#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
1_downloader.py
================================================================================
K-Protocol — Universal GWOSC API v2 Parallel Acquisition & Workspace Manager
================================================================================
Role in the 3-File Sealed Architecture:
  [1] 1_downloader.py   : Live GWOSC API v2 acquisition utility (THIS FILE).
                          - Fetches raw 4 kHz HDF5 strain (H1, L1, V1, K1)
                            into `01_raw_strain/` (auto-slicing 4096s O4 bulk
                            frames down to standard 32s cutouts).
                          - Fetches unaltered official LVK parameter JSONs
                            into `02_ligo_official/`.
  [2] 2_run_engine.py   : 100% offline, SHA-256 sealed physics & residual audit
                          core. Reads ONLY `01_raw_strain/`, writes predictions
                          and noise-convergence diagnostics to `03_predictions/`.
  [3] 3_compare_ligo.py : Offline benchmark auditor comparing `03_predictions/`
                          against `02_ligo_official/` -> `04_audit_reports/`.

Key Features:
  - Zero-setup auto-bootstrap of the 4 standard protocol directories.
  - Interactive numbered dashboard menu when launched without CLI arguments,
    plus full CLI flags for automated batch pipelines.
  - Metadata-based local HDF5 inventory scanner: recognizes ANY existing 32s or
    4096s HDF5 file in `01_raw_strain/` regardless of filename, preventing
    redundant downloads and allowing manual third-party file drops.
  - Automatic local HDF5 cache import
    into the standard K-Protocol directory layout.

Data-integrity / safety features:
  - Sliced 32s windows are only written when EVERY sample was actually covered
    by a source frame (explicit `filled` mask); gappy windows are refused
    instead of being cached forever as "complete".
  - 16 kHz fallback now honours the time offset of the source file (no more
    silent time-shift) and records its provenance in `meta/Provenance`.
  - Native 32s files are validated (4096 Hz + covers event +/- 12 s).
  - Unverified-SSL fallback is OPT-IN (`--insecure-ssl` / K_PROTOCOL_INSECURE_SSL=1).
  - SHA-256 manifest (`01_raw_strain_manifest.json`) of every file acquired.
  - Official-JSON files without PE (`has_pe=false`) are re-fetched automatically.
  - API/network failures are reported as ERR, not as "unavailable".
  - Legacy migration: HDF5 import is atomic and never deletes a differing
    duplicate; archiving of PDFs/scripts is a separate opt-in (default: No).
  - Thread-safe stats, prompt Ctrl+C handling, offline catalog cache,
    prefix (not substring) event matching.
================================================================================
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import ssl
import sys
import threading
import time
from typing import Any, Dict, List, Optional, Set, Tuple
import urllib.error
import urllib.parse
import urllib.request

try:
    import h5py
    import numpy as np
except ImportError as exc:
    sys.stderr.write(
        f"[FATAL] Missing required scientific package: {exc}\n"
        "        Please run: pip install numpy scipy h5py\n"
    )
    sys.exit(1)


# ==============================================================================
# 0. Protocol Constants & Standard Directory Layout
# ==============================================================================
PROTOCOL_VERSION = "1.0.0"
GWOSC_API_V2 = "https://gwosc.org/api/v2"
VALID_DETECTORS = ("H1", "L1", "V1", "K1")
TARGET_SAMPLE_RATE = 4096
SLICE_DURATION_SEC = 32
HALF_WINDOW_SEC = SLICE_DURATION_SEC // 2  # +/- 16 seconds around integer GPS
# A local file counts as "already have it" when it covers event_gps +/- this
# margin. (Native GWOSC 32s files can start ~1 s after floor(gps)-16, so the
# full +/-16 s cannot be required without needlessly re-downloading them.)
CACHE_MARGIN_SEC = 12.0

BASE_DIR = Path(__file__).resolve().parent
DIR_RAW_STRAIN = BASE_DIR / "01_raw_strain"
DIR_LIGO_OFFICIAL = BASE_DIR / "02_ligo_official"
DIR_PREDICTIONS = BASE_DIR / "03_predictions"
DIR_PRED_EVENTS = DIR_PREDICTIONS / "events"
DIR_AUDIT_REPORTS = BASE_DIR / "04_audit_reports"
DIR_LEGACY_ARCHIVE = BASE_DIR / "99_legacy_archive"
FILE_MANIFEST = BASE_DIR / "01_raw_strain_manifest.json"
FILE_CATALOG_CACHE = BASE_DIR / ".gwosc_catalog_cache.json"

OBSERVATORY_NAMES = {
    "H1": "LIGO Hanford Observatory",
    "L1": "LIGO Livingston Observatory",
    "V1": "Virgo Observatory",
    "K1": "KAGRA Observatory",
}

_PRINT_LOCK = threading.Lock()
_STATS_LOCK = threading.Lock()
_MANIFEST_LOCK = threading.Lock()
_STOP_EVENT = threading.Event()  # set on Ctrl+C so workers abort promptly
_MANIFEST_NEW: Dict[str, Dict[str, Any]] = {}


class DownloadAborted(RuntimeError):
    """Raised inside worker threads when the user interrupted the run."""


def safe_print(msg: str) -> None:
    """Thread-safe console output with immediate flush."""
    with _PRINT_LOCK:
        print(msg, flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def record_manifest(
    path: Path,
    source_urls: Optional[List[str]] = None,
    extra: Optional[Dict[str, Any]] = None,
) -> None:
    """Remember SHA-256 / size (+ optional event/detector/GPS context) of an acquired file."""
    try:
        digest = sha256_file(path)
        entry = {
            "sha256": digest,
            "size": path.stat().st_size,
            "recorded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "source_urls": list(source_urls or []),
        }
        if extra:
            entry.update(extra)
        with _MANIFEST_LOCK:
            _MANIFEST_NEW[path.name] = entry
    except OSError:
        pass


def flush_manifest() -> None:
    """Merge newly recorded hashes into `01_raw_strain_manifest.json` atomically."""
    with _MANIFEST_LOCK:
        if not _MANIFEST_NEW:
            return
        new_items = dict(_MANIFEST_NEW)
        _MANIFEST_NEW.clear()
    data: Dict[str, Any] = {"schema": "k_protocol_raw_strain_manifest", "files": {}}
    if FILE_MANIFEST.is_file():
        try:
            with open(FILE_MANIFEST, "r", encoding="utf-8") as f:
                loaded = json.load(f)
            if isinstance(loaded, dict) and isinstance(loaded.get("files"), dict):
                data = loaded
        except (OSError, ValueError):
            pass
    data["files"].update(new_items)
    data["updated_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    data["protocol_version"] = PROTOCOL_VERSION
    tmp = FILE_MANIFEST.with_suffix(".json.tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False, sort_keys=True)
    os.replace(tmp, FILE_MANIFEST)


def ensure_standard_directories() -> None:
    """Create the standard K-Protocol directories (01..04 + 03_predictions/events)."""
    for folder in (
        DIR_RAW_STRAIN,
        DIR_LIGO_OFFICIAL,
        DIR_PREDICTIONS,
        DIR_PRED_EVENTS,
        DIR_AUDIT_REPORTS,
    ):
        folder.mkdir(parents=True, exist_ok=True)


def cleanup_temp_files(folder: Path) -> None:
    """Remove leftover partial download artifacts (`_tmp_bulk_*`, `*.part`)."""
    if not folder.is_dir():
        return
    for pattern in ("_tmp_bulk_*", "*.part", "*.tmp"):
        for item in folder.glob(pattern):
            try:
                item.unlink()
            except OSError:
                pass


# ==============================================================================
# 1. Legacy Workspace Detection & One-Click Migration
# ==============================================================================
def detect_legacy_artifacts(root: Path = BASE_DIR) -> Dict[str, List[Path]]:
    """Scan root workspace for pre-existing local HDF5 caches and legacy files."""
    found: Dict[str, List[Path]] = {
        "cache_hdf5": [],
        "v1_dir": [],
        "v1_hdf5": [],
        "v3_scripts": [],
        "v3_results": [],
        "papers_pdf": [],
    }
    cache_dir = root / "gwosc_32s_cache"
    if cache_dir.is_dir():
        found["cache_hdf5"] = [
            p for p in cache_dir.rglob("*")
            if p.is_file() and p.suffix.lower() in (".hdf5", ".h5")
        ]

    v1_dir = root / "Source_Code_and_Verification"
    if v1_dir.is_dir():
        found["v1_dir"] = [v1_dir]
        found["v1_hdf5"] = [
            p for p in v1_dir.rglob("*")
            if p.is_file() and p.suffix.lower() in (".hdf5", ".h5")
        ]

    for p in root.iterdir():
        if not p.is_file():
            continue
        name = p.name
        if name.startswith(("compare_v3_", "patch_v3_")):
            found["v3_scripts"].append(p)
        elif name.startswith("batch_v3_") and p.suffix.lower() in (".json", ".csv"):
            found["v3_results"].append(p)
        elif p.suffix.lower() == ".pdf":
            found["papers_pdf"].append(p)

    return found


def _atomic_import(src: Path, dst: Path, move: bool) -> str:
    """
    Copy `src` -> `dst` atomically (via `.part` + os.replace).
    Returns 'IMPORTED', 'DUPLICATE' (identical size already at dst) or
    'CONFLICT' (dst exists but differs -> nothing is touched or deleted).
    The source is only removed (move=True) after the copy fully succeeded.
    """
    if dst.exists():
        try:
            same = dst.stat().st_size == src.stat().st_size
        except OSError:
            same = False
        if not same:
            return "CONFLICT"
        if move:
            try:
                src.unlink()
            except OSError:
                pass
        return "DUPLICATE"
    tmp = dst.with_name(dst.name + ".part")
    try:
        shutil.copy2(src, tmp)
        os.replace(tmp, dst)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    if move:
        try:
            src.unlink()
        except OSError:
            pass
    return "IMPORTED"


def migrate_legacy_workspace(root: Path = BASE_DIR, archive_clutter: bool = False) -> Tuple[int, int]:
    """
    Consolidate existing HDF5 files into `01_raw_strain/` without re-downloading.
    Archiving of old scripts/PDFs/results into `99_legacy_archive/` happens ONLY
    when `archive_clutter=True` (explicit opt-in; default is to leave them alone).

    Safety rules: imports are atomic; a same-named but differently-sized file is
    reported as a conflict and left untouched; the old `gwosc_32s_cache/` folder
    is removed only if nothing but temp files remains inside it.
    Returns (migrated_hdf5_count, archived_item_count).
    """
    ensure_standard_directories()
    artifacts = detect_legacy_artifacts(root)
    migrated_h5 = 0
    archived_items = 0

    # 1) Import HDF5 waveforms from existing Source_Code_and_Verification (copy)
    # 2) Import HDF5 waveforms from existing gwosc_32s_cache (move)
    for group, move in (("v1_hdf5", False), ("cache_hdf5", True)):
        for h5_path in artifacts[group]:
            status = _atomic_import(h5_path, DIR_RAW_STRAIN / h5_path.name, move=move)
            if status == "IMPORTED":
                migrated_h5 += 1
            elif status == "CONFLICT":
                safe_print(
                    f"[!] Skipped {h5_path} : a different file named '{h5_path.name}' "
                    f"already exists in 01_raw_strain/ (left untouched)."
                )

    cache_dir = root / "gwosc_32s_cache"
    if cache_dir.is_dir():
        cleanup_temp_files(cache_dir)
        leftovers = [p for p in cache_dir.rglob("*") if p.is_file()]
        if not leftovers:
            try:
                shutil.rmtree(cache_dir)
            except OSError:
                pass
        else:
            safe_print(
                f"[!] `{cache_dir.name}/` kept: {len(leftovers)} file(s) were not imported."
            )

    # 3) Optional archive of pre-existing scripts, papers and old batch outputs
    if archive_clutter:
        dir_papers = DIR_LEGACY_ARCHIVE / "papers"
        dir_scripts = DIR_LEGACY_ARCHIVE / "old_scripts"
        dir_results = DIR_LEGACY_ARCHIVE / "old_results"

        def _archive(src: Path, dst_dir: Path) -> None:
            nonlocal archived_items
            dst_dir.mkdir(parents=True, exist_ok=True)
            dst = dst_dir / src.name
            if dst.exists():
                safe_print(f"[!] Archive skipped (name already in archive): {src.name}")
                return
            shutil.move(str(src), str(dst))
            archived_items += 1

        if artifacts["v1_dir"]:
            _archive(artifacts["v1_dir"][0], DIR_LEGACY_ARCHIVE)
        for pdf in artifacts["papers_pdf"]:
            _archive(pdf, dir_papers)
        for scr in artifacts["v3_scripts"]:
            _archive(scr, dir_scripts)
        for res in artifacts["v3_results"]:
            _archive(res, dir_results)

    return migrated_h5, archived_items


# ==============================================================================
# 2. Local HDF5 Metadata Inventory Scanner (Filename-Agnostic)
# ==============================================================================
class LocalStrainInventory:
    """
    Indexes all `.hdf5` / `.h5` files inside `01_raw_strain/` by reading their
    internal HDF5 headers (`Detector`, `GPSstart`, `Duration`, `Xspacing`).
    Guarantees recognition of any valid GWOSC or third-party strain file
    regardless of how the filename is formatted.
    """

    def __init__(self, strain_dir: Path = DIR_RAW_STRAIN) -> None:
        self.strain_dir = strain_dir
        self._lock = threading.Lock()
        # Map: detector -> list of (gps_start, gps_end, sample_rate, Path)
        self.segments: Dict[str, List[Tuple[float, float, float, Path]]] = {
            det: [] for det in VALID_DETECTORS
        }
        self.total_files = 0
        self.corrupt_files: List[Path] = []
        self.rescan()

    @staticmethod
    def _decode_attr(val: Any) -> str:
        if isinstance(val, (bytes, np.bytes_)):
            return val.decode("utf-8", errors="ignore").strip()
        if isinstance(val, np.ndarray) and val.size > 0:
            item = val.flat[0]
            if isinstance(item, (bytes, np.bytes_)):
                return item.decode("utf-8", errors="ignore").strip()
            return str(item).strip()
        return str(val).strip()

    @classmethod
    def inspect_hdf5_header(cls, path: Path) -> Optional[Tuple[str, float, float, float]]:
        """
        Return (detector, gps_start, gps_end, sample_rate_hz) without reading
        the bulk strain array into memory. Returns None if invalid/corrupt.
        """
        try:
            with h5py.File(path, "r") as h5:
                if "strain" not in h5 or "Strain" not in h5["strain"]:
                    return None
                dset = h5["strain"]["Strain"]
                n_pts = int(dset.shape[0])
                if n_pts < 4096:
                    return None

                # Resolve sample spacing (dt) and start GPS
                dt = float(dset.attrs.get("Xspacing", 0.0))
                gps_start: Optional[float] = None
                if "Xstart" in dset.attrs:
                    gps_start = float(dset.attrs["Xstart"])

                det = ""
                if "meta" in h5:
                    meta = h5["meta"]
                    if "Detector" in meta:
                        det = cls._decode_attr(meta["Detector"][()])
                    if gps_start is None and "GPSstart" in meta:
                        gps_start = float(meta["GPSstart"][()])
                    if dt <= 0.0 and "Duration" in meta and n_pts > 0:
                        dur = float(meta["Duration"][()])
                        if dur > 0:
                            dt = dur / float(n_pts)

                if not det:
                    m = re.search(r"(?:^|[_\-])(H1|L1|V1|K1)(?:[_\-\.]|$)", path.name)
                    if m:
                        det = m.group(1)

                if det not in VALID_DETECTORS or gps_start is None or dt <= 0.0:
                    return None

                fs = round(1.0 / dt)
                gps_end = gps_start + n_pts * dt
                return det, gps_start, gps_end, float(fs)
        except Exception:
            return None

    def rescan(self) -> None:
        with self._lock:
            self.segments = {det: [] for det in VALID_DETECTORS}
            self.total_files = 0
            self.corrupt_files = []
            if not self.strain_dir.is_dir():
                return

            for path in self.strain_dir.rglob("*"):
                if not path.is_file() or path.suffix.lower() not in (".hdf5", ".h5"):
                    continue
                if path.name.startswith("_tmp_bulk_"):
                    continue
                info = self.inspect_hdf5_header(path)
                if info is None:
                    self.corrupt_files.append(path)
                    continue
                det, g0, g1, fs = info
                self.segments[det].append((g0, g1, fs, path))
                self.total_files += 1

    def find_covering_file(
        self, detector: str, event_gps: float, margin_sec: float = CACHE_MARGIN_SEC
    ) -> Optional[Path]:
        """
        Check if an already-downloaded HDF5 file covers [event_gps - margin, event_gps + margin].
        """
        req_start = event_gps - margin_sec
        req_end = event_gps + margin_sec
        with self._lock:
            for g0, g1, _fs, path in self.segments.get(detector, []):
                if g0 <= req_start + 0.5 and g1 >= req_end - 0.5 and path.is_file():
                    return path
        return None

    def register_new_file(self, path: Path) -> None:
        info = self.inspect_hdf5_header(path)
        if info is not None:
            det, g0, g1, fs = info
            with self._lock:
                # Replace any stale entry for the same path (e.g. after --overwrite)
                for d in VALID_DETECTORS:
                    before = len(self.segments[d])
                    self.segments[d] = [s for s in self.segments[d] if s[3] != path]
                    self.total_files -= before - len(self.segments[d])
                self.segments[det].append((g0, g1, fs, path))
                self.total_files += 1


# ==============================================================================
# 3. Resilient HTTP / SSL Client for GWOSC API v2
# ==============================================================================
def _insecure_ssl_requested() -> bool:
    return os.environ.get("K_PROTOCOL_INSECURE_SSL", "").strip().lower() in ("1", "true", "yes")


def _build_ssl_contexts(allow_insecure: bool = False) -> List[ssl.SSLContext]:
    """
    Verified contexts only (certifi first if installed, then the system store).
    An UNVERIFIED context is appended ONLY when explicitly requested
    (`--insecure-ssl` or env K_PROTOCOL_INSECURE_SSL=1): silently falling back to
    no certificate checking would let a man-in-the-middle swap strain data.
    """
    contexts: List[ssl.SSLContext] = []
    try:
        import certifi  # type: ignore
        contexts.append(ssl.create_default_context(cafile=certifi.where()))
    except Exception:
        pass
    try:
        contexts.append(ssl.create_default_context())
    except Exception:
        pass
    if allow_insecure:
        contexts.append(ssl._create_unverified_context())
    return contexts


_SSL_CONTEXTS = _build_ssl_contexts(_insecure_ssl_requested())


def enable_insecure_ssl() -> None:
    """Opt in to the unverified-SSL fallback (Windows Pythons lacking root CAs)."""
    global _SSL_CONTEXTS
    safe_print(
        "[!] WARNING: unverified SSL fallback enabled. Downloads are no longer "
        "protected against tampering; check 01_raw_strain_manifest.json hashes."
    )
    _SSL_CONTEXTS = _build_ssl_contexts(True)


def _ssl_hint(err: Optional[Exception]) -> str:
    if err is not None and "CERTIFICATE_VERIFY_FAILED" in str(err):
        return " (certificate verification failed; install `certifi` or re-run with --insecure-ssl)"
    return ""


def http_get_bytes(url: str, timeout: int = 45, max_retries: int = 4) -> bytes:
    """Download raw bytes from `url` with exponential backoff and SSL fallback."""
    headers = {
        "User-Agent": f"K-Protocol-Downloader/{PROTOCOL_VERSION} (Python/{sys.version.split()[0]})",
        "Accept": "application/json, application/octet-stream, */*",
    }
    last_err: Optional[Exception] = None
    for attempt in range(max_retries):
        for ctx in _SSL_CONTEXTS:
            if _STOP_EVENT.is_set():
                raise DownloadAborted("interrupted")
            try:
                req = urllib.request.Request(url, headers=headers)
                with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                    return resp.read()
            except urllib.error.HTTPError as exc:
                # 404 means endpoint/resource genuinely does not exist; do not spin
                if exc.code == 404:
                    raise
                last_err = exc
                break
            except urllib.error.URLError as exc:
                last_err = exc
                if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                    continue
                break
            except Exception as exc:
                last_err = exc
                break
        if attempt < max_retries - 1:
            time.sleep(1.2 * (2 ** attempt))
    raise RuntimeError(
        f"HTTP request failed after {max_retries} attempts ({url}): {last_err}{_ssl_hint(last_err)}"
    )


def http_get_json(url: str, timeout: int = 35, max_retries: int = 4) -> Any:
    raw = http_get_bytes(url, timeout=timeout, max_retries=max_retries)
    return json.loads(raw.decode("utf-8"))


def stream_download_to_file(url: str, dst_part: Path, timeout: int = 90, max_retries: int = 4) -> None:
    """
    Stream large HDF5 files (e.g. 128 MB O4 4096s frames) in 1 MB chunks.
    The byte count is checked against Content-Length so a truncated transfer is
    retried instead of being accepted.
    """
    headers = {
        "User-Agent": f"K-Protocol-Downloader/{PROTOCOL_VERSION}",
    }
    last_err: Optional[Exception] = None
    try:
        for attempt in range(max_retries):
            for ctx in _SSL_CONTEXTS:
                try:
                    req = urllib.request.Request(url, headers=headers)
                    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                        expected = resp.headers.get("Content-Length")
                        written = 0
                        with open(dst_part, "wb") as out_f:
                            while True:
                                if _STOP_EVENT.is_set():
                                    raise DownloadAborted("interrupted")
                                chunk = resp.read(1024 * 1024)
                                if not chunk:
                                    break
                                out_f.write(chunk)
                                written += len(chunk)
                    if expected is not None and expected.strip().isdigit() and written != int(expected):
                        raise IOError(f"truncated download: got {written} of {expected} bytes")
                    if written > 1024:
                        return
                    last_err = RuntimeError(f"response too small ({written} bytes)")
                    break
                except DownloadAborted:
                    raise
                except urllib.error.HTTPError as exc:
                    if exc.code == 404:
                        raise
                    last_err = exc
                    break
                except urllib.error.URLError as exc:
                    last_err = exc
                    if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                        continue
                    break
                except Exception as exc:
                    last_err = exc
                    break
            if attempt < max_retries - 1:
                time.sleep(1.5 * (2 ** attempt))
        raise RuntimeError(f"Stream download failed ({url}): {last_err}{_ssl_hint(last_err)}")
    except BaseException:
        try:
            dst_part.unlink()
        except OSError:
            pass
        raise


# ==============================================================================
# 4. GWOSC API v2 Live Catalog & Event Discovery
# ==============================================================================
def canonical_event_name(raw_name: str) -> str:
    """Strip `-v1`, `-v2` version suffix to obtain canonical event identifier."""
    clean = raw_name.strip()
    return re.sub(r"-v\d+$", "", clean)


def parse_version_number(short_name: str) -> int:
    m = re.search(r"-v(\d+)$", short_name.strip())
    return int(m.group(1)) if m else 0


def fetch_all_gwosc_events() -> Tuple[Dict[str, Dict[str, Any]], Dict[str, List[str]]]:
    """
    Query GWOSC API v2 `/event-versions` across all pages.
    Returns:
      - events_by_id: canonical_name -> merged event record (keeping highest version
        metadata while remembering all catalogs the event has appeared in).
      - catalog_map : catalog_name -> sorted list of canonical event names.
    """
    url: Optional[str] = f"{GWOSC_API_V2}/event-versions?include-default-parameters=true&page_size=100"
    raw_versions: List[Dict[str, Any]] = []

    while url:
        payload = http_get_json(url)
        if isinstance(payload, dict):
            batch = payload.get("results", [])
            raw_versions.extend(batch)
            nxt = payload.get("next")
            url = str(nxt) if nxt else None
        elif isinstance(payload, list):
            raw_versions.extend(payload)
            url = None
        else:
            url = None

    events_by_id: Dict[str, Dict[str, Any]] = {}
    catalog_sets: Dict[str, Set[str]] = {}

    for item in raw_versions:
        if not isinstance(item, dict):
            continue
        short_name = str(item.get("shortName") or item.get("name") or "").strip()
        if not short_name or item.get("gps") is None:
            continue

        ev_id = canonical_event_name(str(item.get("name") or short_name))
        ver_num = parse_version_number(short_name)
        cat_name = str(item.get("catalog") or "Uncategorized").strip()
        dets = sorted(
            d for d in (item.get("detectors") or [])
            if d in VALID_DETECTORS
        )
        gps_val = float(item["gps"])

        catalog_sets.setdefault(cat_name, set()).add(ev_id)

        existing = events_by_id.get(ev_id)
        if existing is None:
            events_by_id[ev_id] = {
                "event": ev_id,
                "shortName": short_name,
                "version": ver_num,
                "primary_catalog": cat_name,
                "catalogs": {cat_name},
                "gps": gps_val,
                "detectors": set(dets),
                "summary_payload": item,
            }
        else:
            existing["catalogs"].add(cat_name)
            existing["detectors"].update(dets)
            if ver_num >= existing["version"]:
                existing["shortName"] = short_name
                existing["version"] = ver_num
                existing["primary_catalog"] = cat_name
                existing["gps"] = gps_val
                existing["summary_payload"] = item

    # Finalize sets into sorted lists
    for rec in events_by_id.values():
        rec["catalogs"] = sorted(rec["catalogs"])
        rec["detectors"] = [d for d in VALID_DETECTORS if d in rec["detectors"]]

    catalog_map: Dict[str, List[str]] = {}
    for cat, ev_set in sorted(catalog_sets.items()):
        catalog_map[cat] = sorted(ev_set, key=lambda eid: events_by_id[eid]["gps"])

    return events_by_id, catalog_map


def load_event_catalog() -> Tuple[Dict[str, Dict[str, Any]], Dict[str, List[str]]]:
    """
    Live catalog with an on-disk fallback: a successful fetch refreshes
    `.gwosc_catalog_cache.json`; if the API is unreachable the last cached copy
    is used (with a warning) so local data can still be inspected/upgraded.
    """
    try:
        events_by_id, catalog_map = fetch_all_gwosc_events()
        try:
            tmp = FILE_CATALOG_CACHE.with_suffix(".json.tmp")
            with open(tmp, "w", encoding="utf-8") as f:
                json.dump(
                    {"saved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                     "events_by_id": events_by_id, "catalog_map": catalog_map},
                    f, ensure_ascii=False,
                )
            os.replace(tmp, FILE_CATALOG_CACHE)
        except (OSError, TypeError, ValueError):
            pass
        return events_by_id, catalog_map
    except DownloadAborted:
        raise
    except Exception as exc:
        if FILE_CATALOG_CACHE.is_file():
            try:
                with open(FILE_CATALOG_CACHE, "r", encoding="utf-8") as f:
                    cached = json.load(f)
                safe_print(
                    f"[!] GWOSC API unreachable ({exc}).\n"
                    f"    Using cached catalog from {cached.get('saved_utc', '?')}; "
                    f"downloads will probably fail until the network is back."
                )
                return cached["events_by_id"], cached["catalog_map"]
            except (OSError, ValueError, KeyError):
                pass
        sys.stderr.write(
            f"[FATAL] Cannot reach GWOSC API v2 and no cached catalog exists: {exc}\n"
        )
        sys.exit(2)


def match_events(events_by_id: Dict[str, Dict[str, Any]], tokens: List[str]) -> List[str]:
    """Case-insensitive event-name PREFIX match (exact names are prefixes of themselves)."""
    toks = [t.strip().upper() for t in tokens if t.strip()]
    return [eid for eid in events_by_id if any(eid.upper().startswith(t) for t in toks)]


# ==============================================================================
# 5. Official LIGO Parameter JSON Fetcher -> `02_ligo_official/`
# ==============================================================================
def _cached_json_has_pe(path: Path) -> bool:
    """
    True if the cached official record already contains PE parameters.
    New files carry a `has_pe` flag near the top (cheap head sniff); files written
    by version 1.0.0 lack it, so they are parsed once to decide.
    """
    try:
        with open(path, "r", encoding="utf-8") as f:
            head = f.read(2048)
        m = re.search(r'"has_pe"\s*:\s*(true|false)', head)
        if m:
            return m.group(1) == "true"
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        return bool(data.get("parameter_sets")) or bool(
            (data.get("event_version_detail") or {}).get("default_parameters")
        )
    except (OSError, ValueError, AttributeError):
        return False  # unreadable/corrupt cache -> fetch again


def fetch_official_ligo_json(
    ev_rec: Dict[str, Any],
    overwrite: bool = False,
) -> Tuple[str, str]:
    """
    Download unaltered GWOSC API v2 event-version detail and full PE parameter
    sets into `02_ligo_official/{event}.json`.
    Returns (status_tag, detail_message).
    """
    ev_id = ev_rec["event"]
    short_name = ev_rec["shortName"]
    out_path = DIR_LIGO_OFFICIAL / f"{ev_id}.json"

    if out_path.is_file() and out_path.stat().st_size > 64 and not overwrite:
        # Re-fetch records saved before PE results were published (has_pe=false).
        if _cached_json_has_pe(out_path):
            return "CACHED", out_path.name

    q_short = urllib.parse.quote(short_name)
    detail_url = f"{GWOSC_API_V2}/event-versions/{q_short}?include-default-parameters=true"
    detail_data = http_get_json(detail_url)

    # Fetch full posterior parameter sets (`/parameters` endpoint, paginated if needed)
    param_sets: List[Any] = []
    p_url: Optional[str] = f"{GWOSC_API_V2}/event-versions/{q_short}/parameters?page_size=100"
    try:
        while p_url:
            p_payload = http_get_json(p_url)
            if isinstance(p_payload, dict) and "results" in p_payload:
                param_sets.extend(p_payload.get("results", []))
                nxt = p_payload.get("next")
                p_url = str(nxt) if nxt else None
            elif isinstance(p_payload, list):
                param_sets.extend(p_payload)
                p_url = None
            elif isinstance(p_payload, dict):
                param_sets.append(p_payload)
                p_url = None
            else:
                p_url = None
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise

    has_pe = bool(param_sets) or bool(detail_data.get("default_parameters"))
    envelope = {
        "schema": "gwosc_api_v2_official_record",
        "has_pe": has_pe,  # keep near the top: `_cached_json_has_pe` sniffs the file head
        "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "event": ev_id,
        "shortName": short_name,
        "catalog": detail_data.get("catalog", ev_rec["primary_catalog"]),
        "all_catalogs": ev_rec["catalogs"],
        "gps": detail_data.get("gps", ev_rec["gps"]),
        "detectors": detail_data.get("detectors", ev_rec["detectors"]),
        "event_version_detail": detail_data,
        "parameter_sets": param_sets,
    }

    tmp_path = DIR_LIGO_OFFICIAL / f"{ev_id}.json.tmp"
    with open(tmp_path, "w", encoding="utf-8") as f:
        json.dump(envelope, f, indent=2, ensure_ascii=False)
    os.replace(tmp_path, out_path)

    return ("SAVED" if has_pe else "SAVED_NO_PE_YET"), out_path.name


# ==============================================================================
# 6. Raw 4 kHz Strain Fetcher & 4096s -> 32s Slicer -> `01_raw_strain/`
# ==============================================================================
def _entry_url(e: Dict[str, Any]) -> str:
    return str(e.get("download_url") or e.get("url") or "").strip()


def _entry_sr(e: Dict[str, Any]) -> int:
    sr = int(e.get("sample_rate") or 0)
    if sr == 0:
        dl = _entry_url(e).upper()
        if "4KHZ" in dl:
            return 4096
        if "16KHZ" in dl:
            return 16384
    return sr


def _entry_dur(e: Dict[str, Any]) -> int:
    d = int(e.get("duration") or 0)
    if d == 0:
        m = re.search(r"-(\d+)\.(?:hdf5|h5)$", _entry_url(e), re.I)
        if m:
            return int(m.group(1))
    return d


def _entry_gstart(e: Dict[str, Any]) -> Optional[int]:
    gs = e.get("gps_start")
    if gs is not None:
        return int(gs)
    m = re.search(r"-(\d{9,11})-\d+\.(?:hdf5|h5)$", _entry_url(e), re.I)
    return int(m.group(1)) if m else None


def _query_strain_file_entries(short_name: str, detector: str, gps: float) -> List[Dict[str, Any]]:
    """
    Query GWOSC API v2 for HDF5 strain files covering [gps - 16, gps + 16].
    Combines event-version strain-files and GPS-range strain-files fallback.
    A 404 simply means "nothing listed"; any OTHER failure (network, 5xx, bad
    JSON) is raised if it left us without candidates, so that a transient outage
    is reported as an error and not mistaken for "no data on GWOSC".
    """
    q_short = urllib.parse.quote(short_name)
    t_req0 = int(math.floor(gps)) - HALF_WINDOW_SEC
    t_req1 = t_req0 + SLICE_DURATION_SEC

    candidates: List[Dict[str, Any]] = []
    errors: List[str] = []
    urls_to_try = [
        f"{GWOSC_API_V2}/event-versions/{q_short}/strain-files?detector={detector}",
        f"{GWOSC_API_V2}/strain-files?detector={detector}&gps-start={t_req0}&gps-end={t_req1}",
    ]

    seen_dl: Set[str] = set()
    for api_url in urls_to_try:
        try:
            payload = http_get_json(api_url)
            rows = payload.get("results", []) if isinstance(payload, dict) else (
                payload if isinstance(payload, list) else []
            )
            for r in rows:
                if not isinstance(r, dict):
                    continue
                det = str(r.get("detector") or "")
                if det and det != detector:
                    continue
                dl_url = _entry_url(r)
                if not dl_url or dl_url in seen_dl:
                    continue
                fmt = str(r.get("file_format") or "")
                if not dl_url.lower().endswith((".hdf5", ".h5")) and "HDF" not in fmt.upper():
                    continue
                seen_dl.add(dl_url)
                candidates.append(r)
        except DownloadAborted:
            raise
        except urllib.error.HTTPError as exc:
            if exc.code != 404:
                errors.append(f"HTTP {exc.code} @ {api_url}")
            continue
        except Exception as exc:
            errors.append(f"{exc}")
            continue
        # If event-version endpoint already returned exact 32s 4096Hz file, stop early
        if any(_entry_dur(c) == 32 and _entry_sr(c) == TARGET_SAMPLE_RATE for c in candidates):
            break

    if not candidates and errors:
        raise RuntimeError("GWOSC strain-file query failed: " + "; ".join(errors[:2]))
    return candidates


def _frames_overlapping(
    entries: List[Dict[str, Any]], sample_rate: int, t0: int, t1: int, min_dur: int
) -> List[Dict[str, Any]]:
    """Frames at `sample_rate` that overlap [t0, t1), sorted by start, de-duplicated."""
    known: List[Tuple[int, Dict[str, Any]]] = []
    unknown: List[Dict[str, Any]] = []
    for e in entries:
        dur = _entry_dur(e)
        if _entry_sr(e) != sample_rate or dur < min_dur:
            continue
        gs = _entry_gstart(e)
        if gs is None:
            unknown.append(e)
        elif gs + dur > t0 and gs < t1:
            known.append((gs, e))
    known.sort(key=lambda x: x[0])
    chosen: List[Dict[str, Any]] = []
    seen_gs: Set[int] = set()
    for gs, e in known:
        if gs not in seen_gs:
            seen_gs.add(gs)
            chosen.append(e)
    if not chosen and unknown:
        chosen = [unknown[0]]  # start unknown: coverage is verified after download
    return chosen


def _select_optimal_strain_files(
    entries: List[Dict[str, Any]], gps: float
) -> Tuple[str, List[Dict[str, Any]]]:
    """
    Prefer native 32-second 4096 Hz HDF5 cutouts when available (O1-O3).
    Otherwise select covering 4096-second 4096 Hz bulk HDF5 frame(s) (O4).
    Falls back to 16384 Hz HDF5 (4x anti-aliased decimation) only if 4096 Hz is absent.
    """
    t0 = int(math.floor(gps)) - HALF_WINDOW_SEC
    t1 = t0 + SLICE_DURATION_SEC

    # 1) Exact 32s @ 4096 Hz (prefer one whose known start covers the event)
    exact_32 = [e for e in entries if _entry_dur(e) == 32 and _entry_sr(e) == TARGET_SAMPLE_RATE]
    if exact_32:
        def _covers(e: Dict[str, Any]) -> bool:
            gs = _entry_gstart(e)
            return (
                gs is not None
                and gs <= gps - CACHE_MARGIN_SEC + 0.5
                and gs + 32 >= gps + CACHE_MARGIN_SEC - 0.5
            )
        exact_32.sort(key=lambda e: not _covers(e))  # stable: covering files first
        return "NATIVE_32S", [exact_32[0]]

    # 2) Bulk frames @ 4096 Hz overlapping [t0, t1]
    bulk_4k = _frames_overlapping(entries, TARGET_SAMPLE_RATE, t0, t1, min_dur=SLICE_DURATION_SEC + 1)
    if bulk_4k:
        return "SLICE_BULK_4K", bulk_4k

    # 3) Fallback: any 16384 Hz frame(s) overlapping the window
    any_16k = _frames_overlapping(entries, 16384, t0, t1, min_dur=0)
    if any_16k:
        return "DECIMATE_16K", any_16k

    return "NONE", []


def place_native_rate_segment(
    canvas: np.ndarray,
    filled: np.ndarray,
    read_fn: Any,
    g0_raw: float,
    n_raw: int,
    gps_start_32: int,
) -> None:
    """
    Copy the part of a 4096 Hz source segment (starting at GPS `g0_raw`, `n_raw`
    samples, read via `read_fn(i0, i1)`) that falls inside the output window into
    `canvas`, marking the covered samples in `filled`.
    """
    n_out = canvas.size
    off = int(round((g0_raw - float(gps_start_32)) * TARGET_SAMPLE_RATE))
    i_out0 = max(0, off)
    i_out1 = min(n_out, off + n_raw)
    if i_out1 > i_out0:
        i_in0 = i_out0 - off
        i_in1 = i_in0 + (i_out1 - i_out0)
        canvas[i_out0:i_out1] = np.asarray(read_fn(i_in0, i_in1), dtype=np.float64)
        filled[i_out0:i_out1] = True


def place_decimated_segment(
    canvas: np.ndarray,
    filled: np.ndarray,
    read_fn: Any,
    g0_raw: float,
    n_raw: int,
    fs_raw: int,
    gps_start_32: int,
) -> None:
    """
    Decimate a high-rate source segment (e.g. 16384 Hz) to 4096 Hz and place it on
    the output grid with the correct time offset.

    * Handles sources that start before OR after the window start.
    * Reads 2 s of padding on each side (where the file has it) so the FIR
      anti-aliasing filter's edge transient stays outside the 32 s window; edges
      that coincide with the real file boundary cannot be padded.
    * The decimation phase is chosen so decimated samples land exactly on the
      4096 Hz grid anchored at `gps_start_32`.
    """
    from scipy import signal as sp_signal

    if fs_raw % TARGET_SAMPLE_RATE != 0:
        raise RuntimeError(f"Cannot decimate {fs_raw} Hz to {TARGET_SAMPLE_RATE} Hz (not an integer ratio)")
    ratio = fs_raw // TARGET_SAMPLE_RATE
    n_out = canvas.size
    pad_raw = 2 * fs_raw  # multiple of `ratio`

    i_s = int(round((float(gps_start_32) - g0_raw) * fs_raw))  # raw index of window start
    i_r0 = i_s - pad_raw if i_s - pad_raw >= 0 else (i_s % ratio)
    i_r1 = min(n_raw, i_s + n_out * ratio + pad_raw)
    if i_r1 - i_r0 < ratio * 64 or i_r1 <= 0:
        return

    raw = np.asarray(read_fn(i_r0, i_r1), dtype=np.float64)
    # Zero-phase polyphase FIR with a Kaiser(14) window: ~1e-7 passband error
    # (scipy's default `decimate` FIR is only ~1e-3 accurate at 100 Hz).
    dec = sp_signal.resample_poly(raw, 1, ratio, window=("kaiser", 14.0))

    shift = (i_r0 - i_s) // ratio  # canvas index of dec[0] (exact: difference divisible by ratio)
    k0 = max(0, -shift)
    c0 = shift + k0
    c1 = min(n_out, shift + dec.size)
    if c1 > c0:
        canvas[c0:c1] = dec[k0:k0 + (c1 - c0)]
        filled[c0:c1] = True


def _write_standard_32s_hdf5(
    out_path: Path,
    strain_32s: np.ndarray,
    detector: str,
    gps_start_32: int,
    event_id: str,
    event_gps: float,
    source_urls: List[str],
    provenance: str = "sliced-4096Hz",
) -> None:
    """
    Write a GWOSC-layout 32-second 4096 Hz HDF5 file atomically.
    `strain/Strain` and `meta/*` follow the GWOSC layout (readable by
    `2_run_engine.py`, `gwpy`, `pycbc`, `h5py`). NOTE: `quality/simple/DQmask` is a
    K-Protocol mask (1 = all samples of that second are finite), NOT GWOSC's
    category bit-mask.
    """
    n_expected = SLICE_DURATION_SEC * TARGET_SAMPLE_RATE  # 131,072 samples
    if strain_32s.shape != (n_expected,):
        raise ValueError(f"Expected {n_expected} samples, got {strain_32s.shape}")

    tmp_out = out_path.with_suffix(".hdf5.part")
    dt = 1.0 / float(TARGET_SAMPLE_RATE)

    with h5py.File(tmp_out, "w") as h5:
        grp_strain = h5.create_group("strain")
        dset = grp_strain.create_dataset(
            "Strain",
            data=strain_32s.astype(np.float64),
            dtype=np.float64,
            compression="gzip",
            compression_opts=4,
        )
        dset.attrs["Npoints"] = int(n_expected)
        dset.attrs["Xspacing"] = float(dt)
        dset.attrs["Xstart"] = float(gps_start_32)
        dset.attrs["Xunits"] = "seconds"
        dset.attrs["Yunits"] = "strain"

        grp_meta = h5.create_group("meta")
        str_dt = h5py.string_dtype(encoding="utf-8")
        grp_meta.create_dataset("Detector", data=detector, dtype=str_dt)
        grp_meta.create_dataset("Observatory", data=OBSERVATORY_NAMES.get(detector, detector), dtype=str_dt)
        grp_meta.create_dataset("GPSstart", data=int(gps_start_32), dtype=np.int64)
        grp_meta.create_dataset("Duration", data=int(SLICE_DURATION_SEC), dtype=np.int64)
        grp_meta.create_dataset("EventName", data=event_id, dtype=str_dt)
        grp_meta.create_dataset("EventGPS", data=float(event_gps), dtype=np.float64)
        grp_meta.create_dataset("SourceURL", data=";".join(source_urls), dtype=str_dt)
        grp_meta.create_dataset("KProtocolSlicer", data=PROTOCOL_VERSION, dtype=str_dt)
        grp_meta.create_dataset("Provenance", data=provenance, dtype=str_dt)

        grp_qual = h5.create_group("quality")
        grp_simple = grp_qual.create_group("simple")
        valid_mask = (~np.isnan(strain_32s)).astype(np.int32)
        # 1 Hz mask (1 = all 4096 samples in that second are finite)
        dq_1hz = valid_mask.reshape(SLICE_DURATION_SEC, TARGET_SAMPLE_RATE).all(axis=1).astype(np.int32)
        qset = grp_simple.create_dataset("DQmask", data=dq_1hz, dtype=np.int32)
        qset.attrs["Xstart"] = float(gps_start_32)
        qset.attrs["Xspacing"] = 1.0
        qset.attrs["Semantics"] = "K-Protocol: 1 = all samples finite; not GWOSC DQ category bits"

    os.replace(tmp_out, out_path)


def fetch_detector_strain_32s(
    ev_rec: Dict[str, Any],
    detector: str,
    inventory: LocalStrainInventory,
    overwrite: bool = False,
) -> Tuple[str, str]:
    """
    Acquire 32-second 4096 Hz HDF5 strain for `(event, detector)` into `01_raw_strain/`.
    Skips immediately if any local HDF5 file already covers the event GPS window.

    Status tags: CACHED, DOWNLOADED_32S, SLICED_32S, UNAVAILABLE, and INCOMPLETE
    (source frames did not cover the whole 32 s window -> nothing is written).
    """
    if _STOP_EVENT.is_set():
        raise DownloadAborted("interrupted")

    ev_id = ev_rec["event"]
    short_name = ev_rec["shortName"]
    gps = float(ev_rec["gps"])
    gps_start_32 = int(math.floor(gps)) - HALF_WINDOW_SEC
    out_name = f"{ev_id}_{detector}_4KHZ_32S_{gps_start_32}.hdf5"
    out_path = DIR_RAW_STRAIN / out_name

    if not overwrite:
        existing = inventory.find_covering_file(detector, gps)
        if existing is not None:
            return "CACHED", existing.name

    entries = _query_strain_file_entries(short_name, detector, gps)
    mode, chosen = _select_optimal_strain_files(entries, gps)
    if mode == "NONE" or not chosen:
        return "UNAVAILABLE", f"No 4kHz HDF5 on GWOSC for {detector}"

    # Case A: Native 32s 4096 Hz file on GWOSC -> direct download + validation
    if mode == "NATIVE_32S":
        dl_url = _entry_url(chosen[0])
        tmp_part = DIR_RAW_STRAIN / f"_tmp_bulk_{ev_id}_{detector}_{threading.get_ident()}.part"
        try:
            stream_download_to_file(dl_url, tmp_part)
            hdr = LocalStrainInventory.inspect_hdf5_header(tmp_part)
            if hdr is None:
                raise RuntimeError("Downloaded 32s HDF5 failed header validation")
            det_h, g0, g1, fs_h = hdr
            if det_h != detector or int(fs_h) != TARGET_SAMPLE_RATE:
                raise RuntimeError(f"Unexpected file content: detector={det_h}, fs={fs_h} Hz")
            if not (g0 <= gps - CACHE_MARGIN_SEC + 0.5 and g1 >= gps + CACHE_MARGIN_SEC - 0.5):
                raise RuntimeError(
                    f"Native file spans GPS {g0:.0f}-{g1:.0f}, does not cover event {gps:.1f} +/- {CACHE_MARGIN_SEC:.0f}s"
                )
            # Name by the ACTUAL start GPS (can differ from floor(gps)-16 by ~1 s)
            final_path = DIR_RAW_STRAIN / f"{ev_id}_{detector}_4KHZ_32S_{int(round(g0))}.hdf5"
            os.replace(tmp_part, final_path)
            record_manifest(final_path, [dl_url], {"event": ev_id, "event_gps": gps, "detector": detector})
            inventory.register_new_file(final_path)
            return "DOWNLOADED_32S", final_path.name
        finally:
            if tmp_part.exists():
                try:
                    tmp_part.unlink()
                except OSError:
                    pass

    # Case B: Bulk 4096s (O4) or 16kHz -> download temp frame(s), slice exact 32s, purge temp
    n_out = SLICE_DURATION_SEC * TARGET_SAMPLE_RATE
    canvas = np.full(n_out, np.nan, dtype=np.float64)
    filled = np.zeros(n_out, dtype=bool)  # which samples were really supplied by a source
    source_urls: List[str] = []
    used_decimation = False
    decimated_from = 0

    for seg_idx, entry in enumerate(chosen):
        dl_url = _entry_url(entry)
        source_urls.append(dl_url)
        tmp_bulk = DIR_RAW_STRAIN / f"_tmp_bulk_{ev_id}_{detector}_{seg_idx}_{threading.get_ident()}.part"
        try:
            stream_download_to_file(dl_url, tmp_bulk, timeout=120)
            with h5py.File(tmp_bulk, "r") as h5:
                dset = h5["strain"]["Strain"]
                dt_raw = float(dset.attrs.get("Xspacing", 1.0 / TARGET_SAMPLE_RATE))
                fs_raw = int(round(1.0 / dt_raw))
                if "Xstart" in dset.attrs:
                    g0_raw = float(dset.attrs["Xstart"])
                else:
                    g0_raw = float(h5["meta"]["GPSstart"][()])
                n_raw = int(dset.shape[0])

                def _read(a: int, b: int, _d: Any = dset) -> np.ndarray:
                    return _d[a:b]

                if fs_raw == TARGET_SAMPLE_RATE:
                    place_native_rate_segment(canvas, filled, _read, g0_raw, n_raw, gps_start_32)
                elif fs_raw % TARGET_SAMPLE_RATE == 0:
                    place_decimated_segment(canvas, filled, _read, g0_raw, n_raw, fs_raw, gps_start_32)
                    used_decimation = True
                    decimated_from = fs_raw
                else:
                    raise RuntimeError(f"Unsupported source sample rate {fs_raw} Hz in {dl_url}")
        finally:
            if tmp_bulk.exists():
                try:
                    tmp_bulk.unlink()
                except OSError:
                    pass

    n_filled = int(filled.sum())
    if n_filled < n_out:
        missing_s = (n_out - n_filled) / float(TARGET_SAMPLE_RATE)
        return (
            "INCOMPLETE",
            f"{detector}: source frames cover only {n_filled}/{n_out} samples "
            f"({missing_s:.1f}s missing) of the 32s window; nothing written",
        )

    provenance = (
        f"decimated-{decimated_from}Hz-to-4096Hz-kaiser14-polyphase-zero-phase" if used_decimation else "sliced-4096Hz"
    )
    _write_standard_32s_hdf5(
        out_path=out_path,
        strain_32s=canvas,
        detector=detector,
        gps_start_32=gps_start_32,
        event_id=ev_id,
        event_gps=gps,
        source_urls=source_urls,
        provenance=provenance,
    )
    record_manifest(out_path, source_urls, {"event": ev_id, "event_gps": gps, "detector": detector})
    inventory.register_new_file(out_path)
    return "SLICED_32S", out_path.name


# ==============================================================================
# 7. Parallel Batch Execution Engine
# ==============================================================================
def execute_acquisition_plan(
    target_events: List[Dict[str, Any]],
    inventory: LocalStrainInventory,
    fetch_strain: bool = True,
    fetch_json: bool = True,
    workers: int = 8,
    overwrite: bool = False,
) -> None:
    """
    Execute parallel download of 4-detector HDF5 cutouts and official LIGO JSONs.
    """
    if not target_events:
        print("[!] No matching events selected. Nothing to download.")
        return

    ensure_standard_directories()
    cleanup_temp_files(DIR_RAW_STRAIN)
    _STOP_EVENT.clear()

    print("\n" + "=" * 100)
    print(
        f" K-PROTOCOL ACQUISITION RUN | Events={len(target_events)} | "
        f"Strain={'ON' if fetch_strain else 'OFF'} | LIGO-JSON={'ON' if fetch_json else 'OFF'} | "
        f"Threads={workers}"
    )
    print("=" * 100)

    t_start = time.perf_counter()
    stats = {
        "strain_cached": 0,
        "strain_new": 0,
        "strain_unavail": 0,
        "strain_incomplete": 0,
        "strain_err": 0,
        "json_cached": 0,
        "json_new": 0,
        "json_err": 0,
    }

    def bump(key: str) -> None:
        with _STATS_LOCK:
            stats[key] += 1

    def _short(exc: BaseException, n: int = 140) -> str:
        msg = str(exc).replace("\n", " ")
        return msg if len(msg) <= n else msg[: n - 3] + "..."

    def _process_single_event(idx: int, total: int, ev: Dict[str, Any]) -> None:
        ev_id = ev["event"]
        dets: List[str] = ev["detectors"]
        det_reports: List[str] = []
        notes: List[str] = []

        if fetch_strain:
            for det in dets:
                if _STOP_EVENT.is_set():
                    return
                try:
                    st, detail = fetch_detector_strain_32s(ev, det, inventory, overwrite=overwrite)
                    if st == "CACHED":
                        bump("strain_cached")
                        det_reports.append(f"{det}:OK(cached)")
                    elif st in ("DOWNLOADED_32S", "SLICED_32S"):
                        bump("strain_new")
                        tag = "32s" if st == "DOWNLOADED_32S" else "sliced"
                        det_reports.append(f"{det}:NEW({tag})")
                    elif st == "INCOMPLETE":
                        bump("strain_incomplete")
                        det_reports.append(f"{det}:INCOMPLETE")
                        notes.append(detail)
                    else:
                        bump("strain_unavail")
                        det_reports.append(f"{det}:N/A")
                except DownloadAborted:
                    return
                except Exception as exc:
                    bump("strain_err")
                    det_reports.append(f"{det}:ERR({_short(exc)})")

        json_report = ""
        if fetch_json and not _STOP_EVENT.is_set():
            try:
                jst, _jname = fetch_official_ligo_json(ev, overwrite=overwrite)
                if jst == "CACHED":
                    bump("json_cached")
                    json_report = "JSON:OK(cached)"
                else:
                    bump("json_new")
                    json_report = f"JSON:{jst}"
            except DownloadAborted:
                return
            except Exception as exc:
                bump("json_err")
                json_report = f"JSON:ERR({_short(exc)})"

        parts = [p for p in (" ".join(det_reports), json_report) if p]
        line = (
            f"  [{idx:3d}/{total:3d}] {ev_id:<20} ({ev['primary_catalog']:<18}) | "
            + " | ".join(parts)
        )
        if notes:
            line += "".join(f"\n        ! {n}" for n in notes)
        safe_print(line)

    interrupted = False
    pool = ThreadPoolExecutor(max_workers=max(1, workers))
    futures = [
        pool.submit(_process_single_event, i + 1, len(target_events), ev)
        for i, ev in enumerate(target_events)
    ]
    try:
        for fut in as_completed(futures):
            try:
                fut.result()
            except DownloadAborted:
                pass
            except Exception as exc:  # a bug in one event must not abort the whole batch
                bump("strain_err")
                safe_print(f"  [!] worker failure: {_short(exc)}")
    except KeyboardInterrupt:
        interrupted = True
        _STOP_EVENT.set()
        safe_print("\n[!] Interrupted by user (Ctrl+C). Stopping workers and cleaning up `.part` files...")
        pool.shutdown(wait=True, cancel_futures=True)  # downloads abort at the next chunk
    finally:
        pool.shutdown(wait=True)
        cleanup_temp_files(DIR_RAW_STRAIN)  # safe now: no worker is running any more
        try:
            flush_manifest()
        except OSError as exc:
            safe_print(f"[!] Could not write {FILE_MANIFEST.name}: {exc}")
        _STOP_EVENT.clear()

    elapsed = time.perf_counter() - t_start
    print("-" * 100)
    print(
        f" [{'INTERRUPTED' if interrupted else 'COMPLETED'} in {elapsed:.1f}s]\n"
        f"   - 01_raw_strain/    : New={stats['strain_new']}, Cached={stats['strain_cached']}, "
        f"Unavailable={stats['strain_unavail']}, Incomplete={stats['strain_incomplete']}, "
        f"Errors={stats['strain_err']}\n"
        f"   - 02_ligo_official/ : New={stats['json_new']}, Cached={stats['json_cached']}, "
        f"Errors={stats['json_err']}\n"
        f"   - SHA-256 manifest  : {FILE_MANIFEST.name}"
    )
    print("=" * 100)


# ==============================================================================
# 8. Interactive Console Dashboard (User-Friendly Korean/Global UX in English)
# ==============================================================================
def parse_number_selection(raw_inp: str, max_idx: int) -> List[int]:
    """Parse inputs like `1`, `1,3,5`, `2-4` into 1-based sorted indices."""
    chosen: Set[int] = set()
    for token in raw_inp.split(","):
        tok = token.strip()
        if not tok:
            continue
        if "-" in tok:
            a_str, b_str = tok.split("-", 1)
            if a_str.strip().isdigit() and b_str.strip().isdigit():
                a, b = int(a_str), int(b_str)
                for k in range(min(a, b), max(a, b) + 1):
                    if 1 <= k <= max_idx:
                        chosen.add(k)
        elif tok.isdigit():
            k = int(tok)
            if 1 <= k <= max_idx:
                chosen.add(k)
    return sorted(chosen)


def count_local_coverage(
    ev_ids: List[str],
    events_by_id: Dict[str, Dict[str, Any]],
    inventory: LocalStrainInventory,
) -> Tuple[int, int, int]:
    """
    Return (full_strain_events, partial_strain_events, official_json_events)
    currently stored locally for a list of event IDs.
    """
    full_s = 0
    part_s = 0
    json_cnt = 0
    for eid in ev_ids:
        ev = events_by_id[eid]
        dets = ev["detectors"]
        have_dets = [
            d for d in dets
            if inventory.find_covering_file(d, ev["gps"], margin_sec=CACHE_MARGIN_SEC) is not None
        ]
        if dets and len(have_dets) == len(dets):
            full_s += 1
        elif have_dets:
            part_s += 1
        if (DIR_LIGO_OFFICIAL / f"{eid}.json").is_file():
            json_cnt += 1
    return full_s, part_s, json_cnt


# ==============================================================================
# 7b. Manifest sync: SHA-256 + event / event_gps for EVERY local HDF5 (offline-capable)
# ==============================================================================
def _gps_from_official_json(folder: Path) -> Dict[str, Dict[str, Any]]:
    """Fallback catalog from `02_ligo_official/*.json` (only `gps`/detectors are read)."""
    out: Dict[str, Dict[str, Any]] = {}
    if not folder.is_dir():
        return out

    def _find_gps(obj: Any, depth: int = 0) -> Optional[float]:
        if depth > 4:
            return None
        if isinstance(obj, dict):
            for key in ("gps", "GPS", "gps_time", "event_gps"):
                v = obj.get(key)
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    return float(v)
            for v in obj.values():
                r = _find_gps(v, depth + 1)
                if r is not None:
                    return r
        elif isinstance(obj, list):
            for v in obj[:50]:
                r = _find_gps(v, depth + 1)
                if r is not None:
                    return r
        return None

    for jp in sorted(folder.glob("*.json")):
        try:
            with open(jp, "r", encoding="utf-8") as f:
                g = _find_gps(json.load(f))
        except (OSError, ValueError):
            continue
        if g is not None:
            out[canonical_event_name(jp.stem)] = {"event": canonical_event_name(jp.stem), "gps": g, "detectors": []}
    return out


def _catalog_for_sync() -> Tuple[Dict[str, Dict[str, Any]], str]:
    """Offline first: local catalog cache -> official JSONs -> live API (only if both are empty)."""
    if FILE_CATALOG_CACHE.is_file():
        try:
            with open(FILE_CATALOG_CACHE, "r", encoding="utf-8") as f:
                ev = json.load(f).get("events_by_id")
            if isinstance(ev, dict) and ev:
                return ev, "catalog_cache"
        except (OSError, ValueError):
            pass
    ev = _gps_from_official_json(DIR_LIGO_OFFICIAL)
    if ev:
        return ev, "02_ligo_official_json"
    try:
        ev, _ = load_event_catalog()
        return ev, "gwosc_api"
    except SystemExit:
        return {}, "none"


def match_event_for_file(
    events_by_id: Dict[str, Dict[str, Any]], detector: str, g0: float, g1: float
) -> Optional[Tuple[str, float]]:
    """Event whose GPS lies inside [g0, g1] and which has this detector (if listed); nearest to file centre."""
    mid = 0.5 * (g0 + g1)
    best: Optional[Tuple[float, str, float]] = None
    for eid, ev in events_by_id.items():
        try:
            gps = float(ev["gps"])
        except (KeyError, TypeError, ValueError):
            continue
        dets = ev.get("detectors") or []
        if not (g0 <= gps <= g1):
            continue
        if dets and detector not in dets:
            continue
        d = abs(gps - mid)
        if best is None or d < best[0]:
            best = (d, eid, gps)
    return None if best is None else (best[1], best[2])


def sync_manifest(
    strain_dir: Path = DIR_RAW_STRAIN,
    manifest_path: Path = FILE_MANIFEST,
    events_by_id: Optional[Dict[str, Dict[str, Any]]] = None,
    verbose: bool = True,
) -> Dict[str, int]:
    """
    Rebuild/refresh the raw-strain manifest for EVERY local .hdf5/.h5:
    SHA-256, size, detector, and (when the file covers a catalogued event)
    `event` + `event_gps`. Existing entries are updated, never dropped.
    """
    src = "given"
    if events_by_id is None:
        events_by_id, src = _catalog_for_sync()
    data: Dict[str, Any] = {"schema": "k_protocol_raw_strain_manifest", "files": {}}
    if manifest_path.is_file():
        try:
            with open(manifest_path, "r", encoding="utf-8") as f:
                loaded = json.load(f)
            if isinstance(loaded, dict) and isinstance(loaded.get("files"), dict):
                data = loaded
        except (OSError, ValueError):
            pass
    files = data["files"]
    stats = {"files": 0, "with_event": 0, "no_event": 0, "unreadable": 0, "new": 0}
    paths = sorted(
        p for p in strain_dir.rglob("*")
        if p.is_file() and p.suffix.lower() in (".hdf5", ".h5") and not p.name.startswith("_tmp_bulk_")
    ) if strain_dir.is_dir() else []
    now = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    for p in paths:
        stats["files"] += 1
        ent = dict(files.get(p.name) or {})
        if not ent:
            stats["new"] += 1
        try:
            ent["sha256"] = sha256_file(p)
            ent["size"] = p.stat().st_size
        except OSError:
            stats["unreadable"] += 1
            continue
        ent.setdefault("recorded_utc", now)
        ent.setdefault("source_urls", [])
        info = LocalStrainInventory.inspect_hdf5_header(p)
        if info is not None:
            det, g0, g1, _fs = info
            ent["detector"] = det
            m = match_event_for_file(events_by_id, det, g0, g1)
            if m is not None:
                ent["event"], ent["event_gps"] = m[0], m[1]
        if ent.get("event") and ent.get("event_gps") is not None:
            stats["with_event"] += 1
        else:
            stats["no_event"] += 1
        files[p.name] = ent
    data["files"] = files
    data["updated_utc"] = now
    data["protocol_version"] = PROTOCOL_VERSION
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = manifest_path.with_suffix(".json.tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False, sort_keys=True)
    os.replace(tmp, manifest_path)
    if verbose:
        safe_print(
            f"[+] Manifest synced ({src}): {stats['files']} HDF5 file(s) hashed "
            f"({stats['new']} newly listed); event+event_gps for {stats['with_event']}, "
            f"no catalogued event for {stats['no_event']} -> {manifest_path.name}"
        )
    return stats



def run_interactive_dashboard(default_workers: int = 8) -> None:
    """Interactive menu when `python 1_downloader.py` is run without arguments."""
    ensure_standard_directories()
    cleanup_temp_files(DIR_RAW_STRAIN)

    print("=" * 100)
    print(f" K-PROTOCOL — UNIVERSAL GWOSC DATA ACQUISITION CONSOLE")
    print(f" Workspace Root : {BASE_DIR}")
    print(f" Raw Strain Dir : {DIR_RAW_STRAIN.name}/   |   Official LIGO JSON Dir : {DIR_LIGO_OFFICIAL.name}/")
    print("=" * 100)

    # Check if unmigrated local cache or legacy files exist in BASE_DIR
    legacy = detect_legacy_artifacts(BASE_DIR)
    n_leg_h5 = len(legacy["cache_hdf5"]) + len(legacy["v1_hdf5"])
    n_leg_misc = (
        len(legacy["v1_dir"]) + len(legacy["v3_scripts"])
        + len(legacy["v3_results"]) + len(legacy["papers_pdf"])
    )
    if n_leg_h5 > 0:
        print(f"\n[!] Detected {n_leg_h5} cached HDF5 file(s) outside `01_raw_strain/`.")
        ans = input("    Import them into `01_raw_strain/` now? (atomic; nothing is overwritten) [Y/n]: ").strip().lower()
        if ans in ("", "y", "yes"):
            moved_h5, _ = migrate_legacy_workspace(BASE_DIR, archive_clutter=False)
            print(f"    [+] {moved_h5} HDF5 file(s) imported to `01_raw_strain/`.")
    if n_leg_misc > 0:
        print(
            f"\n[!] Found legacy scripts/results/PDFs in the workspace root "
            f"({n_leg_misc} item(s); this includes EVERY .pdf in this folder)."
        )
        ans = input("    Move them into `99_legacy_archive/`? [y/N]: ").strip().lower()
        if ans in ("y", "yes"):
            _, arch_cnt = migrate_legacy_workspace(BASE_DIR, archive_clutter=True)
            print(f"    [+] {arch_cnt} legacy item(s) moved to `99_legacy_archive/`.")

    print("\n[*] Scanning local `01_raw_strain/` HDF5 headers & querying live GWOSC API v2 inventory...")
    inventory = LocalStrainInventory(DIR_RAW_STRAIN)
    if inventory.corrupt_files:
        print(
            f"[!] {len(inventory.corrupt_files)} unreadable/unrecognised HDF5 file(s) in `01_raw_strain/` "
            f"(ignored), e.g. {inventory.corrupt_files[0].name}"
        )
    events_by_id, catalog_map = load_event_catalog()
    cat_names = list(catalog_map.keys())

    while True:
        print("\n" + "-" * 100)
        print(
            f" LIVE GWOSC API v2 CATALOGS (Total Unique Events={len(events_by_id)} | "
            f"Local HDF5 Files={inventory.total_files})"
        )
        print("-" * 100)
        print(f"  {'No.':<5} {'Catalog Name':<26} {'Events':>7}   {'4-Det Strain Ready':>20}   {'LIGO JSON Ready':>16}")
        print("  " + "-" * 94)
        for idx, cname in enumerate(cat_names, start=1):
            eids = catalog_map[cname]
            full_s, part_s, j_cnt = count_local_coverage(eids, events_by_id, inventory)
            part_note = f" (+{part_s} partial)" if part_s > 0 else ""
            strain_col = f"{full_s}/{len(eids)}{part_note}"
            json_col = f"{j_cnt}/{len(eids)}"
            print(f"  [{idx:2d}]  {cname:<26} {len(eids):>7}   {strain_col:>20}   {json_col:>16}")

        print("  " + "-" * 94)
        print("  [A]   Select ALL catalogs")
        print("  [S]   Search / download specific event(s) by name (e.g. GW150914, GW200224, GW231226)")
        print("  [U]   Upgrade existing local events (fetch missing V1/K1 detectors + Official LIGO JSONs)")
        print("  [M]   Sync / rebuild 01_raw_strain_manifest.json (SHA-256 + event_gps for all local HDF5)")
        print("  [0]   Exit")
        print("-" * 100)

        sel = input("Select catalog number(s) (e.g. 4 or 3,4 or 1-5) or option [A/S/U/M/0]: ").strip()
        if not sel or sel in ("0", "q", "Q", "exit"):
            print("[*] Exiting downloader.")
            break

        selected_ids: List[str] = []
        up = sel.upper()

        if up == "M":
            sync_manifest(events_by_id=events_by_id)
            continue
        if up == "A":
            selected_ids = sorted(events_by_id.keys(), key=lambda k: events_by_id[k]["gps"])
        elif up == "S":
            raw_q = input("Enter event name(s) or prefix(es) separated by comma (e.g. GW150914, GW2302): ").strip()
            tokens = [t.strip().upper() for t in raw_q.split(",") if t.strip()]
            if not tokens:
                continue
            matched = match_events(events_by_id, tokens)
            matched.sort(key=lambda k: events_by_id[k]["gps"])
            if not matched:
                print(f"[!] No GWOSC events matched: {tokens}")
                continue
            print(f"[*] Matched {len(matched)} event(s): {', '.join(matched[:15])}{' ...' if len(matched) > 15 else ''}")
            selected_ids = matched
        elif up == "U":
            # Find any event that already has at least 1 detector file locally
            upgrade_ids: List[str] = []
            for eid, ev in events_by_id.items():
                has_any = any(
                    inventory.find_covering_file(d, ev["gps"], margin_sec=CACHE_MARGIN_SEC) is not None
                    for d in ev["detectors"]
                )
                if has_any:
                    upgrade_ids.append(eid)
            upgrade_ids.sort(key=lambda k: events_by_id[k]["gps"])
            if not upgrade_ids:
                print("[!] No local events found in `01_raw_strain/` yet. Please select a catalog first.")
                continue
            print(
                f"[*] Found {len(upgrade_ids)} locally present event(s). "
                "Will fetch any missing H1/L1/V1/K1 files and missing `02_ligo_official/*.json`."
            )
            selected_ids = upgrade_ids
        else:
            idxs = parse_number_selection(sel, len(cat_names))
            if not idxs:
                print(f"[!] Invalid selection: '{sel}'")
                continue
            seen: Set[str] = set()
            for i in idxs:
                for eid in catalog_map[cat_names[i - 1]]:
                    if eid not in seen:
                        seen.add(eid)
                        selected_ids.append(eid)
            selected_ids.sort(key=lambda k: events_by_id[k]["gps"])

        print("\n   Acquisition Mode:")
        print("    [1] Full Sync : Raw 4 kHz Strain (H1/L1/V1/K1 -> 01_raw_strain) + Official LIGO JSON (-> 02_ligo_official) [Default]")
        print("    [2] Strain Only: Raw 4 kHz Strain (.hdf5) only")
        print("    [3] JSON Only  : Official LIGO Parameters (.json) only (fast refresh)")
        mode_inp = input("  Choose mode [1/2/3, Enter=1]: ").strip() or "1"
        if mode_inp not in ("1", "2", "3"):
            print("[!] Invalid mode.")
            continue

        w_inp = input(f"  Parallel download threads [Enter={default_workers}]: ").strip()
        workers = int(w_inp) if w_inp.isdigit() and int(w_inp) >= 1 else default_workers

        ow_inp = input("  Re-download & overwrite files that already exist locally? [y/N]: ").strip().lower()

        target_recs = [events_by_id[eid] for eid in selected_ids]
        execute_acquisition_plan(
            target_events=target_recs,
            inventory=inventory,
            fetch_strain=(mode_inp in ("1", "2")),
            fetch_json=(mode_inp in ("1", "3")),
            workers=workers,
            overwrite=(ow_inp in ("y", "yes")),
        )


# ==============================================================================
# 9. CLI Entry Point
# ==============================================================================
def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="K-Protocol — Universal GWOSC API v2 Parallel Downloader (4-Detector HDF5 + Official LIGO JSON)"
    )
    ap.add_argument(
        "--catalog",
        default=None,
        help="Catalog filter (e.g. 'GWTC-1', 'GWTC-2.1', 'GWTC-3', 'GWTC-4.1', 'GWTC-5.0', 'ALL'). "
             "If omitted along with --events, launches interactive menu.",
    )
    ap.add_argument(
        "--events",
        default=None,
        help="Comma-separated event names or name PREFIXES (e.g. 'GW150914,GW2302').",
    )
    ap.add_argument(
        "--upgrade-local",
        action="store_true",
        help="Scan `01_raw_strain/` and fetch missing V1/K1 detector files + official LIGO JSONs for existing events.",
    )
    ap.add_argument(
        "--migrate-legacy",
        action="store_true",
        help="Import existing local HDF5 caches into `01_raw_strain/` (add --archive-clutter to also archive old files).",
    )
    ap.add_argument(
        "--mode",
        choices=("both", "strain", "json"),
        default="both",
        help="Download both HDF5+JSON ('both'), HDF5 only ('strain'), or official LIGO JSON only ('json').",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=8,
        help="Number of parallel download threads (default: 8).",
    )
    ap.add_argument(
        "--max-events",
        type=int,
        default=0,
        help="Optional maximum number of events to process (0 = no limit).",
    )
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-download and overwrite existing local files.",
    )
    ap.add_argument(
        "--sync-manifest",
        action="store_true",
        help="Offline-capable: hash every local HDF5 and (re)write 01_raw_strain_manifest.json with "
             "sha256, size, detector, event and event_gps (matched via the local catalog cache).",
    )
    ap.add_argument(
        "--insecure-ssl",
        action="store_true",
        help="Allow an UNVERIFIED SSL fallback (only for Pythons lacking root CAs; "
             "also enabled by env K_PROTOCOL_INSECURE_SSL=1). Off by default.",
    )
    ap.add_argument(
        "--archive-clutter",
        action="store_true",
        help="With --migrate-legacy: also move old scripts/results/ALL root PDFs into 99_legacy_archive/ "
             "(default: only import HDF5 files).",
    )
    return ap


def main() -> None:
    parser = build_arg_parser()
    args = parser.parse_args()

    ensure_standard_directories()

    if args.insecure_ssl:
        enable_insecure_ssl()

    if args.migrate_legacy:
        moved_h5, arch_cnt = migrate_legacy_workspace(BASE_DIR, archive_clutter=args.archive_clutter)
        print(
            f"[+] Legacy migration complete: {moved_h5} HDF5 files -> `01_raw_strain/`, "
            f"{arch_cnt} legacy items -> `99_legacy_archive/`."
        )
        if not (args.catalog or args.events or args.upgrade_local):
            return

    if args.sync_manifest:
        sync_manifest()
        if not (args.catalog or args.events or args.upgrade_local):
            return

    # Launch interactive dashboard if no batch CLI target was specified
    if not (args.catalog or args.events or args.upgrade_local):
        run_interactive_dashboard(default_workers=args.workers)
        return

    inventory = LocalStrainInventory(DIR_RAW_STRAIN)
    events_by_id, catalog_map = load_event_catalog()

    selected_ids: List[str] = []
    seen: Set[str] = set()

    if args.upgrade_local:
        for eid, ev in events_by_id.items():
            if any(inventory.find_covering_file(d, ev["gps"], margin_sec=CACHE_MARGIN_SEC) is not None for d in ev["detectors"]):
                seen.add(eid)
                selected_ids.append(eid)

    if args.catalog:
        q_cat = args.catalog.strip().upper()
        if q_cat == "ALL":
            for eid in events_by_id:
                if eid not in seen:
                    seen.add(eid)
                    selected_ids.append(eid)
        else:
            # Handle common alias 'GWTC-4.0' -> 'GWTC-4.1' seamlessly
            q_norm = "GWTC-4" if q_cat in ("GWTC-4.0", "GWTC-4") else q_cat
            for cname, eids in catalog_map.items():
                if q_norm in cname.upper():
                    for eid in eids:
                        if eid not in seen:
                            seen.add(eid)
                            selected_ids.append(eid)

    if args.events:
        tokens = [t.strip() for t in args.events.split(",") if t.strip()]
        for eid in match_events(events_by_id, tokens):
            if eid not in seen:
                seen.add(eid)
                selected_ids.append(eid)

    selected_ids.sort(key=lambda k: events_by_id[k]["gps"])
    if args.max_events > 0:
        selected_ids = selected_ids[: args.max_events]

    target_recs = [events_by_id[eid] for eid in selected_ids]
    execute_acquisition_plan(
        target_events=target_recs,
        inventory=inventory,
        fetch_strain=(args.mode in ("both", "strain")),
        fetch_json=(args.mode in ("both", "json")),
        workers=args.workers,
        overwrite=args.overwrite,
    )


if __name__ == "__main__":
    main()
