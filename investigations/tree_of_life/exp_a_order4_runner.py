"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Complete End-to-End Order-4 Real-Data
Runner, Tamper-Proof Single-Shot Execution Lock, & Crash-Safe Checkpointing.

Satisfies Claude Opus 5.6 Pass 40 Steers 176, 178, 179, 183, and 184 [BLOCKING / WORDING]:
  1. **Steer 176 [BLOCKING] — Complete End-to-End Real-Data Loader:**
     - Streams from the exact 6 cached `.npz` files (`dev_eligibility_chr{10,7,4,1}.npz`,
       `dev_events_common_contract.npz`, `dev_border_strata.npz`), W22 v2 reference FASTA
       (`DEV` chroms `chr10, chr7, chr4, chr1` ONLY via `tol_guard`; sealed chroms
       `chr2,3,5,6,8,9` skipped/refused at every loop), and `results/tol_exp_a_blind_opportunity.json`
       (empirical `[-15, +15]` motif PWM).
     - Exact `center_0based -> (tile_idx, local_cand_idx)` mapping against packed
       `elig_e4_packed` with HARD zero unexplained drops (`dropped_unexplained == 0`).
     - **Explicit Full-Union Border-Stratum Resolution (Steer 201 exact outer-tile figure):**
       `52%` of single-border tiles (`52.22%` left-only, `52.27%` right-only) holding `17%` of
       their events (`16.98%` left-only, `16.95%` right-only) lie strictly outside the `44,311`
       primary concordant tiles (Orders 2 and 3 simulated primary tiles only, NOT outer tiles).
       This runner builds the **full union tile set** (`105,405` tiles: `concordant` U
       `left_only` U `right_only` U secondary endpoints) so **100% of `E4_gw`-eligible
       `left_only` (`442,375`), `right_only` (`442,786`), and `concordant` (`150,529`)
       `bound_B_primary_ts` events** enter the primary Col 5 Border-Recovery Gate with ZERO
       silent dropping. ALSO runs the concordant-tile-restricted (`44,311` tiles) border-gate
       sensitivity AND **read-depth (`1`, `2-3`, `>=4` total reads) + tissue (`Endosperm`,
       `Primary_Leaf`, `Pollen`, `Root`) border-stratum breakdowns** (`Steer 183`).
  2. **Steer 178 / 192 / 198 / 199 [BLOCKING / WORDING] — Tamper-Proof Lock, Pre-Gate `.npz` Evidence,
     Validate-Before-Receipt, & SIGTERM Crash-Safe Checkpointing:**
     - Hard-codes canonical real-mode constants inside this module (NEVER overridable by CLI
       arguments in real mode, including `expected_n_plants`, `chunk_tiles`, and `evidence_dir`!):
       `CANONICAL_LOCK_PATH`, `CANONICAL_RECEIPT_PATH`, `CANONICAL_EVIDENCE_DIR`,
       `CANONICAL_MASKS = (10, 7, 8, 15)`, `CANONICAL_N_BOOT = 2000`, `CANONICAL_SEED = 20261229`,
       `CANONICAL_NUIS_DIM = 20`.
     - Verifies SHA256 hashes of EVERY code module (`exp_a_order4_runner.py`,
       `exp_a_order4_pipeline.py`, `choice_lab/__init__.py`, `projector.py`, `likelihood.py`,
       `clustered_cv.py`, `tol_guard.py`, `TOL_STAGE0_LOCK.json`, `weft_phase/__init__.py`,
       `weft_phase/dsp.py`, `weft_phase/analysis.py`, frozen Corduroy `.so`), exact pinned
       `numpy` & `scipy` versions, AND EVERY input file. Any mismatch raises `Order4LockTamperError`.
     - Supports `--validate-only` (loads, maps, and validates all real inputs & lock hashes with
       ZERO receipt created and ZERO outcomes computed) and `--create-lock` (explicit `--signer`
       and `--allow-real-order4-execution`, zero defaults).
     - Atomically creates `CANONICAL_RECEIPT_PATH` with `os.open(..., O_CREAT | O_EXCL | O_WRONLY)`
       with `status="started"` strictly AFTER full input loading & validation succeed and
       immediately BEFORE the first statistical fit; installs `SIGTERM`/`SIGINT` handlers so
       interruption cleanly writes `crash_log.json` before exiting.
     - Saves a SHA256-hashed `.npz` evidence file under `results/order4_evidence/` BEFORE gates
       are evaluated for EVERY mask, EVERY endpoint, and EVERY read-depth/tissue breakdown.
     - **EXPLICIT CRASH RULE:** If a real DEV run crashes mid-execution after creating
       `results/tol_exp_a_order4_run_receipt.json`, completed masks and secondary endpoints
       remain preserved atomically in `results/tol_exp_a_order4_checkpoints/` and the
       `"started"` receipt is NEVER automatically deleted or overwritten. Any resumption or
       re-run after a crash REQUIRES a dated written O.J.R. re-authorization naming the exact
       crash log, partial checkpoint SHA256s, and disposition of the prior receipt.
  3. **Steer 179 [BLOCKING] — All 7 Mandatory Endpoints + Deterministic Verdict:**
     1. `bound_B_primary_ts` (`150,529`, `w = 1`, masks `±10` primary + `±7, ±8, ±15`)
     2. `thinned_10kb` (deterministic greedy `D_min = 10,000 bp` per DEV chrom, `seed = 20261229`,
        evaluated under O.J.R.'s approved Col-1 directional & effect-size consistency check)
     3. `bound_B_inv_m_coord` (`1 / m_coord` unique-coordinate weights on `bound_B_primary_ts`)
     4. `singleton_1p1t` (`74,209`)
     5. `bound_B_strict` (`136,074`)
     6. `bound_C_ts` (`189,901`, tissue-specific) + `bound_C_all` (`217,999`, all-concordant)
     7. `clean_bound_B_ts` (`129,955`, excluding `MuKiller` `E61/E74` & disputed `L75T`/`P99`)
     Calls `pipe.compute_order4_verdict(...)` to emit one deterministic final verdict JSON and
     writes a Stipulation-S1 phasing figure specification stub.

ZERO AST `assert` statements anywhere in this module (`python3 -O` enforced).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import gc
import gzip
import json
import math
import os
from pathlib import Path
import platform
import resource
import signal
import socket
import subprocess
import sys
import tempfile
import time
import traceback
from typing import Any, Iterator, Mapping, Sequence

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from weft_phase.dsp import greedy_thin_positions

# ---------------------------------------------------------------------------
# 1. Hard-Coded Canonical Real-Mode Constants (NEVER Overridable in Real Mode)
# ---------------------------------------------------------------------------
RUNNER_VERSION: str = "order4_real_runner_v2.0_frozen"

CANONICAL_LOCK_PATH: Path = REPO_ROOT / "splits" / "EXP_A_ORDER4_EXECUTION_LOCK.json"
CANONICAL_RECEIPT_PATH: Path = REPO_ROOT / "results" / "tol_exp_a_order4_run_receipt.json"
CANONICAL_CHECKPOINT_DIR: Path = REPO_ROOT / "results" / "tol_exp_a_order4_checkpoints"
CANONICAL_EVIDENCE_DIR: Path = REPO_ROOT / "results" / "order4_evidence"
CANONICAL_OUT_JSON: Path = REPO_ROOT / "results" / "tol_exp_a_order4_real_dev.json"
CANONICAL_FIG_STUB_PATH: Path = REPO_ROOT / "results" / "tol_exp_a_order4_stipulation_s1_spec.json"

CANONICAL_MASKS: tuple[int, ...] = (10, 7, 8, 15)
CANONICAL_N_BOOT: int = 2000
CANONICAL_SEED: int = 20261229
CANONICAL_NUIS_DIM: int = 20
CANONICAL_N_PLANTS: int = 17
CANONICAL_THIN_MIN_DIST_BP: int = 10_000
CANONICAL_CHUNK_TILES: int = 300

CANONICAL_MAIZE_DIR: Path = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CANONICAL_CACHE_DIR: Path = CANONICAL_MAIZE_DIR / "dev_opportunity_v2"
CANONICAL_W22_FNA: Path = CANONICAL_MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
CANONICAL_W22_REPORT: Path = CANONICAL_MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
CANONICAL_OPP_JSON: Path = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"

DEV_CHROMS_ORDER: tuple[str, ...] = pipe.DEV_CHROMS_ORDER
DEV_CHROMS: frozenset[str] = pipe.DEV_CHROMS
VAL_DEV_CHROMS: frozenset[str] = pipe.VAL_DEV_CHROMS
VAULT_FINAL_CHROMS: frozenset[str] = pipe.VAULT_FINAL_CHROMS
SEALED_CHROMS: frozenset[str] = pipe.SEALED_CHROMS

EXPECTED_EVENT_COLUMNS: tuple[str, ...] = (
    "chrom_idx",
    "center_0based",
    "tile_500_id",
    "plant_idx",
    "bio_idx_or_neg1",
    "n_plants_any",
    "n_plants_conc",
    "n_tissues_in_plant_any",
    "flags_bitmask",
    "elig_bitmask",
    "left_reads",
    "right_reads",
)

# Exact E4_gw real-DEV counts frozen from results/tol_exp_a_blind_opportunity.json
CANONICAL_REAL_EXPECTED_COUNTS: dict[str, int] = {
    "bound_B_primary_ts": 150_529,
    "left_only": 442_375,
    "right_only": 442_786,
    "concordant": 150_529,
    "singleton_1p1t": 74_209,
    "bound_B_strict": 136_074,
    "bound_C_ts": 189_901,
    "bound_C_all": 217_999,
    "clean_bound_B_ts": 129_955,
}

# Exact list of code files bound by the tamper-proof execution lock (relative to REPO_ROOT, Steer 199)
CANONICAL_CODE_FILES: tuple[tuple[str, str], ...] = (
    ("exp_a_order4_runner.py", "investigations/tree_of_life/exp_a_order4_runner.py"),
    ("exp_a_order4_pipeline.py", "investigations/tree_of_life/exp_a_order4_pipeline.py"),
    ("choice_lab/__init__.py", "investigations/tree_of_life/choice_lab/__init__.py"),
    ("choice_lab/projector.py", "investigations/tree_of_life/choice_lab/projector.py"),
    ("choice_lab/likelihood.py", "investigations/tree_of_life/choice_lab/likelihood.py"),
    ("choice_lab/clustered_cv.py", "investigations/tree_of_life/choice_lab/clustered_cv.py"),
    ("tol_guard.py", "investigations/tree_of_life/tol_guard.py"),
    ("TOL_STAGE0_LOCK.json", "investigations/tree_of_life/TOL_STAGE0_LOCK.json"),
    ("weft_phase/__init__.py", "weft_phase/__init__.py"),
    ("weft_phase/dsp.py", "weft_phase/dsp.py"),
    ("weft_phase/analysis.py", "weft_phase/analysis.py"),
)
CODE_FILES_TO_HASH: tuple[tuple[str, str], ...] = CANONICAL_CODE_FILES

CRASH_RULE_TEXT: str = (
    "CRASH RULE (Steer 178): Once tol_exp_a_order4_run_receipt.json is atomically created "
    "with status='started' via O_CREAT|O_EXCL before computing any real outcome, any repeat "
    "or resumed invocation is hard-refused (Order4RepeatRunError). Completed masks and "
    "secondary endpoints are checkpointed atomically under results/tol_exp_a_order4_checkpoints/. "
    "A crashed run with an existing receipt requires a dated O.J.R. written re-authorization "
    "naming the crash log, partial checkpoint SHA256 digests, and disposition of the prior receipt."
)

# Packed base + softmask lookup table: bits 0..2 = base (A=0,C=1,G=2,T=3,N=4), bit 3 = softmask
_PACKED_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _val in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0 | 8), (ord("c"), 1 | 8), (ord("g"), 2 | 8), (ord("t"), 3 | 8),
    (ord("n"), 4 | 8), (ord("N"), 4),
):
    _PACKED_LUT[_ch] = _val

# Read-depth bins for Steer 183 border-stratum breakdown
READ_DEPTH_BINS: tuple[tuple[str, int, int | None], ...] = (
    ("reads_1", 1, 1),
    ("reads_2_3", 2, 3),
    ("reads_ge4", 4, None),
)


class Order4LockTamperError(pipe.Order4ExecutionLockedError):
    """Raised when the Order-4 execution lock is missing, invalid, or ANY code/input hash mismatches."""


class Order4RepeatRunError(RuntimeError):
    """Raised when the single-shot Order-4 execution receipt already exists on disk."""


class Order4InputError(ValueError):
    """Raised when Order-4 inputs fail schema, drop, coordinate, tile, or synthetic-isolation checks."""


class Order4InterruptedError(RuntimeError):
    """Raised by SIGTERM/SIGINT handlers so crash_log.json is flushed cleanly before exiting."""

    def __init__(self, message: str, *, signum: int) -> None:
        super().__init__(message)
        self.signum = int(signum)


def _require(cond: bool, msg: str, exc_type: type[Exception] = RuntimeError) -> None:
    """Explicit runtime guard active under `python3 -O` (ZERO AST `assert` statements)."""
    if not cond:
        raise exc_type(msg)


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> str:
    """Atomically write JSON via temp file + fsync + os.replace and return its SHA256 digest."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=False) + "\n"
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(str(tmp_path), str(path))
    except Exception:
        tmp_path.unlink(missing_ok=True)
        raise
    return tg.sha256_file(path)


def _atomic_save_npz(path: Path, arrays: Mapping[str, Any]) -> str:
    """Atomically write compressed `.npz` via temp file + fsync + os.replace and return SHA256."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            np.savez_compressed(fh, **arrays)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(str(tmp_path), str(path))
    except Exception:
        tmp_path.unlink(missing_ok=True)
        raise
    return tg.sha256_file(path)


def _git_head_sha(repo_root: Path = REPO_ROOT) -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=5,
        ).strip()
        return out if out else "unknown"
    except Exception:
        return "unknown"


# ---------------------------------------------------------------------------
# 2. Tamper-Proof Lock & Single-Shot Atomic Receipt (Steer 178 [BLOCKING])
# ---------------------------------------------------------------------------
def _resolve_input_file_map(
    cache_dir: Path,
    fasta_path: Path,
    opp_json_path: Path,
    w22_report_path: Path | None = None,
) -> dict[str, Path]:
    """Return the exact canonical map of input files bound into the execution lock."""
    files: dict[str, Path] = {
        "tol_exp_a_blind_opportunity.json": Path(opp_json_path).resolve(),
        "w22_fasta": Path(fasta_path).resolve(),
        "dev_events_common_contract.npz": (Path(cache_dir) / "dev_events_common_contract.npz").resolve(),
        "dev_border_strata.npz": (Path(cache_dir) / "dev_border_strata.npz").resolve(),
    }
    for ch in DEV_CHROMS_ORDER:
        tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        files[f"dev_eligibility_{ch}.npz"] = (Path(cache_dir) / f"dev_eligibility_{ch}.npz").resolve()
    if w22_report_path is not None:
        files["w22_assembly_report"] = Path(w22_report_path).resolve()
    return files


def compute_code_and_input_hashes(
    *,
    cache_dir: Path = CANONICAL_CACHE_DIR,
    fasta_path: Path = CANONICAL_W22_FNA,
    opp_json_path: Path = CANONICAL_OPP_JSON,
    w22_report_path: Path | None = CANONICAL_W22_REPORT,
    repo_root: Path = REPO_ROOT,
    code_overrides: Mapping[str, Path] | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    """Compute live SHA256 hashes of EVERY Order-4 code module and input data file."""
    code_hashes: dict[str, str] = {}
    for key, rel in CODE_FILES_TO_HASH:
        if code_overrides is not None and key in code_overrides:
            fpath = Path(code_overrides[key]).resolve()
        else:
            fpath = (Path(repo_root) / rel).resolve()
        if not fpath.is_file():
            raise Order4LockTamperError(f"Missing locked code file {key!r} at {fpath}")
        code_hashes[key] = tg.sha256_file(fpath)

    input_map = _resolve_input_file_map(cache_dir, fasta_path, opp_json_path, w22_report_path=w22_report_path)
    input_hashes: dict[str, str] = {}
    for key, fpath in sorted(input_map.items()):
        if not fpath.is_file():
            raise Order4LockTamperError(f"Missing locked input file {key!r} at {fpath}")
        input_hashes[key] = tg.sha256_file(fpath)

    return code_hashes, input_hashes


def build_execution_lock_manifest(
    *,
    signer: str,
    allow_real_order4_execution: bool,
    pre_registration_pass: str,
    cache_dir: Path = CANONICAL_CACHE_DIR,
    fasta_path: Path = CANONICAL_W22_FNA,
    opp_json_path: Path = CANONICAL_OPP_JSON,
    w22_report_path: Path | None = CANONICAL_W22_REPORT,
    masks: Sequence[int] = CANONICAL_MASKS,
    n_boot: int = CANONICAL_N_BOOT,
    seed: int = CANONICAL_SEED,
    nuis_dim: int = CANONICAL_NUIS_DIM,
    numpy_version: str | None = None,
    scipy_version: str | None = None,
    repo_root: Path = REPO_ROOT,
    code_overrides: Mapping[str, Path] | None = None,
) -> dict[str, Any]:
    """Build a complete tamper-proof lock manifest dict hashing all code modules, inputs, and NumPy/SciPy versions.

    Steer 199: `signer`, `allow_real_order4_execution`, and `pre_registration_pass` have NO default
    values and MUST be supplied explicitly by the caller.
    """
    _require(
        isinstance(signer, str) and bool(signer.strip()),
        "Lock creation requires an explicit non-empty signer string.",
        ValueError,
    )
    _require(
        isinstance(allow_real_order4_execution, bool),
        "Lock creation requires an explicit boolean allow_real_order4_execution flag.",
        ValueError,
    )
    _require(
        isinstance(pre_registration_pass, str) and bool(pre_registration_pass.strip()),
        "Lock creation requires an explicit non-empty pre_registration_pass string.",
        ValueError,
    )
    code_hashes, input_hashes = compute_code_and_input_hashes(
        cache_dir=cache_dir,
        fasta_path=fasta_path,
        opp_json_path=opp_json_path,
        w22_report_path=w22_report_path,
        repo_root=repo_root,
        code_overrides=code_overrides,
    )
    so_sha = tg.check_frozen_corduroy_so(repo_root=repo_root)
    eff_np_ver = str(np.__version__ if numpy_version is None else numpy_version)
    eff_sp_ver = str(scipy.__version__ if scipy_version is None else scipy_version)
    return {
        "lock_schema_version": "EXP_A_ORDER4_EXECUTION_LOCK_v3",
        "authorized_by": signer,
        "signer": signer,
        "allow_real_dev_order4": bool(allow_real_order4_execution),
        "allow_real_order4_execution": bool(allow_real_order4_execution),
        "track": "exp_a_maize_mu",
        "val_dev_sealed": True,
        "vault_final_sealed": True,
        "pre_registration_pass": pre_registration_pass,
        "canonical_masks": [int(m) for m in masks],
        "canonical_n_boot": int(n_boot),
        "canonical_seed": int(seed),
        "canonical_nuis_dim": int(nuis_dim),
        "numpy_version": eff_np_ver,
        "scipy_version": eff_sp_ver,
        "frozen_runner_sha256": code_hashes["exp_a_order4_runner.py"],
        "frozen_pipeline_sha256": code_hashes["exp_a_order4_pipeline.py"],
        "frozen_corduroy_so_sha256": so_sha,
        "code_hashes": code_hashes,
        "input_hashes": input_hashes,
        "crash_rule": CRASH_RULE_TEXT,
    }


def verify_tamper_proof_lock(
    lock_path: Path,
    *,
    cache_dir: Path,
    fasta_path: Path,
    opp_json_path: Path,
    w22_report_path: Path | None,
    expected_masks: Sequence[int] = CANONICAL_MASKS,
    expected_n_boot: int = CANONICAL_N_BOOT,
    expected_seed: int = CANONICAL_SEED,
    expected_nuis_dim: int = CANONICAL_NUIS_DIM,
    repo_root: Path = REPO_ROOT,
    code_overrides: Mapping[str, Path] | None = None,
) -> dict[str, Any]:
    """Verify O.J.R. authorization, exact NumPy/SciPy versions, AND SHA256 hashes of EVERY code & input file."""
    # First-line governance & DEV-only barrier (active under python3 -O)
    guard_info = pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    lp = Path(lock_path)
    if not lp.is_file():
        raise Order4LockTamperError(
            f"ORDER-4 REAL DEV EXECUTION LOCKED: missing tamper-proof lock file at {lp}."
        )
    try:
        payload = json.loads(lp.read_text(encoding="utf-8"))
    except Exception as exc:
        raise Order4LockTamperError(f"Unreadable Order-4 lock JSON at {lp}: {exc}") from exc

    _require(isinstance(payload, Mapping), "Lock JSON top-level must be an object.", Order4LockTamperError)
    _require(
        payload.get("authorized_by") == "O.J.R.",
        f"Lock authorized_by must be 'O.J.R.', got {payload.get('authorized_by')!r}",
        Order4LockTamperError,
    )
    if "signer" in payload:
        _require(
            payload.get("signer") == "O.J.R.",
            f"Lock signer must be 'O.J.R.', got {payload.get('signer')!r}",
            Order4LockTamperError,
        )
    _require(
        payload.get("allow_real_dev_order4") is True,
        f"Lock allow_real_dev_order4 must be True, got {payload.get('allow_real_dev_order4')!r}",
        Order4LockTamperError,
    )
    if "allow_real_order4_execution" in payload:
        _require(
            payload.get("allow_real_order4_execution") is True,
            f"Lock allow_real_order4_execution must be True, got {payload.get('allow_real_order4_execution')!r}",
            Order4LockTamperError,
        )
    _require(
        payload.get("track") == "exp_a_maize_mu",
        f"Lock track must be 'exp_a_maize_mu', got {payload.get('track')!r}",
        Order4LockTamperError,
    )
    _require(
        payload.get("val_dev_sealed") is True and payload.get("vault_final_sealed") is True,
        "Lock must keep val_dev_sealed=True and vault_final_sealed=True.",
        Order4LockTamperError,
    )
    pr_pass = payload.get("pre_registration_pass")
    _require(
        isinstance(pr_pass, str) and bool(pr_pass.strip()),
        "Lock requires non-empty pre_registration_pass.",
        Order4LockTamperError,
    )

    # Verify exact pinned NumPy & SciPy versions (Steer 199)
    lock_np_ver = payload.get("numpy_version")
    lock_sp_ver = payload.get("scipy_version")
    live_np_ver = str(np.__version__)
    live_sp_ver = str(scipy.__version__)
    _require(
        isinstance(lock_np_ver, str) and lock_np_ver == live_np_ver,
        f"Lock numpy_version mismatch: lock={lock_np_ver!r} != live={live_np_ver!r}",
        Order4LockTamperError,
    )
    _require(
        isinstance(lock_sp_ver, str) and lock_sp_ver == live_sp_ver,
        f"Lock scipy_version mismatch: lock={lock_sp_ver!r} != live={live_sp_ver!r}",
        Order4LockTamperError,
    )

    # Verify canonical runtime parameters bound in lock
    _require(
        payload.get("canonical_masks") == [int(m) for m in expected_masks],
        f"Lock masks mismatch: lock={payload.get('canonical_masks')!r} != expected={list(expected_masks)!r}",
        Order4LockTamperError,
    )
    _require(
        payload.get("canonical_n_boot") == int(expected_n_boot),
        f"Lock n_boot mismatch: lock={payload.get('canonical_n_boot')!r} != expected={expected_n_boot}",
        Order4LockTamperError,
    )
    _require(
        payload.get("canonical_seed") == int(expected_seed),
        f"Lock seed mismatch: lock={payload.get('canonical_seed')!r} != expected={expected_seed}",
        Order4LockTamperError,
    )
    _require(
        payload.get("canonical_nuis_dim") == int(expected_nuis_dim),
        f"Lock nuis_dim mismatch: lock={payload.get('canonical_nuis_dim')!r} != expected={expected_nuis_dim}",
        Order4LockTamperError,
    )

    live_code_hashes, live_input_hashes = compute_code_and_input_hashes(
        cache_dir=cache_dir,
        fasta_path=fasta_path,
        opp_json_path=opp_json_path,
        w22_report_path=w22_report_path,
        repo_root=repo_root,
        code_overrides=code_overrides,
    )

    locked_code = payload.get("code_hashes")
    _require(isinstance(locked_code, Mapping), "Lock missing 'code_hashes' mapping.", Order4LockTamperError)
    if set(locked_code.keys()) != set(live_code_hashes.keys()):
        raise Order4LockTamperError(
            f"Lock code_hashes key mismatch: missing={sorted(set(live_code_hashes) - set(locked_code))}, "
            f"extra={sorted(set(locked_code) - set(live_code_hashes))}"
        )
    for key, live_sha in sorted(live_code_hashes.items()):
        exp_sha = locked_code.get(key)
        if exp_sha != live_sha:
            raise Order4LockTamperError(
                f"TAMPER DETECTED in code module {key!r}: lock={exp_sha!r} != live={live_sha!r}"
            )

    if payload.get("frozen_pipeline_sha256") != live_code_hashes["exp_a_order4_pipeline.py"]:
        raise Order4LockTamperError("Lock frozen_pipeline_sha256 mismatch with exp_a_order4_pipeline.py")
    if payload.get("frozen_runner_sha256") != live_code_hashes["exp_a_order4_runner.py"]:
        raise Order4LockTamperError("Lock frozen_runner_sha256 mismatch with exp_a_order4_runner.py")
    if payload.get("frozen_corduroy_so_sha256") != guard_info["corduroy_so_sha256"]:
        raise Order4LockTamperError("Lock frozen_corduroy_so_sha256 mismatch with Corduroy binary")

    locked_inputs = payload.get("input_hashes")
    _require(isinstance(locked_inputs, Mapping), "Lock missing 'input_hashes' mapping.", Order4LockTamperError)
    if set(locked_inputs.keys()) != set(live_input_hashes.keys()):
        raise Order4LockTamperError(
            f"Lock input_hashes key mismatch: missing={sorted(set(live_input_hashes) - set(locked_inputs))}, "
            f"extra={sorted(set(locked_inputs) - set(live_input_hashes))}"
        )
    for key, live_sha in sorted(live_input_hashes.items()):
        exp_sha = locked_inputs.get(key)
        if exp_sha != live_sha:
            raise Order4LockTamperError(
                f"TAMPER DETECTED in input file {key!r}: lock={exp_sha!r} != live={live_sha!r}"
            )

    return {
        "lock_path": str(lp.resolve()),
        "lock_sha256": tg.sha256_file(lp),
        "authorized_by": payload["authorized_by"],
        "pre_registration_pass": pr_pass,
        "canonical_masks": [int(m) for m in expected_masks],
        "canonical_n_boot": int(expected_n_boot),
        "canonical_seed": int(expected_seed),
        "canonical_nuis_dim": int(expected_nuis_dim),
        "numpy_version": live_np_ver,
        "scipy_version": live_sp_ver,
        "code_hashes": live_code_hashes,
        "input_hashes": live_input_hashes,
        "corduroy_so_sha256": guard_info["corduroy_so_sha256"],
    }


def create_atomic_started_receipt(
    receipt_path: Path,
    lock_info: Mapping[str, Any],
    *,
    checkpoint_dir: Path,
    out_json_path: Path,
    mode_label: str,
    evidence_dir: Path | None = None,
) -> dict[str, Any]:
    """Atomically create single-shot `status='started'` receipt via `O_CREAT | O_EXCL` BEFORE first fit."""
    rp = Path(receipt_path)
    rp.parent.mkdir(parents=True, exist_ok=True)
    receipt_payload: dict[str, Any] = {
        "runner_version": RUNNER_VERSION,
        "status": "started",
        "mode": mode_label,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "completed_utc": None,
        "git_head": _git_head_sha(),
        "pid": os.getpid(),
        "hostname": socket.gethostname(),
        "python_version": platform.python_version(),
        "numpy_version": str(np.__version__),
        "scipy_version": str(scipy.__version__),
        "python_optimize_flag": int(sys.flags.optimize),
        "lock_path": lock_info["lock_path"],
        "lock_sha256": lock_info["lock_sha256"],
        "authorized_by": lock_info["authorized_by"],
        "pre_registration_pass": lock_info["pre_registration_pass"],
        "canonical_params": {
            "masks": list(lock_info["canonical_masks"]),
            "n_boot": int(lock_info["canonical_n_boot"]),
            "seed": int(lock_info["canonical_seed"]),
            "nuis_dim": int(lock_info["canonical_nuis_dim"]),
        },
        "code_hashes": dict(lock_info["code_hashes"]),
        "input_hashes": dict(lock_info["input_hashes"]),
        "checkpoint_dir": str(Path(checkpoint_dir).resolve()),
        "evidence_dir": None if evidence_dir is None else str(Path(evidence_dir).resolve()),
        "out_json_path": str(Path(out_json_path).resolve()),
        "crash_rule": CRASH_RULE_TEXT,
    }
    encoded = (json.dumps(receipt_payload, indent=2) + "\n").encode("utf-8")
    try:
        fd = os.open(str(rp), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError as exc:
        raise Order4RepeatRunError(
            f"SINGLE-SHOT ORDER-4 RECEIPT ALREADY EXISTS at {rp}. Repeat or crashed re-runs "
            f"are hard-refused. {CRASH_RULE_TEXT}"
        ) from exc
    try:
        view = memoryview(encoded)
        written = 0
        while written < len(encoded):
            n = os.write(fd, view[written:])
            _require(n > 0, f"Short write while creating receipt {rp}")
            written += n
        os.fsync(fd)
    finally:
        os.close(fd)
    return receipt_payload


def finalize_receipt(
    receipt_path: Path,
    started_payload: Mapping[str, Any],
    *,
    final_verdict: str,
    out_json_sha256: str,
    checkpoint_hashes: Mapping[str, str],
    elapsed_sec: float,
    evidence_hashes: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Atomically transition an existing started receipt to `status='completed'`."""
    updated = dict(started_payload)
    updated["status"] = "completed"
    updated["completed_utc"] = datetime.now(timezone.utc).isoformat()
    updated["final_verdict"] = str(final_verdict)
    updated["output_json_sha256"] = str(out_json_sha256)
    updated["checkpoint_files_sha256"] = dict(checkpoint_hashes)
    if evidence_hashes is not None:
        updated["evidence_files_sha256"] = dict(evidence_hashes)
    updated["elapsed_sec"] = round(float(elapsed_sec), 3)
    _atomic_write_json(Path(receipt_path), updated)
    return updated


def _enforce_synthetic_path_isolation(paths_to_check: Sequence[Path | None]) -> None:
    """Strictly refuse any real data/lock/receipt/results/evidence path when running in synthetic test mode."""
    forbidden_roots = (
        CANONICAL_MAIZE_DIR.resolve(),
        CANONICAL_CACHE_DIR.resolve(),
        CANONICAL_LOCK_PATH.resolve(),
        CANONICAL_RECEIPT_PATH.resolve(),
        CANONICAL_OUT_JSON.resolve(),
        CANONICAL_CHECKPOINT_DIR.resolve(),
        CANONICAL_EVIDENCE_DIR.resolve(),
        CANONICAL_OPP_JSON.resolve(),
        CANONICAL_FIG_STUB_PATH.resolve(),
    )
    for raw_p in paths_to_check:
        if raw_p is None:
            continue
        p = Path(raw_p).resolve()
        s = str(p)
        if "dev_opportunity_v2" in p.parts:
            raise Order4InputError(f"Synthetic test mode refuses real cache path: {p}")
        for forb in forbidden_roots:
            if p == forb or forb in p.parents:
                raise Order4InputError(
                    f"Synthetic test mode refuses real production path {p} (inside forbidden {forb})."
                )
        if s.startswith(str(CANONICAL_MAIZE_DIR)):
            raise Order4InputError(f"Synthetic test mode refuses real maize data path: {p}")


# ---------------------------------------------------------------------------
# 3. Vectorized 20-Col PackedTileSource (< 1e-14 Parity with pipe.PackedTileSource)
# ---------------------------------------------------------------------------
class VectorizedPackedTileSource(pipe.PackedTileSource):
    """Vectorized chunk-streaming subclass of `pipe.PackedTileSource` (exact `< 1e-14` parity).

    Computes the identical 20-column (or 18-column legacy) `X_order4`, masked `Z_chunk`, and
    optional `X_pos_chunk` in vectorized NumPy over each chunk of tiles rather than looping
    per-tile in Python, accelerating full-DEV streaming by ~8-12x at identical numerical output.
    """

    def __init__(
        self,
        tile_seq_packed: np.ndarray,
        tile_e4_mask: np.ndarray,
        pwm_pm15: np.ndarray,
        tile_block_idx: Sequence[int] | np.ndarray,
        proj_info: Mapping[int, Mapping[str, Any]],
        *,
        tile_imm31_mask: np.ndarray | None = None,
        d3mer_147_cache: np.ndarray | None = None,
        include_outer_pm15_comp: bool = True,
        tile_chroms: Sequence[str] | None = None,
    ) -> None:
        super().__init__(
            tile_seq_packed,
            tile_e4_mask,
            pwm_pm15,
            tile_block_idx,
            proj_info,
            tile_imm31_mask=tile_imm31_mask,
            d3mer_147_cache=d3mer_147_cache,
            include_outer_pm15_comp=include_outer_pm15_comp,
            tile_chroms=tile_chroms,
        )

    def iter_chunks(
        self,
        *,
        chunk_tiles: int = CANONICAL_CHUNK_TILES,
        active_tile_mask: np.ndarray | None = None,
        mask_radius: int | None = None,
        include_pos_flank: bool = False,
    ) -> Iterator[pipe.TileChunk]:
        if active_tile_mask is not None:
            am = np.asarray(active_tile_mask, dtype=bool)
            _require(am.shape == (self.n_tiles,), "active_tile_mask shape mismatch", ValueError)
            sel_tiles = np.flatnonzero(am & (self.tile_sizes > 0))
        else:
            sel_tiles = np.flatnonzero(self.tile_sizes > 0)

        step = max(1, int(chunk_tiles))
        need_z = mask_radius is not None
        mr_int = int(mask_radius) if need_z else pipe.PRIMARY_MASK_RADIUS
        w_cos = self.proj_info[mr_int]["w_cos_1df"] if need_z else None
        flank_idx = self.proj_info[mr_int]["flank_base_idx"] if (include_pos_flank and need_z) else None
        pwm = self.pwm_pm15
        n_nuis = self.n_nuis
        inc_out = bool(self.include_outer_pm15_comp)

        for i0 in range(0, sel_tiles.size, step):
            tids = sel_tiles[i0 : i0 + step]
            segs = self.tile_seq_packed[tids]
            e4_c = self.tile_e4_mask[tids]
            lt_idx, cand_pos = np.nonzero(e4_c)
            sizes = np.sum(e4_c, axis=1, dtype=np.int64)
            starts = np.zeros(tids.size, dtype=np.int64)
            if tids.size > 1:
                np.cumsum(sizes[:-1], out=starts[1:])
            m_tot = int(lt_idx.size)
            if m_tot == 0:
                yield pipe.TileChunk(
                    tile_indices=tids,
                    tile_sizes=sizes,
                    tile_starts=starts,
                    cand_to_local_tile=lt_idx,
                    X_chunk=np.zeros((0, n_nuis), dtype=np.float64),
                    Z_chunk=None,
                    X_pos_chunk=None,
                    cand_local_pos=cand_pos,
                )
                continue

            code = segs & np.uint8(7)
            soft = ((segs >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
            is_gc = ((code == 1) | (code == 2)).astype(np.float64)
            pos_seg = pipe.HALF_L + cand_pos

            X_c = np.empty((m_tot, n_nuis), dtype=np.float64)
            X_c[:, 0] = pwm[15, code[lt_idx, pos_seg]]
            for d_off in range(1, 11):
                X_c[:, d_off] = (
                    pwm[15 - d_off, code[lt_idx, pos_seg - d_off]]
                    + pwm[15 + d_off, code[lt_idx, pos_seg + d_off]]
                )

            cs_gc = np.zeros((tids.size, pipe.SEG_LEN + 1), dtype=np.float64)
            np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
            gc_c = (cs_gc[lt_idx, cand_pos + pipe.WIN_L] - cs_gc[lt_idx, cand_pos]) / float(pipe.WIN_L) - 0.50
            X_c[:, 11] = gc_c
            X_c[:, 12] = gc_c * gc_c
            X_c[:, 13] = gc_c * gc_c * gc_c

            if self.d3mer_147_cache is not None:
                X_c[:, 14] = self.d3mer_147_cache[tids][lt_idx, cand_pos].astype(np.float64) / 64.0
            else:
                d3_chunk = np.empty((tids.size, pipe.TILE_BP), dtype=np.uint8)
                for loc_t in range(tids.size):
                    d3_chunk[loc_t] = pipe.distinct_3mers_in_147bp_fast(code[loc_t])
                X_c[:, 14] = d3_chunk[lt_idx, cand_pos].astype(np.float64) / 64.0

            cs_soft = np.zeros((tids.size, pipe.SEG_LEN + 1), dtype=np.float64)
            np.cumsum(soft, axis=1, out=cs_soft[:, 1:])
            X_c[:, 15] = (cs_soft[lt_idx, cand_pos + pipe.WIN_L] - cs_soft[lt_idx, cand_pos]) / float(pipe.WIN_L)

            if self.tile_imm31_mask is not None:
                X_c[:, 16] = self.tile_imm31_mask[tids][lt_idx, cand_pos].astype(np.float64)
            else:
                X_c[:, 16] = 1.0

            X_c[:, 17] = (
                np.abs(
                    (cs_gc[lt_idx, cand_pos + 69] - cs_gc[lt_idx, cand_pos + 19])
                    - (cs_gc[lt_idx, cand_pos + 128] - cs_gc[lt_idx, cand_pos + 78])
                )
                / 50.0
            )

            need_steps = inc_out or need_z
            step_ww_ss: np.ndarray | None = None
            is_w: np.ndarray | None = None
            is_s: np.ndarray | None = None
            if need_steps:
                is_w = (code == 0) | (code == 3)
                is_s = (code == 1) | (code == 2)
                step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (
                    is_s[:, :-1] & is_s[:, 1:]
                ).astype(np.float64)

            if inc_out:
                _require(step_ww_ss is not None, "Internal error: step_ww_ss missing")
                X_c[:, 18] = (
                    (cs_gc[lt_idx, cand_pos + pipe.HALF_L - 10] - cs_gc[lt_idx, cand_pos + pipe.HALF_L - 15])
                    + (cs_gc[lt_idx, cand_pos + pipe.HALF_L + 16] - cs_gc[lt_idx, cand_pos + pipe.HALF_L + 11])
                ) / 10.0 - 0.50
                cs_ww = np.zeros((tids.size, pipe.SEG_LEN), dtype=np.float64)
                np.cumsum(step_ww_ss, axis=1, out=cs_ww[:, 1:])
                X_c[:, 19] = (
                    (cs_ww[lt_idx, cand_pos + pipe.HALF_L - 11] - cs_ww[lt_idx, cand_pos + pipe.HALF_L - 15])
                    + (cs_ww[lt_idx, cand_pos + pipe.HALF_L + 15] - cs_ww[lt_idx, cand_pos + pipe.HALF_L + 11])
                ) / 8.0

            Z_c: np.ndarray | None = None
            Xp_c: np.ndarray | None = None
            if need_z:
                _require(step_ww_ss is not None and w_cos is not None, "Missing projection inputs")
                sw_all = np.lib.stride_tricks.sliding_window_view(step_ww_ss, pipe.N_STEPS, axis=1)
                Z_c = sw_all[lt_idx, cand_pos] @ w_cos
                if include_pos_flank and flank_idx is not None:
                    _require(is_w is not None and is_s is not None, "Missing base masks for Model 3")
                    ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
                    bw_all = np.lib.stride_tricks.sliding_window_view(ws_base, pipe.WIN_L, axis=1)
                    Xp_c = np.ascontiguousarray(bw_all[lt_idx, cand_pos][:, flank_idx], dtype=np.float64)

            yield pipe.TileChunk(
                tile_indices=tids,
                tile_sizes=sizes,
                tile_starts=starts,
                cand_to_local_tile=lt_idx,
                X_chunk=X_c,
                Z_chunk=Z_c,
                X_pos_chunk=Xp_c,
                cand_local_pos=cand_pos,
            )


# ---------------------------------------------------------------------------
# 4. Complete End-to-End Real-Schema Loader (Steer 176 [BLOCKING])
# ---------------------------------------------------------------------------
@dataclass
class LoadedOrder4Dataset:
    """Complete verified real-layout Order-4 dataset across union & primary tile universes."""

    chrom_names: tuple[str, ...]
    plant_names: tuple[str, ...]
    tissue_names: tuple[str, ...]
    bio_names: tuple[str, ...]
    bio_tissue_idx: np.ndarray
    pwm_pm15: np.ndarray
    tile_bg_acgt: list[float]

    # Full union tile arrays (concordant U left_only U right_only U all secondary endpoints)
    union_tile_keys: np.ndarray  # (T_u,) int64 = chrom_idx * 10_000_000 + tile_500_id
    union_tile_chrom_idx: np.ndarray  # (T_u,) int16
    union_tile_tid: np.ndarray  # (T_u,) int32
    union_tile_seq_packed: np.ndarray  # (T_u, 646) uint8
    union_tile_e4_mask: np.ndarray  # (T_u, 500) bool
    union_tile_imm31_mask: np.ndarray  # (T_u, 500) bool
    union_tile_d3mer_cache: np.ndarray  # (T_u, 500) uint8
    union_uniq_blocks: np.ndarray  # (B_u,) int64
    union_tile_block_idx: np.ndarray  # (T_u,) int64

    # Primary concordant tile subset (exact tiles occupied by bound_B_primary_ts)
    primary_tile_indices_in_union: np.ndarray  # (T_p,) int64 indices into union arrays
    primary_uniq_blocks: np.ndarray  # (B_p,) int64
    primary_tile_block_idx: np.ndarray  # (T_p,) int64
    primary_cv_info: dict[str, Any]

    # Primary & concordant events indexed against primary tile universe (0..T_p-1)
    primary_events_on_primary_tiles: pipe.SparseDrawEvents
    concordant_events_on_primary_tiles: pipe.SparseDrawEvents
    left_only_on_primary_tiles: pipe.SparseDrawEvents
    right_only_on_primary_tiles: pipe.SparseDrawEvents

    # Full-union border strata indexed against union tile universe (0..T_u-1, ZERO drops!)
    left_only_union: pipe.SparseDrawEvents
    right_only_union: pipe.SparseDrawEvents
    concordant_union: pipe.SparseDrawEvents
    border_left_reads: np.ndarray
    border_right_reads: np.ndarray
    border_bio_idx: np.ndarray
    border_stratum_code: np.ndarray
    border_flags_bitmask: np.ndarray
    border_union_tile_idx: np.ndarray
    border_local_cand_idx: np.ndarray
    border_plant_idx: np.ndarray

    # All 7 endpoints (raw union-tile-indexed SparseDrawEvents + exact metadata)
    endpoints_on_union: dict[str, pipe.SparseDrawEvents]
    endpoint_metadata: dict[str, dict[str, Any]]
    loader_diagnostics: dict[str, Any]


def load_motif_pwm_from_opp_json(opp_json_path: Path) -> tuple[np.ndarray, list[float]]:
    """Load and validate the empirical `[-15, +15]` palindromic PWM from `tol_exp_a_blind_opportunity.json`."""
    p = Path(opp_json_path)
    _require(p.is_file(), f"Missing opportunity JSON: {p}", Order4InputError)
    opp = json.loads(p.read_text(encoding="utf-8"))
    _require(
        opp.get("real_10_3bp_phase_outcomes_computed") is False,
        "Opportunity JSON must be 100% phase-outcome blind (real_10_3bp_phase_outcomes_computed == False).",
        Order4InputError,
    )
    cc = opp["common_contract_opportunity_and_motif"]
    mprof = cc["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
    tile_bg = np.asarray(mprof["tile_bg_acgt"], dtype=np.float64)
    _require(
        tile_bg.shape == (4,) and bool(np.all(np.isfinite(tile_bg))) and bool(np.all(tile_bg > 0.0)),
        f"Invalid tile_bg_acgt in {p}: {tile_bg!r}",
        Order4InputError,
    )
    tile_bg = tile_bg / float(np.sum(tile_bg))

    per_off = mprof["per_offset_pm15"]
    _require(len(per_off) == 31, f"Expected 31 offsets in per_offset_pm15, got {len(per_off)}", Order4InputError)
    pwm_pm15 = np.zeros((31, 4), dtype=np.float64)
    seen = set()
    for rec in per_off:
        off = int(rec["offset_bp"])
        idx = off + 15
        _require(0 <= idx < 31 and idx not in seen, f"Invalid/duplicate motif offset {off}", Order4InputError)
        seen.add(idx)
        probs = np.clip(np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64), 1e-6, 1.0)
        _require(bool(np.all(np.isfinite(probs))), f"Non-finite motif probs at offset {off}", Order4InputError)
        probs /= float(np.sum(probs))
        pwm_pm15[idx] = np.log(probs / np.clip(tile_bg, 1e-6, 1.0))

    pwm_pm15 = 0.5 * (pwm_pm15 + pwm_pm15[::-1, ::-1])
    _require(
        bool(np.all(np.isfinite(pwm_pm15))) and float(np.max(np.abs(pwm_pm15))) > 0.0,
        "Loaded motif PWM must be finite and strictly non-zero.",
        Order4InputError,
    )
    return pwm_pm15, [float(x) for x in tile_bg]


def _load_chr_accession_map(w22_report_path: Path | None) -> dict[str, str]:
    if w22_report_path is None:
        return {}
    p = Path(w22_report_path)
    _require(p.is_file(), f"Missing W22 assembly report: {p}", Order4InputError)
    acc_to_chr: dict[str, str] = {}
    for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def _open_fasta_binary(fasta_path: Path):
    p = Path(fasta_path)
    _require(p.is_file(), f"Missing FASTA file: {p}", Order4InputError)
    with p.open("rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, "rb")
    return p.open("rb")


def _build_thinned_10kb_indices(
    chrom_idx: np.ndarray,
    center_0based: np.ndarray,
    plant_idx: np.ndarray,
    chrom_names: Sequence[str],
    *,
    min_dist_bp: int = CANONICAL_THIN_MIN_DIST_BP,
    seed: int = CANONICAL_SEED,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Exact deterministic greedy spatial thinning (`D_min = 10,000 bp`) per DEV chromosome.

    For each DEV chromosome `c` (index `ci`), runs `weft_phase.dsp.greedy_thin_positions`
    on unique `center_0based` coordinates with `seed = seed + ci`, then deterministically
    selects 1 representative event per kept coordinate (using `default_rng(seed + 1000 + ci)`
    over canonically sorted `plant_idx` when `m_coord > 1`), verifying strictly that every
    pair of retained events on the same chromosome is separated by `>= min_dist_bp`.
    """
    kept_global_indices: list[int] = []
    per_chrom_counts: dict[str, dict[str, int]] = {}
    min_observed_spacing = None

    for ci, cname in enumerate(chrom_names):
        tg.guard_split_assignment(str(cname), DEV_CHROMS, SEALED_CHROMS)
        sel = np.flatnonzero(chrom_idx == ci)
        if sel.size == 0:
            per_chrom_counts[str(cname)] = {"input_events": 0, "unique_coords": 0, "kept_events": 0}
            continue
        centers_c = center_0based[sel]
        uniq_c = np.unique(centers_c)
        kept_pos = greedy_thin_positions(uniq_c, min_dist=int(min_dist_bp), seed=int(seed) + int(ci))
        if kept_pos.size >= 2:
            sp = int(np.min(np.diff(kept_pos)))
            _require(
                sp >= int(min_dist_bp),
                f"Thinned spacing violation on {cname}: min_spacing={sp} < {min_dist_bp}",
            )
            min_observed_spacing = sp if min_observed_spacing is None else min(min_observed_spacing, sp)

        # Map each kept coordinate deterministically to one event index
        # Sort sel by (center_0based, plant_idx, original_index) for 100% input-order invariance
        order_c = np.lexsort((sel, plant_idx[sel], centers_c))
        sel_sorted = sel[order_c]
        cen_sorted = centers_c[order_c]
        rng_pick = np.random.default_rng(int(seed) + 1000 + int(ci))

        lo_arr = np.searchsorted(cen_sorted, kept_pos, side="left")
        hi_arr = np.searchsorted(cen_sorted, kept_pos, side="right")
        for lo, hi in zip(lo_arr.tolist(), hi_arr.tolist()):
            cnt = hi - lo
            _require(cnt >= 1, f"Internal error: kept coordinate missing on {cname}")
            pick_off = 0 if cnt == 1 else int(rng_pick.integers(0, cnt))
            kept_global_indices.append(int(sel_sorted[lo + pick_off]))

        per_chrom_counts[str(cname)] = {
            "input_events": int(sel.size),
            "unique_coords": int(uniq_c.size),
            "kept_events": int(kept_pos.size),
        }

    kept_arr = np.asarray(sorted(kept_global_indices), dtype=np.int64)
    meta = {
        "method": "weft_phase.dsp.greedy_thin_positions_per_dev_chrom_plus_deterministic_1_per_coord",
        "min_dist_bp": int(min_dist_bp),
        "seed": int(seed),
        "n_events_kept": int(kept_arr.size),
        "min_observed_same_chrom_spacing_bp": min_observed_spacing,
        "per_chrom": per_chrom_counts,
    }
    return kept_arr, meta


def _compute_inv_m_coord_weights(
    chrom_idx: np.ndarray,
    center_0based: np.ndarray,
) -> tuple[np.ndarray, int]:
    """Compute exact `1 / m_coord` weights so every unique `(chrom_idx, center_0based)` sums to 1.0."""
    n = int(chrom_idx.size)
    if n == 0:
        return np.empty(0, dtype=np.float64), 0
    coord_key = chrom_idx.astype(np.int64) * 10_000_000_000 + center_0based.astype(np.int64)
    uniq_k, inv, counts = np.unique(coord_key, return_inverse=True, return_counts=True)
    weights = 1.0 / counts[inv].astype(np.float64)
    _require(bool(np.all(np.isfinite(weights))) and bool(np.all(weights > 0.0)), "Invalid 1/m_coord weights")
    return weights, int(uniq_k.size)


def _verify_buffered_cv_separation(cv_info: Mapping[str, Any], buffer_bp: float = pipe.BUFFER_BP) -> None:
    """Explicitly verify every CV fold satisfies strict `> buffer_bp` spatial separation on same contig."""
    contigs = [str(c) for c in cv_info["blk_contigs"]]
    coords = np.asarray(cv_info["blk_coords"], dtype=np.float64)
    n_blocks = len(contigs)
    for c in contigs:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
    folds = cv_info["folds"]
    _require(len(folds) >= 2, f"Expected >= 2 CV folds, got {len(folds)}", Order4InputError)
    seen_val = np.zeros(n_blocks, dtype=np.int64)
    for fld in folds:
        tr = np.asarray(fld.train_idx, dtype=np.int64)
        va = np.asarray(fld.val_idx, dtype=np.int64)
        _require(tr.size > 0 and va.size > 0, f"Fold {fld.fold_id} has empty train or val set", Order4InputError)
        seen_val[va] += 1
        _require(np.intersect1d(tr, va).size == 0, f"Fold {fld.fold_id} train/val overlap!", Order4InputError)
        if buffer_bp > 0.0:
            by_c_va: dict[str, list[float]] = {}
            for idx in va.tolist():
                by_c_va.setdefault(contigs[idx], []).append(float(coords[idx]))
            by_c_va_sorted = {k: np.sort(np.asarray(v, dtype=np.float64)) for k, v in by_c_va.items()}
            by_c_tr: dict[str, list[float]] = {}
            for idx in tr.tolist():
                by_c_tr.setdefault(contigs[idx], []).append(float(coords[idx]))
            for cname, tr_list in by_c_tr.items():
                va_arr = by_c_va_sorted.get(cname)
                if va_arr is None or va_arr.size == 0:
                    continue
                tr_arr = np.asarray(tr_list, dtype=np.float64)
                pos = np.searchsorted(va_arr, tr_arr)
                has_r = pos < va_arr.size
                if np.any(has_r):
                    min_r = float(np.min(np.abs(va_arr[pos[has_r]] - tr_arr[has_r])))
                    _require(
                        min_r > float(buffer_bp),
                        f"CV buffer violation on {cname} fold {fld.fold_id}: min_dist={min_r} <= {buffer_bp}",
                        Order4InputError,
                    )
                has_l = pos > 0
                if np.any(has_l):
                    min_l = float(np.min(np.abs(tr_arr[has_l] - va_arr[pos[has_l] - 1])))
                    _require(
                        min_l > float(buffer_bp),
                        f"CV buffer violation on {cname} fold {fld.fold_id}: min_dist={min_l} <= {buffer_bp}",
                        Order4InputError,
                    )
    _require(bool(np.all(seen_val == 1)), "CV folds do not form an exact partition of blocks", Order4InputError)


def load_order4_dataset(
    *,
    cache_dir: Path = CANONICAL_CACHE_DIR,
    fasta_path: Path = CANONICAL_W22_FNA,
    opp_json_path: Path = CANONICAL_OPP_JSON,
    w22_report_path: Path | None = CANONICAL_W22_REPORT,
    expected_counts: Mapping[str, int] | None = CANONICAL_REAL_EXPECTED_COUNTS,
    expected_n_plants: int = CANONICAL_N_PLANTS,
    seed: int = CANONICAL_SEED,
    verbose: bool = True,
) -> LoadedOrder4Dataset:
    """End-to-end real-schema loader from the 6 cached `.npz` files + W22 v2 FASTA + opp JSON.

    Enforces:
      - `tol_guard` DEV-only (`chr1,4,7,10`) on every chromosome in every cache & FASTA header.
      - Exact `center_0based -> (tile_idx, local_cand_idx)` mapping against packed `elig_e4_packed`
        with HARD zero unexplained drops (`dropped_unexplained == 0`).
      - Full union tile set across `concordant U left_only U right_only U bound_C_all` so 100%
        of `E4_gw`-eligible single-border events (`52%` of single-border tiles holding `17%` of
        their events lie outside primary tiles; Orders 2 & 3 did not simulate outer tiles) enter
        Col 5 without dropping.
      - Exact 1:1 parity between `dev_border_strata.npz` concordant rows and
        `dev_events_common_contract.npz` `bound_B_primary_ts` rows.
      - Exact expected counts (when `expected_counts` is provided) and 17 active plants.
    """
    # First-line DEV-only governance guard
    pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    cdir = Path(cache_dir)
    pwm_pm15, tile_bg_acgt = load_motif_pwm_from_opp_json(opp_json_path)

    # --- 1. Load dev_events_common_contract.npz ---
    ev_path = cdir / "dev_events_common_contract.npz"
    _require(ev_path.is_file(), f"Missing events cache: {ev_path}", Order4InputError)
    with np.load(ev_path, allow_pickle=False) as ev_npz:
        ev_chrom_names = tuple(str(x) for x in ev_npz["chrom_names"].tolist())
        for ch in ev_chrom_names:
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        _require(
            set(ev_chrom_names) == set(DEV_CHROMS_ORDER) and len(ev_chrom_names) == len(DEV_CHROMS_ORDER),
            f"Unexpected DEV chrom_names in events cache: {ev_chrom_names}",
            Order4InputError,
        )
        plant_names = tuple(str(x) for x in ev_npz["plant_names"].tolist())
        _require(
            len(plant_names) == int(expected_n_plants) and len(set(plant_names)) == len(plant_names),
            f"Expected {expected_n_plants} unique plant_names, got {len(plant_names)}",
            Order4InputError,
        )
        tissue_names = tuple(str(x) for x in ev_npz["tissue_names"].tolist())
        bio_names = tuple(str(x) for x in ev_npz["bio_names"].tolist())
        bio_tissue_idx = np.asarray(ev_npz["bio_tissue_idx"], dtype=np.int16).copy()
        cols = tuple(str(x) for x in ev_npz["columns"].tolist())
        _require(cols == EXPECTED_EVENT_COLUMNS, f"Event columns mismatch: {cols} != {EXPECTED_EVENT_COLUMNS}", Order4InputError)
        events = np.asarray(ev_npz["events"], dtype=np.int64).copy()

    _require(events.ndim == 2 and events.shape[1] == 12, f"Invalid events shape: {events.shape}", Order4InputError)

    # Canonicalize chromosome index onto DEV_CHROMS_ORDER (by NAME, never silently assuming order!)
    canon_chr_to_idx = {ch: i for i, ch in enumerate(DEV_CHROMS_ORDER)}
    ev_chr_remap = np.array([canon_chr_to_idx[ch] for ch in ev_chrom_names], dtype=np.int16)
    ev_cidx_raw = events[:, 0]
    _require(
        events.shape[0] > 0 and int(np.min(ev_cidx_raw)) >= 0 and int(np.max(ev_cidx_raw)) < len(ev_chrom_names),
        "Out-of-range chrom_idx in dev_events_common_contract.npz",
        Order4InputError,
    )
    ev_cidx = ev_chr_remap[ev_cidx_raw]
    ev_center = events[:, 1]
    ev_tid_stored = events[:, 2]
    ev_plant = events[:, 3]
    ev_flags = events[:, 8]
    ev_elig = events[:, 9]

    _require(
        bool(np.all((ev_center // pipe.TILE_BP) == ev_tid_stored)),
        "Coordinate/tile_500_id mismatch inside dev_events_common_contract.npz (shifted centers detected).",
        Order4InputError,
    )
    _require(
        int(np.min(ev_plant)) >= 0 and int(np.max(ev_plant)) < len(plant_names),
        "Out-of-range plant_idx in dev_events_common_contract.npz",
        Order4InputError,
    )

    # Endpoint masks (exact E4_gw bit 16 = 0x10)
    ev_e4 = (ev_elig & 16) != 0
    m_bb_ts = ev_e4 & ((ev_flags & 32) == 0) & ((ev_flags & 128) != 0)
    m_sing = ev_e4 & ((ev_flags & 1) != 0)
    m_bb_strict = ev_e4 & ((ev_flags & 64) == 0)
    m_bc_ts = ev_e4 & ((ev_flags & 128) != 0)
    m_bc_all = ev_e4
    m_clean = m_bb_ts & ((ev_flags & (4 | 8 | 16)) == 0)

    # --- 2. Load dev_border_strata.npz ---
    bs_path = cdir / "dev_border_strata.npz"
    _require(bs_path.is_file(), f"Missing border strata cache: {bs_path}", Order4InputError)
    with np.load(bs_path, allow_pickle=False) as bs_npz:
        bs_chrom_names = tuple(str(x) for x in bs_npz["chrom_names"].tolist())
        for ch in bs_chrom_names:
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        _require(
            set(bs_chrom_names) == set(DEV_CHROMS_ORDER) and len(bs_chrom_names) == len(DEV_CHROMS_ORDER),
            f"Unexpected DEV chrom_names in border strata cache: {bs_chrom_names}",
            Order4InputError,
        )
        bs_plant_names = tuple(str(x) for x in bs_npz["plant_names"].tolist())
        _require(
            bs_plant_names == plant_names,
            f"plant_names mismatch between events and border strata caches: {bs_plant_names} != {plant_names}",
            Order4InputError,
        )
        bs_cidx_raw = np.asarray(bs_npz["chrom_idx"], dtype=np.int64)
        bs_center = np.asarray(bs_npz["center_0based"], dtype=np.int64)
        bs_tid_stored = np.asarray(bs_npz["tile_500_id"], dtype=np.int64)
        bs_plant = np.asarray(bs_npz["plant_idx"], dtype=np.int64)
        bs_bio = np.asarray(bs_npz["bio_idx_or_neg1"], dtype=np.int64)
        bs_strat = np.asarray(bs_npz["border_stratum"], dtype=np.uint8)
        bs_flags = np.asarray(bs_npz["flags_bitmask"], dtype=np.uint16)
        bs_elig = np.asarray(bs_npz["elig_bitmask"], dtype=np.uint8)
        bs_lreads = np.asarray(bs_npz["left_reads"], dtype=np.int64)
        bs_rreads = np.asarray(bs_npz["right_reads"], dtype=np.int64)

    _require(
        bs_cidx_raw.size > 0 and int(np.min(bs_cidx_raw)) >= 0 and int(np.max(bs_cidx_raw)) < len(bs_chrom_names),
        "Out-of-range chrom_idx in dev_border_strata.npz",
        Order4InputError,
    )
    bs_chr_remap = np.array([canon_chr_to_idx[ch] for ch in bs_chrom_names], dtype=np.int16)
    bs_cidx = bs_chr_remap[bs_cidx_raw]
    _require(
        bool(np.all((bs_center // pipe.TILE_BP) == bs_tid_stored)),
        "Coordinate/tile_500_id mismatch inside dev_border_strata.npz (shifted centers detected).",
        Order4InputError,
    )
    _require(
        int(np.min(bs_plant)) >= 0 and int(np.max(bs_plant)) < len(plant_names),
        "Out-of-range plant_idx in dev_border_strata.npz",
        Order4InputError,
    )

    bs_e4 = (bs_elig & np.uint8(16)) != 0
    bs_bb_ts_mask = bs_e4 & ((bs_flags & np.uint16(32)) == 0) & ((bs_flags & np.uint16(128)) != 0)
    bs_m_L = bs_bb_ts_mask & (bs_strat == 0)
    bs_m_R = bs_bb_ts_mask & (bs_strat == 1)
    bs_m_C = bs_bb_ts_mask & (bs_strat == 2)

    # Enforce exact expected counts when provided (real DEV counts)
    observed_counts = {
        "bound_B_primary_ts": int(np.sum(m_bb_ts)),
        "left_only": int(np.sum(bs_m_L)),
        "right_only": int(np.sum(bs_m_R)),
        "concordant": int(np.sum(bs_m_C)),
        "singleton_1p1t": int(np.sum(m_sing)),
        "bound_B_strict": int(np.sum(m_bb_strict)),
        "bound_C_ts": int(np.sum(m_bc_ts)),
        "bound_C_all": int(np.sum(m_bc_all)),
        "clean_bound_B_ts": int(np.sum(m_clean)),
    }
    if expected_counts is not None:
        for k, exp_v in expected_counts.items():
            if k in observed_counts and observed_counts[k] != int(exp_v):
                raise Order4InputError(
                    f"Exact expected count mismatch for {k!r}: observed={observed_counts[k]} != expected={exp_v}"
                )

    # Hard 1:1 parity check between dev_events_common_contract bound_B_primary_ts and dev_border_strata concordant
    def _sorted_triplet_key(ci: np.ndarray, cen: np.ndarray, pl: np.ndarray) -> np.ndarray:
        k = np.empty((ci.size, 3), dtype=np.int64)
        k[:, 0] = ci
        k[:, 1] = cen
        k[:, 2] = pl
        ord_i = np.lexsort((k[:, 2], k[:, 1], k[:, 0]))
        return k[ord_i]

    k_prim = _sorted_triplet_key(ev_cidx[m_bb_ts], ev_center[m_bb_ts], ev_plant[m_bb_ts])
    k_conc = _sorted_triplet_key(bs_cidx[bs_m_C], bs_center[bs_m_C], bs_plant[bs_m_C])
    _require(
        k_prim.shape == k_conc.shape and bool(np.array_equal(k_prim, k_conc)),
        f"Concordant border stratum (n={k_conc.shape[0]}) does NOT match primary bound_B_primary_ts (n={k_prim.shape[0]})!",
        Order4InputError,
    )

    # Verify left_only and right_only border strata are non-empty and not identical arrays
    _require(
        int(np.sum(bs_m_L)) > 0 and int(np.sum(bs_m_R)) > 0,
        f"Empty single-border stratum: left_only={int(np.sum(bs_m_L))}, right_only={int(np.sum(bs_m_R))}",
        Order4InputError,
    )
    k_left = _sorted_triplet_key(bs_cidx[bs_m_L], bs_center[bs_m_L], bs_plant[bs_m_L])
    k_right = _sorted_triplet_key(bs_cidx[bs_m_R], bs_center[bs_m_R], bs_plant[bs_m_R])
    _require(
        not (k_left.shape == k_right.shape and bool(np.array_equal(k_left, k_right))),
        "left_only and right_only border strata are identical arrays!",
        Order4InputError,
    )

    # Verify all 17 active plants have >= 1 primary event
    plant_counts_prim = np.bincount(ev_plant[m_bb_ts], minlength=len(plant_names))
    if not bool(np.all(plant_counts_prim > 0)):
        zero_pl = [plant_names[i] for i in range(len(plant_names)) if plant_counts_prim[i] == 0]
        raise Order4InputError(f"Active plant(s) with 0 primary events: {zero_pl}")

    # --- 3. Build Full Union Tile Universe (concordant U left_only U right_only U bound_C_all) ---
    # Every E4_gw-eligible event across ALL endpoints and ALL 3 border strata is covered!
    all_ev_tkeys = ev_cidx[m_bc_all].astype(np.int64) * 10_000_000 + ev_tid_stored[m_bc_all].astype(np.int64)
    all_bs_tkeys = bs_cidx[bs_e4].astype(np.int64) * 10_000_000 + bs_tid_stored[bs_e4].astype(np.int64)
    union_tile_keys = np.unique(np.concatenate([all_ev_tkeys, all_bs_tkeys]))
    n_union_tiles = int(union_tile_keys.size)
    _require(n_union_tiles > 0, "No occupied E4_gw tiles found!", Order4InputError)

    prim_tkeys = np.unique(ev_cidx[m_bb_ts].astype(np.int64) * 10_000_000 + ev_tid_stored[m_bb_ts].astype(np.int64))
    left_tkeys = np.unique(bs_cidx[bs_m_L].astype(np.int64) * 10_000_000 + bs_tid_stored[bs_m_L].astype(np.int64))
    right_tkeys = np.unique(bs_cidx[bs_m_R].astype(np.int64) * 10_000_000 + bs_tid_stored[bs_m_R].astype(np.int64))

    primary_tile_indices_in_union = np.searchsorted(union_tile_keys, prim_tkeys)
    _require(
        bool(np.array_equal(union_tile_keys[primary_tile_indices_in_union], prim_tkeys)),
        "Internal error mapping primary tiles into union tile set.",
    )
    prim_tkey_set_mask = np.zeros(n_union_tiles, dtype=bool)
    prim_tkey_set_mask[primary_tile_indices_in_union] = True
    union_to_primary_tile = np.full(n_union_tiles, -1, dtype=np.int64)
    union_to_primary_tile[primary_tile_indices_in_union] = np.arange(prim_tkeys.size, dtype=np.int64)

    left_in_prim_tiles = int(np.sum(np.isin(left_tkeys, prim_tkeys)))
    right_in_prim_tiles = int(np.sum(np.isin(right_tkeys, prim_tkeys)))
    left_outer_tile_frac = 1.0 - (left_in_prim_tiles / max(int(left_tkeys.size), 1))
    right_outer_tile_frac = 1.0 - (right_in_prim_tiles / max(int(right_tkeys.size), 1))

    union_tile_chrom_idx = (union_tile_keys // 10_000_000).astype(np.int16)
    union_tile_tid = (union_tile_keys % 10_000_000).astype(np.int32)

    union_blk_key = union_tile_chrom_idx.astype(np.int64) * 100_000 + (union_tile_tid // pipe.TILES_PER_BLOCK).astype(np.int64)
    union_uniq_blocks, union_tile_block_idx = np.unique(union_blk_key, return_inverse=True)
    union_tile_block_idx = union_tile_block_idx.astype(np.int64)

    prim_chr_idx = union_tile_chrom_idx[primary_tile_indices_in_union]
    prim_tid = union_tile_tid[primary_tile_indices_in_union]
    prim_blk_key = prim_chr_idx.astype(np.int64) * 100_000 + (prim_tid // pipe.TILES_PER_BLOCK).astype(np.int64)
    primary_uniq_blocks, primary_tile_block_idx = np.unique(prim_blk_key, return_inverse=True)
    primary_tile_block_idx = primary_tile_block_idx.astype(np.int64)

    # --- 4. Stream W22 v2 DEV FASTA + dev_eligibility_{c}.npz into Union Tile Arrays ---
    acc_to_chr = _load_chr_accession_map(w22_report_path)
    tile_seq_packed = np.full((n_union_tiles, pipe.SEG_LEN), 4, dtype=np.uint8)
    tile_e4_mask = np.zeros((n_union_tiles, pipe.TILE_BP), dtype=bool)
    tile_imm31_mask = np.zeros((n_union_tiles, pipe.TILE_BP), dtype=bool)
    tile_m_e4 = np.zeros(n_union_tiles, dtype=np.int16)

    by_chrom: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for ci, cname in enumerate(DEV_CHROMS_ORDER):
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        sel = np.flatnonzero(union_tile_chrom_idx == ci)
        by_chrom[cname] = (sel, union_tile_tid[sel])

    chroms_seen: set[str] = set()
    chr_lengths: dict[str, int] = {}
    cur_chr: str | None = None
    packed_parts: list[np.ndarray] = []
    buf = bytearray()
    flush_bytes = 8 * 1024 * 1024

    def _flush() -> None:
        if buf:
            packed_parts.append(_PACKED_LUT[np.frombuffer(buf, dtype=np.uint8)].copy())
            buf.clear()

    def _finish() -> None:
        nonlocal cur_chr
        if cur_chr is None:
            return
        _flush()
        tg.guard_split_assignment(cur_chr, DEV_CHROMS, SEALED_CHROMS)
        tot_len = sum(int(p.size) for p in packed_parts)
        packed = np.empty(tot_len, dtype=np.uint8)
        pos = 0
        for p_arr in packed_parts:
            n_p = int(p_arr.size)
            packed[pos : pos + n_p] = p_arr
            pos += n_p
        packed_parts.clear()

        elig_path = cdir / f"dev_eligibility_{cur_chr}.npz"
        _require(elig_path.is_file(), f"Missing eligibility cache: {elig_path}", Order4InputError)
        with np.load(elig_path, allow_pickle=False) as ef:
            ef_chr = str(ef["chrom"].item())
            tg.guard_split_assignment(ef_chr, DEV_CHROMS, SEALED_CHROMS)
            _require(ef_chr == cur_chr, f"Eligibility chrom mismatch: {ef_chr} != {cur_chr}", Order4InputError)
            chr_len = int(ef["chr_len"].item())
            _require(
                chr_len == tot_len,
                f"FASTA length {tot_len} != eligibility chr_len {chr_len} on {cur_chr}",
                Order4InputError,
            )
            e4_bits = np.unpackbits(ef["elig_e4_packed"])[:chr_len].astype(bool)
            imm_bits = np.unpackbits(ef["elig_e4_imm31_packed"])[:chr_len].astype(bool)

        sel_idx, tids = by_chrom[cur_chr]
        for loc_i in range(sel_idx.size):
            u_i = int(sel_idx[loc_i])
            t_id = int(tids[loc_i])
            t_lo = t_id * pipe.TILE_BP
            _require(t_lo < chr_len, f"Tile {t_id} out of bounds on {cur_chr} (len={chr_len})", Order4InputError)
            t_hi = min(chr_len, t_lo + pipe.TILE_BP)
            t_w = t_hi - t_lo
            e4_t = e4_bits[t_lo:t_hi]
            tile_e4_mask[u_i, :t_w] = e4_t
            tile_imm31_mask[u_i, :t_w] = imm_bits[t_lo:t_hi]
            tile_m_e4[u_i] = int(np.sum(e4_t))

            s_lo = t_lo - pipe.HALF_L
            s_hi = t_lo + pipe.TILE_BP + pipe.HALF_L
            src_lo = max(0, s_lo)
            src_hi = min(chr_len, s_hi)
            tile_seq_packed[u_i, src_lo - s_lo : src_hi - s_lo] = packed[src_lo:src_hi]

        chroms_seen.add(cur_chr)
        chr_lengths[cur_chr] = tot_len
        if verbose:
            print(
                f"  [Loader] {cur_chr}: len={tot_len:,}, union_tiles={sel_idx.size:,}, "
                f"E4_gw_cands={int(tile_m_e4[sel_idx].sum()):,} | RSS={_rss_gb_decimal()} GB",
                flush=True,
            )
        del packed, e4_bits, imm_bits
        gc.collect()
        cur_chr = None

    with _open_fasta_binary(fasta_path) as fh:
        for line in fh:
            if line.startswith(b">"):
                _finish()
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in SEALED_CHROMS:
                    cur_chr = None
                    continue
                if cname in by_chrom:
                    tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                    cur_chr = cname
                else:
                    cur_chr = None
            elif cur_chr is not None:
                buf.extend(line.rstrip(b"\r\n"))
                if len(buf) >= flush_bytes:
                    _flush()
        _finish()

    missing_ch = sorted(set(by_chrom.keys()) - chroms_seen)
    _require(not missing_ch, f"Missing DEV chrom(s) in FASTA {fasta_path}: {missing_ch}", Order4InputError)

    # Precompute exact 147-bp distinct 3-mer cache across union tiles
    d3_cache = np.empty((n_union_tiles, pipe.TILE_BP), dtype=np.uint8)
    for u_i in range(n_union_tiles):
        d3_cache[u_i] = pipe.distinct_3mers_in_147bp_fast(tile_seq_packed[u_i] & np.uint8(7))

    # --- 5. Exact center_0based -> (tile_idx, local_cand_idx) Mapping with ZERO Unexplained Drops ---
    rank_in_tile = np.cumsum(tile_e4_mask, axis=1, dtype=np.int32) - 1

    def _map_events_exact(
        cidx_arr: np.ndarray,
        center_arr: np.ndarray,
        plant_arr: np.ndarray,
        weights_arr: np.ndarray | None,
        label: str,
    ) -> pipe.SparseDrawEvents:
        n_ev = int(cidx_arr.size)
        if n_ev == 0:
            return pipe.SparseDrawEvents(
                np.empty(0, dtype=np.int64),
                np.empty(0, dtype=np.int64),
                np.empty(0, dtype=np.float64),
                np.empty(0, dtype=np.int64),
            )
        tids_ev = center_arr // pipe.TILE_BP
        offs_ev = center_arr % pipe.TILE_BP
        tkeys_ev = cidx_arr.astype(np.int64) * 10_000_000 + tids_ev.astype(np.int64)
        u_idx = np.searchsorted(union_tile_keys, tkeys_ev)
        in_tile = (u_idx < n_union_tiles) & (union_tile_keys[np.minimum(u_idx, n_union_tiles - 1)] == tkeys_ev)
        u_safe = np.where(in_tile, u_idx, 0)
        in_e4 = in_tile & tile_e4_mask[u_safe, offs_ev]
        dropped_unexplained = int(np.sum(~in_e4))
        if dropped_unexplained != 0:
            raise Order4InputError(
                f"ZERO-DROP VIOLATION in {label!r}: dropped_unexplained={dropped_unexplained} / {n_ev} "
                f"events failed tile lookup or elig_e4_packed check."
            )
        local_cand = rank_in_tile[u_idx, offs_ev].astype(np.int64)
        m_for_ev = tile_m_e4[u_idx].astype(np.int64)
        _require(
            bool(np.all((local_cand >= 0) & (local_cand < m_for_ev))),
            f"Candidate index out of bounds in {label!r}",
            Order4InputError,
        )
        w_out = (
            np.ones(n_ev, dtype=np.float64)
            if weights_arr is None
            else np.asarray(weights_arr, dtype=np.float64)
        )
        _require(
            w_out.shape == (n_ev,) and bool(np.all(np.isfinite(w_out))) and bool(np.all(w_out > 0.0)),
            f"Non-positive or non-finite weights in {label!r}",
            Order4InputError,
        )
        return pipe.SparseDrawEvents(
            tile_idx=u_idx.astype(np.int64),
            local_cand_idx=local_cand,
            weight=w_out,
            plant_idx=plant_arr.astype(np.int64),
        )

    # Map all 7 endpoints cleanly onto union tile indices (zero drops!)
    ep_bb_ts_u = _map_events_exact(ev_cidx[m_bb_ts], ev_center[m_bb_ts], ev_plant[m_bb_ts], None, "bound_B_primary_ts")
    inv_m_w, n_uniq_bb = _compute_inv_m_coord_weights(ev_cidx[m_bb_ts], ev_center[m_bb_ts])
    ep_inv_m_u = _map_events_exact(ev_cidx[m_bb_ts], ev_center[m_bb_ts], ev_plant[m_bb_ts], inv_m_w, "bound_B_inv_m_coord")

    thin_loc_idx, thin_meta = _build_thinned_10kb_indices(
        ev_cidx[m_bb_ts], ev_center[m_bb_ts], ev_plant[m_bb_ts], DEV_CHROMS_ORDER,
        min_dist_bp=CANONICAL_THIN_MIN_DIST_BP, seed=seed,
    )
    bb_idx_all = np.flatnonzero(m_bb_ts)
    thin_ev_idx = bb_idx_all[thin_loc_idx]
    ep_thin_u = _map_events_exact(ev_cidx[thin_ev_idx], ev_center[thin_ev_idx], ev_plant[thin_ev_idx], None, "thinned_10kb")
    ep_sing_u = _map_events_exact(ev_cidx[m_sing], ev_center[m_sing], ev_plant[m_sing], None, "singleton_1p1t")
    ep_strict_u = _map_events_exact(ev_cidx[m_bb_strict], ev_center[m_bb_strict], ev_plant[m_bb_strict], None, "bound_B_strict")
    ep_bc_ts_u = _map_events_exact(ev_cidx[m_bc_ts], ev_center[m_bc_ts], ev_plant[m_bc_ts], None, "bound_C_ts")
    ep_bc_all_u = _map_events_exact(ev_cidx[m_bc_all], ev_center[m_bc_all], ev_plant[m_bc_all], None, "bound_C_all")
    ep_clean_u = _map_events_exact(ev_cidx[m_clean], ev_center[m_clean], ev_plant[m_clean], None, "clean_bound_B_ts")

    # Map ALL E4_gw border-stratum rows onto union tile indices (zero drops!)
    bs_all_e4_mapped = _map_events_exact(
        bs_cidx[bs_e4], bs_center[bs_e4], bs_plant[bs_e4], None, "dev_border_strata_e4_gw"
    )
    bs_e4_strat = bs_strat[bs_e4]
    bs_e4_flags = bs_flags[bs_e4]
    bs_e4_lreads = bs_lreads[bs_e4]
    bs_e4_rreads = bs_rreads[bs_e4]
    bs_e4_bio = bs_bio[bs_e4]
    bs_e4_bb_ts = ((bs_e4_flags & np.uint16(32)) == 0) & ((bs_e4_flags & np.uint16(128)) != 0)

    def _slice_sparse(ev: pipe.SparseDrawEvents, mask: np.ndarray) -> pipe.SparseDrawEvents:
        return pipe.SparseDrawEvents(
            tile_idx=ev.tile_idx[mask],
            local_cand_idx=ev.local_cand_idx[mask],
            weight=ev.weight[mask],
            plant_idx=None if ev.plant_idx is None else ev.plant_idx[mask],
        )

    left_only_union = _slice_sparse(bs_all_e4_mapped, bs_e4_bb_ts & (bs_e4_strat == 0))
    right_only_union = _slice_sparse(bs_all_e4_mapped, bs_e4_bb_ts & (bs_e4_strat == 1))
    concordant_union = _slice_sparse(bs_all_e4_mapped, bs_e4_bb_ts & (bs_e4_strat == 2))

    # Map primary + concordant + restricted left/right onto primary tile universe (0..T_p-1)
    def _remap_to_primary_tiles(ev: pipe.SparseDrawEvents, require_all_in_primary: bool) -> pipe.SparseDrawEvents:
        p_tidx = union_to_primary_tile[ev.tile_idx]
        if require_all_in_primary:
            _require(bool(np.all(p_tidx >= 0)), "Primary/concordant event fell outside primary tile universe!")
            return pipe.SparseDrawEvents(p_tidx, ev.local_cand_idx, ev.weight, ev.plant_idx)
        keep = p_tidx >= 0
        return pipe.SparseDrawEvents(
            tile_idx=p_tidx[keep],
            local_cand_idx=ev.local_cand_idx[keep],
            weight=ev.weight[keep],
            plant_idx=None if ev.plant_idx is None else ev.plant_idx[keep],
        )

    prim_on_p = _remap_to_primary_tiles(ep_bb_ts_u, require_all_in_primary=True)
    conc_on_p = _remap_to_primary_tiles(concordant_union, require_all_in_primary=True)
    left_on_p = _remap_to_primary_tiles(left_only_union, require_all_in_primary=False)
    right_on_p = _remap_to_primary_tiles(right_only_union, require_all_in_primary=False)

    # Build deterministic 100-kb buffered 5-fold CV splits on primary blocks and verify separation
    prim_block_weights = np.bincount(primary_tile_block_idx[prim_on_p.tile_idx], minlength=primary_uniq_blocks.size)
    primary_cv_info = pipe.build_buffered_block_folds(
        primary_uniq_blocks,
        DEV_CHROMS_ORDER,
        prim_block_weights,
        n_folds=pipe.N_CV_FOLDS,
        buffer_bp=pipe.BUFFER_BP,
    )
    _verify_buffered_cv_separation(primary_cv_info, buffer_bp=pipe.BUFFER_BP)

    endpoints_on_union = {
        "bound_B_primary_ts": ep_bb_ts_u,
        "thinned_10kb": ep_thin_u,
        "bound_B_inv_m_coord": ep_inv_m_u,
        "singleton_1p1t": ep_sing_u,
        "bound_B_strict": ep_strict_u,
        "bound_C_ts": ep_bc_ts_u,
        "bound_C_all": ep_bc_all_u,
        "clean_bound_B_ts": ep_clean_u,
    }
    endpoint_metadata = {
        "bound_B_primary_ts": {
            "n_events": int(ep_bb_ts_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_bb_ts_u.weight)),
            "n_unique_coords": n_uniq_bb,
            "n_tiles": int(prim_tkeys.size),
            "role": "primary",
        },
        "thinned_10kb": {
            "n_events": int(ep_thin_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_thin_u.weight)),
            "n_tiles": int(np.unique(ep_thin_u.tile_idx).size),
            "role": "mandatory_secondary_col1_consistency",
            "thinning_details": thin_meta,
        },
        "bound_B_inv_m_coord": {
            "n_events": int(ep_inv_m_u.tile_idx.size),
            "sum_weights": round(float(np.sum(ep_inv_m_u.weight)), 4),
            "n_unique_coords": n_uniq_bb,
            "n_tiles": int(prim_tkeys.size),
            "role": "mandatory_secondary_unique_coord_weight",
        },
        "singleton_1p1t": {
            "n_events": int(ep_sing_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_sing_u.weight)),
            "n_tiles": int(np.unique(ep_sing_u.tile_idx).size),
            "role": "mandatory_secondary_singleton",
        },
        "bound_B_strict": {
            "n_events": int(ep_strict_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_strict_u.weight)),
            "n_tiles": int(np.unique(ep_strict_u.tile_idx).size),
            "role": "mandatory_secondary_strict_filter",
        },
        "bound_C_ts": {
            "n_events": int(ep_bc_ts_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_bc_ts_u.weight)),
            "n_tiles": int(np.unique(ep_bc_ts_u.tile_idx).size),
            "role": "mandatory_secondary_bound_C_tissue_specific",
        },
        "bound_C_all": {
            "n_events": int(ep_bc_all_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_bc_all_u.weight)),
            "n_tiles": int(np.unique(ep_bc_all_u.tile_idx).size),
            "role": "mandatory_secondary_bound_C_all_concordant",
        },
        "clean_bound_B_ts": {
            "n_events": int(ep_clean_u.tile_idx.size),
            "sum_weights": float(np.sum(ep_clean_u.weight)),
            "n_tiles": int(np.unique(ep_clean_u.tile_idx).size),
            "role": "mandatory_secondary_clean_excl_mukiller_L75T_P99",
        },
    }

    loader_diagnostics = {
        "dropped_unexplained": 0,
        "dev_chroms_loaded": list(DEV_CHROMS_ORDER),
        "chr_lengths_bp": chr_lengths,
        "n_active_plants": len(plant_names),
        "plant_event_counts_primary": {plant_names[i]: int(plant_counts_prim[i]) for i in range(len(plant_names))},
        "n_union_tiles_total": n_union_tiles,
        "n_union_tiles_m_e4_ge2": int(np.sum(tile_m_e4 >= 2)),
        "n_union_tiles_m_e4_eq1": int(np.sum(tile_m_e4 == 1)),
        "n_primary_concordant_tiles": int(prim_tkeys.size),
        "n_left_only_tiles": int(left_tkeys.size),
        "n_right_only_tiles": int(right_tkeys.size),
        "left_only_outer_tile_frac": round(left_outer_tile_frac, 5),
        "right_only_outer_tile_frac": round(right_outer_tile_frac, 5),
        "left_only_events_union": int(left_only_union.tile_idx.size),
        "left_only_events_in_concordant_tiles": int(left_on_p.tile_idx.size),
        "left_only_outer_event_frac": round(
            1.0 - (left_on_p.tile_idx.size / max(left_only_union.tile_idx.size, 1)), 5
        ),
        "right_only_events_union": int(right_only_union.tile_idx.size),
        "right_only_events_in_concordant_tiles": int(right_on_p.tile_idx.size),
        "right_only_outer_event_frac": round(
            1.0 - (right_on_p.tile_idx.size / max(right_only_union.tile_idx.size, 1)), 5
        ),
        "border_tile_resolution_policy": (
            "Full union tile set (concordant U left_only U right_only) used for primary Col 5 "
            "Border-Recovery Gate so 100% of E4_gw-eligible single-border events are retained "
            "(zero silent dropping); concordant-tile-restricted border gate co-reported as sensitivity."
        ),
        "n_primary_blocks_100kb": int(primary_uniq_blocks.size),
        "n_union_blocks_100kb": int(union_uniq_blocks.size),
        "primary_cv_embargoed_blocks_per_fold": list(primary_cv_info["n_embargoed_per_fold"]),
        "observed_counts": observed_counts,
    }

    return LoadedOrder4Dataset(
        chrom_names=DEV_CHROMS_ORDER,
        plant_names=plant_names,
        tissue_names=tissue_names,
        bio_names=bio_names,
        bio_tissue_idx=bio_tissue_idx,
        pwm_pm15=pwm_pm15,
        tile_bg_acgt=tile_bg_acgt,
        union_tile_keys=union_tile_keys,
        union_tile_chrom_idx=union_tile_chrom_idx,
        union_tile_tid=union_tile_tid,
        union_tile_seq_packed=tile_seq_packed,
        union_tile_e4_mask=tile_e4_mask,
        union_tile_imm31_mask=tile_imm31_mask,
        union_tile_d3mer_cache=d3_cache,
        union_uniq_blocks=union_uniq_blocks,
        union_tile_block_idx=union_tile_block_idx,
        primary_tile_indices_in_union=primary_tile_indices_in_union,
        primary_uniq_blocks=primary_uniq_blocks,
        primary_tile_block_idx=primary_tile_block_idx,
        primary_cv_info=primary_cv_info,
        primary_events_on_primary_tiles=prim_on_p,
        concordant_events_on_primary_tiles=conc_on_p,
        left_only_on_primary_tiles=left_on_p,
        right_only_on_primary_tiles=right_on_p,
        left_only_union=left_only_union,
        right_only_union=right_only_union,
        concordant_union=concordant_union,
        border_left_reads=bs_e4_lreads,
        border_right_reads=bs_e4_rreads,
        border_bio_idx=bs_e4_bio,
        border_stratum_code=bs_e4_strat,
        border_flags_bitmask=bs_e4_flags,
        border_union_tile_idx=bs_all_e4_mapped.tile_idx,
        border_local_cand_idx=bs_all_e4_mapped.local_cand_idx,
        border_plant_idx=bs_all_e4_mapped.plant_idx if bs_all_e4_mapped.plant_idx is not None else np.empty(0, dtype=np.int64),
        endpoints_on_union=endpoints_on_union,
        endpoint_metadata=endpoint_metadata,
        loader_diagnostics=loader_diagnostics,
    )


# ---------------------------------------------------------------------------
# 5. Tile-Subset Builder, Border Breakdowns (Steer 183), & Secondary Runners
# ---------------------------------------------------------------------------
def _make_tile_source_for_subset(
    ds: LoadedOrder4Dataset,
    union_indices: np.ndarray,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    include_outer_pm15_comp: bool = True,
) -> tuple[VectorizedPackedTileSource, np.ndarray, np.ndarray, np.ndarray]:
    """Slice union tile arrays cleanly to `union_indices` without any extra FASTA I/O."""
    u_idx = np.asarray(union_indices, dtype=np.int64)
    chr_sub = ds.union_tile_chrom_idx[u_idx]
    tid_sub = ds.union_tile_tid[u_idx]
    blk_key = chr_sub.astype(np.int64) * 100_000 + (tid_sub // pipe.TILES_PER_BLOCK).astype(np.int64)
    uniq_blk, tile_blk = np.unique(blk_key, return_inverse=True)
    tile_blk = tile_blk.astype(np.int64)
    src = VectorizedPackedTileSource(
        ds.union_tile_seq_packed[u_idx],
        ds.union_tile_e4_mask[u_idx],
        ds.pwm_pm15,
        tile_blk,
        proj_info,
        tile_imm31_mask=ds.union_tile_imm31_mask[u_idx],
        d3mer_147_cache=ds.union_tile_d3mer_cache[u_idx],
        include_outer_pm15_comp=include_outer_pm15_comp,
    )
    return src, uniq_blk, tile_blk, u_idx


def _remap_events_to_subset(
    ev_union: pipe.SparseDrawEvents,
    active_union_indices: np.ndarray,
) -> pipe.SparseDrawEvents:
    """Remap union-tile-indexed SparseDrawEvents onto a sorted subset of union tiles."""
    loc = np.searchsorted(active_union_indices, ev_union.tile_idx)
    _require(
        ev_union.tile_idx.size == 0
        or (
            bool(np.all(loc < active_union_indices.size))
            and bool(np.array_equal(active_union_indices[loc], ev_union.tile_idx))
        ),
        "Event tile_idx missing from active subset.",
    )
    return pipe.SparseDrawEvents(
        tile_idx=loc.astype(np.int64),
        local_cand_idx=ev_union.local_cand_idx,
        weight=ev_union.weight,
        plant_idx=ev_union.plant_idx,
    )


def _extract_border_strata_for_mask(
    ds: LoadedOrder4Dataset,
    row_mask: np.ndarray,
) -> tuple[pipe.SparseDrawEvents, pipe.SparseDrawEvents, pipe.SparseDrawEvents]:
    """Build `(left_only, right_only, concordant)` SparseDrawEvents on union tiles for a boolean row mask."""
    out: list[pipe.SparseDrawEvents] = []
    for s_code in (0, 1, 2):
        ms = row_mask & (ds.border_stratum_code == s_code)
        n_s = int(np.sum(ms))
        out.append(
            pipe.SparseDrawEvents(
                tile_idx=ds.border_union_tile_idx[ms],
                local_cand_idx=ds.border_local_cand_idx[ms],
                weight=np.ones(n_s, dtype=np.float64),
                plant_idx=ds.border_plant_idx[ms],
            )
        )
    return out[0], out[1], out[2]


def _strip_border_evidence_arrays(border_res: Mapping[str, Any]) -> dict[str, Any]:
    """Return a JSON-serializable shallow copy of a border-gate dict without NumPy `evidence_arrays`."""
    return {k: v for k, v in border_res.items() if k != "evidence_arrays"}


def _save_gate_evidence_npz(
    evidence_dir: Path,
    filename: str,
    cv_scores: Mapping[str, Any],
    cv_info: Mapping[str, Any],
    grid: Any,
    proj_info: Mapping[int, Mapping[str, Any]],
    plant_names: Sequence[str],
    *,
    border_gate_result: Mapping[str, Any] | None,
    border_block_ids: Sequence[Any] | None,
    alpha: float,
    n_boot_spec: int,
    seed: int,
) -> dict[str, Any]:
    """Save a Steer-192 SHA256-hashed `.npz` evidence archive BEFORE evaluating gates."""
    arrays = pipe.extract_order4_evidence_arrays(
        cv_scores,
        cv_info,
        grid,
        proj_info,
        plant_names,
        border_gate_result=border_gate_result,
        border_block_ids=border_block_ids,
        alpha=alpha,
        n_boot_spec=n_boot_spec,
        seed=seed,
    )
    mr = int(cv_scores["mask_radius"])
    pinfo = proj_info[mr]
    arrays["live_coding_indices"] = np.asarray(pinfo["live_coding_1df_indices"], dtype=np.int64)
    arrays["offband_comb_indices"] = np.asarray(pinfo["offband_comb_1df_indices"], dtype=np.int64)
    arrays["comb_10bp_index"] = np.array(int(pinfo["comb_10bp_index"]), dtype=np.int64)
    arrays["target_band_mask"] = np.asarray(grid.target_band_mask, dtype=bool)
    out_path = Path(evidence_dir) / filename
    sha = _atomic_save_npz(out_path, arrays)
    return {
        "filename": filename,
        "path": str(out_path.resolve()),
        "sha256": sha,
        "bytes": int(out_path.stat().st_size),
    }


def _save_border_breakdown_evidence_npz(
    evidence_dir: Path,
    filename: str,
    border_gate_result: Mapping[str, Any],
    *,
    block_ids: Sequence[Any],
) -> dict[str, Any]:
    """Save a Steer-192 SHA256-hashed `.npz` evidence archive for a border-only breakdown."""
    arrays = pipe.extract_border_evidence_arrays(border_gate_result, block_ids=block_ids)
    out_path = Path(evidence_dir) / filename
    sha = _atomic_save_npz(out_path, arrays)
    return {
        "filename": filename,
        "path": str(out_path.resolve()),
        "sha256": sha,
        "bytes": int(out_path.stat().st_size),
    }


def _run_single_stratum_or_summary(
    tile_source: VectorizedPackedTileSource,
    ev: pipe.SparseDrawEvents,
    *,
    n_blocks: int,
    sd_within_f0: float,
    mask_radius: int,
    f0_idx: int,
    chunk_tiles: int,
    return_fit: bool = False,
) -> dict[str, Any] | tuple[dict[str, Any], dict[str, Any] | None]:
    """Fit `[X_order4, z_f0]` on one border stratum (used e.g. for `reads_1` where concordant=0)."""
    if ev.tile_idx.size == 0:
        summary = {"n_events": 0, "status": "empty_stratum", "or_hat": None, "beta_f0": None, "se_block": None}
        return (summary, None) if return_fit else summary
    fit = pipe._fit_multinomial_with_block_influence(
        tile_source,
        ev,
        None,
        mask_radius=mask_radius,
        f0_idx=f0_idx,
        n_blocks=n_blocks,
        l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
        chunk_tiles=chunk_tiles,
    )
    beta = float(fit["beta_f0"])
    se = float(fit["se_block"])
    or_hat = float(math.exp(beta * sd_within_f0)) if math.isfinite(beta) else float("nan")
    z_val = beta / se if (math.isfinite(beta) and math.isfinite(se) and se > 0.0) else float("nan")
    summary = {
        "n_events": int(round(fit["n_events"])),
        "n_blocks_active": int(fit["n_blocks_active"]),
        "converged": bool(fit["converged"]),
        "beta_f0": round(beta, 6) if math.isfinite(beta) else None,
        "se_block": round(se, 6) if math.isfinite(se) else None,
        "z_block": round(z_val, 4) if math.isfinite(z_val) else None,
        "or_hat": round(or_hat, 5) if math.isfinite(or_hat) else None,
    }
    return (summary, fit) if return_fit else summary


def compute_border_stratum_breakdowns(
    ds: LoadedOrder4Dataset,
    union_source: VectorizedPackedTileSource,
    primary_source: VectorizedPackedTileSource,
    *,
    sd_within_f0: float,
    mask_radius: int,
    f0_idx: int,
    chunk_tiles: int,
    evidence_dir: Path | None = None,
) -> dict[str, Any]:
    """Compute Steer 176, 183, 192 & 194 border-stratum sensitivities with hashed `.npz` archives:
      1. Concordant-tile-restricted (`44,311` tiles) Border-Recovery Gate sensitivity;
      2. Read-depth (`1`, `2-3`, `>=4` total reads) border-stratum breakdown;
      3. Tissue (`Endosperm`, `Primary_Leaf`, `Pollen`, `Root`) border-stratum breakdown.
    """
    n_union_blocks = int(ds.union_uniq_blocks.size)
    n_prim_blocks = int(ds.primary_uniq_blocks.size)
    union_blk_ids = [str(b) for b in ds.union_uniq_blocks.tolist()]
    prim_blk_ids = [str(b) for b in ds.primary_uniq_blocks.tolist()]
    breakdown_evidence: dict[str, dict[str, Any]] = {}

    # 1. Concordant-tile-restricted border-gate sensitivity
    concordant_tile_restricted_raw = pipe.evaluate_border_recovery_gate(
        primary_source,
        ds.left_only_on_primary_tiles,
        ds.right_only_on_primary_tiles,
        ds.concordant_events_on_primary_tiles,
        n_blocks=n_prim_blocks,
        sd_within_f0=sd_within_f0,
        mask_radius=mask_radius,
        f0_idx=f0_idx,
        alpha=pipe.ALPHA_TWO_SIDED,
        l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
        chunk_tiles=chunk_tiles,
        return_evidence_arrays=True,
    )
    concordant_tile_restricted = _strip_border_evidence_arrays(concordant_tile_restricted_raw)
    if evidence_dir is not None:
        ev_rec = _save_border_breakdown_evidence_npz(
            evidence_dir,
            f"border_pm{int(mask_radius)}_concordant_tile_restricted.npz",
            concordant_tile_restricted_raw,
            block_ids=prim_blk_ids,
        )
        concordant_tile_restricted["evidence_npz_path"] = ev_rec["path"]
        concordant_tile_restricted["evidence_npz_sha256"] = ev_rec["sha256"]
        breakdown_evidence["concordant_tile_restricted"] = ev_rec

    # 2. Read-depth breakdown (1, 2-3, >=4 total reads) on bound_B_primary_ts border strata
    bb_ts_bs = ((ds.border_flags_bitmask & np.uint16(32)) == 0) & ((ds.border_flags_bitmask & np.uint16(128)) != 0)
    tot_reads = ds.border_left_reads + ds.border_right_reads
    by_read_depth: dict[str, Any] = {}
    for bin_name, r_lo, r_hi in READ_DEPTH_BINS:
        rm = bb_ts_bs & (tot_reads >= r_lo)
        if r_hi is not None:
            rm &= tot_reads <= r_hi
        ev_L, ev_R, ev_C = _extract_border_strata_for_mask(ds, rm)
        n_L, n_R, n_C = int(ev_L.tile_idx.size), int(ev_R.tile_idx.size), int(ev_C.tile_idx.size)
        if n_L >= 20 and n_R >= 20 and n_C >= 20:
            bg_raw = pipe.evaluate_border_recovery_gate(
                union_source,
                ev_L,
                ev_R,
                ev_C,
                n_blocks=n_union_blocks,
                sd_within_f0=sd_within_f0,
                mask_radius=mask_radius,
                f0_idx=f0_idx,
                alpha=pipe.ALPHA_TWO_SIDED,
                l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
                chunk_tiles=chunk_tiles,
                return_evidence_arrays=True,
            )
            bg_json = _strip_border_evidence_arrays(bg_raw)
            ev_rec = None
            if evidence_dir is not None:
                ev_rec = _save_border_breakdown_evidence_npz(
                    evidence_dir,
                    f"border_pm{int(mask_radius)}_read_depth_{bin_name}.npz",
                    bg_raw,
                    block_ids=union_blk_ids,
                )
                bg_json["evidence_npz_path"] = ev_rec["path"]
                bg_json["evidence_npz_sha256"] = ev_rec["sha256"]
                breakdown_evidence[f"read_depth_{bin_name}"] = ev_rec
            by_read_depth[bin_name] = {
                "read_range": [r_lo, r_hi],
                "mode": "full_border_gate",
                "n_events_by_stratum": {"left_only": n_L, "right_only": n_R, "concordant": n_C},
                "border_gate": bg_json,
                "evidence_npz_path": None if ev_rec is None else ev_rec["path"],
                "evidence_npz_sha256": None if ev_rec is None else ev_rec["sha256"],
            }
        else:
            # e.g. reads_1 has left_only & right_only (1 read total), whereas concordant requires >=2 reads
            s_L, f_L = _run_single_stratum_or_summary(
                union_source, ev_L, n_blocks=n_union_blocks, sd_within_f0=sd_within_f0,
                mask_radius=mask_radius, f0_idx=f0_idx, chunk_tiles=chunk_tiles, return_fit=True,
            )
            s_R, f_R = _run_single_stratum_or_summary(
                union_source, ev_R, n_blocks=n_union_blocks, sd_within_f0=sd_within_f0,
                mask_radius=mask_radius, f0_idx=f0_idx, chunk_tiles=chunk_tiles, return_fit=True,
            )
            s_C, f_C = _run_single_stratum_or_summary(
                union_source, ev_C, n_blocks=n_union_blocks, sd_within_f0=sd_within_f0,
                mask_radius=mask_radius, f0_idx=f0_idx, chunk_tiles=chunk_tiles, return_fit=True,
            )
            ev_rec = None
            if evidence_dir is not None:
                arr_map: dict[str, Any] = {
                    "has_border": np.array(False, dtype=bool),
                    "mode": np.array("per_stratum_only", dtype=str),
                    "border_block_ids": np.asarray(union_blk_ids, dtype=str),
                    "sd_within_f0": np.array(float(sd_within_f0), dtype=np.float64),
                }
                for tag, f_obj in (("left", f_L), ("right", f_R), ("conc", f_C)):
                    if f_obj is not None:
                        arr_map[f"beta_{tag}"] = np.array(float(f_obj["beta_f0"]), dtype=np.float64)
                        arr_map[f"se_{tag}"] = np.array(float(f_obj["se_block"]), dtype=np.float64)
                        arr_map[f"psi_{tag}"] = np.asarray(f_obj["psi_block"], dtype=np.float64)
                        arr_map[f"active_{tag}"] = np.asarray(f_obj["active_block_mask"], dtype=bool)
                        arr_map[f"n_events_{tag}"] = np.array(float(f_obj["n_events"]), dtype=np.float64)
                        arr_map[f"converged_{tag}"] = np.array(bool(f_obj["converged"]), dtype=bool)
                fn = f"border_pm{int(mask_radius)}_read_depth_{bin_name}.npz"
                out_p = Path(evidence_dir) / fn
                sha_s = _atomic_save_npz(out_p, arr_map)
                ev_rec = {"filename": fn, "path": str(out_p.resolve()), "sha256": sha_s, "bytes": int(out_p.stat().st_size)}
                breakdown_evidence[f"read_depth_{bin_name}"] = ev_rec
            by_read_depth[bin_name] = {
                "read_range": [r_lo, r_hi],
                "mode": "per_stratum_only",
                "note": (
                    "Concordant calls require >=1 left AND >=1 right read (>=2 total reads), "
                    "so reads_1 reports single-border left_only and right_only ORs directly."
                )
                if n_C == 0
                else "Insufficient events in at least one stratum for full 3-stratum gate.",
                "n_events_by_stratum": {"left_only": n_L, "right_only": n_R, "concordant": n_C},
                "left_only": s_L,
                "right_only": s_R,
                "concordant": s_C,
                "evidence_npz_path": None if ev_rec is None else ev_rec["path"],
                "evidence_npz_sha256": None if ev_rec is None else ev_rec["sha256"],
            }

    # 3. Tissue breakdown (Endosperm, Primary_Leaf, Pollen, Root) on bound_B_primary_ts border strata
    by_tissue: dict[str, Any] = {}
    valid_bio = ds.border_bio_idx >= 0
    bs_tissue_idx = np.full(ds.border_bio_idx.size, -1, dtype=np.int16)
    bs_tissue_idx[valid_bio] = ds.bio_tissue_idx[ds.border_bio_idx[valid_bio]]
    for t_i, t_name in enumerate(ds.tissue_names):
        tm = bb_ts_bs & (bs_tissue_idx == t_i)
        ev_L, ev_R, ev_C = _extract_border_strata_for_mask(ds, tm)
        n_L, n_R, n_C = int(ev_L.tile_idx.size), int(ev_R.tile_idx.size), int(ev_C.tile_idx.size)
        if n_L >= 20 and n_R >= 20 and n_C >= 20:
            bg_raw = pipe.evaluate_border_recovery_gate(
                union_source,
                ev_L,
                ev_R,
                ev_C,
                n_blocks=n_union_blocks,
                sd_within_f0=sd_within_f0,
                mask_radius=mask_radius,
                f0_idx=f0_idx,
                alpha=pipe.ALPHA_TWO_SIDED,
                l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
                chunk_tiles=chunk_tiles,
                return_evidence_arrays=True,
            )
            bg_json = _strip_border_evidence_arrays(bg_raw)
            ev_rec = None
            if evidence_dir is not None:
                ev_rec = _save_border_breakdown_evidence_npz(
                    evidence_dir,
                    f"border_pm{int(mask_radius)}_tissue_{t_name}.npz",
                    bg_raw,
                    block_ids=union_blk_ids,
                )
                bg_json["evidence_npz_path"] = ev_rec["path"]
                bg_json["evidence_npz_sha256"] = ev_rec["sha256"]
                breakdown_evidence[f"tissue_{t_name}"] = ev_rec
            by_tissue[t_name] = {
                "mode": "full_border_gate",
                "n_events_by_stratum": {"left_only": n_L, "right_only": n_R, "concordant": n_C},
                "border_gate": bg_json,
                "evidence_npz_path": None if ev_rec is None else ev_rec["path"],
                "evidence_npz_sha256": None if ev_rec is None else ev_rec["sha256"],
            }
        else:
            by_tissue[t_name] = {
                "mode": "insufficient_events",
                "n_events_by_stratum": {"left_only": n_L, "right_only": n_R, "concordant": n_C},
            }

    return {
        "mask_radius_bp": int(mask_radius),
        "concordant_tile_restricted_sensitivity": concordant_tile_restricted,
        "by_read_depth": by_read_depth,
        "by_tissue": by_tissue,
        "evidence_files": breakdown_evidence,
        "ruling_a_uneven_recovery_qc_grid": [float(q) for q in pipe.BORDER_GATE_UNEVEN_QC_GRID],
        "border_fail_meaning": pipe.BORDER_GATE_FAIL_ARTEFACT_MEANING,
        "steer183_interpretation_caveat": (
            "A border-recovery FAIL means artefact or noisy single-border calls (cannot be told "
            "apart from counts alone; Steer 196). A border-recovery PASS requires the recovery-corrected "
            "artefact share to remain < 50% across the entire Ruling-A uneven-recovery (qC, qL) range "
            "(Steer 194), allows up to 50% artefact by design, and cannot rule out a recovery bias "
            "shared identically by both borders."
        ),
    }


def _run_secondary_endpoint(
    ds: LoadedOrder4Dataset,
    endpoint_name: str,
    union_source: VectorizedPackedTileSource,
    grid: Any,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    mask_radius: int,
    n_boot_spec: int,
    chunk_tiles: int,
    seed: int,
    include_outer_pm15_comp: bool = True,
    border_row_mask: np.ndarray | None = None,
    evidence_dir: Path | None = None,
) -> dict[str, Any]:
    """Run one mandatory secondary endpoint at the primary `±10` mask with Steer-192 `.npz` evidence."""
    ev_u = ds.endpoints_on_union[endpoint_name]
    active_u = np.unique(ev_u.tile_idx)
    sub_src, sub_ublk, sub_tblk, _ = _make_tile_source_for_subset(
        ds, active_u, proj_info, include_outer_pm15_comp=include_outer_pm15_comp
    )
    ev_sub = _remap_events_to_subset(ev_u, active_u)
    blk_w = np.bincount(sub_tblk[ev_sub.tile_idx], weights=ev_sub.weight, minlength=sub_ublk.size)
    cv_sub = pipe.build_buffered_block_folds(
        sub_ublk, ds.chrom_names, blk_w, n_folds=pipe.N_CV_FOLDS, buffer_bp=pipe.BUFFER_BP
    )
    _verify_buffered_cv_separation(cv_sub, buffer_bp=pipe.BUFFER_BP)

    cv_scores = pipe.fit_order4_cv_and_scores_batch(
        sub_src,
        [ev_sub],
        cv_sub,
        grid,
        mask_radius=mask_radius,
        n_plants=len(ds.plant_names),
        l2_penalty=pipe.NUISANCE_L2_STABILIZER,
        warm_start=None,
        r_batch=1,
        chunk_tiles=chunk_tiles,
        include_model3=False,
        exact_oof_f0=True,
        exact_oof_all_freqs=True,
    )
    sd_f0 = float(cv_scores["sd_within"][grid.f0_index])

    border_res = None
    if border_row_mask is not None:
        ev_L, ev_R, ev_C = _extract_border_strata_for_mask(ds, border_row_mask)
        if ev_L.tile_idx.size >= 20 and ev_R.tile_idx.size >= 20 and ev_C.tile_idx.size >= 20:
            border_res = pipe.evaluate_border_recovery_gate(
                union_source,
                ev_L,
                ev_R,
                ev_C,
                n_blocks=int(ds.union_uniq_blocks.size),
                sd_within_f0=sd_f0,
                mask_radius=mask_radius,
                f0_idx=int(grid.f0_index),
                alpha=pipe.ALPHA_TWO_SIDED,
                l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
                chunk_tiles=chunk_tiles,
                return_evidence_arrays=True,
            )

    # Steer 192 [BLOCKING]: save SHA256-hashed `.npz` evidence BEFORE evaluating gates!
    ev_rec = None
    if evidence_dir is not None:
        union_blk_ids = [str(b) for b in ds.union_uniq_blocks.tolist()]
        ev_rec = _save_gate_evidence_npz(
            evidence_dir,
            f"endpoint_{endpoint_name}_pm{int(mask_radius)}.npz",
            cv_scores,
            cv_sub,
            grid,
            proj_info,
            ds.plant_names,
            border_gate_result=border_res,
            border_block_ids=union_blk_ids if border_res is not None else None,
            alpha=pipe.ALPHA_TWO_SIDED,
            n_boot_spec=n_boot_spec,
            seed=seed,
        )

    gate_res = pipe.evaluate_order4_gates(
        cv_scores,
        cv_sub,
        grid,
        proj_info,
        ds.plant_names,
        border_gate_results=border_res,
        alpha=pipe.ALPHA_TWO_SIDED,
        n_boot_spec=n_boot_spec,
        seed=seed,
    )
    if ev_rec is not None:
        gate_res["evidence_npz_path"] = ev_rec["path"]
        gate_res["evidence_npz_sha256"] = ev_rec["sha256"]
    return {
        "endpoint": endpoint_name,
        "metadata": ds.endpoint_metadata[endpoint_name],
        "gate_results": gate_res,
        "sd_within_f0": sd_f0,
        "evidence_npz_path": None if ev_rec is None else ev_rec["path"],
        "evidence_npz_sha256": None if ev_rec is None else ev_rec["sha256"],
        "evidence_record": ev_rec,
    }


def write_stipulation_s1_figure_stub(
    stub_path: Path,
    final_payload: Mapping[str, Any],
    out_json_path: Path,
) -> str:
    """Write deterministic Stipulation-S1 phasing figure generator spec stub (Standing Rule 11)."""
    prim_pm10 = final_payload["primary_results_by_mask"].get(f"pm{pipe.PRIMARY_MASK_RADIUS}", {})
    diag = prim_pm10.get("step_diagnostics", {})
    verdict = final_payload.get("verdict", {})
    stub = {
        "stipulation_s1_stub_version": "tol_exp_a_order4_stipulation_s1_v2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_result_json": str(Path(out_json_path).resolve()),
        "execution_lock_path": str(CANONICAL_LOCK_PATH),
        "primary_pm10_evidence_npz_path": prim_pm10.get("evidence_npz_path"),
        "primary_pm10_evidence_npz_sha256": prim_pm10.get("evidence_npz_sha256"),
        "final_verdict": verdict,
        "required_panels": [
            "Panel A: Primary (±10) and sensitivity (±7, ±8, ±15) 1-df OR_hat with 95% 100-kb block CIs and OR_min=1.05 bar",
            "Panel B: All 7 pre-registered endpoints (bound_B_primary_ts, thinned_10kb [Col-1 check], bound_B_inv_m_coord, singleton_1p1t, bound_B_strict, bound_C_ts, bound_C_all, clean_bound_B_ts)",
            "Panel C: Steer 180/183/194 Border-Recovery Gate comparison — left_only, right_only, concordant, and recovery-corrected ORs across union tiles (52% outer single-border tiles holding 17% of events retained) vs. concordant-restricted tiles + Ruling-A uneven-recovery range",
            "Panel D: Read-depth & tissue subgroup breakdowns + full 91-frequency rival OOF Delta_LL spectrum loaded from the Steer-192 hashed `.npz` evidence file",
        ],
        "primary_pm10_headline": {
            "or_hat_uncorrected": diag.get("col1_mean_or_hat"),
            "or_corrected": verdict.get("or_corrected", diag.get("col5_or_corrected")),
            "or_corrected_ci95": [
                verdict.get("or_corrected_ci95_low", diag.get("col5_or_corrected_ci95_low")),
                verdict.get("or_corrected_ci95_high", diag.get("col5_or_corrected_ci95_high")),
            ],
            "max_artefact_share_uneven": diag.get("col5_max_artefact_share_uneven"),
            "uncorrected_only_meets_or_min": verdict.get("uncorrected_only_meets_or_min"),
            "non_gating_conflicts": verdict.get("non_gating_conflicts", []),
            "abs_z_block": diag.get("col1_median_abs_z_block"),
            "p_block": diag.get("col1_mean_p_block"),
        },
        "note": "Render deterministically via investigations/tree_of_life/plot_exp_a_order4_stipulation_s1.py.",
    }
    return _atomic_write_json(Path(stub_path), stub)


# ---------------------------------------------------------------------------
# 6. End-to-End Orchestrator (`execute_order4_run`) & Strict CLI
# ---------------------------------------------------------------------------
def _validate_inputs_via_pipeline(
    primary_source: VectorizedPackedTileSource,
    union_source: VectorizedPackedTileSource,
    ds: LoadedOrder4Dataset,
    *,
    masks: Sequence[int],
    n_boot: int,
    expected_counts: Mapping[str, int] | None,
    expected_n_plants: int,
    require_real_defaults: bool,
) -> dict[str, Any]:
    """Call `pipe.validate_order4_inputs` on BOTH primary and full-union tile universes (Steer 177)."""
    prim_exp: dict[str, int] | None = None
    union_exp: dict[str, int] | None = None
    if expected_counts is not None:
        prim_exp = {
            k: int(v) for k, v in expected_counts.items()
            if k in ("primary", "bound_B_primary_ts", "concordant")
        } or None
        union_exp = {
            k: int(v) for k, v in expected_counts.items()
            if k in ("primary", "bound_B_primary_ts", "concordant", "left_only", "right_only")
        } or None

    prim_val = pipe.validate_order4_inputs(
        primary_source,
        ds.primary_events_on_primary_tiles,
        ds.left_only_on_primary_tiles,
        ds.right_only_on_primary_tiles,
        ds.concordant_events_on_primary_tiles,
        ds.primary_cv_info,
        ds.plant_names,
        mask_radii=masks,
        n_boot_spec=n_boot,
        expected_counts=prim_exp,
        dropped_unexplained=int(ds.loader_diagnostics["dropped_unexplained"]),
        expected_n_plants=expected_n_plants,
        expected_n_nuis=CANONICAL_NUIS_DIM,
        min_buffer_bp=pipe.BUFFER_BP,
        tile_chroms=primary_source.tile_chroms,
        pwm_pm15=ds.pwm_pm15,
        require_real_defaults=require_real_defaults,
    )

    union_blk_weights = np.bincount(
        ds.union_tile_block_idx[ds.endpoints_on_union["bound_B_primary_ts"].tile_idx],
        minlength=ds.union_uniq_blocks.size,
    )
    union_cv_info = pipe.build_buffered_block_folds(
        ds.union_uniq_blocks,
        ds.chrom_names,
        union_blk_weights,
        n_folds=pipe.N_CV_FOLDS,
        buffer_bp=pipe.BUFFER_BP,
    )
    union_val = pipe.validate_order4_inputs(
        union_source,
        ds.endpoints_on_union["bound_B_primary_ts"],
        ds.left_only_union,
        ds.right_only_union,
        ds.concordant_union,
        union_cv_info,
        ds.plant_names,
        mask_radii=masks,
        n_boot_spec=n_boot,
        expected_counts=union_exp,
        dropped_unexplained=int(ds.loader_diagnostics["dropped_unexplained"]),
        expected_n_plants=expected_n_plants,
        expected_n_nuis=CANONICAL_NUIS_DIM,
        min_buffer_bp=pipe.BUFFER_BP,
        tile_chroms=union_source.tile_chroms,
        pwm_pm15=ds.pwm_pm15,
        require_real_defaults=require_real_defaults,
    )
    return {"primary_tile_universe": prim_val, "union_tile_universe": union_val}


def _compute_verdict_via_pipeline(
    results_by_mask: Mapping[str, Any],
    secondary_results: Mapping[str, Any],
) -> dict[str, Any]:
    """Call `pipe.compute_order4_verdict` to produce the single deterministic final verdict (Steer 179)."""
    prim_key = f"pm{pipe.PRIMARY_MASK_RADIUS}"
    _require(prim_key in results_by_mask, f"Missing primary mask result {prim_key!r}", Order4InputError)
    sens_map = {k: v for k, v in results_by_mask.items() if k != prim_key}
    sec_gate_map = {ep_name: ep_payload["gate_results"] for ep_name, ep_payload in secondary_results.items()}
    v = pipe.compute_order4_verdict(
        results_by_mask[prim_key],
        sensitivity_mask_results=sens_map,
        secondary_endpoint_results=sec_gate_map,
        or_min=pipe.TARGET_MDE_OR,
    )
    return v.to_dict()


def execute_order4_run(
    *,
    synthetic_test_mode: bool = False,
    validate_only: bool = False,
    lock_path: Path | None = None,
    receipt_path: Path | None = None,
    checkpoint_dir: Path | None = None,
    evidence_dir: Path | None = None,
    out_json_path: Path | None = None,
    fig_stub_path: Path | None = None,
    cache_dir: Path | None = None,
    fasta_path: Path | None = None,
    opp_json_path: Path | None = None,
    w22_report_path: Path | None = None,
    masks: Sequence[int] | None = None,
    n_boot: int | None = None,
    seed: int | None = None,
    nuis_dim: int | None = None,
    expected_counts: Mapping[str, int] | None = None,
    expected_n_plants: int | None = None,
    chunk_tiles: int | None = None,
    code_overrides: Mapping[str, Path] | None = None,
    verbose: bool = True,
) -> dict[str, Any]:
    """Execute the complete tamper-proof, single-shot, checkpointed Order-4 pipeline.

    In REAL mode (`synthetic_test_mode=False`), ALL paths, masks, bootstrap count, seed,
    nuisance dimension, `expected_n_plants`, `chunk_tiles`, `evidence_dir`, and expected
    counts are HARD-LOCKED to canonical module constants and ANY caller override raises
    `Order4InputError` (Steer 199).

    Steer 198:
      - If `validate_only=True`, verifies the lock, loads & maps all inputs, runs
        `validate_order4_inputs(...)`, prints a validation summary, and exits with ZERO
        receipt created and ZERO outcomes computed.
      - Otherwise, atomically creates the `O_CREAT | O_EXCL` single-shot receipt strictly
        AFTER input loading & validation succeed and immediately BEFORE the first statistical fit.
      - Installs `SIGTERM`/`SIGINT` signal handlers so interruption writes `crash_log.json`
        cleanly before exiting.
    """
    t0 = time.monotonic()

    # VERY FIRST STATEMENT: enforce tol_guard DEV-only lock under python3 -O
    pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    if not synthetic_test_mode:
        # Real mode: FORBID every override of canonical locked parameters (Steer 199 includes expected_n_plants & chunk_tiles)!
        forbidden_overrides = {
            "lock_path": lock_path,
            "receipt_path": receipt_path,
            "checkpoint_dir": checkpoint_dir,
            "evidence_dir": evidence_dir,
            "out_json_path": out_json_path,
            "fig_stub_path": fig_stub_path,
            "cache_dir": cache_dir,
            "fasta_path": fasta_path,
            "opp_json_path": opp_json_path,
            "w22_report_path": w22_report_path,
            "masks": masks,
            "n_boot": n_boot,
            "seed": seed,
            "nuis_dim": nuis_dim,
            "expected_counts": expected_counts,
            "expected_n_plants": expected_n_plants,
            "chunk_tiles": chunk_tiles,
            "code_overrides": code_overrides,
        }
        bad = [k for k, v in forbidden_overrides.items() if v is not None]
        if bad:
            raise Order4InputError(
                f"Real DEV mode forbids overriding canonical locked parameters: {bad}. "
                f"Pass --synthetic-test-mode ONLY on synthetic test fixtures."
            )
        eff_lock = CANONICAL_LOCK_PATH
        eff_receipt = CANONICAL_RECEIPT_PATH
        eff_ckpt_dir = CANONICAL_CHECKPOINT_DIR
        eff_evidence_dir = CANONICAL_EVIDENCE_DIR
        eff_out_json = CANONICAL_OUT_JSON
        eff_fig_stub = CANONICAL_FIG_STUB_PATH
        eff_cache_dir = CANONICAL_CACHE_DIR
        eff_fasta = CANONICAL_W22_FNA
        eff_opp_json = CANONICAL_OPP_JSON
        eff_w22_report: Path | None = CANONICAL_W22_REPORT
        eff_masks = CANONICAL_MASKS
        eff_n_boot = CANONICAL_N_BOOT
        eff_seed = CANONICAL_SEED
        eff_nuis_dim = CANONICAL_NUIS_DIM
        eff_expected_counts: Mapping[str, int] | None = CANONICAL_REAL_EXPECTED_COUNTS
        eff_expected_n_plants = CANONICAL_N_PLANTS
        eff_chunk_tiles = CANONICAL_CHUNK_TILES
        eff_require_real_defaults = True
        mode_label = "real_dev"
    else:
        _require(
            lock_path is not None
            and receipt_path is not None
            and checkpoint_dir is not None
            and out_json_path is not None
            and cache_dir is not None
            and fasta_path is not None
            and opp_json_path is not None,
            "Synthetic test mode requires explicit isolated temporary paths.",
            Order4InputError,
        )
        eff_lock = Path(lock_path)
        eff_receipt = Path(receipt_path)
        eff_ckpt_dir = Path(checkpoint_dir)
        eff_out_json = Path(out_json_path)
        eff_evidence_dir = Path(evidence_dir) if evidence_dir is not None else (eff_out_json.parent / "evidence")
        eff_fig_stub = Path(fig_stub_path) if fig_stub_path is not None else eff_out_json.with_name("stipulation_s1_spec.json")
        eff_cache_dir = Path(cache_dir)
        eff_fasta = Path(fasta_path)
        eff_opp_json = Path(opp_json_path)
        eff_w22_report = Path(w22_report_path) if w22_report_path is not None else None
        eff_masks = tuple(int(m) for m in (CANONICAL_MASKS if masks is None else masks))
        eff_n_boot = int(CANONICAL_N_BOOT if n_boot is None else n_boot)
        eff_seed = int(CANONICAL_SEED if seed is None else seed)
        eff_nuis_dim = int(CANONICAL_NUIS_DIM if nuis_dim is None else nuis_dim)
        eff_expected_counts = expected_counts
        eff_expected_n_plants = int(CANONICAL_N_PLANTS if expected_n_plants is None else expected_n_plants)
        eff_chunk_tiles = int(CANONICAL_CHUNK_TILES if chunk_tiles is None else chunk_tiles)
        eff_require_real_defaults = False
        mode_label = "synthetic_test"

        # Strictly refuse any real paths inside synthetic test mode!
        _enforce_synthetic_path_isolation(
            [
                eff_lock, eff_receipt, eff_ckpt_dir, eff_evidence_dir, eff_out_json,
                eff_fig_stub, eff_cache_dir, eff_fasta, eff_opp_json, eff_w22_report,
            ]
        )

    _require(eff_nuis_dim == CANONICAL_NUIS_DIM, f"Order-4 requires {CANONICAL_NUIS_DIM} nuisance cols, got {eff_nuis_dim}", Order4InputError)
    _require(pipe.PRIMARY_MASK_RADIUS in eff_masks, f"Primary mask ±{pipe.PRIMARY_MASK_RADIUS} MUST be included in masks={eff_masks}", Order4InputError)

    runtime_env = {
        "python_version": platform.python_version(),
        "numpy_version": str(np.__version__),
        "scipy_version": str(scipy.__version__),
        "python_optimize_flag": int(sys.flags.optimize),
        "git_head": _git_head_sha(),
    }

    # Step 1: Verify tamper-proof lock (all 11 code modules + all input files + NumPy/SciPy versions)
    lock_info = verify_tamper_proof_lock(
        eff_lock,
        cache_dir=eff_cache_dir,
        fasta_path=eff_fasta,
        opp_json_path=eff_opp_json,
        w22_report_path=eff_w22_report,
        expected_masks=eff_masks,
        expected_n_boot=eff_n_boot,
        expected_seed=eff_seed,
        expected_nuis_dim=eff_nuis_dim,
        code_overrides=code_overrides,
    )

    # Refuse repeat run immediately BEFORE wasting time loading if a receipt already exists (when not --validate-only)
    if (not validate_only) and eff_receipt.exists():
        raise Order4RepeatRunError(
            f"SINGLE-SHOT ORDER-4 RECEIPT ALREADY EXISTS at {eff_receipt}. Repeat or crashed re-runs "
            f"are hard-refused. {CRASH_RULE_TEXT}"
        )

    # Step 2 (Steer 198): Load & validate ALL inputs BEFORE consuming the single-shot receipt!
    ds = load_order4_dataset(
        cache_dir=eff_cache_dir,
        fasta_path=eff_fasta,
        opp_json_path=eff_opp_json,
        w22_report_path=eff_w22_report,
        expected_counts=eff_expected_counts,
        expected_n_plants=eff_expected_n_plants,
        seed=eff_seed,
        verbose=verbose,
    )

    # Step 3: Build projectors & 20-col vectorized TileSources (primary + full union)
    grid, proj_info = pipe.build_order4_projectors(mask_radii=eff_masks)
    union_tile_chroms = [ds.chrom_names[int(ci)] for ci in ds.union_tile_chrom_idx.tolist()]
    primary_tile_chroms = [union_tile_chroms[int(i)] for i in ds.primary_tile_indices_in_union.tolist()]
    union_source = VectorizedPackedTileSource(
        ds.union_tile_seq_packed,
        ds.union_tile_e4_mask,
        ds.pwm_pm15,
        ds.union_tile_block_idx,
        proj_info,
        tile_imm31_mask=ds.union_tile_imm31_mask,
        d3mer_147_cache=ds.union_tile_d3mer_cache,
        include_outer_pm15_comp=True,
        tile_chroms=union_tile_chroms,
    )
    primary_source = VectorizedPackedTileSource(
        ds.union_tile_seq_packed[ds.primary_tile_indices_in_union],
        ds.union_tile_e4_mask[ds.primary_tile_indices_in_union],
        ds.pwm_pm15,
        ds.primary_tile_block_idx,
        proj_info,
        tile_imm31_mask=ds.union_tile_imm31_mask[ds.primary_tile_indices_in_union],
        d3mer_147_cache=ds.union_tile_d3mer_cache[ds.primary_tile_indices_in_union],
        include_outer_pm15_comp=True,
        tile_chroms=primary_tile_chroms,
    )

    # Step 4: Hard input validation (Steer 177) on primary inputs AND full-union border strata
    val_info = _validate_inputs_via_pipeline(
        primary_source,
        union_source,
        ds,
        masks=eff_masks,
        n_boot=eff_n_boot,
        expected_counts=eff_expected_counts,
        expected_n_plants=eff_expected_n_plants,
        require_real_defaults=eff_require_real_defaults,
    )
    _require(
        not (
            np.array_equal(ds.left_only_union.tile_idx, ds.right_only_union.tile_idx)
            and np.array_equal(ds.left_only_union.local_cand_idx, ds.right_only_union.local_cand_idx)
            and np.array_equal(ds.left_only_union.plant_idx, ds.right_only_union.plant_idx)
        ),
        "Full-union left_only and right_only border strata are identical arrays.",
        Order4InputError,
    )

    # Steer 198: --validate-only returns clean summary without creating receipt or computing any outcomes!
    if validate_only:
        val_summary = {
            "runner_version": RUNNER_VERSION,
            "status": "validated_only",
            "mode": mode_label,
            "real_10_3bp_phase_outcomes_computed": False,
            "receipt_created": False,
            "receipt_already_exists": eff_receipt.exists(),
            "elapsed_sec": round(time.monotonic() - t0, 3),
            "peak_rss_gb_decimal": _rss_gb_decimal(),
            "runtime_environment": runtime_env,
            "authorization": lock_info,
            "loader_diagnostics": ds.loader_diagnostics,
            "input_validation": val_info,
        }
        if verbose:
            print(json.dumps(val_summary, indent=2), flush=True)
        return val_summary

    # Step 5 (Steer 198): Install SIGTERM/SIGINT handlers BEFORE creating the atomic receipt
    # so there is ZERO race window where a started receipt exists without crash_log protection!
    eff_ckpt_dir.mkdir(parents=True, exist_ok=True)
    eff_evidence_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_hashes: dict[str, str] = {}
    evidence_hashes: dict[str, str] = {}
    evidence_archive_masks: dict[str, dict[str, Any]] = {}
    evidence_archive_endpoints: dict[str, dict[str, Any]] = {}
    evidence_archive_breakdowns: dict[str, dict[str, Any]] = {}

    prev_sigterm = signal.getsignal(signal.SIGTERM)
    prev_sigint = signal.getsignal(signal.SIGINT)

    def _signal_handler(signum: int, _frame: Any) -> None:
        sig_name = signal.Signals(signum).name
        raise Order4InterruptedError(f"Order-4 runner interrupted by {sig_name} ({signum})", signum=signum)

    signal.signal(signal.SIGTERM, _signal_handler)
    signal.signal(signal.SIGINT, _signal_handler)
    receipt_created = False

    try:
        # Atomically create single-shot "started" receipt IMMEDIATELY BEFORE the first statistical fit!
        started_receipt = create_atomic_started_receipt(
            eff_receipt,
            lock_info,
            checkpoint_dir=eff_ckpt_dir,
            out_json_path=eff_out_json,
            mode_label=mode_label,
            evidence_dir=eff_evidence_dir,
        )
        receipt_created = True

        # Step 6: Run primary endpoint bound_B_primary_ts across all masks with Steer-192 pre-gate `.npz` & checkpoints
        primary_results_by_mask: dict[str, Any] = {}
        border_breakdowns_pm10: dict[str, Any] | None = None
        n_union_blocks = int(ds.union_uniq_blocks.size)
        union_blk_ids = [str(b) for b in ds.union_uniq_blocks.tolist()]

        for mr in eff_masks:
            mr_i = int(mr)
            t_m0 = time.monotonic()
            cv_scores = pipe.fit_order4_cv_and_scores_batch(
                primary_source,
                [ds.primary_events_on_primary_tiles],
                ds.primary_cv_info,
                grid,
                mask_radius=mr_i,
                n_plants=len(ds.plant_names),
                l2_penalty=pipe.NUISANCE_L2_STABILIZER,
                warm_start=None,
                r_batch=1,
                chunk_tiles=eff_chunk_tiles,
                include_model3=True,
                exact_oof_f0=True,
                exact_oof_all_freqs=True,
            )
            sd_f0 = float(cv_scores["sd_within"][grid.f0_index])

            # Primary Col 5 Border-Recovery Gate runs on FULL UNION tile set (100% of single-border events!)
            border_res_union = pipe.evaluate_border_recovery_gate(
                union_source,
                ds.left_only_union,
                ds.right_only_union,
                ds.concordant_union,
                n_blocks=n_union_blocks,
                sd_within_f0=sd_f0,
                mask_radius=mr_i,
                f0_idx=int(grid.f0_index),
                alpha=pipe.ALPHA_TWO_SIDED,
                l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
                chunk_tiles=eff_chunk_tiles,
                return_evidence_arrays=True,
            )

            m_key = f"pm{mr_i}"
            gate_seed = eff_seed + mr_i * 100

            # Steer 192 [BLOCKING]: save full hashed `.npz` evidence archive BEFORE evaluating gates!
            ev_rec = _save_gate_evidence_npz(
                eff_evidence_dir,
                f"mask_{m_key}.npz",
                cv_scores,
                ds.primary_cv_info,
                grid,
                proj_info,
                ds.plant_names,
                border_gate_result=border_res_union,
                border_block_ids=union_blk_ids,
                alpha=pipe.ALPHA_TWO_SIDED,
                n_boot_spec=eff_n_boot,
                seed=gate_seed,
            )
            evidence_hashes[ev_rec["filename"]] = ev_rec["sha256"]
            evidence_archive_masks[m_key] = ev_rec

            gate_res = pipe.evaluate_order4_gates(
                cv_scores,
                ds.primary_cv_info,
                grid,
                proj_info,
                ds.plant_names,
                border_gate_results=border_res_union,
                alpha=pipe.ALPHA_TWO_SIDED,
                n_boot_spec=eff_n_boot,
                seed=gate_seed,
            )
            gate_res["border_gate_tile_universe"] = "full_union_all_3_strata_zero_drop"
            gate_res["evidence_npz_path"] = ev_rec["path"]
            gate_res["evidence_npz_sha256"] = ev_rec["sha256"]
            gate_res["elapsed_sec"] = round(time.monotonic() - t_m0, 3)

            primary_results_by_mask[m_key] = gate_res

            # Atomic per-mask checkpoint save (Steer 178)
            ckpt_mask_path = eff_ckpt_dir / f"mask_{m_key}.json"
            checkpoint_hashes[ckpt_mask_path.name] = _atomic_write_json(ckpt_mask_path, gate_res)

            # At primary mask ±10, also compute & checkpoint Steer 176/183/192 border breakdowns
            if mr_i == pipe.PRIMARY_MASK_RADIUS:
                border_breakdowns_pm10 = compute_border_stratum_breakdowns(
                    ds,
                    union_source,
                    primary_source,
                    sd_within_f0=sd_f0,
                    mask_radius=mr_i,
                    f0_idx=int(grid.f0_index),
                    chunk_tiles=eff_chunk_tiles,
                    evidence_dir=eff_evidence_dir,
                )
                for b_key, b_ev in border_breakdowns_pm10.get("evidence_files", {}).items():
                    evidence_hashes[b_ev["filename"]] = b_ev["sha256"]
                    evidence_archive_breakdowns[b_key] = b_ev
                ckpt_bd_path = eff_ckpt_dir / "border_breakdowns_pm10.json"
                checkpoint_hashes[ckpt_bd_path.name] = _atomic_write_json(ckpt_bd_path, border_breakdowns_pm10)

            if verbose:
                diag = gate_res["step_diagnostics"]
                print(
                    f"  [Mask ±{mr_i}] OR={diag['col1_mean_or_hat']} | corr_OR={diag.get('col5_or_corrected')} "
                    f"| |z|={diag['col1_median_abs_z_block']} | p={diag['col1_mean_p_block']} "
                    f"| {gate_res['elapsed_sec']}s | RSS={_rss_gb_decimal()} GB",
                    flush=True,
                )

        # Step 7: Run ALL mandatory secondary endpoints at primary ±10 with Steer-192 `.npz` & checkpoints (Steer 179)
        bs_flags = ds.border_flags_bitmask
        secondary_plan: tuple[tuple[str, np.ndarray | None], ...] = (
            ("thinned_10kb", None),
            ("bound_B_inv_m_coord", None),
            ("singleton_1p1t", (bs_flags & np.uint16(1)) != 0),
            ("bound_B_strict", (bs_flags & np.uint16(64)) == 0),
            ("bound_C_ts", (bs_flags & np.uint16(128)) != 0),
            ("bound_C_all", np.ones(bs_flags.size, dtype=bool)),
            ("clean_bound_B_ts", ((bs_flags & np.uint16(32)) == 0) & ((bs_flags & np.uint16(128)) != 0) & ((bs_flags & np.uint16(28)) == 0)),
        )
        secondary_results: dict[str, Any] = {}
        for ep_idx, (ep_name, bs_mask) in enumerate(secondary_plan):
            t_e0 = time.monotonic()
            ep_res = _run_secondary_endpoint(
                ds,
                ep_name,
                union_source,
                grid,
                proj_info,
                mask_radius=pipe.PRIMARY_MASK_RADIUS,
                n_boot_spec=eff_n_boot,
                chunk_tiles=eff_chunk_tiles,
                seed=eff_seed + 10_000 + ep_idx * 100,
                include_outer_pm15_comp=True,
                border_row_mask=bs_mask,
                evidence_dir=eff_evidence_dir,
            )
            ev_ep = ep_res.pop("evidence_record", None)
            if ev_ep is not None:
                evidence_hashes[ev_ep["filename"]] = ev_ep["sha256"]
                evidence_archive_endpoints[ep_name] = ev_ep
            ep_res["elapsed_sec"] = round(time.monotonic() - t_e0, 3)
            secondary_results[ep_name] = ep_res
            ckpt_ep_path = eff_ckpt_dir / f"endpoint_{ep_name}.json"
            checkpoint_hashes[ckpt_ep_path.name] = _atomic_write_json(ckpt_ep_path, ep_res)

        # Step 8: Deterministic final verdict (Steers 179, 194, 196, 197, 200)
        verdict_dict = _compute_verdict_via_pipeline(primary_results_by_mask, secondary_results)

        frozen_spec = dict(pipe.get_order4_frozen_spec())
        frozen_spec["order4_auth_lock_path"] = str(CANONICAL_LOCK_PATH)

        elapsed_total = round(time.monotonic() - t0, 3)
        final_payload: dict[str, Any] = {
            "runner_version": RUNNER_VERSION,
            "mode": mode_label,
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "elapsed_sec": elapsed_total,
            "peak_rss_gb_decimal": _rss_gb_decimal(),
            "runtime_environment": runtime_env,
            "authorization": lock_info,
            "input_validation": val_info,
            "loader_diagnostics": ds.loader_diagnostics,
            "frozen_spec": frozen_spec,
            "primary_mask": f"pm{pipe.PRIMARY_MASK_RADIUS}",
            "primary_results_by_mask": primary_results_by_mask,
            "border_breakdowns_pm10": border_breakdowns_pm10,
            "secondary_endpoints": secondary_results,
            "verdict": verdict_dict,
            "non_gating_conflicts": verdict_dict.get("non_gating_conflicts", []),
            "evidence_archive": {
                "evidence_dir": str(eff_evidence_dir.resolve()),
                "masks": evidence_archive_masks,
                "secondary_endpoints": evidence_archive_endpoints,
                "border_breakdowns_pm10": evidence_archive_breakdowns,
                "files_sha256": evidence_hashes,
            },
            "checkpoint_files_sha256": checkpoint_hashes,
            "crash_rule": CRASH_RULE_TEXT,
        }

        out_sha = _atomic_write_json(eff_out_json, final_payload)
        fig_stub_sha = write_stipulation_s1_figure_stub(eff_fig_stub, final_payload, eff_out_json)
        final_payload["output_json_sha256"] = out_sha
        final_payload["stipulation_s1_stub_path"] = str(eff_fig_stub.resolve())
        final_payload["stipulation_s1_stub_sha256"] = fig_stub_sha

        finalize_receipt(
            eff_receipt,
            started_receipt,
            final_verdict=str(verdict_dict.get("verdict", "UNKNOWN")),
            out_json_sha256=out_sha,
            checkpoint_hashes=checkpoint_hashes,
            elapsed_sec=elapsed_total,
            evidence_hashes=evidence_hashes,
        )
        return final_payload

    except BaseException as exc:
        # Leave the "started" receipt intact (NEVER delete on crash/SIGTERM!) and record crash_log.json
        if receipt_created:
            crash_payload = {
                "crashed_utc": datetime.now(timezone.utc).isoformat(),
                "exception_type": type(exc).__name__,
                "exception_message": str(exc),
                "interrupted_by_signal": getattr(exc, "signum", None),
                "traceback": traceback.format_exc(),
                "completed_checkpoints_before_crash": checkpoint_hashes,
                "completed_evidence_before_crash": evidence_hashes,
                "receipt_path": str(eff_receipt.resolve()),
                "crash_rule": CRASH_RULE_TEXT,
            }
            try:
                _atomic_write_json(eff_ckpt_dir / "crash_log.json", crash_payload)
            except Exception:
                pass
        raise
    finally:
        signal.signal(signal.SIGTERM, prev_sigterm)
        signal.signal(signal.SIGINT, prev_sigint)


def _parse_explicit_bool(val: str) -> bool:
    low = str(val).strip().lower()
    if low == "true":
        return True
    if low == "false":
        return False
    raise argparse.ArgumentTypeError(f"Expected explicit 'true' or 'false', got {val!r}")


def main(argv: Sequence[str] | None = None) -> int:
    """Strict CLI entrypoint: canonical real mode accepts ZERO parameter overrides."""
    pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    parser = argparse.ArgumentParser(
        description=(
            "Order-4 Real DEV Maize Mu Runner (Steers 176/178/179/183/192/198/199). "
            "Real mode uses hard-coded canonical lock/receipt/evidence/masks/n_boot/seed/nuis_dim "
            "and forbids CLI overrides. Supports --validate-only and --create-lock."
        )
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        default=False,
        help="Verify lock hashes, load & validate all inputs, print summary, and exit with ZERO receipt/outcomes (Steer 198).",
    )
    parser.add_argument(
        "--create-lock",
        action="store_true",
        default=False,
        help="Create tamper-proof execution lock JSON (requires explicit --signer, --allow-real-order4-execution, --pre-registration-pass; Steer 199).",
    )
    parser.add_argument("--signer", type=str, default=None, help="Explicit signer string for --create-lock (NO default).")
    parser.add_argument(
        "--allow-real-order4-execution",
        type=_parse_explicit_bool,
        default=None,
        help="Explicit 'true' or 'false' flag for --create-lock (NO default).",
    )
    parser.add_argument(
        "--pre-registration-pass",
        type=str,
        default=None,
        help="Explicit pre-registration clearance pass tag for --create-lock (NO default).",
    )
    parser.add_argument(
        "--lock-out",
        type=Path,
        default=None,
        help="Destination path for --create-lock (defaults to canonical splits/EXP_A_ORDER4_EXECUTION_LOCK.json).",
    )
    parser.add_argument(
        "--synthetic-test-mode",
        action="store_true",
        default=False,
        help="Run ONLY on isolated synthetic test fixtures (hard-refuses real paths).",
    )
    # All override options default to None so real mode detects & refuses ANY caller override (Steer 199)!
    parser.add_argument("--chunk-tiles", type=int, default=None)
    parser.add_argument("--expected-n-plants", type=int, default=None)
    parser.add_argument("--lock-path", type=Path, default=None)
    parser.add_argument("--receipt-path", type=Path, default=None)
    parser.add_argument("--checkpoint-dir", type=Path, default=None)
    parser.add_argument("--evidence-dir", type=Path, default=None)
    parser.add_argument("--out-json", type=Path, default=None)
    parser.add_argument("--fig-stub", type=Path, default=None)
    parser.add_argument("--cache-dir", type=Path, default=None)
    parser.add_argument("--fasta", type=Path, default=None)
    parser.add_argument("--opp-json", type=Path, default=None)
    parser.add_argument("--w22-report", type=Path, default=None)
    parser.add_argument("--masks", type=int, nargs="+", default=None)
    parser.add_argument("--n-boot", type=int, default=None)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--nuis-dim", type=int, default=None)

    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.create_lock:
        _require(
            args.signer is not None
            and args.allow_real_order4_execution is not None
            and args.pre_registration_pass is not None,
            "--create-lock requires explicit --signer, --allow-real-order4-execution {true,false}, and --pre-registration-pass.",
            Order4InputError,
        )
        dst_lock = CANONICAL_LOCK_PATH if args.lock_out is None else Path(args.lock_out)
        if dst_lock.exists():
            raise Order4InputError(f"Refusing to overwrite existing lock file at {dst_lock}")
        manifest = build_execution_lock_manifest(
            signer=str(args.signer),
            allow_real_order4_execution=bool(args.allow_real_order4_execution),
            pre_registration_pass=str(args.pre_registration_pass),
            cache_dir=CANONICAL_CACHE_DIR if args.cache_dir is None else Path(args.cache_dir),
            fasta_path=CANONICAL_W22_FNA if args.fasta is None else Path(args.fasta),
            opp_json_path=CANONICAL_OPP_JSON if args.opp_json is None else Path(args.opp_json),
            w22_report_path=CANONICAL_W22_REPORT if args.w22_report is None else Path(args.w22_report),
            masks=CANONICAL_MASKS if args.masks is None else tuple(int(m) for m in args.masks),
            n_boot=CANONICAL_N_BOOT if args.n_boot is None else int(args.n_boot),
            seed=CANONICAL_SEED if args.seed is None else int(args.seed),
            nuis_dim=CANONICAL_NUIS_DIM if args.nuis_dim is None else int(args.nuis_dim),
        )
        sha = _atomic_write_json(dst_lock, manifest)
        print(f"[Create-Lock] Wrote {dst_lock.resolve()} (SHA256={sha})", flush=True)
        return 0

    try:
        execute_order4_run(
            synthetic_test_mode=bool(args.synthetic_test_mode),
            validate_only=bool(args.validate_only),
            lock_path=args.lock_path,
            receipt_path=args.receipt_path,
            checkpoint_dir=args.checkpoint_dir,
            evidence_dir=args.evidence_dir,
            out_json_path=args.out_json,
            fig_stub_path=args.fig_stub,
            cache_dir=args.cache_dir,
            fasta_path=args.fasta,
            opp_json_path=args.opp_json,
            w22_report_path=args.w22_report,
            masks=args.masks,
            n_boot=args.n_boot,
            seed=args.seed,
            nuis_dim=args.nuis_dim,
            expected_n_plants=args.expected_n_plants,
            chunk_tiles=args.chunk_tiles,
            verbose=True,
        )
    except Order4InterruptedError as exc:
        return 128 + int(exc.signum)
    return 0


__all__ = [
    "RUNNER_VERSION",
    "CANONICAL_LOCK_PATH",
    "CANONICAL_RECEIPT_PATH",
    "CANONICAL_CHECKPOINT_DIR",
    "CANONICAL_EVIDENCE_DIR",
    "CANONICAL_OUT_JSON",
    "CANONICAL_FIG_STUB_PATH",
    "CANONICAL_MASKS",
    "CANONICAL_N_BOOT",
    "CANONICAL_SEED",
    "CANONICAL_NUIS_DIM",
    "CANONICAL_N_PLANTS",
    "CANONICAL_REAL_EXPECTED_COUNTS",
    "CANONICAL_CODE_FILES",
    "CODE_FILES_TO_HASH",
    "CRASH_RULE_TEXT",
    "Order4LockTamperError",
    "Order4RepeatRunError",
    "Order4InputError",
    "Order4InterruptedError",
    "VectorizedPackedTileSource",
    "LoadedOrder4Dataset",
    "compute_code_and_input_hashes",
    "build_execution_lock_manifest",
    "verify_tamper_proof_lock",
    "create_atomic_started_receipt",
    "finalize_receipt",
    "load_motif_pwm_from_opp_json",
    "load_order4_dataset",
    "compute_border_stratum_breakdowns",
    "write_stipulation_s1_figure_stub",
    "execute_order4_run",
    "main",
]

if __name__ == "__main__":
    raise SystemExit(main())
