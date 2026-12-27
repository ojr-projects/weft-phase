"""Stage-0 lock, split guard, and canonical coordinate-contract utilities for Tree-of-Life tracks.

Zero `assert` statements anywhere in this module so every guard remains active under `python -O`.
Implements the coordinate and jitter-transfer rules from `docs/tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md` §2 D.2 & §4.
"""
from __future__ import annotations

import cmath
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[2]
LEGACY_LOCK_PATH = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"
TOL_LOCK_PATH = Path(__file__).resolve().parent / "TOL_STAGE0_LOCK.json"
EXPECTED_CORDUROY_SO_RELPATH = "rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so"
EXPECTED_CORDUROY_SO_SHA256 = "68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1"

ALLOWED_MODES = frozenset({"STAGE0_METADATA_AND_DEV_ONLY"})
REQUIRED_EVENT_FIELDS = (
    "ref_sha256",
    "sample_id",
    "chrom",
    "start",
    "end",
    "strand",
    "anchor_half_bp",
    "local_seq_sha256",
    "paired_end_id",
    "ancestral_event_id",
    "family",
    "orig_block_id",
)
VALID_STRANDS = frozenset({"+", "-", "."})

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def sha256_file(path: Path) -> str:
    """Compute SHA256 hex digest of a file in streaming chunks."""
    if not path.is_file():
        raise FileNotFoundError(f"Expected file does not exist: {path}")
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp(seq: str) -> str:
    """Reverse complement DNA string preserving N/case."""
    return seq.translate(_RC_TABLE)[::-1]


def check_frozen_corduroy_so(repo_root: Path = REPO_ROOT) -> str:
    """Verify the frozen Corduroy Rust extension binary SHA256."""
    so_path = repo_root / EXPECTED_CORDUROY_SO_RELPATH
    actual = sha256_file(so_path)
    if actual != EXPECTED_CORDUROY_SO_SHA256:
        raise RuntimeError(
            f"Frozen Corduroy .so SHA256 mismatch at {so_path}: "
            f"expected {EXPECTED_CORDUROY_SO_SHA256}, got {actual}"
        )
    return actual


def enforce_tol_locks(
    legacy_lock_path: Path = LEGACY_LOCK_PATH,
    tol_lock_path: Path = TOL_LOCK_PATH,
    track: str | None = None,
) -> dict[str, Any]:
    """Enforce both legacy CORDUROY_DEV_LOCK.json and TOL_STAGE0_LOCK.json under `python -O`."""
    if not legacy_lock_path.is_file():
        raise RuntimeError(f"Missing legacy lock file: {legacy_lock_path}")
    legacy = json.loads(legacy_lock_path.read_text(encoding="utf-8"))
    if legacy.get("mode") != "DEV_ONLY":
        raise RuntimeError(f"Legacy lock mode must be 'DEV_ONLY', got {legacy.get('mode')!r}")
    if legacy.get("val_dev_sealed") is not True:
        raise RuntimeError(f"Legacy lock val_dev_sealed must be True, got {legacy.get('val_dev_sealed')!r}")
    if legacy.get("vault_final_sealed") is not True:
        raise RuntimeError(f"Legacy lock vault_final_sealed must be True, got {legacy.get('vault_final_sealed')!r}")

    if not tol_lock_path.is_file():
        raise RuntimeError(f"Missing TOL lock file: {tol_lock_path}")
    tol = json.loads(tol_lock_path.read_text(encoding="utf-8"))
    if tol.get("mode") not in ALLOWED_MODES:
        raise RuntimeError(f"TOL lock mode must be in {sorted(ALLOWED_MODES)}, got {tol.get('mode')!r}")
    tracks = tol.get("tracks")
    if not isinstance(tracks, dict) or not tracks:
        raise RuntimeError("TOL lock must define a non-empty 'tracks' mapping.")

    if track is not None:
        if track not in tracks:
            raise RuntimeError(f"Unknown TOL track {track!r}; known: {sorted(tracks)}")
        t_cfg = tracks[track]
        if t_cfg.get("val_dev_sealed") is not True:
            raise RuntimeError(f"Track {track!r} val_dev_sealed must be True, got {t_cfg.get('val_dev_sealed')!r}")
        if t_cfg.get("vault_final_sealed") is not True:
            raise RuntimeError(f"Track {track!r} vault_final_sealed must be True, got {t_cfg.get('vault_final_sealed')!r}")
    else:
        for t_name, t_cfg in tracks.items():
            if t_cfg.get("val_dev_sealed") is not True:
                raise RuntimeError(f"Track {t_name!r} val_dev_sealed must be True.")
            if t_cfg.get("vault_final_sealed") is not True:
                raise RuntimeError(f"Track {t_name!r} vault_final_sealed must be True.")

    return {"legacy": legacy, "tol": tol}


def guard_split_assignment(
    unit_id: str,
    allowed_dev_units: set[str] | frozenset[str],
    held_out_units: set[str] | frozenset[str],
) -> None:
    """First-line parser guard rejecting held-out or unregistered split units."""
    if not isinstance(unit_id, str) or not unit_id:
        raise ValueError(f"unit_id must be a non-empty string, got {unit_id!r}")
    if unit_id in held_out_units:
        raise RuntimeError(f"SEAL BREACH BLOCKED: unit {unit_id!r} belongs to a sealed held-out split.")
    if unit_id not in allowed_dev_units:
        raise RuntimeError(f"UNREGISTERED UNIT BLOCKED: unit {unit_id!r} is not in allowed_dev_units.")


def _is_sha256_hex(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val) == 64
        and all(ch in "0123456789abcdef" for ch in val)
    )


def validate_event_record(rec: Mapping[str, Any]) -> None:
    """Validate canonical Ledger §4 0-based half-open event record."""
    if not isinstance(rec, Mapping):
        raise ValueError(f"Event record must be a mapping, got {type(rec).__name__}")
    missing = [k for k in REQUIRED_EVENT_FIELDS if k not in rec]
    if missing:
        raise ValueError(f"Event record missing required fields: {missing}")

    if not _is_sha256_hex(rec["ref_sha256"]):
        raise ValueError(f"ref_sha256 must be 64-char lowercase hex, got {rec['ref_sha256']!r}")
    if not _is_sha256_hex(rec["local_seq_sha256"]):
        raise ValueError(f"local_seq_sha256 must be 64-char lowercase hex, got {rec['local_seq_sha256']!r}")

    for k in ("sample_id", "chrom", "paired_end_id", "ancestral_event_id", "family", "orig_block_id"):
        if not isinstance(rec[k], str) or not rec[k].strip():
            raise ValueError(f"Field {k!r} must be a non-empty string, got {rec[k]!r}")

    start = rec["start"]
    end = rec["end"]
    if isinstance(start, bool) or not isinstance(start, int) or start < 0:
        raise ValueError(f"start must be a non-negative int, got {start!r}")
    if isinstance(end, bool) or not isinstance(end, int) or end < start:
        raise ValueError(f"end must be an int >= start ({start}), got {end!r}")

    strand = rec["strand"]
    if strand not in VALID_STRANDS:
        raise ValueError(f"strand must be one of {sorted(VALID_STRANDS)}, got {strand!r}")

    ahb = rec["anchor_half_bp"]
    if isinstance(ahb, bool) or not isinstance(ahb, int) or ahb < 0:
        raise ValueError(f"anchor_half_bp must be a non-negative int, got {ahb!r}")


def reconstruct_virtual_empty_site(
    chrom_seq: str,
    s: int,
    e: int,
    d: int,
    require_exact_tsd: bool = True,
) -> dict[str, Any]:
    """Reconstruct pre-insertion host sequence per Ledger §2 D.2 verbatim.

    Given 0-based half-open TE/insert body `[s, e)` excluding both length-`d` TSDs:
      - left TSD  = `[s - d, s)`
      - right TSD = `[e, e + d)`
      - pre-insertion sequence = `C[:s] + C[e + d:]`
      - retained target spans `[s - d, s)` in pre-insertion coordinates
      - center = `s - d + (d - 1) / 2`  (exact `anchor_half_bp = 2 * (s - d) + (d - 1)`)

    Notice for odd `d` (e.g. maize Mu `d=9`), `anchor_half_bp` is even (integer base center).
    For even `d` (e.g. `TA` `d=2`, `hAT` `d=8`), `anchor_half_bp` is odd (exact half-integer center;
    left index is `anchor_half_bp // 2` matching Corduroy's `is_half=True` convention).
    """
    n = len(chrom_seq)
    if isinstance(d, bool) or not isinstance(d, int) or d < 0:
        raise ValueError(f"TSD length d must be a non-negative int, got {d!r}")
    if isinstance(s, bool) or not isinstance(s, int) or isinstance(e, bool) or not isinstance(e, int):
        raise ValueError("s and e must be integers.")
    if s < d:
        raise ValueError(f"Edge crop violation: s={s} < d={d}")
    if e < s:
        raise ValueError(f"Invalid interval: e={e} < s={s}")
    if e + d > n:
        raise ValueError(f"Edge crop violation: e+d={e + d} > len(chrom_seq)={n}")

    tsd_left = chrom_seq[s - d : s]
    tsd_right = chrom_seq[e : e + d]
    tsd_match = tsd_left.upper() == tsd_right.upper()
    if require_exact_tsd and not tsd_match:
        raise ValueError(f"TSD mismatch: left={tsd_left!r} != right={tsd_right!r} (s={s}, e={e}, d={d})")

    pre_seq = chrom_seq[:s] + chrom_seq[e + d :]
    target_start = s - d
    target_end = s
    anchor_half_bp = 2 * target_start + (d - 1)
    if anchor_half_bp < 0:
        # Happens only when s == 0 and d == 0 (empty target at chrom start)
        anchor_half_bp = 0
    return {
        "pre_seq": pre_seq,
        "target_start": target_start,
        "target_end": target_end,
        "tsd_left": tsd_left,
        "tsd_right": tsd_right,
        "tsd_match": tsd_match,
        "anchor_half_bp": anchor_half_bp,
        "is_half": (anchor_half_bp % 2 == 1),
        "left_index": anchor_half_bp // 2,
        "inserted_len": (e - s) + d,
    }


def phase_jitter_retention(
    offsets_bp: Sequence[float],
    weights: Sequence[float],
    freq: float = 1.0 / 10.3,
) -> dict[str, float]:
    """Compute Ledger §4 amplitude and power retention under discrete positional jitter.

    `amplitude_retention = |sum_k p_k * exp(2*pi*i*f*d_k)|`
    `power_retention = amplitude_retention ** 2`
    """
    if len(offsets_bp) == 0 or len(offsets_bp) != len(weights):
        raise ValueError("offsets_bp and weights must be non-empty and equal length.")
    total_w = float(sum(weights))
    if not math.isfinite(total_w) or total_w <= 0.0:
        raise ValueError(f"weights must sum to a positive finite number, got {total_w!r}")
    if any(w < 0.0 or not math.isfinite(w) for w in weights):
        raise ValueError("weights must be finite and non-negative.")

    acc = 0.0 + 0.0j
    for d_k, w_k in zip(offsets_bp, weights):
        p_k = float(w_k) / total_w
        acc += p_k * cmath.exp(2j * math.pi * float(freq) * float(d_k))

    amp = abs(acc)
    return {
        "amplitude_retention": amp,
        "power_retention": amp * amp,
        "phase_shift_rad": cmath.phase(acc),
        "phase_shift_deg": math.degrees(cmath.phase(acc)),
    }
