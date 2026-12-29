"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Blind Outer-Band Composition Check
Beyond ±15 bp (Pass 41 Ruling B / Steer 195).

Enforces O.J.R.'s Pass 41 Ruling B Steps 1–5:
  1. Commit-before-run gate (`--confirm-committed-sha` matching clean `git HEAD`).
  2. DEV-only primary data (`chr10,7,4,1` via `tol_guard`; `VAL_DEV`/`VAULT_FINAL` sealed).
  3. Hard anti-leakage contract: fits ONLY the frozen 20-col nuisance model (zero harmonics)
     and emits ONLY the 4 whole-period pooled differences (`obs - pred_20col`) with 100-kb
     block-bootstrap 95% CIs (`n_boot=2000`): `mean_gc_pm16_25`, `mean_ww_ss_pm16_25`,
     `mean_gc_pm26_35`, `mean_ww_ss_pm26_35`.
  4. Pre-set synthetic decision margins (`--mode calibrate-margins`, `real_dev_events_read=False`).
  5. Single-shot atomic execution receipt (`O_CREAT | O_EXCL`) refusing repeat runs.
ZERO AST `assert` statements (`python3 -O` enforced).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import gc
import gzip
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import tempfile
import time
from typing import Any, Iterator, Mapping, Sequence

if "calibrate-margins" in sys.argv:
    for _ek in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[_ek] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
for _p in (str(REPO_ROOT), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import tol_guard as tg
from investigations.tree_of_life import exp_a_order4_pipeline as pipe

SCHEMA_VERSION = "TOL_EXP_A_BLIND_OUTER_BAND_CHECK_v1"
MARGIN_SCHEMA_VERSION = "TOL_EXP_A_OUTER_BAND_MARGINS_v1"
BAND_FEATURE_NAMES: tuple[str, ...] = ("mean_gc_pm16_25", "mean_ww_ss_pm16_25", "mean_gc_pm26_35", "mean_ww_ss_pm26_35")
CANONICAL_MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CANONICAL_CACHE_DIR = CANONICAL_MAIZE_DIR / "dev_opportunity_v2"
CANONICAL_W22_FNA = CANONICAL_MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
CANONICAL_W22_REPORT = CANONICAL_MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
CANONICAL_OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"
CANONICAL_MARGINS_JSON = REPO_ROOT / "results" / "tol_exp_a_outer_band_margins.json"
CANONICAL_MARGINS_MD = REPO_ROOT / "docs" / "tol_exp_a_outer_band_margin_spec.md"
CANONICAL_REAL_OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_outer_band_real_dev.json"
CANONICAL_REAL_RECEIPT_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_outer_band_receipt.json"
PREP_COMMIT_PATHS: tuple[str, ...] = (
    "investigations/tree_of_life/exp_a_blind_outer_band_check.py",
    "tests/test_exp_a_blind_outer_band_check.py",
    "results/tol_exp_a_outer_band_margins.json",
    "docs/tol_exp_a_outer_band_margin_spec.md",
)
DEV_CHROMS_ORDER, DEV_CHROMS, SEALED_CHROMS = pipe.DEV_CHROMS_ORDER, pipe.DEV_CHROMS, pipe.SEALED_CHROMS
CANONICAL_NUIS_DIM, CANONICAL_N_BOOT, CANONICAL_BOOT_SEED, CANONICAL_CHUNK_TILES = 20, 2000, 20261229, 300
CANONICAL_EXPECTED_PRIMARY_EVENTS, CANONICAL_EXPECTED_PRIMARY_TILES = 150_529, 44_311
EXPECTED_EVENT_COLUMNS: tuple[str, ...] = (
    "chrom_idx", "center_0based", "tile_500_id", "plant_idx", "bio_idx_or_neg1", "n_plants_any",
    "n_plants_conc", "n_tissues_in_plant_any", "flags_bitmask", "elig_bitmask", "left_reads", "right_reads",
)
_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _c, _v in ((65, 0), (67, 1), (71, 2), (84, 3), (97, 8), (99, 9), (103, 10), (116, 11), (110, 12), (78, 4)):
    _PACKED_LUT[_c] = _v
ALLOWED_TOP_KEYS: frozenset[str] = frozenset({
    "schema_version", "mode", "generated_utc", "script_path", "script_sha256", "git_head",
    "margins_file_sha256", "real_dev_events_read", "dev_chroms", "val_dev_sealed", "vault_final_sealed",
    "phase_blind_nuisance_only", "pooled_whole_period_only", "symmetric_bands_only", "nuisance_dim",
    "n_events", "n_tiles", "n_blocks_100kb", "n_boot", "seed", "nuisance_fit_diagnostics", "bands", "decision",
})
ALLOWED_BAND_SUBKEYS: frozenset[str] = frozenset({"obs_minus_pred", "ci95_low", "ci95_high", "se_block_boot", "margin_abs", "within_margin"})
FORBIDDEN_KEY_TOKENS: tuple[str, ...] = (
    "offset", "off_", "left", "right", "10_3", "10.3", "harmonic", "spectral", "beta_f0", "z_f0",
    "or_hat", "pm16_20", "pm21_25", "pm26_30", "pm31_35", "theta", "per_site", "per_tile", "raw_obs", "raw_pred",
)
DEFAULT_CALIBRATION_GRID: tuple[tuple[str, float], ...] = (
    ("gc_to25", 0.40), ("gc_to25", 0.52), ("gc_to35", 0.15), ("gc_to35", 0.27),
    ("ww_to25", 0.015), ("ww_to25", 0.030), ("ww_to35", 0.020), ("ww_to35", 0.045),
)
_CAL_CTX: dict[str, Any] = {}


class OuterBandRepeatRunError(RuntimeError):
    """Single-shot real-DEV receipt already exists."""
class OuterBandCommitGateError(RuntimeError):
    """Real run invoked without clean committed HEAD matching --confirm-committed-sha."""
class OuterBandInputError(ValueError):
    """Invalid input schema, DEV-only violation, drop violation, or path isolation error."""
class AntiLeakageViolationError(RuntimeError):
    """Forbidden or non-allowlisted key detected in output payload."""


def _require(cond: bool, msg: str, exc_type: type[Exception] = RuntimeError) -> None:
    if not cond:
        raise exc_type(msg)


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tp = Path(tmp)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(payload, indent=2, sort_keys=False) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(str(tp), str(path))
    except Exception:
        tp.unlink(missing_ok=True)
        raise
    return tg.sha256_file(path)


def _git_head_sha(repo_root: Path = REPO_ROOT) -> str:
    try:
        return subprocess.check_output(["git", "-C", str(repo_root), "rev-parse", "HEAD"], stderr=subprocess.DEVNULL, text=True, timeout=5).strip() or "unknown"
    except Exception:
        return "unknown"


def verify_committed_clean_head(expected_sha: str, repo_root: Path = REPO_ROOT) -> str:
    """Ruling B Step 1: verify script, tests, and pre-set margins are committed on clean HEAD."""
    _require(isinstance(expected_sha, str) and len(expected_sha.strip()) >= 7, "Ruling B Step 1 requires --confirm-committed-sha <sha>.", OuterBandCommitGateError)
    head, exp = _git_head_sha(repo_root), expected_sha.strip()
    _require(head != "unknown" and (head == exp or head.startswith(exp)), f"HEAD={head} does not match --confirm-committed-sha={exp}.", OuterBandCommitGateError)
    st = subprocess.check_output(["git", "-C", str(repo_root), "status", "--porcelain", "--", *PREP_COMMIT_PATHS], stderr=subprocess.DEVNULL, text=True, timeout=5).strip()
    _require(st == "", f"Uncommitted changes in Ruling-B prep files:\n{st}", OuterBandCommitGateError)
    return head


def _enforce_synthetic_path_isolation(paths: Sequence[Path | None]) -> None:
    forb = (CANONICAL_MAIZE_DIR.resolve(), CANONICAL_CACHE_DIR.resolve(), CANONICAL_OPP_JSON.resolve(), CANONICAL_REAL_OUT_JSON.resolve(), CANONICAL_REAL_RECEIPT_JSON.resolve())
    for raw_p in paths:
        if raw_p is None:
            continue
        p = Path(raw_p).resolve()
        _require("dev_opportunity_v2" not in p.parts and not str(p).startswith(str(CANONICAL_MAIZE_DIR)), f"Synthetic mode refuses real data path: {p}", OuterBandInputError)
        for fb in forb:
            _require(p != fb and fb not in p.parents, f"Synthetic mode refuses real production path: {p}", OuterBandInputError)


def validate_anti_leakage_payload(payload: Mapping[str, Any]) -> None:
    """Verify payload emits ONLY the 4 pooled band differences and ZERO forbidden keys."""
    _require(isinstance(payload, Mapping) and not (set(payload.keys()) - ALLOWED_TOP_KEYS), "Forbidden top-level keys in blind payload.", AntiLeakageViolationError)
    for flag in ("phase_blind_nuisance_only", "pooled_whole_period_only", "symmetric_bands_only", "val_dev_sealed", "vault_final_sealed"):
        _require(payload.get(flag) is True, f"{flag} must be True", AntiLeakageViolationError)
    bands = payload.get("bands")
    _require(isinstance(bands, Mapping) and set(bands.keys()) == set(BAND_FEATURE_NAMES), f"bands must equal {BAND_FEATURE_NAMES}", AntiLeakageViolationError)
    for bn in BAND_FEATURE_NAMES:
        ent = bands[bn]
        _require(isinstance(ent, Mapping) and set(ent.keys()) == ALLOWED_BAND_SUBKEYS and isinstance(ent["within_margin"], bool), f"Invalid subkeys in {bn}", AntiLeakageViolationError)
        for nk in ("obs_minus_pred", "ci95_low", "ci95_high", "se_block_boot", "margin_abs"):
            _require(isinstance(ent[nk], (int, float)) and math.isfinite(float(ent[nk])), f"Non-finite {bn}.{nk}", AntiLeakageViolationError)

    def _scan(obj: Any, pfx: str) -> None:
        if isinstance(obj, Mapping):
            for k, v in obj.items():
                kl = str(k).lower()
                for tok in FORBIDDEN_KEY_TOKENS:
                    _require(tok not in kl, f"Forbidden token {tok!r} in key {pfx}.{k}", AntiLeakageViolationError)
                _scan(v, f"{pfx}.{k}" if pfx else str(k))
        elif isinstance(obj, (list, tuple)):
            for i, it in enumerate(obj):
                _scan(it, f"{pfx}[{i}]")
    _scan(payload, "")


def compute_pooled_4band_features(segs: np.ndarray, lt_idx: np.ndarray, cand_pos: np.ndarray) -> np.ndarray:
    """Compute ONLY the 4 whole-period pooled symmetric outer-band features (20 bases / 18 steps each)."""
    code = segs & np.uint8(7)
    is_gc = ((code == 1) | (code == 2)).astype(np.float64)
    is_w, is_s = (code == 0) | (code == 3), (code == 1) | (code == 2)
    step_ww = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float64)
    cs_gc = np.zeros((segs.shape[0], pipe.SEG_LEN + 1), dtype=np.float64)
    np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
    cs_ww = np.zeros((segs.shape[0], pipe.SEG_LEN), dtype=np.float64)
    np.cumsum(step_ww, axis=1, out=cs_ww[:, 1:])
    c = pipe.HALF_L + cand_pos
    out = np.empty((cand_pos.size, 4), dtype=np.float64)
    out[:, 0] = ((cs_gc[lt_idx, c - 15] - cs_gc[lt_idx, c - 25]) + (cs_gc[lt_idx, c + 26] - cs_gc[lt_idx, c + 16])) / 20.0
    out[:, 1] = ((cs_ww[lt_idx, c - 16] - cs_ww[lt_idx, c - 25]) + (cs_ww[lt_idx, c + 25] - cs_ww[lt_idx, c + 16])) / 18.0
    out[:, 2] = ((cs_gc[lt_idx, c - 25] - cs_gc[lt_idx, c - 35]) + (cs_gc[lt_idx, c + 36] - cs_gc[lt_idx, c + 26])) / 20.0
    out[:, 3] = ((cs_ww[lt_idx, c - 26] - cs_ww[lt_idx, c - 35]) + (cs_ww[lt_idx, c + 35] - cs_ww[lt_idx, c + 26])) / 18.0
    return out


class NuisanceOnlyTileSource:
    """Frozen 20-column-only streaming tile source with ZERO harmonic/projector capability."""

    def __init__(self, tile_seq_packed: np.ndarray, tile_e4_mask: np.ndarray, pwm_pm15: np.ndarray, tile_block_idx: Sequence[int] | np.ndarray, *, tile_imm31_mask: np.ndarray | None = None, d3mer_147_cache: np.ndarray | None = None) -> None:
        self.tile_seq_packed = np.asarray(tile_seq_packed, dtype=np.uint8)
        self.tile_e4_mask = np.asarray(tile_e4_mask, dtype=bool)
        self.n_tiles = int(self.tile_seq_packed.shape[0])
        _require(self.tile_seq_packed.shape == (self.n_tiles, pipe.SEG_LEN) and self.tile_e4_mask.shape == (self.n_tiles, pipe.TILE_BP), "Tile shape mismatch", ValueError)
        self.tile_block_idx = np.asarray(tile_block_idx, dtype=np.int64)
        _require(self.tile_block_idx.shape == (self.n_tiles,), "tile_block_idx shape mismatch", ValueError)
        self.pwm_pm15 = pipe._normalize_pwm_pm15(pwm_pm15)
        self.tile_imm31_mask = None if tile_imm31_mask is None else np.asarray(tile_imm31_mask, dtype=bool)
        self.d3mer_147_cache = None if d3mer_147_cache is None else np.asarray(d3mer_147_cache, dtype=np.uint8)
        self.tile_sizes = np.sum(self.tile_e4_mask, axis=1, dtype=np.int64)
        self.n_nuis = CANONICAL_NUIS_DIM

    def iter_chunks(self, *, chunk_tiles: int = CANONICAL_CHUNK_TILES, active_tile_mask: np.ndarray | None = None) -> Iterator[pipe.TileChunk]:
        sel = np.flatnonzero((self.tile_sizes > 0) if active_tile_mask is None else (np.asarray(active_tile_mask, dtype=bool) & (self.tile_sizes > 0)))
        step, pwm = max(1, int(chunk_tiles)), self.pwm_pm15
        for i0 in range(0, sel.size, step):
            tids = sel[i0 : i0 + step]
            segs, e4_c = self.tile_seq_packed[tids], self.tile_e4_mask[tids]
            lt, cp = np.nonzero(e4_c)
            sizes = np.sum(e4_c, axis=1, dtype=np.int64)
            starts = np.zeros(tids.size, dtype=np.int64)
            if tids.size > 1:
                np.cumsum(sizes[:-1], out=starts[1:])
            if lt.size == 0:
                yield pipe.TileChunk(tids, sizes, starts, lt, np.zeros((0, CANONICAL_NUIS_DIM), dtype=np.float64), None, None, cp)
                continue
            code, soft = segs & np.uint8(7), ((segs >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
            is_gc, ps = ((code == 1) | (code == 2)).astype(np.float64), pipe.HALF_L + cp
            X = np.empty((lt.size, CANONICAL_NUIS_DIM), dtype=np.float64)
            X[:, 0] = pwm[15, code[lt, ps]]
            for d in range(1, 11):
                X[:, d] = pwm[15 - d, code[lt, ps - d]] + pwm[15 + d, code[lt, ps + d]]
            cs_gc = np.zeros((tids.size, pipe.SEG_LEN + 1), dtype=np.float64)
            np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
            gc_c = (cs_gc[lt, cp + pipe.WIN_L] - cs_gc[lt, cp]) / float(pipe.WIN_L) - 0.50
            X[:, 11], X[:, 12], X[:, 13] = gc_c, gc_c * gc_c, gc_c * gc_c * gc_c
            d3_arr = self.d3mer_147_cache[tids] if self.d3mer_147_cache is not None else np.vstack([pipe.distinct_3mers_in_147bp_fast(code[i]) for i in range(tids.size)])
            X[:, 14] = d3_arr[lt, cp].astype(np.float64) / 64.0
            cs_sf = np.zeros((tids.size, pipe.SEG_LEN + 1), dtype=np.float64)
            np.cumsum(soft, axis=1, out=cs_sf[:, 1:])
            X[:, 15] = (cs_sf[lt, cp + pipe.WIN_L] - cs_sf[lt, cp]) / float(pipe.WIN_L)
            X[:, 16] = self.tile_imm31_mask[tids][lt, cp].astype(np.float64) if self.tile_imm31_mask is not None else 1.0
            X[:, 17] = np.abs((cs_gc[lt, cp + 69] - cs_gc[lt, cp + 19]) - (cs_gc[lt, cp + 128] - cs_gc[lt, cp + 78])) / 50.0
            is_w, is_s = (code == 0) | (code == 3), (code == 1) | (code == 2)
            step_ww = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float64)
            X[:, 18] = ((cs_gc[lt, cp + pipe.HALF_L - 10] - cs_gc[lt, cp + pipe.HALF_L - 15]) + (cs_gc[lt, cp + pipe.HALF_L + 16] - cs_gc[lt, cp + pipe.HALF_L + 11])) / 10.0 - 0.50
            cs_ww = np.zeros((tids.size, pipe.SEG_LEN), dtype=np.float64)
            np.cumsum(step_ww, axis=1, out=cs_ww[:, 1:])
            X[:, 19] = ((cs_ww[lt, cp + pipe.HALF_L - 11] - cs_ww[lt, cp + pipe.HALF_L - 15]) + (cs_ww[lt, cp + pipe.HALF_L + 15] - cs_ww[lt, cp + pipe.HALF_L + 11])) / 8.0
            yield pipe.TileChunk(tids, sizes, starts, lt, X, None, None, cp)


def evaluate_blind_outer_bands(
    tile_source: NuisanceOnlyTileSource, events: pipe.SparseDrawEvents, margins: Mapping[str, float],
    *, mode: str, real_dev_events_read: bool, margins_file_sha256: str = "synthetic_in_memory",
    n_boot: int = CANONICAL_N_BOOT, seed: int = CANONICAL_BOOT_SEED, chunk_tiles: int = CANONICAL_CHUNK_TILES,
) -> dict[str, Any]:
    """Fit frozen 20-col nuisance MLE (zero harmonics) and compute ONLY the 4 pooled
    outer-band `obs - pred` differences with 100-kb influence-adjusted block-bootstrap 95% CIs."""
    _require(set(margins.keys()) >= set(BAND_FEATURE_NAMES) and int(n_boot) >= 100, "Invalid margins or n_boot", ValueError)
    m_vec = np.array([float(margins[k]) for k in BAND_FEATURE_NAMES], dtype=np.float64)
    _require(bool(np.all(np.isfinite(m_vec) & (m_vec > 0.0))), "Margins must be finite > 0", ValueError)
    ev_t, ev_c, ev_w = np.asarray(events.tile_idx, dtype=np.int64), np.asarray(events.local_cand_idx, dtype=np.int64), np.asarray(events.weight, dtype=np.float64)
    _require(ev_t.size > 0 and int(np.min(ev_t)) >= 0 and int(np.max(ev_t)) < tile_source.n_tiles, "Invalid event tile indices", OuterBandInputError)
    tile_blk = tile_source.tile_block_idx
    n_blocks = int(np.max(tile_blk)) + 1
    order = np.argsort(ev_t, kind="mergesort")
    ev_t_s, ev_c_s, ev_w_s = ev_t[order], ev_c[order], ev_w[order]
    t_st = np.searchsorted(ev_t_s, np.arange(tile_source.n_tiles, dtype=np.int64), side="left")
    t_en = np.searchsorted(ev_t_s, np.arange(tile_source.n_tiles, dtype=np.int64), side="right")
    K_tile = np.bincount(ev_t_s, weights=ev_w_s, minlength=tile_source.n_tiles).astype(np.float64)
    act_tiles = K_tile > 0.0

    S_X = np.zeros(CANONICAL_NUIS_DIM, dtype=np.float64)
    for ch in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=act_tiles):
        for li, t in enumerate(ch.tile_indices.tolist()):
            a, b = int(t_st[t]), int(t_en[t])
            if a < b:
                S_X += ev_w_s[a:b] @ ch.X_chunk[int(ch.tile_starts[li]) + ev_c_s[a:b]]

    fit = pipe.fit_order4_null_batch(tile_source, S_X[None, :], K_tile[None, :], l2_penalty=pipe.NUISANCE_L2_STABILIZER, active_tile_mask=act_tiles, r_batch=1, chunk_tiles=chunk_tiles, grad_tol=1e-9)
    _require(bool(fit.converged[0]), f"20-col nuisance MLE did not converge (grad={fit.grad_max[0]})")
    th = fit.theta[0].copy()

    D_blk, K_blk = np.zeros((n_blocks, 4), dtype=np.float64), np.zeros(n_blocks, dtype=np.float64)
    U_blk, I_fx = np.zeros((n_blocks, CANONICAL_NUIS_DIM), dtype=np.float64), np.zeros((4, CANONICAL_NUIS_DIM), dtype=np.float64)
    for ch in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=act_tiles):
        tids, starts, c2t, X_c = ch.tile_indices, ch.tile_starts, ch.cand_to_local_tile, ch.X_chunk
        F4 = compute_pooled_4band_features(tile_source.tile_seq_packed[tids], c2t, ch.cand_local_pos)
        eta = X_c @ th
        ex = np.exp(eta - np.maximum.reduceat(eta, starts)[c2t])
        p_hat = ex / np.add.reduceat(ex, starts)[c2t]
        mu_f4, mu_x = np.add.reduceat(p_hat[:, None] * F4, starts, axis=0), np.add.reduceat(p_hat[:, None] * X_c, starts, axis=0)
        I_fx += ((F4 - mu_f4[c2t]) * (p_hat * K_tile[tids][c2t])[:, None]).T @ (X_c - mu_x[c2t])
        for li, t in enumerate(tids.tolist()):
            a, b = int(t_st[t]), int(t_en[t])
            if a < b:
                blk, wt = int(tile_blk[t]), ev_w_s[a:b]
                kt, rows = float(np.sum(wt)), int(starts[li]) + ev_c_s[a:b]
                D_blk[blk] += (wt @ F4[rows]) - kt * mu_f4[li]
                U_blk[blk] += (wt @ X_c[rows]) - kt * mu_x[li]
                K_blk[blk] += kt

    act_b = K_blk > 0.0
    n_act = int(np.sum(act_b))
    _require(n_act >= 2, f"Need >= 2 active 100-kb blocks, got {n_act}", OuterBandInputError)
    K_a, D_a, U_a = K_blk[act_b], D_blk[act_b], U_blk[act_b]
    tot_w = float(np.sum(K_a))
    delta_hat = np.sum(D_a, axis=0) / tot_w
    A_fx = I_fx @ pipe._pinv_sym(fit.fisher_xx[0] + np.eye(CANONICAL_NUIS_DIM, dtype=np.float64) * pipe.NUISANCE_L2_STABILIZER)
    D_adj = D_a - ((U_a - (K_a / tot_w)[:, None] * np.sum(U_a, axis=0, keepdims=True)) @ A_fx.T)

    rng, boot = np.random.default_rng(int(seed)), np.empty((int(n_boot), 4), dtype=np.float64)
    for i0 in range(0, int(n_boot), 250):
        bs = min(250, int(n_boot) - i0)
        idx = rng.integers(0, n_act, size=(bs, n_act))
        boot[i0 : i0 + bs] = np.sum(D_adj[idx], axis=1) / np.maximum(np.sum(K_a[idx], axis=1)[:, None], 1e-12)
    ci_lo, ci_hi, se_b = np.quantile(boot, 0.025, axis=0), np.quantile(boot, 0.975, axis=0), np.std(boot, axis=0, ddof=1)

    bands_out: dict[str, dict[str, Any]] = {}
    all_ok = True
    for i, bn in enumerate(BAND_FEATURE_NAMES):
        ma, lo_v, hi_v = float(m_vec[i]), float(ci_lo[i]), float(ci_hi[i])
        ok = bool((lo_v >= -ma) and (hi_v <= ma))
        all_ok = all_ok and ok
        bands_out[bn] = {"obs_minus_pred": round(float(delta_hat[i]), 7), "ci95_low": round(lo_v, 7), "ci95_high": round(hi_v, 7), "se_block_boot": round(float(se_b[i]), 7), "margin_abs": round(ma, 7), "within_margin": ok}
    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "mode": str(mode), "generated_utc": datetime.now(timezone.utc).isoformat(),
        "script_path": "investigations/tree_of_life/exp_a_blind_outer_band_check.py", "script_sha256": tg.sha256_file(Path(__file__).resolve()),
        "git_head": _git_head_sha(), "margins_file_sha256": str(margins_file_sha256), "real_dev_events_read": bool(real_dev_events_read),
        "dev_chroms": list(DEV_CHROMS_ORDER), "val_dev_sealed": True, "vault_final_sealed": True,
        "phase_blind_nuisance_only": True, "pooled_whole_period_only": True, "symmetric_bands_only": True,
        "nuisance_dim": CANONICAL_NUIS_DIM, "n_events": int(ev_t.size), "n_tiles": int(np.sum(act_tiles)),
        "n_blocks_100kb": n_act, "n_boot": int(n_boot), "seed": int(seed),
        "nuisance_fit_diagnostics": {"converged": bool(fit.converged[0]), "n_iter": int(fit.n_iter[0]), "grad_max": float(fit.grad_max[0])},
        "bands": bands_out, "decision": "KEEP_20COL" if all_ok else "ADD_OUTER_BAND_COLS",
    }
    validate_anti_leakage_payload(payload)
    return payload


def _load_pwm_and_check_hashes(opp_json: Path, cache_dir: Path, verify_6_hashes: bool) -> np.ndarray:
    _require(Path(opp_json).is_file(), f"Missing opportunity JSON: {opp_json}", OuterBandInputError)
    opp = json.loads(Path(opp_json).read_text(encoding="utf-8"))
    _require(opp.get("real_10_3bp_phase_outcomes_computed") is False, "Opportunity JSON must be blind.", OuterBandInputError)
    cc = opp["common_contract_opportunity_and_motif"]
    if verify_6_hashes:
        cm = cc["dev_opportunity_v2_cache"]
        fmeta = dict(cm["files"])
        if "border_strata_file" in cm:
            fmeta[str(cm["border_strata_file"]["filename"])] = cm["border_strata_file"]
        for fn, info in sorted(fmeta.items()):
            fp = Path(cache_dir) / fn
            _require(fp.is_file() and tg.sha256_file(fp) == str(info["sha256"]), f"Cache SHA256 mismatch: {fp}", OuterBandInputError)
    mp_d = cc["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
    bg = np.asarray(mp_d["tile_bg_acgt"], dtype=np.float64)
    bg /= float(np.sum(bg))
    pwm = np.zeros((31, 4), dtype=np.float64)
    for rec in mp_d["per_offset_pm15"]:
        pr = np.clip(np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64), 1e-6, 1.0)
        pwm[int(rec["offset_bp"]) + 15] = np.log((pr / float(np.sum(pr))) / np.clip(bg, 1e-6, 1.0))
    return 0.5 * (pwm + pwm[::-1, ::-1])


def load_dev_primary_only_dataset(
    *, cache_dir: Path, fasta_path: Path, opp_json_path: Path, w22_report_path: Path | None,
    verify_6_hashes: bool, expected_n_events: int | None, expected_n_tiles: int | None,
) -> tuple[NuisanceOnlyTileSource, pipe.SparseDrawEvents]:
    """Load ONLY DEV (`chr10,7,4,1`) `bound_B_primary_ts` events and their active E4_gw tiles."""
    pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)
    pwm = _load_pwm_and_check_hashes(opp_json_path, cache_dir, verify_6_hashes)
    ev_path = Path(cache_dir) / "dev_events_common_contract.npz"
    _require(ev_path.is_file(), f"Missing events file: {ev_path}", OuterBandInputError)
    with np.load(ev_path, allow_pickle=False) as d:
        ev_chroms = tuple(str(x) for x in d["chrom_names"].tolist())
        for ch in ev_chroms:
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        _require(set(ev_chroms) == set(DEV_CHROMS_ORDER) and tuple(str(x) for x in d["columns"].tolist()) == EXPECTED_EVENT_COLUMNS, "Invalid events schema/chroms", OuterBandInputError)
        events = np.asarray(d["events"], dtype=np.int64).copy()

    remap = np.array([{ch: i for i, ch in enumerate(DEV_CHROMS_ORDER)}[ch] for ch in ev_chroms], dtype=np.int16)
    ev_cidx, ev_cen, ev_tid = remap[events[:, 0]], events[:, 1], events[:, 2]
    _require(bool(np.all((ev_cen // pipe.TILE_BP) == ev_tid)), "Event center/tile mismatch", OuterBandInputError)
    m_bb = ((events[:, 9] & 16) != 0) & ((events[:, 8] & 32) == 0) & ((events[:, 8] & 128) != 0)
    c_bb, cen_bb, tid_bb = ev_cidx[m_bb], ev_cen[m_bb], ev_tid[m_bb]
    if expected_n_events is not None:
        _require(int(c_bb.size) == int(expected_n_events), f"Expected {expected_n_events} events, got {c_bb.size}", OuterBandInputError)
    tkeys_bb = c_bb.astype(np.int64) * 10_000_000 + tid_bb.astype(np.int64)
    uniq_tk = np.unique(tkeys_bb)
    n_tiles = int(uniq_tk.size)
    if expected_n_tiles is not None:
        _require(n_tiles == int(expected_n_tiles), f"Expected {expected_n_tiles} tiles, got {n_tiles}", OuterBandInputError)
    t_cidx, t_tid = (uniq_tk // 10_000_000).astype(np.int16), (uniq_tk % 10_000_000).astype(np.int32)
    _, t_blk = np.unique(t_cidx.astype(np.int64) * 100_000 + (t_tid // pipe.TILES_PER_BLOCK).astype(np.int64), return_inverse=True)

    acc_map = {ps[4]: ps[0] for ln in (Path(w22_report_path).read_text(encoding="utf-8", errors="replace").splitlines() if w22_report_path is not None else []) if not ln.startswith("#") for ps in [ln.split("\t")] if len(ps) > 6 and ps[1] == "assembled-molecule"}
    tile_seq, tile_e4, tile_imm = np.full((n_tiles, pipe.SEG_LEN), 4, dtype=np.uint8), np.zeros((n_tiles, pipe.TILE_BP), dtype=bool), np.zeros((n_tiles, pipe.TILE_BP), dtype=bool)
    by_chr = {ch: (np.flatnonzero(t_cidx == ci), t_tid[t_cidx == ci]) for ci, ch in enumerate(DEV_CHROMS_ORDER)}
    seen, cur_chr, parts, buf = set(), None, [], bytearray()

    def _finish() -> None:
        nonlocal cur_chr
        if cur_chr is None:
            return
        if buf:
            parts.append(_PACKED_LUT[np.frombuffer(buf, dtype=np.uint8)].copy())
            buf.clear()
        tg.guard_split_assignment(cur_chr, DEV_CHROMS, SEALED_CHROMS)
        packed = np.concatenate(parts) if parts else np.empty(0, dtype=np.uint8)
        parts.clear()
        tot_len = int(packed.size)
        ep = Path(cache_dir) / f"dev_eligibility_{cur_chr}.npz"
        _require(ep.is_file(), f"Missing eligibility cache: {ep}", OuterBandInputError)
        with np.load(ep, allow_pickle=False) as ef:
            ef_chr = str(ef["chrom"].item())
            tg.guard_split_assignment(ef_chr, DEV_CHROMS, SEALED_CHROMS)
            _require(ef_chr == cur_chr and int(ef["chr_len"].item()) == tot_len, f"Eligibility mismatch on {cur_chr}", OuterBandInputError)
            e4_b, im_b = np.unpackbits(ef["elig_e4_packed"])[:tot_len].astype(bool), np.unpackbits(ef["elig_e4_imm31_packed"])[:tot_len].astype(bool)
        sel_i, tids = by_chr[cur_chr]
        for li in range(sel_i.size):
            ui, tid = int(sel_i[li]), int(tids[li])
            lo, hi = tid * pipe.TILE_BP, min(tot_len, (tid + 1) * pipe.TILE_BP)
            tile_e4[ui, : hi - lo], tile_imm[ui, : hi - lo] = e4_b[lo:hi], im_b[lo:hi]
            slo, shi = lo - pipe.HALF_L, lo + pipe.TILE_BP + pipe.HALF_L
            a0, a1 = max(0, slo), min(tot_len, shi)
            tile_seq[ui, a0 - slo : a1 - slo] = packed[a0:a1]
        seen.add(cur_chr)
        del packed, e4_b, im_b
        gc.collect()
        cur_chr = None

    with Path(fasta_path).open("rb") as pr:
        opener = gzip.open if pr.read(2) == b"\x1f\x8b" else open
    with opener(fasta_path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                _finish()
                tok = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cn = acc_map.get(tok, tok)
                cur_chr = None if (cn in SEALED_CHROMS or cn not in by_chr) else cn
                if cur_chr is not None:
                    tg.guard_split_assignment(cur_chr, DEV_CHROMS, SEALED_CHROMS)
            elif cur_chr is not None:
                buf.extend(line.rstrip(b"\r\n"))
                if len(buf) >= 8 * 1024 * 1024:
                    parts.append(_PACKED_LUT[np.frombuffer(buf, dtype=np.uint8)].copy())
                    buf.clear()
        _finish()

    _require(seen == set(DEV_CHROMS_ORDER), f"Missing DEV chroms in FASTA: {sorted(set(DEV_CHROMS_ORDER) - seen)}", OuterBandInputError)
    d3 = np.empty((n_tiles, pipe.TILE_BP), dtype=np.uint8)
    for ui in range(n_tiles):
        d3[ui] = pipe.distinct_3mers_in_147bp_fast(tile_seq[ui] & np.uint8(7))
    rank, u_idx, offs = np.cumsum(tile_e4, axis=1, dtype=np.int32) - 1, np.searchsorted(uniq_tk, tkeys_bb), cen_bb % pipe.TILE_BP
    ok = (u_idx < n_tiles) & (uniq_tk[np.minimum(u_idx, n_tiles - 1)] == tkeys_bb) & tile_e4[np.minimum(u_idx, n_tiles - 1), offs]
    _require(int(np.sum(~ok)) == 0, f"ZERO-DROP VIOLATION: {int(np.sum(~ok))} events failed E4_gw lookup.", OuterBandInputError)
    return NuisanceOnlyTileSource(tile_seq, tile_e4, pwm, t_blk, tile_imm31_mask=tile_imm, d3mer_147_cache=d3), pipe.SparseDrawEvents(u_idx.astype(np.int64), rank[u_idx, offs].astype(np.int64), np.ones(u_idx.size, dtype=np.float64), None)


def load_margins_json(path: Path) -> tuple[dict[str, float], str]:
    p = Path(path)
    _require(p.is_file(), f"Missing margins JSON: {p}", OuterBandInputError)
    raw = json.loads(p.read_text(encoding="utf-8"))
    _require(raw.get("real_dev_events_read") is False, "Margins JSON must have real_dev_events_read == False.", OuterBandInputError)
    mm = raw.get("pre_set_margins")
    _require(isinstance(mm, Mapping) and set(mm.keys()) == set(BAND_FEATURE_NAMES), "Invalid pre_set_margins keys.", OuterBandInputError)
    margins = {k: float(mm[k]["margin_abs"]) for k in BAND_FEATURE_NAMES}
    _require(all(math.isfinite(v) and v > 0.0 for v in margins.values()), "Margins must be finite > 0.", OuterBandInputError)
    return margins, tg.sha256_file(p)


def create_atomic_receipt(receipt_path: Path, *, mode: str, git_head: str, margins_sha: str) -> dict[str, Any]:
    rp = Path(receipt_path)
    rp.parent.mkdir(parents=True, exist_ok=True)
    rec = {"schema_version": SCHEMA_VERSION, "status": "started", "mode": mode, "started_utc": datetime.now(timezone.utc).isoformat(), "completed_utc": None, "git_head": git_head, "script_sha256": tg.sha256_file(Path(__file__).resolve()), "margins_file_sha256": margins_sha, "pid": os.getpid(), "hostname": socket.gethostname(), "python_version": platform.python_version()}
    enc = (json.dumps(rec, indent=2) + "\n").encode("utf-8")
    try:
        fd = os.open(str(rp), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError as exc:
        raise OuterBandRepeatRunError(f"SINGLE-SHOT RECEIPT EXISTS at {rp}. Repeat run hard-refused (Ruling B Step 5).") from exc
    try:
        mv, w = memoryview(enc), 0
        while w < len(enc):
            n = os.write(fd, mv[w:])
            _require(n > 0, f"Short write on {rp}")
            w += n
        os.fsync(fd)
    finally:
        os.close(fd)
    return rec


def run_blind_check_from_paths(
    *, mode: str, cache_dir: Path, fasta_path: Path, opp_json_path: Path, w22_report_path: Path | None,
    margins_json_path: Path, out_json_path: Path, receipt_path: Path | None, confirm_committed_sha: str | None = None,
    n_boot: int = CANONICAL_N_BOOT, seed: int = CANONICAL_BOOT_SEED, expected_n_events: int | None = None,
    expected_n_tiles: int | None = None, verify_6_hashes: bool = False,
) -> dict[str, Any]:
    _require(mode in ("synthetic-test", "real-dev-once"), f"Invalid mode: {mode}", ValueError)
    if mode == "synthetic-test":
        _enforce_synthetic_path_isolation([cache_dir, fasta_path, opp_json_path, w22_report_path, out_json_path, receipt_path])
        git_head = _git_head_sha()
    else:
        _require(receipt_path is not None, "real-dev-once requires receipt_path", ValueError)
        git_head = verify_committed_clean_head(str(confirm_committed_sha or ""))
        _require(not Path(receipt_path).exists(), f"SINGLE-SHOT RECEIPT EXISTS at {receipt_path}.", OuterBandRepeatRunError)
    margins, m_sha = load_margins_json(margins_json_path)
    src, ev = load_dev_primary_only_dataset(cache_dir=cache_dir, fasta_path=fasta_path, opp_json_path=opp_json_path, w22_report_path=w22_report_path, verify_6_hashes=verify_6_hashes, expected_n_events=expected_n_events, expected_n_tiles=expected_n_tiles)
    started = create_atomic_receipt(receipt_path, mode=mode, git_head=git_head, margins_sha=m_sha) if receipt_path is not None else None
    t0 = time.monotonic()
    payload = evaluate_blind_outer_bands(src, ev, margins, mode=mode, real_dev_events_read=(mode == "real-dev-once"), margins_file_sha256=m_sha, n_boot=n_boot, seed=seed)
    out_sha = _atomic_write_json(out_json_path, payload)
    if receipt_path is not None and started is not None:
        _atomic_write_json(receipt_path, dict(started, status="completed", completed_utc=datetime.now(timezone.utc).isoformat(), output_json_path=str(Path(out_json_path).resolve()), output_json_sha256=out_sha, decision=payload["decision"], elapsed_sec=round(time.monotonic() - t0, 3)))
    return payload


def _make_outer_tail_fn(kind: str, amp: float, p5: np.ndarray):
    out5 = (-15, -14, -13, -12, -11, 11, 12, 13, 14, 15)
    m_l, m_r = p5[[15 + o for o in (-15, -14, -13, -12, -11)]].mean(axis=0), p5[[15 + o for o in (11, 12, 13, 14, 15)]].mean(axis=0)
    def _fn(segs: np.ndarray, lt: np.ndarray, cp: np.ndarray, _unused: np.ndarray) -> np.ndarray:
        code, c = segs & np.uint8(7), pipe.HALF_L + cp
        val = np.zeros(cp.size, dtype=np.float64)
        for o in out5:
            val += 0.5 * p5[15 + o, code[lt, c + o]]
        if amp == 0.0 or kind == "ctrl":
            return val
        if kind in ("gc_to25", "gc_to35"):
            for o in range(16, 26 if kind == "gc_to25" else 36):
                val += amp * (m_l[code[lt, c - o]] + m_r[code[lt, c + o]])
            return val
        f4 = compute_pooled_4band_features(segs, lt, cp)
        return val + amp * 18.0 * (f4[:, 1] if kind == "ww_to25" else (f4[:, 1] + f4[:, 3]))
    return _fn


def _cal_worker(task: tuple[int, str, float, int]) -> dict[str, Any]:
    import exp_a_blind_power_waterfall as W
    idx, kind, amp, n_reps = task
    t0 = time.monotonic()
    src, meta, cv, grid, pi = _CAL_CTX["src"], _CAL_CTX["meta"], _CAL_CTX["cv"], _CAL_CTX["grid"], _CAL_CTX["pi"]
    tfn = _make_outer_tail_fn(kind, amp, src.pwm_pm15)
    W._compute_chunk_m_out = tfn
    base = W.fit_pooled_baseline_compact(src, meta, cv, grid, pi, tail_strength=1.0, masks_geom=(10,), warm_start_theta=None, seed=202650 + idx * 17)
    rng_d, bio_cdf = np.random.default_rng(303000 + idx * 29), np.cumsum(meta["bio_weights"])
    bio_cdf[-1] = 1.0
    obs_s, pred_s, n_tot = np.zeros(4, dtype=np.float64), np.zeros(4, dtype=np.float64), 0.0
    for ch in src.iter_chunks(chunk_tiles=200):
        tids, starts, sizes, c2t, X_c = ch.tile_indices, ch.tile_starts, ch.tile_sizes, ch.cand_to_local_tile, ch.X_chunk
        segs = src.tile_seq_packed[tids]
        f4_c = compute_pooled_4band_features(segs, c2t, ch.cand_local_pos)
        eta_f = X_c @ base["th0_full"]
        ex = np.exp(eta_f - np.maximum.reduceat(eta_f, starts)[c2t])
        pred_t = np.add.reduceat((ex / np.add.reduceat(ex, starts)[c2t])[:, None] * f4_c, starts, axis=0)
        qL_c, qR_c = W._compute_tile_border_probs(segs, c2t, ch.cand_local_pos)
        eta_g = X_c @ W._GEN_THETA_NUIS + tfn(segs, c2t, ch.cand_local_pos, src.pwm_pm15)
        for li in range(tids.size):
            ke = int(meta["tile_k_bb"][int(tids[li])])
            if ke <= 0:
                continue
            r0, m = int(starts[li]), int(sizes[li])
            sim = W.simulate_tile_draws_unified(rng_d, 4, m, ke, eta_g[r0 : r0 + m], qL_c[r0 : r0 + m], qR_c[r0 : r0 + m], W.GEN_SIGMA_HOT, W.GEN_LAMBDA_DIV, bio_cdf, meta["bio_plant_idx"])
            if sim[5].size > 0:
                obs_s += np.sum(f4_c[r0 + sim[5]], axis=0)
                pred_s += float(sim[5].size) * pred_t[li]
                n_tot += float(sim[5].size)
    diff4 = (obs_s - pred_s) / max(n_tot, 1.0)
    sc_105 = dict(W.build_scenario_specs(grid, tail_strength=1.0)[3], masks=(10,), run_sensitivities=False, run_3stage=False)
    res, _ = W.run_scenario_batch_shared_sweep([(3, sc_105)], src, base, meta, cv, grid, pi, n_reps=n_reps, n_boot_spec=200, tail_strength=1.0, seed_tail_offset=9_200_000 + idx * 10000)
    recs = res[sc_105["id"]]["by_mask"]["pm10"]["per_draw_records"]
    cols = [sum(1 for r in recs if r[f"col{c}"]) for c in range(1, 6)]
    return {"kind": kind, "amplitude": float(amp), "n_reps": int(n_reps), "col1_to_col5_counts": cols, "col5_pass_rate": round(cols[4] / float(n_reps), 5), "mean_or_hat": round(float(np.mean([r["or_hat"] for r in recs])), 5), "obs_minus_pred_4band": {k: round(float(diff4[i]), 7) for i, k in enumerate(BAND_FEATURE_NAMES)}, "elapsed_sec": round(time.monotonic() - t0, 1)}


def _interp_80pct(records: Sequence[Mapping[str, Any]], band_key: str) -> dict[str, Any]:
    pts = sorted(records, key=lambda r: float(r["amplitude"]))
    above = [r for r in pts if float(r["col5_pass_rate"]) >= 0.80]
    _require(bool(above), f"No >=0.80 point for {band_key}")
    hi_ok = max(above, key=lambda r: float(r["amplitude"]))
    below = [r for r in pts if float(r["col5_pass_rate"]) < 0.80 and float(r["amplitude"]) > float(hi_ok["amplitude"])]
    _require(bool(below), f"No <0.80 point above {hi_ok['amplitude']} for {band_key}")
    lo_f = min(below, key=lambda r: float(r["amplitude"]))
    p0, p1 = float(hi_ok["col5_pass_rate"]), float(lo_f["col5_pass_rate"])
    frac = (p0 - 0.80) / max(p0 - p1, 1e-12)
    a0, a1 = float(hi_ok["amplitude"]), float(lo_f["amplitude"])
    d0, d1 = abs(float(hi_ok["obs_minus_pred_4band"][band_key])), abs(float(lo_f["obs_minus_pred_4band"][band_key]))
    return {"band": band_key, "bracket_pass_ge80": {"amplitude": a0, "col5_pass_rate": p0, "abs_diff": round(d0, 7)}, "bracket_fail_lt80": {"amplitude": a1, "col5_pass_rate": p1, "abs_diff": round(d1, 7)}, "interpolated_amplitude_at_80pct": round(a0 + frac * (a1 - a0), 6), "interpolated_abs_diff_at_80pct": round(d0 + frac * (d1 - d0), 7)}


def _write_margin_spec_md(path: Path, payload: Mapping[str, Any]) -> None:
    m, n_r = payload["pre_set_margins"], payload["generator_spec"]["n_reps_per_point"]
    lines = [
        "# Experiment A — Pre-Set Blind Outer-Band Decision Margins (Pass 41 Ruling B / Steer 195)", "",
        f"- **Generated UTC:** `{payload['generated_utc']}` | **Real DEV event positions read:** `{payload['real_dev_events_read']}`",
        f"- **Generator:** Frozen Order-3 20-col (`±10` primary, true `OR = 1.05`, half-strength `±11..±15` base tail, `R = {n_r}` cohorts/point, target Col-5 power `>= 80%`).",
        f"- **Script SHA256:** `{payload['script_sha256']}`", "",
        "## 1. Pre-Set Numeric Decision Margins (Locked Before Reading Real `DEV`)", "",
        "| Pooled Whole-Period Band Statistic | Window | Pre-Set Margin (`|obs - pred_20col|`) | Rule |", "|---|---|---:|---|",
    ] + [f"| `{k}` | {m[k]['band_bp']} | `±{m[k]['margin_abs']:.6f}` | 95% 100-kb block-bootstrap CI must lie strictly inside `[-{m[k]['margin_abs']:.6f}, +{m[k]['margin_abs']:.6f}]` |" for k in BAND_FEATURE_NAMES] + [
        "", "**Binding Decision Rule (Ruling B Step 4):** `KEEP_20COL` iff ALL 4 95% CIs lie strictly inside their pre-set margins; otherwise `ADD_OUTER_BAND_COLS` (\"not significant\" alone does not pass).", "",
        f"## 2. Synthetic Sweep Results (`true OR = 1.05`, `±10` Primary Mask, `R = {n_r}`)", "",
        "| Tail Family | Amp | `Col 1/2/3/4/5` | Col 5 | `ΔGC(±16..25)` | `ΔWW-SS(±16..25)` | `ΔGC(±26..35)` | `ΔWW-SS(±26..35)` |", "|---|---:|---|---:|---:|---:|---:|---:|",
    ] + [
        f"| `{r['kind']}` | `{r['amplitude']:.4f}` | `{'/'.join(str(x) for x in r['col1_to_col5_counts'])}` | `{r['col5_pass_rate']:.3f}` | `{r['obs_minus_pred_4band']['mean_gc_pm16_25']:+.6f}` | `{r['obs_minus_pred_4band']['mean_ww_ss_pm16_25']:+.6f}` | `{r['obs_minus_pred_4band']['mean_gc_pm26_35']:+.6f}` | `{r['obs_minus_pred_4band']['mean_ww_ss_pm26_35']:+.6f}` |"
        for r in payload["sweep_records"]
    ] + ["", "## 3. Threshold Interpolations at 80% Col-5 Power", "", "| Derivation | Bracket `>= 80%` | Bracket `< 80%` | Amp@80% | `|Δ|`@80% |", "|---|---|---|---:|---:|"] + [
        f"| `{dk}` | `{dv['bracket_pass_ge80']['amplitude']}` (`{dv['bracket_pass_ge80']['col5_pass_rate']:.3f}`, `{dv['bracket_pass_ge80']['abs_diff']:.6f}`) | `{dv['bracket_fail_lt80']['amplitude']}` (`{dv['bracket_fail_lt80']['col5_pass_rate']:.3f}`, `{dv['bracket_fail_lt80']['abs_diff']:.6f}`) | `{dv['interpolated_amplitude_at_80pct']:.5f}` | `{dv['interpolated_abs_diff_at_80pct']:.6f}` |"
        for dk, dv in payload["threshold_derivations"].items()
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_calibrate_margins(*, sweep_grid: Sequence[tuple[str, float]] = DEFAULT_CALIBRATION_GRID, n_reps: int = 50, workers: int = 4, out_json: Path = CANONICAL_MARGINS_JSON, out_md: Path = CANONICAL_MARGINS_MD) -> dict[str, Any]:
    """Run synthetic Order-3 outer-tail sweep (`real_dev_events_read=False`) and write margins JSON + spec."""
    import exp_a_blind_power_waterfall as W
    pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)
    t0 = time.monotonic()
    _, pwm, _, _ = W.verify_all_6_cache_hashes_and_load_motif()
    meta = W.load_blind_risk_set_structures()
    seq, e4, imm, d3 = W.extract_active_dev_tile_cache(meta)
    grid, pi = pipe.build_order4_projectors(mask_radii=(10,))
    z = W.precompute_fft_z_f0_flat(seq, e4, pi[10]["w_cos_1df"][:, grid.f0_index])
    cv = pipe.build_buffered_block_folds(meta["uniq_blocks"], meta["chrom_names"], meta["block_k_bb"], n_folds=5, buffer_bp=pipe.BUFFER_BP)
    src = W.FastPackedTileSource(seq, e4, pwm, meta["tile_block_idx"], pi, tile_imm31_mask=imm, d3mer_147_cache=d3, z_f0_flat=z)
    _CAL_CTX.clear()
    _CAL_CTX.update(src=src, meta=meta, cv=cv, grid=grid, pi=pi)

    rows: list[dict[str, Any]] = []
    with mp.get_context("fork").Pool(max(1, int(workers))) as pool:
        for rec in pool.imap_unordered(_cal_worker, [(i, k, float(a), int(n_reps)) for i, (k, a) in enumerate(sweep_grid)]):
            print(f"  [CAL] {rec['kind']:8s} amp={rec['amplitude']:.4f} cols={rec['col1_to_col5_counts']} diff={rec['obs_minus_pred_4band']} ({rec['elapsed_sec']}s)", flush=True)
            rows.append(rec)
    rows.sort(key=lambda r: (r["kind"], r["amplitude"]))
    by_k: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by_k.setdefault(r["kind"], []).append(r)
    wc = lambda k: by_k.get("ctrl", []) + by_k.get(k, [])
    deriv = {
        "gc_to25_on_gc16_25": _interp_80pct(wc("gc_to25"), "mean_gc_pm16_25"),
        "gc_to25_on_ww16_25": _interp_80pct(wc("gc_to25"), "mean_ww_ss_pm16_25"),
        "ww_to25_on_ww16_25": _interp_80pct(wc("ww_to25"), "mean_ww_ss_pm16_25"),
        "gc_to35_on_gc26_35": _interp_80pct(wc("gc_to35"), "mean_gc_pm26_35"),
        "gc_to35_on_ww26_35": _interp_80pct(wc("gc_to35"), "mean_ww_ss_pm26_35"),
        "ww_to35_on_ww26_35": _interp_80pct(wc("ww_to35"), "mean_ww_ss_pm26_35"),
    }
    pre_set = {
        "mean_gc_pm16_25": {"margin_abs": round(deriv["gc_to25_on_gc16_25"]["interpolated_abs_diff_at_80pct"], 6), "band_bp": "±16..±25", "basis": "80pct_threshold_gc_to25"},
        "mean_ww_ss_pm16_25": {"margin_abs": round(min(deriv["gc_to25_on_ww16_25"]["interpolated_abs_diff_at_80pct"], deriv["ww_to25_on_ww16_25"]["interpolated_abs_diff_at_80pct"]), 6), "band_bp": "±16..±25", "basis": "min_80pct_gc_to25_and_ww_to25"},
        "mean_gc_pm26_35": {"margin_abs": round(deriv["gc_to35_on_gc26_35"]["interpolated_abs_diff_at_80pct"], 6), "band_bp": "±26..±35", "basis": "80pct_threshold_gc_to35"},
        "mean_ww_ss_pm26_35": {"margin_abs": round(min(deriv["gc_to35_on_ww26_35"]["interpolated_abs_diff_at_80pct"], deriv["ww_to35_on_ww26_35"]["interpolated_abs_diff_at_80pct"]), 6), "band_bp": "±26..±35", "basis": "min_80pct_gc_to35_and_ww_to35"},
    }
    out = {
        "schema_version": MARGIN_SCHEMA_VERSION, "generated_utc": datetime.now(timezone.utc).isoformat(),
        "script_path": "investigations/tree_of_life/exp_a_blind_outer_band_check.py", "script_sha256": tg.sha256_file(Path(__file__).resolve()),
        "git_head": _git_head_sha(), "real_dev_events_read": False, "val_dev_sealed": True, "vault_final_sealed": True,
        "generator_spec": {"mask_bp": 10, "true_or_pre": 1.05, "base_pm11_15_tail_strength": 0.5, "n_reps_per_point": int(n_reps), "target_col5_power": 0.80},
        "pre_set_margins": pre_set, "threshold_derivations": deriv, "sweep_records": rows, "elapsed_sec": round(time.monotonic() - t0, 1),
    }
    _atomic_write_json(out_json, out)
    _write_margin_spec_md(out_md, out)
    return out


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Pass 41 Ruling B (Steer 195) Blind Outer-Band Composition Check")
    ap.add_argument("--mode", required=True, choices=("calibrate-margins", "synthetic-test", "real-dev-once"))
    ap.add_argument("--confirm-committed-sha", default=None)
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--fasta-path", type=Path, default=None)
    ap.add_argument("--opp-json", type=Path, default=None)
    ap.add_argument("--w22-report", type=Path, default=None)
    ap.add_argument("--margins-json", type=Path, default=CANONICAL_MARGINS_JSON)
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument("--receipt-json", type=Path, default=None)
    ap.add_argument("--n-boot", type=int, default=CANONICAL_N_BOOT)
    ap.add_argument("--seed", type=int, default=CANONICAL_BOOT_SEED)
    ap.add_argument("--n-reps", type=int, default=50)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args(argv)
    if args.mode == "calibrate-margins":
        print(json.dumps(run_calibrate_margins(n_reps=args.n_reps, workers=args.workers)["pre_set_margins"], indent=2))
        return 0
    if args.mode == "real-dev-once":
        payload = run_blind_check_from_paths(mode="real-dev-once", cache_dir=CANONICAL_CACHE_DIR, fasta_path=CANONICAL_W22_FNA, opp_json_path=CANONICAL_OPP_JSON, w22_report_path=CANONICAL_W22_REPORT, margins_json_path=CANONICAL_MARGINS_JSON, out_json_path=CANONICAL_REAL_OUT_JSON, receipt_path=CANONICAL_REAL_RECEIPT_JSON, confirm_committed_sha=args.confirm_committed_sha, n_boot=CANONICAL_N_BOOT, seed=CANONICAL_BOOT_SEED, expected_n_events=CANONICAL_EXPECTED_PRIMARY_EVENTS, expected_n_tiles=CANONICAL_EXPECTED_PRIMARY_TILES, verify_6_hashes=True)
        print(json.dumps(payload, indent=2))
        return 0
    _require(all(x is not None for x in (args.cache_dir, args.fasta_path, args.opp_json, args.out_json)), "synthetic-test requires --cache-dir, --fasta-path, --opp-json, --out-json.", OuterBandInputError)
    payload = run_blind_check_from_paths(mode="synthetic-test", cache_dir=args.cache_dir, fasta_path=args.fasta_path, opp_json_path=args.opp_json, w22_report_path=args.w22_report, margins_json_path=args.margins_json, out_json_path=args.out_json, receipt_path=args.receipt_json, n_boot=args.n_boot, seed=args.seed, verify_6_hashes=False)
    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
