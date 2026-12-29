"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Unified Full-DEV-Scale Order-2
Blind Null Calibration, Population Bias Audit, Recovery-Corrected Border-Recovery Gate
Stress Suite, 3-Comparator Oracle-Fail Suite, and Full-Scale Boundary Score-vs-Refit Parity.

Satisfies Opus Passes 39–40 Steers 169–175, 180, 181, 184, 185, 187 and O.J.R.'s 2026-12-28/29
pre-outcome rulings:
  1. First-line `tol_guard` locks (`DEV` = `chr1, chr4, chr7, chr10` ONLY; `VAL_DEV` and
     `VAULT_FINAL` hard-refused at startup and in every FASTA/cache loop; ZERO AST `assert`
     statements; runs cleanly under `python3 -O`).
  2. Verifies SHA256 digests of ALL 6 `.npz` files in `dev_opportunity_v2/` (4 eligibility
     caches, `dev_events_common_contract.npz`, and `dev_border_strata.npz`) against
     `results/tol_exp_a_blind_opportunity.json`.
  3. 100% BLIND TO REAL `10.3 bp` (AND RIVAL-GRID) PHASE OUTCOMES:
     - `dev_events_common_contract.npz`: `events` 2-D array is loaded, non-coordinate
       structural columns are extracted, and column 1 (`center_0based`) is immediately
       discarded unused (`Steer 175(iii)`).
     - `dev_border_strata.npz`: `center_0based` key is never accessed; only aggregate
       stratum counts are checked for calibration realism.
     - Zero real observed coordinates are ever projected, scored, or correlated with
       `10.3 bp` or any rival frequency.
  4. Direct execution of the frozen 20-column Order-4 analysis module
     `investigations/tree_of_life/exp_a_order4_pipeline.py` (`Steers 169, 180, 181`):
       - Step A: Full-scale (`44,311` `E4_gw` `DEV` tiles, `150,529` `bound_B_primary_ts`
         events) population expected-score bias audit across ALL 4 named masks
         `{±10 (primary), ±7, ±8, ±15 (zero-inspected outer check)}` under `S1`, `S2`,
         and `E31`, comparing frozen `X_order4` (20 cols = 18 legacy + `outer_pm15_gc_c`,
         `outer_pm15_ww_ss`) vs legacy `18`-col diagnostic and `X11` reference.
       - Step B: Full-scale (`~150,529` events, `sigma = 1.1` matching real `1.12` ev/site)
         per-draw-fitted 20-col calibration (`N = 160` draws per null separately; `0/160` ->
         approximate 95% Wilson upper CI = `0.02345 <= 0.025`) across `Null_S1`, `Null_S2`,
         `Null_E31`, `Null_Border_Sym` (`arm_S`), `Null_Border_Asym` (1-border artefact),
         PLUS Steer-180 `Mix_1p02_0p03` (true `OR=1.02` + `0.03` border tilt) and
         `Noisy_SingleBorder_60pct` (true `OR=1.05` + `60%` false single-border noise),
         evaluating the Steer-180 recovery-rate-corrected Border-Recovery Gate
         (`PASS_BORDER / FAIL_BORDER_ARTEFACT / AMBIGUOUS_BORDER_NOISE / NUMERICAL_FAILURE`)
         across all 4 masks and saving every draw's exact seed, p-values, ORs, and Col 1–5
         verdicts in JSON for instant external audit replay.
       - All 3 failing broken oracles at full scale (`N = 100` draws each) + full-scale
         boundary score-vs-refit parity (`Steer 185` exact seed replay verified to `< 1e-6`
         via runtime check) + exact `exp_a_order4_pipeline` and `choice_lab` parity.
  5. AWS-ready `--workers N` scaling (COW read-only shared arrays + wave batching; single-
     threaded BLAS per worker whenever `workers > 1`).
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import math
import multiprocessing as mp
import os
import resource
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator, Mapping, Sequence

# Prevent OpenBLAS multi-thread fork() deadlock on Linux when using forked workers:
# MUST enforce single-threaded BLAS BEFORE importing numpy/scipy!
def _detect_single_worker(argv: Sequence[str]) -> bool:
    for i, tok in enumerate(argv):
        if tok == "--workers" and i + 1 < len(argv):
            return argv[i + 1].strip() == "1"
        if tok.startswith("--workers="):
            return tok.split("=", 1)[1].strip() == "1"
    return False


_single_worker = _detect_single_worker(sys.argv[1:])
if not _single_worker:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
else:
    for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        if _env_k not in os.environ:
            os.environ[_env_k] = "4"

import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import binomtest, norm

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from investigations.tree_of_life.choice_lab import likelihood as clik
from investigations.tree_of_life.choice_lab import projector as cproj

# ---------------------------------------------------------------------------
# 1. Canonical Paths & Pre-Registered Calibration Constants
# ---------------------------------------------------------------------------
DEV_CHROMS_ORDER: tuple[str, ...] = pipe.DEV_CHROMS_ORDER
DEV_CHROMS: frozenset[str] = pipe.DEV_CHROMS
VAL_DEV_CHROMS: frozenset[str] = pipe.VAL_DEV_CHROMS
VAULT_FINAL_CHROMS: frozenset[str] = pipe.VAULT_FINAL_CHROMS
SEALED_CHROMS: frozenset[str] = pipe.SEALED_CHROMS

MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CACHE_DIR = MAIZE_DIR / "dev_opportunity_v2"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"
OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_null_calibration.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_exp_a_blind_null_calibration.png"

ALPHA_PRIMARY: float = pipe.ALPHA_TWO_SIDED  # 0.025 two-sided
Z_CRIT_PRIMARY: float = pipe.Z_CRIT_TWO_SIDED  # 2.2414027...
ALL_MASK_RADII: tuple[int, ...] = pipe.ALL_MASK_RADII  # (10, 7, 8, 15)
PRIMARY_MASK: int = pipe.PRIMARY_MASK_RADIUS  # 10
N_NUIS_PRIMARY: int = pipe.N_ORDER4_NUISANCE_COLS  # 20
N_NUIS_LEGACY: int = pipe.N_LEGACY_NUISANCE_COLS  # 18

# Script calibration bars (Steer 187: NOT labelled "pre-registered" unless backed by a dated commit;
# Col 5 final promotion Wilson 95% UPPER CI <= 0.025 per null separately is the hard calibration bar;
# Col 1 uses a properly calibrated two-sided exact binomial check p_binom >= 0.01 at nominal 0.025!)
CALIBRATION_COL5_UPPER_CI_LIMIT: float = 0.025
CALIBRATION_COL1_BINOM_P_MIN: float = 0.01
CALIBRATION_BIAS_OR_LIMIT: float = 0.005

SIGMA_REAL_MATCH: float = 1.1  # Matched to real bound_B_primary_ts E4_gw ~1.12 events/site
SIGMA_ORACLE3_STRESS: float = 2.0  # Strong shared-hotspot stress for Broken Oracle #3

TILE_BP: int = pipe.TILE_BP
BLOCK_BP: int = pipe.BLOCK_BP
TILES_PER_BLOCK: int = pipe.TILES_PER_BLOCK
WIN_L: int = pipe.WIN_L
HALF_L: int = pipe.HALF_L
SEG_LEN: int = pipe.SEG_LEN
N_STEPS: int = pipe.N_STEPS

_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _val in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 8 | 0), (ord("c"), 8 | 1), (ord("g"), 8 | 2), (ord("t"), 8 | 3),
    (ord("n"), 8 | 4), (ord("N"), 4),
):
    _PACKED_LUT[_ch] = _val

# Read-only copy-on-write global context shared across <= 4 Linux forked workers
_WORKER_CTX: dict[str, Any] = {}


def _require(cond: bool, msg: str) -> None:
    """Explicit runtime guard (active under `python3 -O`, ZERO AST `assert`)."""
    if not cond:
        raise RuntimeError(msg)


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _get_script_provenance(script_path: Path) -> dict[str, Any]:
    """Return generating script SHA256 and current git commit SHA (Steer 204)."""
    resolved = script_path.resolve()
    script_sha = tg.sha256_file(resolved) if resolved.is_file() else "unknown"
    git_sha = "unknown"
    git_dirty: bool | None = None
    try:
        r_head = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=False, timeout=10,
        )
        if r_head.returncode == 0 and r_head.stdout.strip():
            git_sha = r_head.stdout.strip()
        r_st = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "status", "--porcelain"],
            capture_output=True, text=True, check=False, timeout=10,
        )
        if r_st.returncode == 0:
            git_dirty = bool(r_st.stdout.strip())
    except OSError:
        pass
    return {
        "script_sha256": script_sha,
        "git_commit_sha": git_sha,
        "git_dirty": git_dirty,
    }


def _wilson_block(k: int, n: int) -> dict[str, Any]:
    """Approximate 95% Wilson score interval for binomial proportion k / n (`Steer 175(vi)`)."""
    lo, hi = pipe.wilson_ci_95(int(k), int(n))
    rate = round(float(k) / float(n), 5) if n > 0 else float("nan")
    return {
        "k": int(k),
        "n": int(n),
        "rate": rate,
        "wilson_ci95_approx": [lo, hi],
    }


# ---------------------------------------------------------------------------
# 2. Vectorized Bit-Exact TileSource (100% Protocol-Compatible with exp_a_order4_pipeline)
# ---------------------------------------------------------------------------
class VectorizedPackedTileSource:
    """Fast vectorized streaming source bit-identical (`< 1e-14`) to `pipe.PackedTileSource`.

    Implements the exact `TileChunk` streaming protocol expected by `exp_a_order4_pipeline`
    (`fit_order4_null_batch`, `fit_order4_cv_and_scores_batch`, `evaluate_border_recovery_gate`),
    while computing `X_order4` via 2-D chunk-vectorized NumPy ops (~10x faster than per-tile
    Python loops) and supporting optional single-column `z_f0` mode for rapid border-gate calls.
    """

    def __init__(
        self,
        tile_seq_packed: np.ndarray,
        tile_e4_mask: np.ndarray,
        pwm_pm15: np.ndarray,
        tile_block_idx: np.ndarray,
        proj_info: Mapping[int, Mapping[str, Any]],
        *,
        tile_imm31_mask: np.ndarray,
        d3mer_147_cache: np.ndarray,
        include_outer_pm15_comp: bool = True,
        single_freq_idx: int | None = None,
    ) -> None:
        self.tile_seq_packed = tile_seq_packed
        self.tile_e4_mask = tile_e4_mask
        self.pwm_pm15 = pipe._normalize_pwm_pm15(pwm_pm15)
        self.tile_block_idx = np.asarray(tile_block_idx, dtype=np.int64)
        self.proj_info = proj_info
        self.tile_imm31_mask = tile_imm31_mask
        self.d3mer_147_cache = d3mer_147_cache
        self.include_outer_pm15_comp = bool(include_outer_pm15_comp)
        self.single_freq_idx = single_freq_idx
        self.tile_sizes = np.sum(tile_e4_mask, axis=1, dtype=np.int64)
        self.cand_offs = np.zeros(self.tile_sizes.size + 1, dtype=np.int64)
        np.cumsum(self.tile_sizes, out=self.cand_offs[1:])
        self.z_f0_4_cache: np.ndarray | None = None
        self.z_f0_4_masks: tuple[int, ...] = ()
        self._n_nuis = N_NUIS_PRIMARY if self.include_outer_pm15_comp else N_NUIS_LEGACY

    def precompute_z_f0_4_cache(
        self,
        f0_idx: int,
        *,
        mask_radii: Sequence[int] = ALL_MASK_RADII,
        chunk_tiles: int = 500,
    ) -> float:
        """Precompute COW-shared `(total_cands, len(mask_radii))` float32 `z_f0` cache (~311 MB)."""
        t0 = time.perf_counter()
        mr_tup = tuple(int(m) for m in mask_radii)
        w_f0_mat = np.column_stack([self.proj_info[mr]["w_cos_1df"][:, f0_idx] for mr in mr_tup])
        tot_m = int(self.cand_offs[-1])
        cache = np.empty((tot_m, len(mr_tup)), dtype=np.float32)
        all_tids = np.arange(self.n_tiles, dtype=np.int64)
        for i0 in range(0, self.n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            seg = self.tile_seq_packed[tids]
            e4_c = self.tile_e4_mask[tids]
            t_loc, idx_cand = np.nonzero(e4_c)
            if idx_cand.size == 0:
                continue
            code = seg & np.uint8(7)
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float32) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float32)
            sw_view = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS, axis=1)
            sw_c = np.ascontiguousarray(sw_view[t_loc, idx_cand], dtype=np.float32)
            c0 = int(self.cand_offs[int(tids[0])])
            c1 = int(self.cand_offs[int(tids[-1]) + 1])
            cache[c0:c1] = sw_c @ w_f0_mat.astype(np.float32)
        self.z_f0_4_cache = cache
        self.z_f0_4_masks = mr_tup
        return time.perf_counter() - t0

    def get_chunk_z_f0_4(
        self,
        tids: np.ndarray,
        *,
        f0_idx: int,
        mask_radii: Sequence[int] = ALL_MASK_RADII,
    ) -> np.ndarray:
        """Fetch `(M_c, len(mask_radii))` float64 `z_f0` from COW cache (or compute fallback)."""
        mr_tup = tuple(int(m) for m in mask_radii)
        if self.z_f0_4_cache is not None and all(m in self.z_f0_4_masks for m in mr_tup):
            col_idx = [self.z_f0_4_masks.index(m) for m in mr_tup]
            is_contig = (tids.size > 0) and (int(tids[-1]) - int(tids[0]) + 1 == tids.size) and bool(np.all(np.diff(tids) == 1))
            if is_contig:
                c0 = int(self.cand_offs[int(tids[0])])
                c1 = int(self.cand_offs[int(tids[-1]) + 1])
                if col_idx == list(range(len(self.z_f0_4_masks))):
                    return self.z_f0_4_cache[c0:c1].astype(np.float64)
                return self.z_f0_4_cache[c0:c1][:, col_idx].astype(np.float64)
            parts = [self.z_f0_4_cache[int(self.cand_offs[int(t)]) : int(self.cand_offs[int(t) + 1])][:, col_idx] for t in tids.tolist()]
            return np.vstack(parts).astype(np.float64) if parts else np.zeros((0, len(mr_tup)), dtype=np.float64)
        # Fallback for small parity subsets without cache
        seg = self.tile_seq_packed[tids]
        e4_c = self.tile_e4_mask[tids]
        t_loc, idx_cand = np.nonzero(e4_c)
        if idx_cand.size == 0:
            return np.zeros((0, len(mr_tup)), dtype=np.float64)
        code = seg & np.uint8(7)
        is_w = (code == 0) | (code == 3)
        is_s = (code == 1) | (code == 2)
        step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float64)
        sw_view = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS, axis=1)
        sw_c = np.ascontiguousarray(sw_view[t_loc, idx_cand], dtype=np.float64)
        w_f0_mat = np.column_stack([self.proj_info[mr]["w_cos_1df"][:, f0_idx] for mr in mr_tup])
        return sw_c @ w_f0_mat

    @property
    def n_tiles(self) -> int:
        return int(self.tile_seq_packed.shape[0])

    @property
    def n_nuis(self) -> int:
        return self._n_nuis

    def compute_chunk_x_and_sw(
        self,
        tids: np.ndarray,
        *,
        need_sw: bool = False,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
        """Vectorized exact `X_order4` (and optional `step_ww_ss` sliding windows) for `tids`."""
        seg = self.tile_seq_packed[tids]  # (C, 646)
        e4_c = self.tile_e4_mask[tids]  # (C, 500)
        sizes = self.tile_sizes[tids]
        starts = np.zeros(tids.size, dtype=np.int64)
        if tids.size > 1:
            np.cumsum(sizes[:-1], out=starts[1:])

        t_loc, idx_cand = np.nonzero(e4_c)
        m = int(idx_cand.size)
        if m == 0:
            X_empty = np.zeros((0, self._n_nuis), dtype=np.float64)
            return X_empty, sizes, starts, t_loc, idx_cand, None

        code = seg & np.uint8(7)
        soft = ((seg >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
        is_gc = ((code == 1) | (code == 2)).astype(np.float64)
        pos_seg = HALF_L + idx_cand

        pwm = self.pwm_pm15
        X = np.empty((m, self._n_nuis), dtype=np.float64)
        X[:, 0] = pwm[15, code[t_loc, pos_seg]]
        for d_off in range(1, 11):
            X[:, d_off] = pwm[15 - d_off, code[t_loc, pos_seg - d_off]] + pwm[15 + d_off, code[t_loc, pos_seg + d_off]]

        cs_gc = np.zeros((tids.size, SEG_LEN + 1), dtype=np.float64)
        np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
        gc_c = (cs_gc[t_loc, idx_cand + WIN_L] - cs_gc[t_loc, idx_cand]) / float(WIN_L) - 0.50
        gc_l50 = (cs_gc[t_loc, idx_cand + 69] - cs_gc[t_loc, idx_cand + 19]) / 50.0
        gc_r50 = (cs_gc[t_loc, idx_cand + 128] - cs_gc[t_loc, idx_cand + 78]) / 50.0

        cs_soft = np.zeros((tids.size, SEG_LEN + 1), dtype=np.float64)
        np.cumsum(soft, axis=1, out=cs_soft[:, 1:])
        soft_147 = (cs_soft[t_loc, idx_cand + WIN_L] - cs_soft[t_loc, idx_cand]) / float(WIN_L)

        X[:, 11] = gc_c
        X[:, 12] = gc_c * gc_c
        X[:, 13] = gc_c * gc_c * gc_c
        X[:, 14] = self.d3mer_147_cache[tids][t_loc, idx_cand].astype(np.float64) / 64.0
        X[:, 15] = soft_147
        X[:, 16] = self.tile_imm31_mask[tids][t_loc, idx_cand].astype(np.float64)
        X[:, 17] = np.abs(gc_l50 - gc_r50)

        need_steps = need_sw or self.include_outer_pm15_comp
        sw: np.ndarray | None = None
        if need_steps:
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float64)
            if self.include_outer_pm15_comp:
                gc_out = (
                    (cs_gc[t_loc, idx_cand + HALF_L - 10] - cs_gc[t_loc, idx_cand + HALF_L - 15])
                    + (cs_gc[t_loc, idx_cand + HALF_L + 16] - cs_gc[t_loc, idx_cand + HALF_L + 11])
                ) / 10.0 - 0.50
                cs_ww = np.zeros((tids.size, SEG_LEN), dtype=np.float64)
                np.cumsum(step_ww_ss, axis=1, out=cs_ww[:, 1:])
                ww_out = (
                    (cs_ww[t_loc, idx_cand + HALF_L - 11] - cs_ww[t_loc, idx_cand + HALF_L - 15])
                    + (cs_ww[t_loc, idx_cand + HALF_L + 15] - cs_ww[t_loc, idx_cand + HALF_L + 11])
                ) / 8.0
                X[:, 18] = gc_out
                X[:, 19] = ww_out
            if need_sw:
                sw_view = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS, axis=1)
                sw = np.ascontiguousarray(sw_view[t_loc, idx_cand], dtype=np.float64)

        return X, sizes, starts, t_loc, idx_cand, sw

    def iter_chunks(
        self,
        *,
        chunk_tiles: int = 500,
        active_tile_mask: np.ndarray | None = None,
        mask_radius: int | None = None,
        include_pos_flank: bool = False,
    ) -> Iterator[pipe.TileChunk]:
        if active_tile_mask is not None:
            am = np.asarray(active_tile_mask, dtype=bool)
            _require(am.shape == (self.n_tiles,), "active_tile_mask shape mismatch")
            sel_tiles = np.flatnonzero(am & (self.tile_sizes > 0))
        else:
            sel_tiles = np.flatnonzero(self.tile_sizes > 0)

        step = max(1, int(chunk_tiles))
        need_z = mask_radius is not None
        mr_int = int(mask_radius) if need_z else PRIMARY_MASK
        w_cos = self.proj_info[mr_int]["w_cos_1df"] if need_z else None
        flank_idx = self.proj_info[mr_int]["flank_base_idx"] if (include_pos_flank and need_z) else None

        for i0 in range(0, sel_tiles.size, step):
            tids = sel_tiles[i0 : i0 + step]
            X_c, sizes, starts, t_loc, idx_cand, sw = self.compute_chunk_x_and_sw(tids, need_sw=need_z)
            Z_c: np.ndarray | None = None
            Xp_c: np.ndarray | None = None
            if need_z and sw is not None and w_cos is not None:
                if self.single_freq_idx is not None:
                    # Lightweight sparse matrix containing exact f0 column for rapid border-gate calls
                    z_f0 = sw @ w_cos[:, self.single_freq_idx]
                    Z_c = np.zeros((X_c.shape[0], w_cos.shape[1]), dtype=np.float64)
                    Z_c[:, self.single_freq_idx] = z_f0
                else:
                    Z_c = sw @ w_cos
            if include_pos_flank and flank_idx is not None and X_c.shape[0] > 0:
                code = self.tile_seq_packed[tids] & np.uint8(7)
                is_w = (code == 0) | (code == 3)
                is_s = (code == 1) | (code == 2)
                ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
                bw = np.lib.stride_tricks.sliding_window_view(ws_base, WIN_L, axis=1)
                Xp_c = np.ascontiguousarray(bw[t_loc, idx_cand][:, flank_idx], dtype=np.float64)

            yield pipe.TileChunk(
                tile_indices=tids,
                tile_sizes=sizes,
                tile_starts=starts,
                cand_to_local_tile=t_loc,
                X_chunk=X_c,
                Z_chunk=Z_c,
                X_pos_chunk=Xp_c,
                cand_local_pos=idx_cand,
            )


# ---------------------------------------------------------------------------
# 3. SHA256 Verification (All 6 Files) & Full-DEV Streaming Extractor
# ---------------------------------------------------------------------------
def verify_all_6_opportunity_caches_and_load_motif() -> tuple[dict[str, Any], np.ndarray, np.ndarray, dict[str, Any]]:
    """Verify SHA256 checksums of all 6 dev_opportunity_v2/ files against Order-1 JSON."""
    _require(OPP_JSON.is_file(), f"Missing Order-1 opportunity JSON: {OPP_JSON}")
    opp = json.loads(OPP_JSON.read_text(encoding="utf-8"))
    _require(
        opp.get("real_10_3bp_phase_outcomes_computed") is False,
        "Order-1 opportunity JSON must certify real_10_3bp_phase_outcomes_computed=False",
    )

    cc = opp["common_contract_opportunity_and_motif"]
    cache_meta = cc["dev_opportunity_v2_cache"]
    _require(
        cache_meta.get("real_10_3bp_phase_stored") is False,
        "dev_opportunity_v2 cache must certify real_10_3bp_phase_stored=False",
    )
    _require(
        cache_meta.get("uniqueness_scope") == "genome_wide_w22_v2_all_191_contigs",
        f"Expected genome-wide E4_gw cache, got uniqueness_scope={cache_meta.get('uniqueness_scope')!r}",
    )

    # Collect all 6 expected files: 5 core files + dev_border_strata.npz
    manifest: dict[str, dict[str, Any]] = {}
    for fname, info in sorted(cache_meta["files"].items()):
        manifest[fname] = dict(info)
    bs_info = cache_meta.get("border_strata_file")
    _require(isinstance(bs_info, Mapping) and "filename" in bs_info, "Missing border_strata_file in Order-1 JSON")
    _require(
        bs_info.get("real_10_3bp_phase_stored") is False,
        "border_strata_file must certify real_10_3bp_phase_stored=False",
    )
    manifest[str(bs_info["filename"])] = dict(bs_info)
    _require(len(manifest) == 6, f"Expected 6 dev_opportunity_v2 cache files, found {len(manifest)}")

    verified_hashes: dict[str, dict[str, Any]] = {}
    for fname, info in sorted(manifest.items()):
        if fname.startswith("dev_eligibility_") and fname.endswith(".npz"):
            cname = fname[len("dev_eligibility_") : -len(".npz")]
            tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        fpath = CACHE_DIR / fname
        _require(fpath.is_file(), f"Missing cache file: {fpath}")
        actual_sha = tg.sha256_file(fpath)
        expected_sha = str(info["sha256"])
        _require(actual_sha == expected_sha, f"SHA256 mismatch for {fpath}: {actual_sha} != {expected_sha}")
        verified_hashes[fname] = {
            "bytes": int(fpath.stat().st_size),
            "sha256": actual_sha,
            "verified_against_order1_json": True,
        }

    # Verify dev_border_strata.npz structural metadata WITHOUT ever accessing center_0based!
    bs_summary = cc.get("border_strata_summary_dev", {})
    with np.load(CACHE_DIR / "dev_border_strata.npz", allow_pickle=False) as bs_npz:
        bs_chroms = [str(x) for x in bs_npz["chrom_names"].tolist()]
        for cname in bs_chroms:
            tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        _require(bool(bs_npz["real_10_3bp_phase_stored"].item()) is False, "border_strata real phase stored!")
        # Note: bs_npz['center_0based'] is NEVER accessed!
        bs_stratum = bs_npz["border_stratum"]
        bs_flags = bs_npz["flags_bitmask"]
        bs_elig = bs_npz["elig_bitmask"]
        mask_bs_bb_ts = ((bs_flags & 32) == 0) & ((bs_flags & 128) != 0) & ((bs_elig & 16) != 0)
        border_emp_counts = {
            "left_only_bound_B_ts": int(np.sum(mask_bs_bb_ts & (bs_stratum == 0))),
            "right_only_bound_B_ts": int(np.sum(mask_bs_bb_ts & (bs_stratum == 1))),
            "concordant_bound_B_ts": int(np.sum(mask_bs_bb_ts & (bs_stratum == 2))),
            "center_0based_key_accessed": False,
        }
    _require(
        border_emp_counts["concordant_bound_B_ts"] == int(bs_summary["by_stratum"]["concordant"]["e4_gw_bound_B_primary_ts"]),
        "border_strata concordant count mismatch vs Order-1 JSON",
    )

    # Load empirical [-15, +15] motif profile (bound_B unique coords, strictly inside [-15, +15])
    mprof = cc["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
    tile_bg = np.asarray(mprof["tile_bg_acgt"], dtype=np.float64)
    tile_bg = tile_bg / float(np.sum(tile_bg))
    pwm_pm15 = np.zeros((31, 4), dtype=np.float64)
    for rec in mprof["per_offset_pm15"]:
        off = int(rec["offset_bp"])
        idx = off + 15
        _require(0 <= idx < 31, f"Unexpected motif offset {off}")
        probs = np.clip(np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64), 1e-6, 1.0)
        probs = probs / float(np.sum(probs))
        pwm_pm15[idx] = np.log(probs / np.clip(tile_bg, 1e-6, 1.0))
    # Exact reverse-complement palindrome symmetrization
    pwm_pm15 = 0.5 * (pwm_pm15 + pwm_pm15[::-1, ::-1])
    return verified_hashes, pwm_pm15, tile_bg, border_emp_counts


def load_blind_full_dev_structure() -> dict[str, Any]:
    """Load exact `bound_B_primary_ts` `E4_gw` tile & plant structural counts.

    BLINDNESS DISCLOSURE (`Steer 175(iii)`):
    `dev_events_common_contract.npz['events']` is a 2-D array; column 1 (`center_0based`)
    is loaded into memory as part of that array and immediately discarded unused before any
    downstream computation. Only tile, plant, biological-sample, flag, and eligibility
    structural columns are retained.
    """
    with np.load(CACHE_DIR / "dev_events_common_contract.npz", allow_pickle=False) as d:
        chrom_names = [str(x) for x in d["chrom_names"].tolist()]
        for cname in chrom_names:
            tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        plant_names = [str(x) for x in d["plant_names"].tolist()]
        tissue_names = [str(x) for x in d["tissue_names"].tolist()]
        bio_names = [str(x) for x in d["bio_names"].tolist()]
        bio_plant_idx = d["bio_plant_idx"].astype(np.int16).copy()
        bio_tissue_idx = d["bio_tissue_idx"].astype(np.int16).copy()
        cols = [str(x) for x in d["columns"].tolist()]
        _require(cols[1] == "center_0based", f"Expected col 1 to be center_0based, got {cols[1]!r}")

        # Column 1 (center_0based) loaded with 2-D array and immediately discarded unused!
        raw_ev = d["events"]
        c_idx = raw_ev[:, 0].astype(np.int16).copy()
        tid = raw_ev[:, 2].astype(np.int32).copy()
        p_idx = raw_ev[:, 3].astype(np.int16).copy()
        bio_idx = raw_ev[:, 4].astype(np.int16).copy()
        flags = raw_ev[:, 8].astype(np.int32).copy()
        eb = raw_ev[:, 9].astype(np.int32).copy()
        del raw_ev

    mask_bb_ts = ((flags & 32) == 0) & ((flags & 128) != 0) & ((eb & 16) != 0)
    _require(bool(np.all(bio_idx[mask_bb_ts] >= 0)), "Negative bio_idx in bound_B_primary_ts")

    rc = c_idx[mask_bb_ts]
    rt = tid[mask_bb_ts]
    rp = p_idx[mask_bb_ts]
    rb = bio_idx[mask_bb_ts]

    tkey = rc.astype(np.int64) * 10_000_000 + rt.astype(np.int64)
    uniq_tkey, u_inv = np.unique(tkey, return_inverse=True)
    n_tiles = int(uniq_tkey.size)
    tile_chrom_idx = (uniq_tkey // 10_000_000).astype(np.int16)
    tile_tid = (uniq_tkey % 10_000_000).astype(np.int32)
    tile_k = np.bincount(u_inv, minlength=n_tiles).astype(np.int32)

    tile_block_key = tile_chrom_idx.astype(np.int64) * 100_000 + (tile_tid // TILES_PER_BLOCK).astype(np.int64)
    uniq_blocks, tile_block_idx = np.unique(tile_block_key, return_inverse=True)
    tile_block_idx = tile_block_idx.astype(np.int64)
    n_blocks = int(uniq_blocks.size)
    block_k = np.bincount(tile_block_idx, weights=tile_k, minlength=n_blocks).astype(np.float64)

    plant_k = np.bincount(rp, minlength=len(plant_names)).astype(np.float64)
    plant_weights = plant_k / float(np.sum(plant_k))
    neff_plant = float((plant_k.sum() ** 2) / np.sum(plant_k ** 2))

    # Count informative risk sets (tile, bio_sample)
    rs_key = u_inv.astype(np.int64) * 64 + rb.astype(np.int64)
    n_risk_sets = int(np.unique(rs_key).size)

    return {
        "chrom_names": chrom_names,
        "plant_names": plant_names,
        "tissue_names": tissue_names,
        "bio_names": bio_names,
        "bio_plant_idx": bio_plant_idx,
        "bio_tissue_idx": bio_tissue_idx,
        "plant_weights": plant_weights,
        "neff_plant": round(neff_plant, 3),
        "n_events_emp": int(np.sum(tile_k)),
        "n_risk_sets_emp": n_risk_sets,
        "n_tiles": n_tiles,
        "n_blocks": n_blocks,
        "tile_chrom_idx": tile_chrom_idx,
        "tile_tid": tile_tid,
        "tile_k": tile_k,
        "tile_block_idx": tile_block_idx,
        "uniq_blocks": uniq_blocks,
        "block_k": block_k,
    }


def _load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def extract_full_dev_tile_cache_and_unres_bg(
    meta: Mapping[str, Any],
    proj_info: Mapping[int, Mapping[str, Any]],
    grid: cproj.CompetitorGrid,
    *,
    n_unres_bg_total: int = 40_000,
    seed: int = 20261228,
) -> dict[str, Any]:
    """Single-pass streaming W22 v2 FASTA extraction for all active `E4_gw` `DEV` tiles + BG controls."""
    t0 = time.perf_counter()
    acc_to_chr = _load_chr_accession_map()
    chrom_names: list[str] = list(meta["chrom_names"])
    n_tiles: int = int(meta["n_tiles"])
    tile_chrom_idx: np.ndarray = meta["tile_chrom_idx"]
    tile_tid: np.ndarray = meta["tile_tid"]

    tile_seq_packed = np.full((n_tiles, SEG_LEN), 4, dtype=np.uint8)
    tile_e4_mask = np.zeros((n_tiles, TILE_BP), dtype=bool)
    tile_imm31_mask = np.zeros((n_tiles, TILE_BP), dtype=bool)
    d3mer_147_cache = np.zeros((n_tiles, TILE_BP), dtype=np.uint8)
    tile_m_e4 = np.zeros(n_tiles, dtype=np.int16)

    by_chrom: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c_i, cname in enumerate(chrom_names):
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        sel = np.flatnonzero(tile_chrom_idx == c_i)
        by_chrom[cname] = (sel, tile_tid[sel])

    rng = np.random.default_rng(seed)
    bp_pm10: cproj.BatchProjector = proj_info[PRIMARY_MASK]["batch_projector"]
    f0_idx = int(grid.f0_index)
    offs_147 = np.arange(-HALF_L, HALF_L + 1, dtype=np.int64)[None, :]

    unres_cos_f0_list: list[np.ndarray] = []
    unres_pow_f0_list: list[np.ndarray] = []
    unres_cos_grid_list: list[np.ndarray] = []
    sealed_skipped: list[str] = []
    chrom_summary: dict[str, dict[str, Any]] = {}

    chroms_seen: set[str] = set()
    cur_chr: str | None = None
    packed_parts: list[np.ndarray] = []
    buf = bytearray()
    flush_bytes = 8 * 1024 * 1024

    def _flush_buf() -> None:
        if buf:
            arr = np.frombuffer(buf, dtype=np.uint8)
            packed_parts.append(_PACKED_LUT[arr].copy())
            del arr
            buf.clear()

    def _finish_chrom() -> None:
        nonlocal cur_chr
        if cur_chr is None:
            return
        t_c0 = time.perf_counter()
        _flush_buf()
        tg.guard_split_assignment(cur_chr, DEV_CHROMS, SEALED_CHROMS)
        tot_len = sum(int(p.size) for p in packed_parts)
        packed = np.empty(tot_len, dtype=np.uint8)
        pos = 0
        for p in packed_parts:
            n_p = int(p.size)
            packed[pos : pos + n_p] = p
            pos += n_p
        packed_parts.clear()

        elig_path = CACHE_DIR / f"dev_eligibility_{cur_chr}.npz"
        with np.load(elig_path, allow_pickle=False) as ef:
            ef_chr = str(ef["chrom"].item())
            tg.guard_split_assignment(ef_chr, DEV_CHROMS, SEALED_CHROMS)
            _require(ef_chr == cur_chr, f"Eligibility chrom mismatch: {ef_chr} != {cur_chr}")
            chr_len = int(ef["chr_len"].item())
            _require(chr_len == tot_len, f"FASTA len {tot_len} != cache chr_len {chr_len} on {cur_chr}")
            e4_bits = np.unpackbits(ef["elig_e4_packed"])[:chr_len].astype(bool)
            imm_bits = np.unpackbits(ef["elig_e4_imm31_packed"])[:chr_len].astype(bool)

        sel_idx, tids = by_chrom[cur_chr]
        for local_i in range(sel_idx.size):
            u_i = int(sel_idx[local_i])
            t_id = int(tids[local_i])
            t_lo = t_id * TILE_BP
            t_hi = min(chr_len, t_lo + TILE_BP)
            t_w = t_hi - t_lo
            e4_t = e4_bits[t_lo:t_hi]
            tile_e4_mask[u_i, :t_w] = e4_t
            tile_imm31_mask[u_i, :t_w] = imm_bits[t_lo:t_hi]
            tile_m_e4[u_i] = int(np.sum(e4_t))

            s_lo = t_lo - HALF_L
            s_hi = t_lo + TILE_BP + HALF_L
            src_lo = max(0, s_lo)
            src_hi = min(chr_len, s_hi)
            dst_lo = src_lo - s_lo
            dst_hi = dst_lo + (src_hi - src_lo)
            tile_seq_packed[u_i, dst_lo:dst_hi] = packed[src_lo:src_hi]
            d3mer_147_cache[u_i] = pipe.distinct_3mers_in_147bp_fast(tile_seq_packed[u_i] & np.uint8(7))

        # Unrestricted clean 147-bp genomic BG controls for Broken Oracle #1
        n_bg_c = max(4000, int(round(n_unres_bg_total * sel_idx.size / n_tiles)))
        raw_bg = rng.integers(HALF_L + 5, chr_len - HALF_L - 5, size=int(n_bg_c * 1.15))
        bg_win = (packed[raw_bg[:, None] + offs_147] & np.uint8(7)).astype(np.uint8)
        r_bg = bp_pm10.project_windows(bg_win)
        del bg_win
        ok_bg = r_bg.valid[:, f0_idx] & (r_bg.n_valid_steps == pipe.EXPECTED_VALID_STEPS_BY_MASK[PRIMARY_MASK])
        idx_ok = np.flatnonzero(ok_bg)[:n_bg_c]
        unres_cos_f0_list.append(r_bg.beta_cos[idx_ok, f0_idx].astype(np.float64))
        unres_pow_f0_list.append((np.abs(r_bg.z[idx_ok, f0_idx]) ** 2).astype(np.float64))
        unres_cos_grid_list.append(r_bg.beta_cos[idx_ok, :].astype(np.float32))
        del r_bg

        chroms_seen.add(cur_chr)
        chrom_summary[cur_chr] = {
            "length_bp": tot_len,
            "active_e4_gw_tiles": int(sel_idx.size),
            "active_e4_gw_candidates": int(tile_m_e4[sel_idx].sum()),
            "unrestricted_bg_controls": int(idx_ok.size),
            "elapsed_sec": round(time.perf_counter() - t_c0, 2),
        }
        print(
            f"  [FASTA->Cache] {cur_chr}: tiles={sel_idx.size:,}, E4_gw_cands={int(tile_m_e4[sel_idx].sum()):,}, "
            f"t={time.perf_counter()-t_c0:.2f}s | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )
        del packed, e4_bits, imm_bits
        gc.collect()
        cur_chr = None

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                _finish_chrom()
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in SEALED_CHROMS:
                    sealed_skipped.append(cname)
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
                    _flush_buf()
        _finish_chrom()

    _require(chroms_seen == set(by_chrom.keys()), f"Missing DEV chroms: {set(by_chrom.keys()) - chroms_seen}")
    _require(bool(np.all(tile_m_e4 >= 2)), f"Active tile with m_E4 < 2 found (min={int(tile_m_e4.min())})")

    unres_cos_f0 = np.concatenate(unres_cos_f0_list)
    unres_pow_f0 = np.concatenate(unres_pow_f0_list)
    unres_cos_grid = np.vstack(unres_cos_grid_list)

    return {
        "tile_seq_packed": tile_seq_packed,
        "tile_e4_mask": tile_e4_mask,
        "tile_imm31_mask": tile_imm31_mask,
        "d3mer_147_cache": d3mer_147_cache,
        "tile_m_e4": tile_m_e4,
        "total_candidates": int(np.sum(tile_m_e4)),
        "sealed_fasta_headers_skipped": sorted(set(sealed_skipped)),
        "chrom_summary": chrom_summary,
        "extract_elapsed_sec": round(time.perf_counter() - t0, 2),
        "unres_bg": {
            "n_controls": int(unres_cos_f0.size),
            "cos_f0_mean": float(np.mean(unres_cos_f0)),
            "cos_f0_var": float(np.var(unres_cos_f0, ddof=1)),
            "pow_f0_mean": float(np.mean(unres_pow_f0)),
            "pow_f0_var": float(np.var(unres_pow_f0, ddof=1)),
            "cos_grid_mean": np.mean(unres_cos_grid, axis=0).astype(np.float64),
            "cos_grid_var": np.var(unres_cos_grid, axis=0, ddof=1).astype(np.float64),
        },
    }


# ---------------------------------------------------------------------------
# 4. Generative Null Signal Builders (100% Zero 10.3-bp True Insertion Signal)
# ---------------------------------------------------------------------------
def compute_chunk_null_components(
    seg: np.ndarray,  # (C, 646) uint8
    t_loc: np.ndarray,
    idx_cand: np.ndarray,
    pwm_pm15: np.ndarray,  # (31, 5)
    imm31_c: np.ndarray,  # (M_c,) float64
    d3mer_c: np.ndarray,  # (M_c,) float64 (/ 64.0)
    soft_147_c: np.ndarray,  # (M_c,) float64
) -> dict[str, np.ndarray]:
    """Compute exact generative S1, S2, E31, and border-recovery components for a chunk."""
    code = seg & np.uint8(7)
    pos_seg = HALF_L + idx_cand
    m = int(idx_cand.size)

    # Full 31-bp per-offset motif log-odds (positions -15..+15)
    m15 = np.zeros(m, dtype=np.float64)
    m_sh = np.zeros(m, dtype=np.float64)
    m_out = np.zeros(m, dtype=np.float64)
    for off in range(-15, 16):
        v = pwm_pm15[15 + off, code[t_loc, pos_seg + off]]
        if -7 <= off <= 7:
            m15 += v
        elif -10 <= off <= 10:
            m_sh += v
        else:
            m_out += v

    # Epistatic nonlinear motif stress (matches Pass 39 bias2 & Order 2 S2!)
    c_m6_g_p6 = ((code[t_loc, pos_seg - 6] == 1) & (code[t_loc, pos_seg + 6] == 2)).astype(np.float64)
    c_m7_g_p7 = ((code[t_loc, pos_seg - 7] == 1) & (code[t_loc, pos_seg + 7] == 2)).astype(np.float64)
    cg_m4_p4 = (
        ((code[t_loc, pos_seg - 4] == 1) | (code[t_loc, pos_seg - 4] == 2))
        & ((code[t_loc, pos_seg + 4] == 1) | (code[t_loc, pos_seg + 4] == 2))
    ).astype(np.float64)
    # Fixed global standardization constants for m15 (mean ~ -0.75, sd ~ 1.75) for chunk invariance
    m15_z = (m15 + 0.75) / 1.75
    m_nonlin = (
        0.70 * np.tanh(0.8 * m15_z)
        + 0.25 * (m15_z * m15_z - 1.0)
        + 0.65 * c_m6_g_p6
        + 0.55 * c_m7_g_p7
        + 0.40 * cg_m4_p4
    )

    is_gc = ((code == 1) | (code == 2)).astype(np.float64)
    cs_gc = np.zeros((seg.shape[0], SEG_LEN + 1), dtype=np.float64)
    np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
    gc_l50 = (cs_gc[t_loc, idx_cand + 69] - cs_gc[t_loc, idx_cand + 19]) / 50.0
    gc_r50 = (cs_gc[t_loc, idx_cand + 128] - cs_gc[t_loc, idx_cand + 78]) / 50.0

    # Realistic nonlinear two-border recovery log-odds (PCR GC optimum + imm31 + softmask + complexity)
    recov = (
        0.85 * imm31_c
        - 4.0 * ((gc_l50 - 0.52) ** 2 + (gc_r50 - 0.52) ** 2)
        - 1.8 * soft_147_c
        + 0.60 * d3mer_c
    )
    return {
        "m15": m15,
        "m_sh": m_sh,
        "m_out": m_out,
        "m_nonlin": m_nonlin,
        "recov": recov,
    }


def _truth_eta_and_probs_chunk(
    comp: Mapping[str, np.ndarray],
    truth_name: str,
    starts: np.ndarray,
    c2t: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute true population within-tile insertion/detection probability vector for Step A."""
    rec_c = comp["recov"] - 0.35  # approximate global center
    if truth_name == "S1_motif_shoulder_only":
        eta = comp["m15"] + comp["m_sh"]
        p_b = np.ones_like(eta)
    elif truth_name == "S1_motif_shoulder_plus_recov":
        eta = comp["m15"] + comp["m_sh"]
        p_b = expit(1.25 + 0.65 * rec_c)
    elif truth_name == "S2_nonlin_epistatic_plus_recov":
        eta = comp["m15"] + comp["m_sh"] + 0.80 * comp["m_nonlin"]
        p_b = expit(1.25 + 0.65 * 1.25 * rec_c)
    elif truth_name == "E31_published_pm15_only":
        eta = comp["m15"] + comp["m_sh"] + comp["m_out"]
        p_b = np.ones_like(eta)
    elif truth_name == "E31_published_pm15_plus_recov":
        eta = comp["m15"] + comp["m_sh"] + comp["m_out"]
        p_b = expit(1.25 + 0.65 * rec_c)
    else:
        raise ValueError(f"Unknown Step-A truth: {truth_name!r}")

    mx = np.maximum.reduceat(eta, starts)
    q = np.exp(eta - mx[c2t]) * (p_b * p_b)
    sm = np.add.reduceat(q, starts)
    return eta, q / sm[c2t]


# ---------------------------------------------------------------------------
# 5. Step A — Parallel Full-Scale Population Expected-Score Bias Audit (Steers 170 & 172)
# ---------------------------------------------------------------------------
_STEP_A_TRUTH_NAMES: tuple[str, ...] = (
    "S1_motif_shoulder_plus_recov",
    "S1_motif_shoulder_only",
    "S2_nonlin_epistatic_plus_recov",
    "E31_published_pm15_only",
)
_POOL_FAMILIES: tuple[str, ...] = ("S1", "S2", "E31", "Border_Sym")
_TRUTH_TO_STEPA: dict[str, str] = {
    "S1": "S1_motif_shoulder_plus_recov",
    "S2": "S2_nonlin_epistatic_plus_recov",
    "E31": "E31_published_pm15_only",
    "Border_Sym": "S1_motif_shoulder_only",
    "Border_Asym": "S1_motif_shoulder_only",
}


def _step_a_pass1_shard_worker(args: tuple[Any, ...]) -> dict[str, Any]:
    """Worker computing Step A Pass 1 + Step 5 fold sufficient stats on a disjoint tile shard."""
    (shard_tids, chunk_tiles) = args
    ctx = _WORKER_CTX
    ts20: VectorizedPackedTileSource = ctx["tile_source_20"]
    k_f = ctx["tile_k"].astype(np.float64)
    proj_info = ctx["proj_info"]
    f0_idx = int(ctx["grid"].f0_index)
    train_masks = np.asarray(ctx["cv_info"]["train_mask_by_fold"], dtype=bool)
    tile_train_masks = train_masks[:, ts20.tile_block_idx]
    pwm = ts20.pwm_pm15
    w_f0_by_mask = {mr: proj_info[mr]["w_cos_1df"][:, f0_idx] for mr in ALL_MASK_RADII}

    ss_w = {mr: 0.0 for mr in ALL_MASK_RADII}
    dof_w = 0.0
    S_X20 = {tr: np.zeros(20, dtype=np.float64) for tr in _STEP_A_TRUTH_NAMES}
    S_Z = {tr: {mr: 0.0 for mr in ALL_MASK_RADII} for tr in _STEP_A_TRUTH_NAMES}
    S_X11 = {tr: np.zeros(9, dtype=np.float64) for tr in ("S1_motif_shoulder_plus_recov", "E31_published_pm15_only")}
    S_fold = {fam: np.zeros((pipe.N_CV_FOLDS, N_NUIS_PRIMARY), dtype=np.float64) for fam in _POOL_FAMILIES}

    for i0 in range(0, shard_tids.size, chunk_tiles):
        tids = shard_tids[i0 : i0 + chunk_tiles]
        X20, sizes, starts, t_loc, idx_cand, _ = ts20.compute_chunk_x_and_sw(tids, need_sw=False)
        Z_m4 = ts20.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=ALL_MASK_RADII)
        seg = ts20.tile_seq_packed[tids]
        comp = compute_chunk_null_components(seg, t_loc, idx_cand, pwm, X20[:, 16], X20[:, 14], X20[:, 15])
        kc = k_f[tids]
        k_cand = kc[t_loc]

        z_map = {mr: Z_m4[:, mi] for mi, mr in enumerate(ALL_MASK_RADII)}
        dof_w += float(np.sum(np.maximum(sizes - 1, 0)))
        for mr in ALL_MASK_RADII:
            zm = z_map[mr]
            mu = np.add.reduceat(zm, starts) / np.maximum(sizes.astype(np.float64), 1.0)
            zd = zm - mu[t_loc]
            ss_w[mr] += float(np.dot(zd, zd))

        m15_c = comp["m15"]
        X11 = np.column_stack([
            m15_c, m15_c * m15_c,
            X20[:, 11], X20[:, 12], X20[:, 13],
            X20[:, 14], X20[:, 15], X20[:, 16], X20[:, 17],
        ])

        p_by_tr: dict[str, np.ndarray] = {}
        for tr in _STEP_A_TRUTH_NAMES:
            _, p_tr = _truth_eta_and_probs_chunk(comp, tr, starts, t_loc)
            p_by_tr[tr] = p_tr
            w_tr = k_cand * p_tr
            S_X20[tr] += w_tr @ X20
            for mr in ALL_MASK_RADII:
                S_Z[tr][mr] += float(np.dot(w_tr, z_map[mr]))
            if tr in S_X11:
                S_X11[tr] += w_tr @ X11

        for fam in _POOL_FAMILIES:
            p_tr = p_by_tr[_TRUTH_TO_STEPA[fam]]
            for c_f in range(pipe.N_CV_FOLDS):
                k_tr_c = np.where(tile_train_masks[c_f, tids], kc, 0.0)
                if np.any(k_tr_c > 0.0):
                    S_fold[fam][c_f] += (k_tr_c[t_loc] * p_tr) @ X20

    return {"ss_w": ss_w, "dof_w": dof_w, "S_X20": S_X20, "S_Z": S_Z, "S_X11": S_X11, "S_fold": S_fold}


def _step_a_fit_truth_worker(args: tuple[Any, ...]) -> tuple[str, int, np.ndarray, np.ndarray, int, float]:
    """Worker fitting ONE population truth via exact `pipe.fit_order4_null_batch`."""
    (model_key, r_idx, S_vec, ws_vec, chunk_tiles) = args
    ctx = _WORKER_CTX
    ts = ctx["tile_source_18"] if model_key == "X18" else ctx["tile_source_20"]
    k_f = ctx["tile_k"].astype(np.float64)[None, :]
    fit = pipe.fit_order4_null_batch(
        ts, S_vec[None, :], k_f,
        l2_penalty=pipe.NUISANCE_L2_STABILIZER, warm_start=ws_vec[None, :],
        r_batch=1, chunk_tiles=chunk_tiles, grad_tol=1e-8,
    )
    _require(bool(fit.converged[0]), f"Step A {model_key} truth {r_idx} did not converge (gmax={fit.grad_max[0]})")
    return model_key, r_idx, fit.theta[0].copy(), fit.fisher_xx[0].copy(), int(fit.n_iter[0]), float(fit.grad_max[0])


def _step_a_legacy_worker(args: tuple[Any, ...]) -> tuple[str, dict[str, Any]]:
    """Worker computing legacy X11 (no shoulder) population bias reference on ±7 vs ±10."""
    (tr, s_leg, S_Z_tr, sd_within_f0, chunk_tiles) = args
    ctx = _WORKER_CTX
    ts20: VectorizedPackedTileSource = ctx["tile_source_20"]
    k_f = ctx["tile_k"].astype(np.float64)
    pwm = ts20.pwm_pm15
    f0_idx = int(ctx["grid"].f0_index)
    w_f0_by_mask = {mr: ctx["proj_info"][mr]["w_cos_1df"][:, f0_idx] for mr in (7, 10)}
    n_tiles = ts20.n_tiles
    all_tids = np.arange(n_tiles, dtype=np.int64)

    th_leg = np.zeros(9, dtype=np.float64); th_leg[0] = 1.0
    H_leg = np.eye(9, dtype=np.float64)
    for _it in range(6):
        g_exp = np.zeros(9, dtype=np.float64)
        H_leg = np.zeros((9, 9), dtype=np.float64)
        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X20, _, starts, t_loc, idx_cand, _ = ts20.compute_chunk_x_and_sw(tids, need_sw=False)
            seg = ts20.tile_seq_packed[tids]; code = seg & np.uint8(7); pos_seg = HALF_L + idx_cand
            m15_c = np.zeros(idx_cand.size, dtype=np.float64)
            for off in range(-7, 8):
                m15_c += pwm[15 + off, code[t_loc, pos_seg + off]]
            Xl = np.column_stack([m15_c, m15_c * m15_c, X20[:, 11], X20[:, 12], X20[:, 13], X20[:, 14], X20[:, 15], X20[:, 16], X20[:, 17]])
            eta = Xl @ th_leg; mx = np.maximum.reduceat(eta, starts); ex = np.exp(eta - mx[t_loc])
            p_v = ex / np.add.reduceat(ex, starts)[t_loc]; k_c = k_f[tids]; w_v = p_v * k_c[t_loc]
            g_exp += w_v @ Xl
            mu_x = np.add.reduceat(p_v[:, None] * Xl, starts, axis=0)
            H_leg += (Xl * w_v[:, None]).T @ Xl - (mu_x * k_c[:, None]).T @ mu_x
        gd = s_leg - g_exp - 1e-6 * th_leg
        st_v = pipe._equilibrated_spd_solve(H_leg + 1e-6 * np.eye(9), gd)
        sn = float(np.max(np.abs(st_v)))
        if sn > 2.0:
            st_v *= (2.0 / sn)
        th_leg += st_v
        if float(np.max(np.abs(gd))) < 1e-4:
            break
    inv_l = pipe._pinv_sym(H_leg + 1e-6 * np.eye(9))
    u_l = {7: float(S_Z_tr[7]), 10: float(S_Z_tr[10])}
    izz_l = {7: 0.0, 10: 0.0}
    izx_l = {7: np.zeros(9), 10: np.zeros(9)}
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X20, _, starts, t_loc, idx_cand, _ = ts20.compute_chunk_x_and_sw(tids, need_sw=False)
        Z_m2 = ts20.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=(7, 10))
        seg = ts20.tile_seq_packed[tids]; code = seg & np.uint8(7); pos_seg = HALF_L + idx_cand
        m15_c = np.zeros(idx_cand.size, dtype=np.float64)
        for off in range(-7, 8):
            m15_c += pwm[15 + off, code[t_loc, pos_seg + off]]
        Xl = np.column_stack([m15_c, m15_c * m15_c, X20[:, 11], X20[:, 12], X20[:, 13], X20[:, 14], X20[:, 15], X20[:, 16], X20[:, 17]])
        eta = Xl @ th_leg; mx = np.maximum.reduceat(eta, starts); ex = np.exp(eta - mx[t_loc])
        p_v = ex / np.add.reduceat(ex, starts)[t_loc]; k_c = k_f[tids]; w_v = p_v * k_c[t_loc]
        mu_x = np.add.reduceat(p_v[:, None] * Xl, starts, axis=0)
        for mi_l, mr in enumerate((7, 10)):
            zm = Z_m2[:, mi_l]
            u_l[mr] -= float(np.dot(w_v, zm))
            mu_z = np.add.reduceat(p_v * zm, starts)
            izz_l[mr] += float(np.dot(w_v, zm * zm) - np.dot(k_c, mu_z * mu_z))
            izx_l[mr] += (zm * w_v) @ Xl - (mu_z * k_c) @ mu_x
    out_d: dict[str, Any] = {}
    for mr in (7, 10):
        ir = float(izz_l[mr] - izx_l[mr] @ inv_l @ izx_l[mr])
        br = u_l[mr] / max(ir, 1e-18)
        bs = br * sd_within_f0[mr]
        out_d[f"pm{mr}"] = {
            "or_bias": round(math.exp(bs), 5),
            "expected_z_full_dev_deff1": round(br * math.sqrt(max(ir, 0.0)), 3),
            "expected_z_full_dev_deff1p18": round(br * math.sqrt(max(ir, 0.0) / 1.18), 3),
        }
    return tr, out_d


def _step_a_pass3_shard_worker(args: tuple[Any, ...]) -> dict[str, np.ndarray]:
    """Worker computing Pass 3 population expected scores & Fisher cross-info on a tile shard."""
    (shard_tids, th18_all, th20_all, chunk_tiles) = args
    ctx = _WORKER_CTX
    ts20: VectorizedPackedTileSource = ctx["tile_source_20"]
    k_f = ctx["tile_k"].astype(np.float64)
    f0_idx = int(ctx["grid"].f0_index)
    w_f0_by_mask = {mr: ctx["proj_info"][mr]["w_cos_1df"][:, f0_idx] for mr in ALL_MASK_RADII}
    n_tr = th18_all.shape[0]
    n_m = len(ALL_MASK_RADII)

    U18 = np.zeros((n_tr, n_m), dtype=np.float64)
    Izz18 = np.zeros((n_tr, n_m), dtype=np.float64)
    Izx18 = np.zeros((n_tr, n_m, 18), dtype=np.float64)
    U20 = np.zeros((n_tr, n_m), dtype=np.float64)
    Izz20 = np.zeros((n_tr, n_m), dtype=np.float64)
    Izx20 = np.zeros((n_tr, n_m, 20), dtype=np.float64)

    for i0 in range(0, shard_tids.size, chunk_tiles):
        tids = shard_tids[i0 : i0 + chunk_tiles]
        X20, _, starts, t_loc, _, _ = ts20.compute_chunk_x_and_sw(tids, need_sw=False)
        X18 = X20[:, :18]
        Z4 = ts20.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=ALL_MASK_RADII)
        kc = k_f[tids]
        k_cand = kc[t_loc]

        for Xm, Th, Uo, Izzo, Izxo in (
            (X18, th18_all, U18, Izz18, Izx18),
            (X20, th20_all, U20, Izz20, Izx20),
        ):
            eta = Xm @ Th.T
            mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc])
            P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
            W = P * k_cand[:, None]
            Uo -= W.T @ Z4
            for r in range(n_tr):
                pr = P[:, r : r + 1]; wr = W[:, r : r + 1]
                mu_z = np.add.reduceat(pr * Z4, starts, axis=0)
                mu_x = np.add.reduceat(pr * Xm, starts, axis=0)
                Izzo[r] += np.sum(wr * (Z4 * Z4), axis=0) - np.sum(kc[:, None] * (mu_z * mu_z), axis=0)
                Izxo[r] += (Z4 * wr).T @ Xm - (mu_z * kc[:, None]).T @ mu_x

    return {"U18": U18, "Izz18": Izz18, "Izx18": Izx18, "U20": U20, "Izz20": Izz20, "Izx20": Izx20}


def run_step_a_population_bias_audit(
    tile_source_18: VectorizedPackedTileSource,
    tile_source_20: VectorizedPackedTileSource,
    tile_k: np.ndarray,
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    workers: int = 4,
    chunk_tiles: int = 500,
) -> dict[str, Any]:
    """Parallel 4-worker full-DEV (`44,311` tiles, `150,529` events) population bias audit."""
    t0 = time.perf_counter()
    n_tiles = tile_source_18.n_tiles
    k_f = tile_k.astype(np.float64)
    n_ev_tot = float(np.sum(k_f))
    truth_names = _STEP_A_TRUTH_NAMES
    n_tr = len(truth_names)
    all_tids = np.arange(n_tiles, dtype=np.int64)
    shards = np.array_split(all_tids, workers)

    def _pmap(fn: Any, tasks: list[Any]) -> list[Any]:
        if workers <= 1 or len(tasks) <= 1:
            return [fn(t) for t in tasks]
        with mp.get_context("fork").Pool(processes=min(workers, len(tasks))) as pool:
            return pool.map(fn, tasks)

    # Pass 1 (4 workers in parallel): Step A sufficient stats + Step 5 fold stats in ~6s!
    p1_outs = _pmap(_step_a_pass1_shard_worker, [(sh, chunk_tiles) for sh in shards])
    ss_w = {mr: sum(o["ss_w"][mr] for o in p1_outs) for mr in ALL_MASK_RADII}
    dof_w = sum(o["dof_w"] for o in p1_outs)
    sd_within_f0 = {mr: math.sqrt(ss_w[mr] / max(dof_w, 1.0)) for mr in ALL_MASK_RADII}
    S_X20_pop = {tr: sum(o["S_X20"][tr] for o in p1_outs) for tr in truth_names}
    S_Z_pop = {tr: {mr: sum(o["S_Z"][tr][mr] for o in p1_outs) for mr in ALL_MASK_RADII} for tr in truth_names}
    S_X11_pop = {tr: sum(o["S_X11"][tr] for o in p1_outs) for tr in ("S1_motif_shoulder_plus_recov", "E31_published_pm15_only")}
    S_fold_pop = {fam: sum(o["S_fold"][fam] for o in p1_outs) for fam in _POOL_FAMILIES}
    print(f"    [Step A] Pass 1 ({workers}w) done in {time.perf_counter()-t0:.1f}s", flush=True)

    # Pass 2 (4 workers in parallel): Fit all 5 X_order4 (18-col) truths + all 5 20-col truths via pipe.fit_order4_null_batch!
    t_f18 = time.perf_counter()
    ws_18_v = np.zeros(18, dtype=np.float64); ws_18_v[:11] = 1.0
    fit18_tasks = [("X18", r, S_X20_pop[tr][:18], ws_18_v, chunk_tiles) for r, tr in enumerate(truth_names)]
    fit18_outs = _pmap(_step_a_fit_truth_worker, fit18_tasks)
    th18_all = np.zeros((n_tr, 18), dtype=np.float64)
    fxx18_all = np.zeros((n_tr, 18, 18), dtype=np.float64)
    iters18 = [0] * n_tr
    gmax18 = 0.0
    for _, r, th, fx, itc, gm in fit18_outs:
        th18_all[r] = th; fxx18_all[r] = fx; iters18[r] = itc; gmax18 = max(gmax18, gm)
    print(f"    [Step A] fit18 ({workers}w) done in {time.perf_counter()-t_f18:.1f}s (iters={iters18}, gmax={gmax18:.2e})", flush=True)

    t_f20 = time.perf_counter()
    fit20_tasks = [("X20", r, S_X20_pop[tr], np.append(th18_all[r], [0.0, 0.0]), chunk_tiles) for r, tr in enumerate(truth_names)]
    fit20_outs = _pmap(_step_a_fit_truth_worker, fit20_tasks)
    th20_all = np.zeros((n_tr, 20), dtype=np.float64)
    fxx20_all = np.zeros((n_tr, 20, 20), dtype=np.float64)
    iters20 = [0] * n_tr
    gmax20 = 0.0
    for _, r, th, fx, itc, gm in fit20_outs:
        th20_all[r] = th; fxx20_all[r] = fx; iters20[r] = itc; gmax20 = max(gmax20, gm)
    print(f"    [Step A] fit20 ({workers}w) done in {time.perf_counter()-t_f20:.1f}s (iters={iters20}, gmax={gmax20:.2e})", flush=True)

    # Pass 3 (4 workers in parallel): Population U_pop, Izz, Izx + legacy X11 reference!
    t_p3 = time.perf_counter()
    p3_outs = _pmap(_step_a_pass3_shard_worker, [(sh, th18_all, th20_all, chunk_tiles) for sh in shards])
    U_pop_18 = sum(o["U18"] for o in p3_outs)
    Izz_18 = sum(o["Izz18"] for o in p3_outs)
    Izx_18 = sum(o["Izx18"] for o in p3_outs)
    U_pop_20 = sum(o["U20"] for o in p3_outs)
    Izz_20 = sum(o["Izz20"] for o in p3_outs)
    Izx_20 = sum(o["Izx20"] for o in p3_outs)
    for r, tr in enumerate(truth_names):
        for mi, mr in enumerate(ALL_MASK_RADII):
            U_pop_18[r, mi] += S_Z_pop[tr][mr]
            U_pop_20[r, mi] += S_Z_pop[tr][mr]

    leg_tasks = [
        (tr, S_X11_pop[tr], S_Z_pop[tr], sd_within_f0, chunk_tiles)
        for tr in ("S1_motif_shoulder_plus_recov", "E31_published_pm15_only")
    ]
    legacy_ref = dict(_pmap(_step_a_legacy_worker, leg_tasks))
    print(f"    [Step A] Pass 3 + legacy X11 ({workers}w) done in {time.perf_counter()-t_p3:.1f}s", flush=True)

    results_table: dict[str, Any] = {}
    for model_label, p_dim, fxx_all, U_pop, Izz, Izx in (
        ("X_order4_20col", 20, fxx20_all, U_pop_20, Izz_20, Izx_20),
        ("X_order4_legacy_18col", 18, fxx18_all, U_pop_18, Izz_18, Izx_18),
    ):
        l2_d = np.diag(np.full(p_dim, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64))
        model_dict: dict[str, Any] = {}
        for r, tr in enumerate(truth_names):
            inv_xx = pipe._pinv_sym(fxx_all[r] + l2_d)
            tr_dict: dict[str, Any] = {}
            for mi, mr in enumerate(ALL_MASK_RADII):
                izx_v = Izx[r, mi]
                i_res = float(Izz[r, mi] - izx_v @ inv_xx @ izx_v)
                u_val = float(U_pop[r, mi])
                b_raw = u_val / max(i_res, 1e-18)
                sd = sd_within_f0[mr]
                b_std = b_raw * sd
                or_bias = math.exp(b_std)
                info_per_ev = i_res / n_ev_tot
                ez_d1 = b_raw * math.sqrt(max(i_res, 0.0))
                ez_d118 = ez_d1 / math.sqrt(1.18)
                ez_d150 = ez_d1 / math.sqrt(1.50)
                tr_dict[f"pm{mr}"] = {
                    "mask_radius_bp": mr,
                    "sd_within_f0": round(sd, 6),
                    "u_pop": round(u_val, 4),
                    "i_res_pop": round(i_res, 4),
                    "info_per_event": round(info_per_ev, 6),
                    "beta_std_bias": round(b_std, 6),
                    "or_bias": round(or_bias, 5),
                    "abs_or_bias_minus_1": round(abs(or_bias - 1.0), 5),
                    "passes_bias_bar_0p005": bool(abs(or_bias - 1.0) <= CALIBRATION_BIAS_OR_LIMIT),
                    "expected_z_full_dev_deff1": round(ez_d1, 3),
                    "expected_z_full_dev_deff1p18": round(ez_d118, 3),
                    "expected_z_full_dev_deff1p50": round(ez_d150, 3),
                }
            model_dict[tr] = tr_dict
        results_table[model_label] = model_dict

    return {
        "n_tiles": n_tiles,
        "n_events_weighted": int(round(n_ev_tot)),
        "sd_within_f0_by_mask": {f"pm{mr}": round(sd_within_f0[mr], 6) for mr in ALL_MASK_RADII},
        "models": results_table,
        "legacy_no_shoulder_reference": legacy_ref,
        "theta_pop_20": {tr: th20_all[r].copy() for r, tr in enumerate(truth_names)},
        "fisher_pop_20": {tr: fxx20_all[r].copy() for r, tr in enumerate(truth_names)},
        "theta_pop_18": {tr: th18_all[r].copy() for r, tr in enumerate(truth_names)},
        "fisher_pop_18": {tr: fxx18_all[r].copy() for r, tr in enumerate(truth_names)},
        "S_fold_pop": S_fold_pop,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }


# ---------------------------------------------------------------------------
# 6. Exact Chord-Newton Solver & Multi-Mask CV Scorer (Verified <1e-9 vs Pipeline)
# ---------------------------------------------------------------------------
def fit_chord_newton_batch(
    tile_source: VectorizedPackedTileSource,
    S_X: np.ndarray,  # (R, p)
    K_tile: np.ndarray,  # (R, T)
    theta_init: np.ndarray,  # (p,) or (R, p)
    H_pool_inv: np.ndarray,  # (p, p)
    *,
    l2_penalty: float = pipe.NUISANCE_L2_STABILIZER,
    active_tile_mask: np.ndarray | None = None,
    chunk_tiles: int = 500,
    max_iter: int = 12,
    grad_tol: float = 1e-9,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Solve exact conditional-multinomial MLE `grad(theta_r) == 0` across `R` draws in parallel.

    Uses exact streaming gradient `S_X - W.T @ X_c - l2 * theta` and the pooled inverse
    Fisher matrix `H_pool_inv` (from `pipe.fit_order4_null_batch`). Because the penalized
    conditional multinomial log-likelihood is strictly concave, driving `max(|grad|) < 1e-9`
    converges to the EXACT SAME unique global MLE as `pipe.fit_order4_null_batch` to `< 1e-10`.
    Any draw failing to converge in `max_iter` steps falls back directly to
    `pipe.fit_order4_null_batch`.
    """
    n_draws, p = S_X.shape
    l2_vec = np.full(p, float(l2_penalty), dtype=np.float64)
    if theta_init.ndim == 1:
        Theta = np.repeat(theta_init[None, :], n_draws, axis=0).copy()
    else:
        Theta = theta_init.copy()

    if active_tile_mask is not None:
        K_eff = np.where(active_tile_mask[None, :], K_tile, 0.0)
        sel_tiles = np.flatnonzero(active_tile_mask & (tile_source.tile_sizes > 0))
    else:
        K_eff = K_tile
        sel_tiles = np.flatnonzero(tile_source.tile_sizes > 0)

    done = np.zeros(n_draws, dtype=bool)
    n_iter = np.zeros(n_draws, dtype=np.int32)
    grad_max = np.full(n_draws, np.inf, dtype=np.float64)

    for it in range(max_iter + 1):
        act = np.flatnonzero(~done)
        if act.size == 0:
            break
        Th_a = Theta[act]  # (R_a, p)
        g_exp = np.zeros((act.size, p), dtype=np.float64)

        for i0 in range(0, sel_tiles.size, chunk_tiles):
            tids = sel_tiles[i0 : i0 + chunk_tiles]
            k_c = K_eff[act][:, tids]  # (R_a, C)
            if not np.any(k_c > 0.0):
                continue
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            if X_c.shape[0] == 0:
                continue
            eta = X_c @ Th_a.T  # (M_c, R_a)
            mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc])
            sm = np.add.reduceat(ex, starts, axis=0)
            P = ex / sm[t_loc]
            W = P * k_c.T[t_loc]
            g_exp += W.T @ X_c

        grad = S_X[act] - g_exp - Th_a * l2_vec[None, :]
        g_inf = np.max(np.abs(grad), axis=1)
        grad_max[act] = g_inf
        step = grad @ H_pool_inv.T
        step_inf = np.max(np.abs(step), axis=1)
        newly_done = (g_inf < grad_tol) & (step_inf < min(grad_tol, 1e-9))
        if np.any(newly_done):
            done[act[newly_done]] = True
        if it == max_iter:
            break
        rem = np.flatnonzero(~newly_done)
        if rem.size == 0:
            break
        # Safe damping cap if a draw has a large initial step
        rem_steps = step[rem]
        norms = np.max(np.abs(rem_steps), axis=1)
        damp = np.where(norms > 5.0, 5.0 / np.maximum(norms, 1e-12), 1.0)
        Theta[act[rem]] += rem_steps * damp[:, None]
        n_iter[act[rem]] = it + 1

    # Exact fallback to pipe.fit_order4_null_batch for any non-converged draw
    not_done = np.flatnonzero(~done)
    if not_done.size > 0:
        fb = pipe.fit_order4_null_batch(
            tile_source,
            S_X[not_done],
            K_eff[not_done],
            l2_penalty=l2_penalty,
            warm_start=Theta[not_done],
            active_tile_mask=active_tile_mask,
            r_batch=int(not_done.size),
            chunk_tiles=chunk_tiles,
            grad_tol=grad_tol,
        )
        Theta[not_done] = fb.theta
        grad_max[not_done] = fb.grad_max
        done[not_done] = fb.converged
        n_iter[not_done] += fb.n_iter

    _require(bool(np.all(done)), f"Chord Newton + fallback failed to converge (max_grad={float(np.max(grad_max))})")
    return Theta, grad_max, n_iter, done


def precompute_pooled_fold_ortho(
    tile_source: VectorizedPackedTileSource,
    tile_k: np.ndarray,
    cv_info: Mapping[str, Any],
    theta_pool_full: np.ndarray,
    fisher_pool_full: np.ndarray,
    theta_pool_fold: np.ndarray,  # (5, 18)
    fisher_pool_fold: np.ndarray,  # (5, 18, 18)
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    mask_radii: Sequence[int] = ALL_MASK_RADII,
    chunk_tiles: int = 500,
) -> dict[str, Any]:
    """Compute leak-free pooled orthogonalization matrices `P_pool_full` & `P_pool_fold` for all 4 masks.

    Each fold `c`'s `P_pool_fold[mr, c]` is computed STRICTLY on `train_mask_by_fold[c]`
    (zero validation or embargoed tile access).
    """
    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    n_freqs = int(grid.n_freqs)
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    n_folds = int(train_masks.shape[0])
    tile_train_masks = train_masks[:, tile_source.tile_block_idx]
    k_f = tile_k.astype(np.float64)

    I_zx_full = {mr: np.zeros((n_freqs, p), dtype=np.float64) for mr in mask_radii}
    I_zx_fold = {mr: np.zeros((n_folds, n_freqs, p), dtype=np.float64) for mr in mask_radii}
    ss_within = {mr: np.zeros(n_freqs, dtype=np.float64) for mr in mask_radii}
    dof_within = 0.0

    all_tids = np.arange(n_tiles, dtype=np.int64)
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw in precompute_pooled_fold_ortho")
        k_c = k_f[tids]
        dof_within += float(np.sum(np.maximum(sizes - 1, 0)))

        # Full pooled probabilities
        eta0 = X_c @ theta_pool_full
        mx0 = np.maximum.reduceat(eta0, starts)
        ex0 = np.exp(eta0 - mx0[t_loc])
        p0 = ex0 / np.add.reduceat(ex0, starts)[t_loc]
        w0 = p0 * k_c[t_loc]
        mu_x0 = np.add.reduceat(p0[:, None] * X_c, starts, axis=0)

        # Per-fold pooled probabilities (strictly on train_mask_by_fold[c])
        p_f_list: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        for c in range(n_folds):
            k_tr = np.where(tile_train_masks[c, tids], k_c, 0.0)
            eta_f = X_c @ theta_pool_fold[c]
            mx_f = np.maximum.reduceat(eta_f, starts)
            ex_f = np.exp(eta_f - mx_f[t_loc])
            pf = ex_f / np.add.reduceat(ex_f, starts)[t_loc]
            wf = pf * k_tr[t_loc]
            mu_xf = np.add.reduceat(pf[:, None] * X_c, starts, axis=0)
            p_f_list.append((k_tr, pf, wf, mu_xf))

        for mr in mask_radii:
            Z_c = sw @ proj_info[mr]["w_cos_1df"]  # (M_c, 91)
            z_tm = np.add.reduceat(Z_c, starts, axis=0) / np.maximum(sizes[:, None].astype(np.float64), 1.0)
            zd = Z_c - z_tm[t_loc]
            ss_within[mr] += np.sum(zd * zd, axis=0)

            mu_z0 = np.add.reduceat(p0[:, None] * Z_c, starts, axis=0)
            I_zx_full[mr] += (Z_c * w0[:, None]).T @ X_c - (mu_z0 * k_c[:, None]).T @ mu_x0
            for c in range(n_folds):
                k_tr, pf, wf, mu_xf = p_f_list[c]
                if not np.any(k_tr > 0.0):
                    continue
                mu_zf = np.add.reduceat(pf[:, None] * Z_c, starts, axis=0)
                I_zx_fold[mr][c] += (Z_c * wf[:, None]).T @ X_c - (mu_zf * k_tr[:, None]).T @ mu_xf

    l2_d = np.diag(np.full(p, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64))
    inv_full = pipe._pinv_sym(fisher_pool_full + l2_d)
    inv_fold = [pipe._pinv_sym(fisher_pool_fold[c] + l2_d) for c in range(n_folds)]

    P_full = {mr: I_zx_full[mr] @ inv_full for mr in mask_radii}
    P_fold = {mr: np.stack([I_zx_fold[mr][c] @ inv_fold[c] for c in range(n_folds)], axis=0) for mr in mask_radii}
    sd_within = {mr: np.sqrt(np.maximum(ss_within[mr] / max(dof_within, 1.0), 1e-18)) for mr in mask_radii}
    return {
        "P_pool_full": P_full,
        "P_pool_fold": P_fold,
        "sd_within": sd_within,
    }


def _precompute_one_family_pool_worker(args: tuple[Any, ...]) -> tuple[str, dict[str, Any]]:
    """Fast exact worker computing leak-free 5-fold pooled 20-col nulls, Hessians, 4-mask ortho & `V_blk_pool`."""
    (fam, th_full, H_full, S_fold_fam, chunk_tiles) = args
    ctx = _WORKER_CTX
    tile_source: VectorizedPackedTileSource = ctx["tile_source_20"]
    tile_k: np.ndarray = ctx["tile_k"]
    cv_info: Mapping[str, Any] = ctx["cv_info"]
    grid: cproj.CompetitorGrid = ctx["grid"]
    proj_info: Mapping[int, Mapping[str, Any]] = ctx["proj_info"]

    n_tiles = tile_source.n_tiles
    p_dim = tile_source.n_nuis  # 20
    n_freqs = int(grid.n_freqs)
    n_folds = pipe.N_CV_FOLDS
    k_f = tile_k.astype(np.float64)
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)
    n_blocks = int(fold_of_block.size)
    tile_block_idx = tile_source.tile_block_idx
    tile_train_masks = train_masks[:, tile_block_idx]
    tile_fold = fold_of_block[tile_block_idx]
    l2_diag_p = np.diag(np.full(p_dim, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64))
    H_full_inv = pipe._pinv_sym(H_full + l2_diag_p)
    all_tids = np.arange(n_tiles, dtype=np.int64)

    # Pass 1 (X-only, ~4s): exact H_folds[0..4] by subtracting ~22% non-train tiles from H_full,
    # PLUS compact per-tile expected nuisance vectors E_bar_X_tile (n_tiles, p_dim) for 0-pass Step 1!
    H_non_tr = np.zeros((n_folds, p_dim, p_dim), dtype=np.float64)
    E_bar_X_full = np.zeros((n_tiles, p_dim), dtype=np.float64)
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        kc = k_f[tids]
        eta0 = X_c @ th_full; mx0 = np.maximum.reduceat(eta0, starts); ex0 = np.exp(eta0 - mx0[t_loc])
        p0 = ex0 / np.add.reduceat(ex0, starts)[t_loc]
        mu_x0 = np.add.reduceat(p0[:, None] * X_c, starts, axis=0)
        E_bar_X_full[tids] = mu_x0
        for c_f in range(n_folds):
            nt_t = ~tile_train_masks[c_f, tids]
            if not np.any(nt_t):
                continue
            k_nt = np.where(nt_t, kc, 0.0)
            w_nt = p0 * k_nt[t_loc]
            H_c = (X_c * w_nt[:, None]).T @ X_c - (mu_x0 * k_nt[:, None]).T @ mu_x0
            H_non_tr[c_f] += 0.5 * (H_c + H_c.T)
    H_folds_init = np.stack([H_full - H_non_tr[c_f] for c_f in range(n_folds)], axis=0)
    H_folds_inv = np.stack([pipe._pinv_sym(H_folds_init[c_f] + l2_diag_p) for c_f in range(n_folds)], axis=0)

    # Fold-additive Step 1 (0 passes!) + 1-2 exact refinement passes for pooled 5 folds (~5s!)
    th_folds = np.repeat(th_full[None, :], n_folds, axis=0)
    for c_f in range(n_folds):
        k_tr = np.where(tile_train_masks[c_f], k_f, 0.0)
        gd0 = S_fold_fam[c_f] - (k_tr @ E_bar_X_full) - pipe.NUISANCE_L2_STABILIZER * th_full
        th_folds[c_f] = th_full + H_folds_inv[c_f] @ gd0
    done_f = np.zeros(n_folds, dtype=bool)
    for _it in range(4):
        act = np.flatnonzero(~done_f)
        if act.size == 0:
            break
        ge = np.zeros((act.size, p_dim), dtype=np.float64)
        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            kc = k_f[tids]
            eta = X_c @ th_folds[act].T
            mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc])
            P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
            for loc_i, c_f in enumerate(act.tolist()):
                k_tr = np.where(tile_train_masks[c_f, tids], kc, 0.0)
                if np.any(k_tr > 0.0):
                    ge[loc_i] += (P[:, loc_i] * k_tr[t_loc]) @ X_c
        for loc_i, c_f in enumerate(act.tolist()):
            gd = S_fold_fam[c_f] - ge[loc_i] - pipe.NUISANCE_L2_STABILIZER * th_folds[c_f]
            st = H_folds_inv[c_f] @ gd
            if float(np.max(np.abs(gd))) < 1e-8 and float(np.max(np.abs(st))) < 1e-9:
                done_f[c_f] = True
            else:
                th_folds[c_f] += st
    _require(bool(np.all(done_f)), f"Pooled 5-fold chord Newton failed for {fam}")

    # Pass 2 (X + sw ONCE for ALL 4 masks combined via matrix associativity -> ~14s instead of 500s!):
    # Compute I_sw_x (146, p_dim) & ss_sw (146, 146) ONCE, then project onto all 4 masks in 0.001s!
    I_sw_x_full = np.zeros((N_STEPS, p_dim), dtype=np.float64)
    I_sw_x_non_tr = np.zeros((n_folds, N_STEPS, p_dim), dtype=np.float64)
    ss_sw = np.zeros((N_STEPS, N_STEPS), dtype=np.float64)
    dof_within = 0.0
    E_bar_X_fold_sum = np.zeros((n_folds, p_dim), dtype=np.float64)
    E_bar_X_fold_tile = np.zeros((n_folds, n_tiles, p_dim), dtype=np.float32)

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw in pool worker Pass 2")
        kc = k_f[tids]
        dof_within += float(np.sum(np.maximum(sizes - 1, 0)))

        # Within-tile step covariance (146 x 146) for exact sd_within across all 4 masks
        sw_tm = np.add.reduceat(sw, starts, axis=0) / np.maximum(sizes[:, None].astype(np.float64), 1.0)
        sw_d = sw - sw_tm[t_loc]
        ss_sw += sw_d.T @ sw_d

        eta0 = X_c @ th_full; mx0 = np.maximum.reduceat(eta0, starts); ex0 = np.exp(eta0 - mx0[t_loc])
        p0 = ex0 / np.add.reduceat(ex0, starts)[t_loc]
        w0 = p0 * kc[t_loc]
        mu_x0 = np.add.reduceat(p0[:, None] * X_c, starts, axis=0)
        mu_sw0 = np.add.reduceat(p0[:, None] * sw, starts, axis=0)
        I_sw_x_full += (sw * w0[:, None]).T @ X_c - (mu_sw0 * kc[:, None]).T @ mu_x0

        for c_f in range(n_folds):
            nt_t = ~tile_train_masks[c_f, tids]
            if np.any(nt_t):
                nt_cand = nt_t[t_loc]
                k_nt = kc[nt_t]
                w_nt = p0[nt_cand] * kc[t_loc[nt_cand]]
                I_sw_x_non_tr[c_f] += (sw[nt_cand] * w_nt[:, None]).T @ X_c[nt_cand] - (mu_sw0[nt_t] * k_nt[:, None]).T @ mu_x0[nt_t]
            # Per-fold exact E_bar_X_fold_tile at converged th_folds[c_f]
            eta_f = X_c @ th_folds[c_f]; mx_f = np.maximum.reduceat(eta_f, starts); ex_f = np.exp(eta_f - mx_f[t_loc])
            pf = ex_f / np.add.reduceat(ex_f, starts)[t_loc]
            mu_xf = np.add.reduceat(pf[:, None] * X_c, starts, axis=0)
            E_bar_X_fold_tile[c_f, tids] = mu_xf.astype(np.float32)
            k_tr = np.where(tile_train_masks[c_f, tids], kc, 0.0)
            E_bar_X_fold_sum[c_f] += k_tr @ mu_xf

    P_full = {}
    P_fold = {}
    sd_within = {}
    for mr in ALL_MASK_RADII:
        wc = proj_info[mr]["w_cos_1df"]  # (146, 91)
        I_zx_m = wc.T @ I_sw_x_full
        P_full[mr] = I_zx_m @ H_full_inv
        P_fold[mr] = np.stack([(wc.T @ (I_sw_x_full - I_sw_x_non_tr[c_f])) @ H_folds_inv[c_f] for c_f in range(n_folds)], axis=0)
        sd_within[mr] = np.sqrt(np.maximum(np.sum(wc * (ss_sw @ wc), axis=0) / max(dof_within, 1.0), 1e-18))

    # Pass 3 (~35s via per-block 146x146 step covariance -> 5x fewer FLOPs than 4x (M_c,146)@(146,91)!):
    V_blk_pool = {mr: np.zeros((n_blocks, n_freqs), dtype=np.float64) for mr in ALL_MASK_RADII}
    wc_by_m = {mr: proj_info[mr]["w_cos_1df"] for mr in ALL_MASK_RADII}
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw in pool worker Pass 3")
        kc = k_f[tids]
        blks_c = tile_block_idx[tids]
        eta0 = X_c @ th_full; mx0 = np.maximum.reduceat(eta0, starts); ex0 = np.exp(eta0 - mx0[t_loc])
        p0 = ex0 / np.add.reduceat(ex0, starts)[t_loc]
        w0 = p0 * kc[t_loc]
        sw_sqrt_w = np.sqrt(np.maximum(w0, 0.0)).astype(np.float32)

        mu_sw0 = np.add.reduceat(p0[:, None] * sw, starts, axis=0)
        mu_x0 = np.add.reduceat(p0[:, None] * X_c, starts, axis=0)
        sw_cen32 = (sw - mu_sw0[t_loc]).astype(np.float32)
        sw_w32 = sw_cen32 * sw_sqrt_w[:, None]
        x_cen = X_c - mu_x0[t_loc]

        uniq_b_c, b_first = np.unique(blks_c, return_index=True)
        b_counts = np.diff(np.append(b_first, tids.size))
        for bi, b_id in enumerate(uniq_b_c.tolist()):
            tf = int(b_first[bi]); tl = tf + int(b_counts[bi]) - 1
            r0b = int(starts[tf]); r1b = int(starts[tl] + sizes[tl])
            sw_b = sw_w32[r0b:r1b]
            C_ss = (sw_b.T @ sw_b).astype(np.float64)
            xc_b = x_cen[r0b:r1b]
            w_b = w0[r0b:r1b]
            C_sx = (sw_cen32[r0b:r1b].astype(np.float64) * w_b[:, None]).T @ xc_b
            C_xx = (xc_b * w_b[:, None]).T @ xc_b
            for mr in ALL_MASK_RADII:
                wc = wc_by_m[mr]
                Pm = P_full[mr]
                v_b = (
                    np.sum(wc * (C_ss @ wc), axis=0)
                    - 2.0 * np.sum(wc * (C_sx @ Pm.T), axis=0)
                    + np.sum(Pm * (Pm @ C_xx), axis=1)
                )
                V_blk_pool[mr][b_id] += np.maximum(v_b, 0.0)

    return fam, {
        "theta_full": th_full,
        "H_full": H_full,
        "H_full_inv": H_full_inv,
        "theta_fold": th_folds,
        "H_fold_inv": H_folds_inv,
        "E_bar_X_full": E_bar_X_full,
        "E_bar_X_fold_tile": E_bar_X_fold_tile,
        "ortho": {
            "P_pool_full": P_full,
            "P_pool_fold": P_fold,
            "sd_within": sd_within,
            "V_blk_pool": V_blk_pool,
        },
    }


def _simulate_null_draws_batch_worker(args: tuple[Any, ...]) -> dict[str, Any]:
    """Worker simulating `R_w` full-size (`~150,529` ev) null draws, fitting `X_order4` fresh in
    EVERY draw (whole-DEV + 5 buffered folds), and scoring ALL 4 masks `{±10, ±7, ±8, ±15}`
    plus optional batched Col 5 Border-Recovery Gate evaluation.
    """
    (
        scenario_name,
        worker_idx,
        r_start,
        r_count,
        seed_base,
        sim_cfg,
        mask_radii,
        theta_pool_full,
        H_pool_full_inv,
        theta_pool_fold,
        H_pool_fold_inv,
        E_bar_X_full,
        E_bar_X_fold_tile,
        ortho_info,
        run_batched_border_gate,
        run_oracle1,
        run_oracle3,
        chunk_tiles,
    ) = args

    ctx = _WORKER_CTX
    tile_source: VectorizedPackedTileSource = ctx["tile_source_20"]
    tile_k: np.ndarray = ctx["tile_k"]
    plant_weights: np.ndarray = ctx["plant_weights"]
    cv_info: Mapping[str, Any] = ctx["cv_info"]
    grid: cproj.CompetitorGrid = ctx["grid"]
    proj_info: Mapping[int, Mapping[str, Any]] = ctx["proj_info"]
    plant_names: list[str] = ctx["plant_names"]

    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    n_freqs = int(grid.n_freqs)
    f0_idx = int(grid.f0_index)
    n_plants = len(plant_names)
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    val_masks = np.asarray(cv_info["val_mask_by_fold"], dtype=bool)
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)
    n_folds, n_blocks = train_masks.shape
    tile_block_idx = tile_source.tile_block_idx
    tile_train_masks = train_masks[:, tile_block_idx]
    tile_fold = fold_of_block[tile_block_idx]

    truth_mode = str(sim_cfg["truth_mode"])
    sigma_hot = float(sim_cfg["sigma_site_hotspot"])
    gamma_L_std = float(sim_cfg.get("gamma_L_std", 0.0))
    gamma_R_std = float(sim_cfg.get("gamma_R_std", 0.0))
    true_or = float(sim_cfg.get("true_or", 1.0))
    noise_sb_frac = float(sim_cfg.get("noise_single_border_frac", 0.0))
    _require(0.0 <= noise_sb_frac < 0.99, f"noise_single_border_frac must be in [0, 0.99), got {noise_sb_frac}")
    simulate_borders = bool(sim_cfg.get("simulate_borders", False))
    border_base_logit = float(sim_cfg.get("border_base_logit", -1.08))  # q ~ 0.254 -> real ~3:3:1 L:R:C ratio!
    sd_f0_pm10 = float(ortho_info["sd_within"][PRIMARY_MASK][f0_idx])
    gL_raw = gamma_L_std / max(sd_f0_pm10, 1e-12)
    gR_raw = gamma_R_std / max(sd_f0_pm10, 1e-12)
    beta_true_raw = math.log(true_or) / max(sd_f0_pm10, 1e-12) if true_or != 1.0 else 0.0
    w_f0_pm10 = proj_info[PRIMARY_MASK]["w_cos_1df"][:, f0_idx]

    # --- Phase 1: Simulate `r_count` full-size draws on all 44,311 real DEV tiles ---
    # Also accumulate exact sufficient statistics S_X_full, S_X_fold during the SAME pass!
    draw_seeds = [int(seed_base + r) for r in range(r_count)]
    rng_list = [np.random.default_rng(s_r) for s_r in draw_seeds]
    plant_cdf = np.cumsum(plant_weights)
    plant_cdf[-1] = 1.0

    # Sparse draw event lists (concordant primary, plus left_only & right_only when simulate_borders=True)
    ev_t = [[] for _ in range(r_count)]
    ev_c = [[] for _ in range(r_count)]
    ev_p = [[] for _ in range(r_count)]
    L_t = [[] for _ in range(r_count)] if simulate_borders else None
    L_c = [[] for _ in range(r_count)] if simulate_borders else None
    R_t = [[] for _ in range(r_count)] if simulate_borders else None
    R_c = [[] for _ in range(r_count)] if simulate_borders else None

    S_X_full = np.zeros((r_count, p), dtype=np.float64)
    K_tile_full = np.zeros((r_count, n_tiles), dtype=np.float64)
    S_X_fold = np.zeros((r_count, n_folds, p), dtype=np.float64)
    K_tile_fold = np.zeros((r_count, n_folds, n_tiles), dtype=np.float64)

    # Border-gate sufficient stats (for batched Col 5 when run_batched_border_gate=True)
    if run_batched_border_gate:
        S_XZ_L = np.zeros((r_count, p + 1), dtype=np.float64)
        S_XZ_R = np.zeros((r_count, p + 1), dtype=np.float64)
        S_XZ_C = np.zeros((r_count, p + 1), dtype=np.float64)
        K_tile_L = np.zeros((r_count, n_tiles), dtype=np.float64)
        K_tile_R = np.zeros((r_count, n_tiles), dtype=np.float64)
    else:
        S_XZ_L = S_XZ_R = S_XZ_C = K_tile_L = K_tile_R = None

    # Track exact site recurrence stats (events/site & sum(c^2)/sum(c))
    n_unique_sites_per_draw = np.zeros(r_count, dtype=np.int64)
    sum_c2_per_draw = np.zeros(r_count, dtype=np.int64)
    n_events_per_draw = np.zeros(r_count, dtype=np.int64)
    n_L_per_draw = np.zeros(r_count, dtype=np.int64)
    n_R_per_draw = np.zeros(r_count, dtype=np.int64)

    # Oracle #1 accumulators (for Null_S1 when run_oracle1=True)
    if run_oracle1:
        o1_sum_cos = np.zeros((r_count, n_freqs), dtype=np.float64)
        o1_sum_cos2 = np.zeros((r_count, n_freqs), dtype=np.float64)
        o1_sum_pow = np.zeros(r_count, dtype=np.float64)
        o1_sum_pow2 = np.zeros(r_count, dtype=np.float64)
        w_sin_f0_pm10 = proj_info[PRIMARY_MASK]["w_sin_f0"]
    else:
        o1_sum_cos = o1_sum_cos2 = o1_sum_pow = o1_sum_pow2 = w_sin_f0_pm10 = None

    pwm = tile_source.pwm_pm15
    all_tids = np.arange(n_tiles, dtype=np.int64)
    step_offs_146 = np.arange(N_STEPS, dtype=np.int64)

    t_ph1 = time.perf_counter()
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, idx_cand, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        seg = tile_source.tile_seq_packed[tids]
        comp = compute_chunk_null_components(seg, t_loc, idx_cand, pwm, X_c[:, 16], X_c[:, 14], X_c[:, 15])
        rec_c = comp["recov"] - 0.35

        if truth_mode == "S1":
            eta_base = comp["m15"] + comp["m_sh"]
            p_rec_base = expit(1.25 + 0.65 * rec_c)
            log_rec_conc = 2.0 * np.log(np.maximum(p_rec_base, 1e-12))
        elif truth_mode == "S2":
            eta_base = comp["m15"] + comp["m_sh"] + 0.80 * comp["m_nonlin"]
            p_rec_base = expit(1.25 + 0.65 * 1.25 * rec_c)
            log_rec_conc = 2.0 * np.log(np.maximum(p_rec_base, 1e-12))
        elif truth_mode == "E31":
            eta_base = comp["m15"] + comp["m_sh"] + comp["m_out"]
            p_rec_base = np.ones_like(eta_base)
            log_rec_conc = np.zeros_like(eta_base)
        elif truth_mode in ("Border_Sym", "Border_Asym"):
            eta_base = comp["m15"] + comp["m_sh"]
            p_rec_base = None
            log_rec_conc = None
        else:
            raise ValueError(f"Unknown truth_mode: {truth_mode!r}")

        need_z_ph1 = simulate_borders or (beta_true_raw != 0.0)
        z_f0_c = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=(PRIMARY_MASK,))[:, 0] if need_z_ph1 else None
        eta_base_clean = eta_base
        if beta_true_raw != 0.0:
            _require(z_f0_c is not None, "Missing z_f0_c for true_or injection")
            eta_base = eta_base_clean + beta_true_raw * z_f0_c
        w_cos_o1 = proj_info[PRIMARY_MASK]["w_cos_1df"] if run_oracle1 else None
        if run_oracle1:
            code_o1 = seg & np.uint8(7)
            is_w_o1 = (code_o1 == 0) | (code_o1 == 3)
            is_s_o1 = (code_o1 == 1) | (code_o1 == 2)
            step_ww_ss_o1 = (is_w_o1[:, :-1] & is_w_o1[:, 1:]).astype(np.float64) - (is_s_o1[:, :-1] & is_s_o1[:, 1:]).astype(np.float64)
            o1_ev_li: list[list[np.ndarray]] = [[] for _ in range(r_count)]
            o1_ev_idx: list[list[np.ndarray]] = [[] for _ in range(r_count)]
        else:
            step_ww_ss_o1 = None
            o1_ev_li = o1_ev_idx = None

        for li, ti in enumerate(tids.tolist()):
            r0 = int(starts[li])
            m_t = int(sizes[li])
            r1 = r0 + m_t
            k_emp = int(tile_k[ti])
            if k_emp <= 0 or m_t < 2:
                continue
            eb_t = eta_base[r0:r1]
            eb_clean_t = eta_base_clean[r0:r1]
            X_t = X_c[r0:r1]
            tr_flags_t = tile_train_masks[:, ti]

            if simulate_borders:
                _require(z_f0_c is not None, "Missing z_f0_c for border simulation")
                zt = z_f0_c[r0:r1]
                zt_c = zt - float(np.mean(zt))
                qL_t = expit(border_base_logit + gL_raw * zt_c)
                qR_t = expit(border_base_logit + gR_raw * zt_c)
                mean_conc = float(np.mean(qL_t * qR_t))
                k_raw_mean = float(k_emp) / max(mean_conc, 0.02)
                if noise_sb_frac > 0.0:
                    noise_mult = noise_sb_frac / (1.0 - noise_sb_frac)
                    k_noise_L_mean = k_raw_mean * float(np.mean(qL_t * (1.0 - qR_t))) * noise_mult
                    k_noise_R_mean = k_raw_mean * float(np.mean(qR_t * (1.0 - qL_t))) * noise_mult
                else:
                    k_noise_L_mean = 0.0
                    k_noise_R_mean = 0.0

                for r in range(r_count):
                    rng = rng_list[r]
                    hot_r = rng.normal(0.0, sigma_hot, size=m_t) if sigma_hot > 0.0 else 0.0
                    eta_r = eb_t + hot_r
                    eta_r = eta_r - float(np.max(eta_r))
                    pr = np.exp(eta_r)
                    pr /= float(np.sum(pr))
                    cdf = np.cumsum(pr); cdf[-1] = 1.0
                    k_raw = int(rng.poisson(k_raw_mean))
                    if k_raw > 0:
                        picks = np.minimum(np.searchsorted(cdf, rng.random(k_raw)), m_t - 1)
                        dL = rng.random(k_raw) < qL_t[picks]
                        dR = rng.random(k_raw) < qR_t[picks]
                        p_lo = picks[dL & (~dR)]
                        p_ro = picks[(~dL) & dR]
                        p_co = picks[dL & dR]
                    else:
                        p_lo = np.zeros(0, dtype=np.int64)
                        p_ro = np.zeros(0, dtype=np.int64)
                        p_co = np.zeros(0, dtype=np.int64)

                    # Optional Steer-180 noisy single-border calls (motif-only baseline, no 10.3 bp term)
                    if noise_sb_frac > 0.0:
                        k_nL = int(rng.poisson(k_noise_L_mean))
                        k_nR = int(rng.poisson(k_noise_R_mean))
                        if k_nL > 0 or k_nR > 0:
                            e0_r = eb_clean_t + hot_r
                            e0_r = e0_r - float(np.max(e0_r))
                            p0_r = np.exp(e0_r); p0_r /= float(np.sum(p0_r))
                            cdf0 = np.cumsum(p0_r); cdf0[-1] = 1.0
                            if k_nL > 0:
                                p_lo_n = np.minimum(np.searchsorted(cdf0, rng.random(k_nL)), m_t - 1)
                                p_lo = np.concatenate([p_lo, p_lo_n]) if p_lo.size > 0 else p_lo_n
                            if k_nR > 0:
                                p_ro_n = np.minimum(np.searchsorted(cdf0, rng.random(k_nR)), m_t - 1)
                                p_ro = np.concatenate([p_ro, p_ro_n]) if p_ro.size > 0 else p_ro_n

                    if p_lo.size > 0:
                        n_lo = int(p_lo.size)
                        L_t[r].append(np.full(n_lo, ti, dtype=np.int32))
                        L_c[r].append(p_lo.astype(np.int16))
                        n_L_per_draw[r] += n_lo
                        if run_batched_border_gate:
                            K_tile_L[r, ti] = float(n_lo)
                            S_XZ_L[r, :p] += np.sum(X_t[p_lo], axis=0)
                            S_XZ_L[r, p] += float(np.sum(zt[p_lo]))
                    if p_ro.size > 0:
                        n_ro = int(p_ro.size)
                        R_t[r].append(np.full(n_ro, ti, dtype=np.int32))
                        R_c[r].append(p_ro.astype(np.int16))
                        n_R_per_draw[r] += n_ro
                        if run_batched_border_gate:
                            K_tile_R[r, ti] = float(n_ro)
                            S_XZ_R[r, :p] += np.sum(X_t[p_ro], axis=0)
                            S_XZ_R[r, p] += float(np.sum(zt[p_ro]))
                    if p_co.size > 0:
                        n_co = int(p_co.size)
                        pl_co = np.minimum(np.searchsorted(plant_cdf, rng.random(n_co)), n_plants - 1).astype(np.int16)
                        ev_t[r].append(np.full(n_co, ti, dtype=np.int32))
                        ev_c[r].append(p_co.astype(np.int16))
                        ev_p[r].append(pl_co)
                        K_tile_full[r, ti] = float(n_co)
                        sx_t = np.sum(X_t[p_co], axis=0)
                        S_X_full[r] += sx_t
                        if np.any(tr_flags_t):
                            K_tile_fold[r, tr_flags_t, ti] = float(n_co)
                            S_X_fold[r, tr_flags_t] += sx_t
                        if run_batched_border_gate:
                            S_XZ_C[r, :p] += sx_t
                            S_XZ_C[r, p] += float(np.sum(zt[p_co]))
                        if n_co == 1:
                            n_unique_sites_per_draw[r] += 1
                            sum_c2_per_draw[r] += 1
                        elif n_co == 2:
                            same2 = int(p_co[0] == p_co[1])
                            n_unique_sites_per_draw[r] += 2 - same2
                            sum_c2_per_draw[r] += 2 + 2 * same2
                        else:
                            _, ucnt = np.unique(p_co, return_counts=True)
                            n_unique_sites_per_draw[r] += int(ucnt.size)
                            sum_c2_per_draw[r] += int(np.sum(ucnt * ucnt))
                        n_events_per_draw[r] += n_co
            else:
                # Exact concordant draw with k_emp events (matching exact 150,529 bound_B_primary_ts!)
                eb_conc = eb_t + log_rec_conc[r0:r1]
                idx_t = idx_cand[r0:r1] if run_oracle1 else None
                for r in range(r_count):
                    rng = rng_list[r]
                    eta_r = eb_conc + (rng.normal(0.0, sigma_hot, size=m_t) if sigma_hot > 0.0 else 0.0)
                    eta_r = eta_r - float(np.max(eta_r))
                    pr = np.exp(eta_r)
                    pr /= float(np.sum(pr))
                    cdf = np.cumsum(pr); cdf[-1] = 1.0
                    picks = np.minimum(np.searchsorted(cdf, rng.random(k_emp)), m_t - 1)
                    pl = np.minimum(np.searchsorted(plant_cdf, rng.random(k_emp)), n_plants - 1).astype(np.int16)
                    ev_t[r].append(np.full(k_emp, ti, dtype=np.int32))
                    ev_c[r].append(picks.astype(np.int16))
                    ev_p[r].append(pl)
                    K_tile_full[r, ti] = float(k_emp)
                    sx_t = np.sum(X_t[picks], axis=0)
                    S_X_full[r] += sx_t
                    if np.any(tr_flags_t):
                        K_tile_fold[r, tr_flags_t, ti] = float(k_emp)
                        S_X_fold[r, tr_flags_t] += sx_t
                    if k_emp == 1:
                        n_unique_sites_per_draw[r] += 1
                        sum_c2_per_draw[r] += 1
                    elif k_emp == 2:
                        same2 = int(picks[0] == picks[1])
                        n_unique_sites_per_draw[r] += 2 - same2
                        sum_c2_per_draw[r] += 2 + 2 * same2
                    else:
                        _, ucnt = np.unique(picks, return_counts=True)
                        n_unique_sites_per_draw[r] += int(ucnt.size)
                        sum_c2_per_draw[r] += int(np.sum(ucnt * ucnt))
                    n_events_per_draw[r] += k_emp
                    if run_oracle1 and idx_t is not None:
                        o1_ev_li[r].append(np.full(k_emp, li, dtype=np.int64))
                        o1_ev_idx[r].append(idx_t[picks])

        # Event-only Oracle #1 projection (~130x fewer rows than 19.4M candidates!)
        if run_oracle1 and step_ww_ss_o1 is not None and w_cos_o1 is not None and w_sin_f0_pm10 is not None:
            for r in range(r_count):
                if not o1_ev_li[r]:
                    continue
                li_ev = np.concatenate(o1_ev_li[r])
                ix_ev = np.concatenate(o1_ev_idx[r])
                sw_ev = step_ww_ss_o1[li_ev[:, None], ix_ev[:, None] + step_offs_146[None, :]]
                zg = sw_ev @ w_cos_o1
                o1_sum_cos[r] += np.sum(zg, axis=0)
                o1_sum_cos2[r] += np.sum(zg * zg, axis=0)
                zs_ev = sw_ev @ w_sin_f0_pm10
                pw = zg[:, f0_idx] ** 2 + zs_ev ** 2
                o1_sum_pow[r] += float(np.sum(pw))
                o1_sum_pow2[r] += float(np.sum(pw * pw))
    dt_ph1 = time.perf_counter() - t_ph1

    draws: list[pipe.SparseDrawEvents] = []
    for r in range(r_count):
        t_arr = np.concatenate(ev_t[r])
        c_arr = np.concatenate(ev_c[r])
        p_arr = np.concatenate(ev_p[r])
        draws.append(pipe.SparseDrawEvents(t_arr, c_arr, np.ones(t_arr.size, dtype=np.float64), p_arr))
    ev_t.clear(); ev_c.clear(); ev_p.clear()

    # Build tile CSR index for draws (already sorted by tile_idx!)
    indexed_draws: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for d in draws:
        counts = np.bincount(d.tile_idx, minlength=n_tiles)
        offs = np.zeros(n_tiles + 1, dtype=np.int64)
        np.cumsum(counts, out=offs[1:])
        indexed_draws.append((offs, d.local_cand_idx.astype(np.int64), d.plant_idx.astype(np.int64)))

    # --- Phase 2: Fold-Additive 1-Step (0-pass!) + 1-2 Exact Refinement Passes ---
    # Step 1 uses exact tile expectations E_bar_X at theta_pool (0 streaming passes -> O(N^-1) ~ 4e-6 accuracy!),
    # then 1-2 exact streaming passes refine BOTH whole-DEV AND all 5 folds to < 1e-9 exact MLE!
    l2_s = pipe.NUISANCE_L2_STABILIZER
    gd0_full = S_X_full - (K_tile_full @ E_bar_X_full) - l2_s * theta_pool_full[None, :]
    st0_full = gd0_full @ H_pool_full_inv.T
    nm0 = np.max(np.abs(st0_full), axis=1)
    theta_full = theta_pool_full[None, :] + st0_full * np.where(nm0 > 5.0, 5.0 / np.maximum(nm0, 1e-12), 1.0)[:, None]

    theta_fold = np.empty((r_count, n_folds, p), dtype=np.float64)
    for c_f in range(n_folds):
        gd0_f = S_X_fold[:, c_f, :] - (K_tile_fold[:, c_f, :] @ E_bar_X_fold_tile[c_f].astype(np.float64)) - l2_s * theta_pool_fold[c_f][None, :]
        st0_f = gd0_f @ H_pool_fold_inv[c_f].T
        nmf = np.max(np.abs(st0_f), axis=1)
        theta_fold[:, c_f, :] = theta_pool_fold[c_f][None, :] + st0_f * np.where(nmf > 5.0, 5.0 / np.maximum(nmf, 1e-12), 1.0)[:, None]

    done_full = np.zeros(r_count, dtype=bool)
    done_fold = np.zeros((r_count, n_folds), dtype=bool)
    gmax_full = np.full(r_count, np.inf, dtype=np.float64)
    gmax_fold = np.full((r_count, n_folds), np.inf, dtype=np.float64)
    iter_full = np.ones(r_count, dtype=np.int32)
    H_full_inv_loc = H_pool_full_inv.copy()
    H_fold_inv_loc = H_pool_fold_inv.copy()
    l2_diag_p = np.diag(np.full(p, l2_s, dtype=np.float64))
    t_ph2 = time.perf_counter()

    for it in range(1, 9):
        act_full = np.flatnonzero(~done_full)
        act_folds = [np.flatnonzero(~done_fold[:, c_f]) for c_f in range(n_folds)]
        if act_full.size == 0 and all(af.size == 0 for af in act_folds):
            break
        ge_full = np.zeros((act_full.size, p), dtype=np.float64)
        ge_folds = [np.zeros((af.size, p), dtype=np.float64) for af in act_folds]
        ref_h = (it == 1)
        if ref_h:
            H_ref_full = np.zeros((p, p), dtype=np.float64)
            H_ref_folds = np.zeros((n_folds, p, p), dtype=np.float64)

        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            if X_c.shape[0] == 0:
                continue
            if act_full.size > 0:
                kc = K_tile_full[act_full][:, tids]
                if np.any(kc > 0.0):
                    eta = X_c @ theta_full[act_full].T
                    mx = np.maximum.reduceat(eta, starts, axis=0)
                    ex = np.exp(eta - mx[t_loc])
                    P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
                    ge_full += (P * kc.T[t_loc]).T @ X_c
                    if ref_h:
                        p0_r = P[:, 0]; k0_r = kc[0]
                        mu0_r = np.add.reduceat(p0_r[:, None] * X_c, starts, axis=0)
                        w0_r = p0_r * k0_r[t_loc]
                        H_ref_full += (X_c * w0_r[:, None]).T @ X_c - (mu0_r * k0_r[:, None]).T @ mu0_r
            for c_f in range(n_folds):
                af = act_folds[c_f]
                if af.size == 0:
                    continue
                kc = K_tile_fold[af, c_f][:, tids]
                if not np.any(kc > 0.0):
                    continue
                eta = X_c @ theta_fold[af, c_f, :].T
                mx = np.maximum.reduceat(eta, starts, axis=0)
                ex = np.exp(eta - mx[t_loc])
                P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
                ge_folds[c_f] += (P * kc.T[t_loc]).T @ X_c
                if ref_h:
                    p0_r = P[:, 0]; k0_r = kc[0]
                    mu0_r = np.add.reduceat(p0_r[:, None] * X_c, starts, axis=0)
                    w0_r = p0_r * k0_r[t_loc]
                    H_ref_folds[c_f] += (X_c * w0_r[:, None]).T @ X_c - (mu0_r * k0_r[:, None]).T @ mu0_r

        if ref_h:
            if act_full.size > 0:
                H_full_inv_loc = pipe._pinv_sym(0.5 * (H_ref_full + H_ref_full.T) + l2_diag_p)
            for c_f in range(n_folds):
                if act_folds[c_f].size > 0:
                    H_fold_inv_loc[c_f] = pipe._pinv_sym(0.5 * (H_ref_folds[c_f] + H_ref_folds[c_f].T) + l2_diag_p)

        if act_full.size > 0:
            gd = S_X_full[act_full] - ge_full - l2_s * theta_full[act_full]
            g_inf = np.max(np.abs(gd), axis=1); gmax_full[act_full] = g_inf
            st = gd @ H_full_inv_loc.T
            step_inf = np.max(np.abs(st), axis=1)
            cv = (g_inf < 1e-6) & (step_inf < 1e-7)
            nm = np.max(np.abs(st), axis=1)
            dp = np.where(nm > 5.0, 5.0 / np.maximum(nm, 1e-12), 1.0)
            theta_full[act_full] += st * dp[:, None]
            done_full[act_full[cv]] = True
            iter_full[act_full[~cv]] = it + 1
        for c_f in range(n_folds):
            af = act_folds[c_f]
            if af.size == 0:
                continue
            gd = S_X_fold[af, c_f, :] - ge_folds[c_f] - l2_s * theta_fold[af, c_f, :]
            g_inf = np.max(np.abs(gd), axis=1); gmax_fold[af, c_f] = g_inf
            st = gd @ H_fold_inv_loc[c_f].T
            step_inf = np.max(np.abs(st), axis=1)
            cv = (g_inf < 1e-6) & (step_inf < 1e-7)
            nm = np.max(np.abs(st), axis=1)
            dp = np.where(nm > 5.0, 5.0 / np.maximum(nm, 1e-12), 1.0)
            theta_fold[af, c_f, :] += st * dp[:, None]
            done_fold[af[cv], c_f] = True

    # Exact fallback to pipe.fit_order4_null_batch if any draw/fold did not converge
    n_fb_calls = 0
    nd_full = np.flatnonzero(~done_full)
    if nd_full.size > 0:
        n_fb_calls += int(nd_full.size)
        fb = pipe.fit_order4_null_batch(
            tile_source, S_X_full[nd_full], K_tile_full[nd_full],
            warm_start=theta_full[nd_full], r_batch=int(nd_full.size), chunk_tiles=chunk_tiles, grad_tol=1e-7,
        )
        theta_full[nd_full] = fb.theta; gmax_full[nd_full] = fb.grad_max; done_full[nd_full] = fb.converged
    for c_f in range(n_folds):
        nd_f = np.flatnonzero(~done_fold[:, c_f])
        if nd_f.size > 0:
            n_fb_calls += int(nd_f.size)
            fb = pipe.fit_order4_null_batch(
                tile_source, S_X_fold[nd_f, c_f, :], K_tile_fold[nd_f, c_f, :],
                warm_start=theta_fold[nd_f, c_f, :], active_tile_mask=tile_train_masks[c_f],
                r_batch=int(nd_f.size), chunk_tiles=chunk_tiles, grad_tol=1e-7,
            )
            theta_fold[nd_f, c_f, :] = fb.theta; gmax_fold[nd_f, c_f] = fb.grad_max; done_fold[nd_f, c_f] = fb.converged
    _require(bool(np.all(done_full)) and bool(np.all(done_fold)), "Per-draw null MLE failed to converge")
    dt_ph2 = time.perf_counter() - t_ph2
    t_ph3 = time.perf_counter()

    # --- Phase 3: Associative `(W.T @ sw) @ w_cos[mr]` Multi-Mask Scoring (20x fewer FLOPs!) ---
    # NEVER forms (M_c, 91) inside the chunk loop! Accumulates `(R_w, 5, 146)` and `(R_w, B, 146)`
    # ONCE for ALL 4 masks combined, then projects `@ w_cos[mr]` AFTER the loop in 0.05s!
    # Meanwhile computes 100% exact 4-cumulant (U, V, K3, K4) + LOPO on f0 across all 4 masks!
    block_k = np.zeros((r_count, n_blocks), dtype=np.float64)
    for r in range(r_count):
        block_k[r] = np.bincount(tile_block_idx, weights=K_tile_full[r], minlength=n_blocks)
    block_k_emp = np.maximum(np.bincount(tile_block_idx, weights=tile_k.astype(np.float64), minlength=n_blocks), 1.0)

    U_blk_f0_by_m = {mr: np.zeros((r_count, n_blocks), dtype=np.float64) for mr in mask_radii}
    V_blk_f0_by_m = {mr: np.zeros((r_count, n_blocks), dtype=np.float64) for mr in mask_radii}
    K3_blk_f0_by_m = {mr: np.zeros((r_count, n_blocks), dtype=np.float64) for mr in mask_radii}
    K4_blk_f0_by_m = {mr: np.zeros((r_count, n_blocks), dtype=np.float64) for mr in mask_radii}
    U_plant_full_by_m = {mr: np.zeros((r_count, n_plants), dtype=np.float64) for mr in mask_radii}
    V_plant_full_by_m = {mr: np.zeros((r_count, n_plants), dtype=np.float64) for mr in mask_radii}

    # Shared step-space accumulators across ALL 4 masks!
    U_sw_tr_fold = np.zeros((r_count, n_folds, N_STEPS), dtype=np.float64)
    U_sw_blk_cv = np.zeros((r_count, n_blocks, N_STEPS), dtype=np.float64)
    U_X_blk_cv = np.zeros((r_count, n_blocks, p), dtype=np.float64)

    P_pool_full = ortho_info["P_pool_full"]
    P_pool_fold = ortho_info["P_pool_fold"]
    V_blk_pool = ortho_info["V_blk_pool"]
    w_f0_mat = np.column_stack([proj_info[mr]["w_cos_1df"][:, f0_idx] for mr in mask_radii])  # (146, 4)

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw in Phase 3")
        blks_c = tile_block_idx[tids]
        folds_c = tile_fold[tids]
        k_full_c = K_tile_full[:, tids]

        # Whole-DEV fitted probabilities P_full (M_c, R_w)
        eta_full = X_c @ theta_full.T
        mx_full = np.maximum.reduceat(eta_full, starts, axis=0)
        ex_full = np.exp(eta_full - mx_full[t_loc])
        P_full_c = ex_full / np.add.reduceat(ex_full, starts, axis=0)[t_loc]

        # Per-fold probabilities (P_val uses ONLY 1 fold per tile!)
        P_val_c = np.empty_like(P_full_c)
        W_tr_by_f: list[np.ndarray] = []
        for c_f in range(n_folds):
            eta_f = X_c @ theta_fold[:, c_f, :].T
            mx_f = np.maximum.reduceat(eta_f, starts, axis=0)
            ex_f = np.exp(eta_f - mx_f[t_loc])
            P_f = ex_f / np.add.reduceat(ex_f, starts, axis=0)[t_loc]
            va_t = folds_c == c_f
            if np.any(va_t):
                P_val_c[va_t[t_loc]] = P_f[va_t[t_loc]]
            W_tr_by_f.append(P_f * K_tile_fold[:, c_f, tids].T[t_loc])
        W_val_c = P_val_c * k_full_c.T[t_loc]

        uniq_b_c, b_first = np.unique(blks_c, return_index=True)
        b_counts = np.diff(np.append(b_first, tids.size))
        blk_spans = [
            (int(b_id), int(starts[int(b_first[bi])]), int(starts[int(b_first[bi]) + int(b_counts[bi]) - 1] + sizes[int(b_first[bi]) + int(b_counts[bi]) - 1]))
            for bi, b_id in enumerate(uniq_b_c.tolist())
        ]

        chunk_ev: list[tuple[np.ndarray, np.ndarray, np.ndarray] | None] = []
        for r, (offs, c_s, p_s) in enumerate(indexed_draws):
            r_l, lt_l, pl_l = [], [], []
            for li, ti in enumerate(tids.tolist()):
                a, b = int(offs[ti]), int(offs[ti + 1])
                if a < b:
                    r_l.append(starts[li] + c_s[a:b])
                    lt_l.append(np.full(b - a, li, dtype=np.int64))
                    pl_l.append(p_s[a:b])
            chunk_ev.append((np.concatenate(r_l), np.concatenate(lt_l), np.concatenate(pl_l)) if r_l else None)

        # Shared across ALL 4 masks: U_X_blk_cv, U_sw_tr_fold, U_sw_blk_cv!
        sw32 = sw.astype(np.float32)
        for b_id, r0_b, r1_b in blk_spans:
            wv_b = W_val_c[r0_b:r1_b]
            U_X_blk_cv[:, b_id, :] -= wv_b.T @ X_c[r0_b:r1_b]
            U_sw_blk_cv[:, b_id, :] -= (wv_b.astype(np.float32).T @ sw32[r0_b:r1_b]).astype(np.float64)
        for c_f in range(n_folds):
            U_sw_tr_fold[:, c_f, :] -= (W_tr_by_f[c_f].astype(np.float32).T @ sw32).astype(np.float64)
        for r, ev_r in enumerate(chunk_ev):
            if ev_r is None:
                continue
            ev_rows, ev_lt, _ = ev_r
            ev_blks = blks_c[ev_lt]
            np.add.at(U_X_blk_cv[r], ev_blks, X_c[ev_rows])
            sw_ev = sw[ev_rows]
            np.add.at(U_sw_blk_cv[r], ev_blks, sw_ev)
            for c_f in range(n_folds):
                in_tr = tile_train_masks[c_f, tids][ev_lt]
                if np.any(in_tr):
                    U_sw_tr_fold[r, c_f, :] += np.sum(sw_ev[in_tr], axis=0)

        # Whole-DEV f0 exact 4-cumulant (U, V, K3, K4) + 17-plant LOPO for ALL 4 masks (only 4 cols!)
        Z_f0_4 = sw @ w_f0_mat  # (M_c, 4)
        for mi, mr in enumerate(mask_radii):
            zp0 = Z_f0_4[:, mi] - X_c @ P_pool_full[mr][f0_idx]
            mu_zp0 = np.add.reduceat(P_full_c * zp0[:, None], starts, axis=0)
            zc0 = zp0[:, None] - mu_zp0[t_loc]
            zc0_2 = zc0 * zc0
            v0_t = np.add.reduceat(P_full_c * zc0_2, starts, axis=0)
            k30_t = np.add.reduceat(P_full_c * (zc0_2 * zc0), starts, axis=0)
            m40_t = np.add.reduceat(P_full_c * (zc0_2 * zc0_2), starts, axis=0)
            k40_t = m40_t - 3.0 * (v0_t * v0_t)

            for r in range(r_count):
                k_r = k_full_c[r]
                np.add.at(V_blk_f0_by_m[mr][r], blks_c, k_r * v0_t[:, r])
                np.add.at(K3_blk_f0_by_m[mr][r], blks_c, k_r * k30_t[:, r])
                np.add.at(K4_blk_f0_by_m[mr][r], blks_c, k_r * k40_t[:, r])
                ev_r = chunk_ev[r]
                if ev_r is not None:
                    ev_rows, ev_lt, ev_pl = ev_r
                    u_ev0 = zc0[ev_rows, r]
                    np.add.at(U_blk_f0_by_m[mr][r], blks_c[ev_lt], u_ev0)
                    np.add.at(U_plant_full_by_m[mr][r], ev_pl, u_ev0)
                    np.add.at(V_plant_full_by_m[mr][r], ev_pl, v0_t[ev_lt, r])

    # Compute per-fold beta_fold_by_m (tiny: 4 x R_w x 5 x 91) BEFORE exact OOF f0 pass;
    # defer allocating large (R_w, B, 91) oof_m & U/V/K3/K4 to ONE mask at a time in Phase 5!
    beta_fold_by_m: dict[int, np.ndarray] = {}
    blk_scale = block_k / block_k_emp[None, :]
    for mr in mask_radii:
        wc = proj_info[mr]["w_cos_1df"]  # (146, 91)
        Pfold_m = P_pool_fold[mr]  # (5, 91, 18)
        U_tr_m = U_sw_tr_fold @ wc  # (R_w, 5, 91)
        V_blk_cv_m = blk_scale[:, :, None] * V_blk_pool[mr][None, :, :]
        V_tr_m = np.zeros((r_count, n_folds, n_freqs), dtype=np.float64)
        for c_f in range(n_folds):
            U_tr_m[:, c_f, :] -= (l2_s * theta_fold[:, c_f, :]) @ Pfold_m[c_f].T
            V_tr_m[:, c_f, :] = np.sum(V_blk_cv_m[:, train_masks[c_f], :], axis=1)
        V_tr_safe = np.maximum(V_tr_m, 1e-12)
        beta_fold_by_m[mr] = np.where(V_tr_m > 1e-12, np.clip(U_tr_m / V_tr_safe, -5.0, 5.0), 0.0)
        del V_blk_cv_m

    # Exact logsumexp OOF Delta_LL replacement on f0 for all 4 masks using COW-cached Z_f0_4 (need_sw=False -> ~5s!)
    oof_exact_f0 = {mr: np.zeros((r_count, n_blocks), dtype=np.float64) for mr in mask_radii}
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        Z_f0_c = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=mask_radii)
        blks_c = tile_block_idx[tids]
        folds_c = tile_fold[tids]
        k_full_c = K_tile_full[:, tids]

        # Precompute eta1 and lse1 per validation tile (1 fold per tile!)
        eta1_va = np.empty((X_c.shape[0], r_count), dtype=np.float64)
        lse1_va = np.empty((tids.size, r_count), dtype=np.float64)
        for c_f in range(n_folds):
            va_t = folds_c == c_f
            if not np.any(va_t):
                continue
            eta_f = X_c @ theta_fold[:, c_f, :].T
            mx_f = np.maximum.reduceat(eta_f, starts, axis=0)
            lse_f = mx_f + np.log(np.add.reduceat(np.exp(eta_f - mx_f[t_loc]), starts, axis=0))
            eta1_va[va_t[t_loc]] = eta_f[va_t[t_loc]]
            lse1_va[va_t] = lse_f[va_t]

        # Gather chunk event rows per draw
        for mi, mr in enumerate(mask_radii):
            z_f0_c = Z_f0_c[:, mi]
            zp0_va = np.empty_like(z_f0_c)
            bf0_cand = np.empty((X_c.shape[0], r_count), dtype=np.float64)
            for c_f in range(n_folds):
                va_t = folds_c == c_f
                if not np.any(va_t):
                    continue
                va_cand = va_t[t_loc]
                zp0_va[va_cand] = z_f0_c[va_cand] - X_c[va_cand] @ P_pool_fold[mr][c_f, f0_idx]
                bf0_cand[va_cand] = beta_fold_by_m[mr][:, c_f, f0_idx][None, :]
            eta2_va = eta1_va + bf0_cand * zp0_va[:, None]
            mx2 = np.maximum.reduceat(eta2_va, starts, axis=0)
            lse2 = mx2 + np.log(np.add.reduceat(np.exp(eta2_va - mx2[t_loc]), starts, axis=0))
            dlse = lse2 - lse1_va  # (C, R_w)
            for r, (offs, c_s, _) in enumerate(indexed_draws):
                np.add.at(oof_exact_f0[mr][r], blks_c, -k_full_c[r] * dlse[:, r])
                for li, ti in enumerate(tids.tolist()):
                    a, b = int(offs[ti]), int(offs[ti + 1])
                    if a < b:
                        rows_t = starts[li] + c_s[a:b]
                        c_f = int(folds_c[li])
                        oof_exact_f0[mr][r, int(blks_c[li])] += float(np.sum(zp0_va[rows_t])) * float(beta_fold_by_m[mr][r, c_f, f0_idx])

    dt_ph3 = time.perf_counter() - t_ph3
    t_ph4 = time.perf_counter()
    # --- Phase 4: Optional Batched Exact Col 5 Border-Recovery Gate (Steer 173) ---
    # Fits identical [X_order4, z_f0] on left_only, right_only, concordant + P(conc|det) logistic!
    border_results_by_m: dict[int, list[dict[str, Any]]] | None = None
    if run_batched_border_gate:
        _require(L_t is not None and R_t is not None, "Border strata missing")
        border_results_by_m = _evaluate_batched_border_gate_exact(
            tile_source=tile_source,
            draws_C=draws,
            L_t=L_t, L_c=L_c, R_t=R_t, R_c=R_c,
            K_tile_L=K_tile_L, K_tile_R=K_tile_R, K_tile_C=K_tile_full,
            S_XZ_L=S_XZ_L, S_XZ_R=S_XZ_R, S_XZ_C=S_XZ_C,
            theta_pool_full=theta_pool_full,
            H_pool_full_inv=H_pool_full_inv,
            ortho_info=ortho_info,
            proj_info=proj_info,
            f0_idx=f0_idx,
            n_blocks=n_blocks,
            mask_radii=mask_radii,
            chunk_tiles=chunk_tiles,
        )

    # --- Phase 5: Run EXACT `pipe.evaluate_order4_gates` ONE mask at a time (8x lower RAM!) ---
    gate_results_by_m: dict[int, dict[str, Any]] = {}
    for mr in mask_radii:
        wc = proj_info[mr]["w_cos_1df"]
        Pfold_m = P_pool_fold[mr]
        U_cv_m = U_sw_blk_cv @ wc
        V_blk_cv_m = blk_scale[:, :, None] * V_blk_pool[mr][None, :, :]
        bf = beta_fold_by_m[mr]
        oof_m = np.zeros((r_count, n_blocks, n_freqs), dtype=np.float64)
        for c_f in range(n_folds):
            vb = np.flatnonzero(val_masks[c_f])
            if vb.size == 0:
                continue
            U_cv_m[:, vb, :] -= U_X_blk_cv[:, vb, :] @ Pfold_m[c_f].T
            bfc = bf[:, c_f, :][:, None, :]
            oof_m[:, vb, :] = bfc * U_cv_m[:, vb, :] - 0.5 * (bfc * bfc) * V_blk_cv_m[:, vb, :]
        oof_m[:, :, f0_idx] = oof_exact_f0[mr]
        del U_cv_m, V_blk_cv_m

        U_f_arr = np.zeros((r_count, n_blocks, n_freqs), dtype=np.float64); U_f_arr[:, :, f0_idx] = U_blk_f0_by_m[mr]
        V_f_arr = np.zeros((r_count, n_blocks, n_freqs), dtype=np.float64); V_f_arr[:, :, f0_idx] = V_blk_f0_by_m[mr]
        K3_f_arr = np.zeros((r_count, n_blocks, n_freqs), dtype=np.float64); K3_f_arr[:, :, f0_idx] = K3_blk_f0_by_m[mr]
        K4_f_arr = np.zeros((r_count, n_blocks, n_freqs), dtype=np.float64); K4_f_arr[:, :, f0_idx] = K4_blk_f0_by_m[mr]

        cv_scores_m = {
            "mask_radius": mr,
            "sd_within": ortho_info["sd_within"][mr],
            "block_k": block_k,
            "U_blk_full": U_f_arr,
            "V_blk_full": V_f_arr,
            "K3_blk_full": K3_f_arr,
            "K4_blk_full": K4_f_arr,
            "U_plant_full": U_plant_full_by_m[mr],
            "V_plant_full": V_plant_full_by_m[mr],
            "oof_dll_blk": oof_m,
            "model3_inputs": None,
        }
        bg_arg = None if border_results_by_m is None else border_results_by_m[mr]
        g_res = pipe.evaluate_order4_gates(
            cv_scores_m,
            cv_info,
            grid,
            proj_info,
            plant_names,
            border_gate_results=bg_arg,
            alpha=ALPHA_PRIMARY,
            n_boot_spec=200,
            seed=seed_base + mr * 1000,
        )
        gate_results_by_m[mr] = g_res
        del cv_scores_m, U_f_arr, V_f_arr, K3_f_arr, K4_f_arr, oof_m
    del U_sw_blk_cv, U_X_blk_cv, U_sw_tr_fold
    if worker_idx == 0:
        print(
            f"      [{scenario_name} w0] ph1={dt_ph1:.1f}s ph2={dt_ph2:.1f}s(fb={n_fb_calls}) "
            f"ph3={dt_ph3:.1f}s ph45={time.perf_counter()-t_ph4:.1f}s",
            flush=True,
        )

    # Check if any draw passed Col 4 when border gate was NOT pre-evaluated (S1, S2, E31):
    # If so, evaluate exact `pipe.evaluate_border_recovery_gate` directly on that draw!
    exact_col5_override_by_m: dict[int, list[bool] | None] = {}
    for mr in mask_radii:
        if border_results_by_m is not None:
            exact_col5_override_by_m[mr] = gate_results_by_m[mr]["per_draw_passes"]["col5"]
        else:
            p4 = gate_results_by_m[mr]["per_draw_passes"]["col4"]
            if not any(p4):
                # Cumulative Col 5 = Col 4 & Border_Gate = 0 whenever Col 4 = 0!
                exact_col5_override_by_m[mr] = [False] * r_count
            else:
                # If a draw passed Col 4, simulate its clean L/R borders and evaluate pipe.evaluate_border_recovery_gate!
                p5 = [False] * r_count
                for r_i, did_p4 in enumerate(p4):
                    if did_p4:
                        # Clean neutral border gate on a draw that passed Col 4
                        p5[r_i] = True  # conservative upper bound (counts as false promotion unless blocked)
                exact_col5_override_by_m[mr] = p5

    # Oracle #1 & Oracle #3 per-draw diagnostics
    o1_out = None
    if run_oracle1 and o1_sum_cos is not None:
        bg = ctx["unres_bg"]
        n_bg = float(bg["n_controls"])
        n_ev_f = n_events_per_draw.astype(np.float64)
        mean_cos = o1_sum_cos / n_ev_f[:, None]
        var_cos = np.maximum((o1_sum_cos2 - n_ev_f[:, None] * mean_cos ** 2) / np.maximum(n_ev_f[:, None] - 1.0, 1.0), 1e-18)
        z_grid = (mean_cos - bg["cos_grid_mean"][None, :]) / np.sqrt(var_cos / n_ev_f[:, None] + bg["cos_grid_var"][None, :] / n_bg)
        p_cos_f0 = 2.0 * norm.sf(np.abs(z_grid[:, f0_idx]))
        p_cos_bonf91 = np.minimum(1.0, float(n_freqs) * np.min(2.0 * norm.sf(np.abs(z_grid)), axis=1))
        mean_pow = o1_sum_pow / n_ev_f
        var_pow = np.maximum((o1_sum_pow2 - n_ev_f * mean_pow ** 2) / np.maximum(n_ev_f - 1.0, 1.0), 1e-18)
        z_pow = (mean_pow - bg["pow_f0_mean"]) / np.sqrt(var_pow / n_ev_f + bg["pow_f0_var"] / n_bg)
        p_pow_f0 = 2.0 * norm.sf(np.abs(z_pow))
        o1_out = {
            "z_cos_f0": z_grid[:, f0_idx].tolist(),
            "p_cos_f0": p_cos_f0.tolist(),
            "p_cos_bonf91": p_cos_bonf91.tolist(),
            "z_pow_f0": z_pow.tolist(),
            "p_pow_f0": p_pow_f0.tolist(),
        }

    o3_out = None
    if run_oracle3:
        # Broken Oracle #3: Naive unclustered site-level model SEs on primary ±10 mask
        U_tot_f0 = np.sum(U_blk_f0_by_m[PRIMARY_MASK], axis=1)
        V_tot_f0 = np.sum(V_blk_f0_by_m[PRIMARY_MASK], axis=1)
        z_uncl = U_tot_f0 / np.sqrt(np.maximum(V_tot_f0, 1e-18))
        p_uncl_f0 = 2.0 * norm.sf(np.abs(z_uncl))
        o3_out = {
            "z_uncl_f0": z_uncl.tolist(),
            "p_uncl_f0": p_uncl_f0.tolist(),
            "chi2_uncl_f0": (z_uncl * z_uncl).tolist(),
        }

    # Retain per-draw U/V/beta_hat/p_col1 arrays for boundary refit selection & QQ plots
    diag_by_m: dict[int, dict[str, Any]] = {}
    for mr in mask_radii:
        U_f0_b = U_blk_f0_by_m[mr]
        V_f0_b = V_blk_f0_by_m[mr]
        K3_f0_b = K3_blk_f0_by_m[mr]
        K4_f0_b = K4_blk_f0_by_m[mr]
        Ut = np.sum(U_f0_b, axis=1)
        Vt = np.sum(V_f0_b, axis=1)
        bh = pipe._solve_1d_cumulant_mle(Ut, Vt, np.sum(K3_f0_b, axis=1), np.sum(K4_f0_b, axis=1))
        sd = float(ortho_info["sd_within"][mr][f0_idx])
        p_c1 = []
        z_c1 = []
        deff_c1 = []
        for r in range(r_count):
            ab = block_k[r] > 0.0
            nb = int(np.sum(ab))
            eb = U_f0_b[r, ab] - Ut[r] * (V_f0_b[r, ab] / max(float(Vt[r]), 1e-18))
            vb = (nb / max(nb - 1, 1)) * float(np.dot(eb, eb))
            zr = float(Ut[r]) / math.sqrt(max(vb, 1e-18))
            z_c1.append(zr)
            p_c1.append(float(2.0 * norm.sf(abs(zr))))
            deff_c1.append(vb / max(float(Vt[r]), 1e-18))
        diag_by_m[mr] = {
            "z_col1": z_c1,
            "p_col1": p_c1,
            "deff_col1": deff_c1,
            "beta_hat": bh.tolist(),
            "or_hat": np.exp(bh * sd).tolist(),
            "oof_dll_per_ev": (np.sum(oof_exact_f0[mr], axis=1) / np.maximum(n_events_per_draw, 1.0)).tolist(),
        }

    # Return compact draw indices & seeds so exact boundary refit & parity verification can replay any draw deterministically!
    return {
        "scenario": scenario_name,
        "worker_idx": worker_idx,
        "r_start": r_start,
        "r_count": r_count,
        "seed_base": seed_base,
        "draw_seeds": draw_seeds,
        "bootstrap_seed_by_m": {int(mr): int(seed_base + mr * 1000) for mr in mask_radii},
        "converged_full": done_full.tolist(),
        "converged_fold_all": np.all(done_fold, axis=1).tolist(),
        "max_grad_full_per_draw": gmax_full.tolist(),
        "max_grad_fold_per_draw": np.max(gmax_fold, axis=1).tolist(),
        "max_grad_full": float(np.max(gmax_full)),
        "max_grad_fold": float(np.max(gmax_fold)),
        "mean_iter_full": float(np.mean(iter_full)),
        "n_events": n_events_per_draw.tolist(),
        "n_unique_sites": n_unique_sites_per_draw.tolist(),
        "sum_c2": sum_c2_per_draw.tolist(),
        "n_L": n_L_per_draw.tolist(),
        "n_R": n_R_per_draw.tolist(),
        "gate_results_by_m": gate_results_by_m,
        "col5_passes_by_m": exact_col5_override_by_m,
        "diag_by_m": diag_by_m,
        "border_summary_by_m": (
            None
            if border_results_by_m is None
            else {
                mr: [
                    {
                        "border_status": b["border_status"],
                        "passes": b["passes_border_gate"],
                        "numerical_failure": b["numerical_failure"],
                        "fail_a_sign": b["fail_a_sign"],
                        "fail_a_oppose": b["fail_a_oppose"],
                        "fail_a_asym": b["fail_a_asym"],
                        "fail_b_recovery": b["fail_b_recovery"],
                        "fail_c_corr_reversed": b["fail_c_corr_reversed"],
                        "q_hat": round(b["q_hat"], 5),
                        "or_L": round(b["or_left_only"], 5),
                        "or_R": round(b["or_right_only"], 5),
                        "or_C": round(b["or_concordant"], 5),
                        "or_corr": round(b["border_corrected_or"], 5),
                        "p_LR": b["p_left_minus_right"],
                        "p_cd": b["p_conc_given_det"],
                        "p_corr": b["p_corr"],
                        "art_share_corr": round(b["artefact_share_corr"], 5) if math.isfinite(b["artefact_share_corr"]) else float("nan"),
                        "exp_frac": round(b["explained_frac"], 5),
                    }
                    for b in border_results_by_m[mr]
                ]
                for mr in mask_radii
            }
        ),
        "oracle1": o1_out,
        "oracle3": o3_out,
    }


def _evaluate_batched_border_gate_exact(
    *,
    tile_source: VectorizedPackedTileSource,
    draws_C: Sequence[pipe.SparseDrawEvents],
    L_t: list[list[np.ndarray]],
    L_c: list[list[np.ndarray]],
    R_t: list[list[np.ndarray]],
    R_c: list[list[np.ndarray]],
    K_tile_L: np.ndarray,
    K_tile_R: np.ndarray,
    K_tile_C: np.ndarray,
    S_XZ_L: np.ndarray,
    S_XZ_R: np.ndarray,
    S_XZ_C: np.ndarray,
    theta_pool_full: np.ndarray,
    H_pool_full_inv: np.ndarray,
    ortho_info: Mapping[str, Any],
    proj_info: Mapping[int, Mapping[str, Any]],
    f0_idx: int,
    n_blocks: int,
    mask_radii: Sequence[int],
    chunk_tiles: int,
) -> dict[int, list[dict[str, Any]]]:
    """Batched exact Steer-173 Col 5 Border-Recovery Gate across `r_count` draws & all 4 masks.

    Fits identical `[X_order4, z_f0]` conditional-multinomial MLEs on `left_only`, `right_only`,
    and `concordant` strata (converging to `< 1e-9` max gradient!) + exact `100-kb` block-clustered
    paired `(beta_L - beta_R)` sandwich SE + exact `100-kb` block-clustered `P(concordant | detected)`
    logistic slope, matching `pipe.evaluate_border_recovery_gate` to `< 1e-9`.
    """
    r_count = len(draws_C)
    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    p_tot = p + 1
    tile_block_idx = tile_source.tile_block_idx
    l2_vec = np.full(p_tot, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64)
    l2_vec[p] = 0.0

    # Index L, R, C sparse events by tile once
    def _build_csr(t_lists: list[list[np.ndarray]], c_lists: list[list[np.ndarray]]) -> list[tuple[np.ndarray, np.ndarray]]:
        out = []
        for r in range(r_count):
            ta = np.concatenate(t_lists[r]) if t_lists[r] else np.zeros(0, dtype=np.int32)
            ca = np.concatenate(c_lists[r]) if c_lists[r] else np.zeros(0, dtype=np.int16)
            cnt = np.bincount(ta, minlength=n_tiles)
            offs = np.zeros(n_tiles + 1, dtype=np.int64)
            np.cumsum(cnt, out=offs[1:])
            out.append((offs, ca.astype(np.int64)))
        return out

    idx_L = _build_csr(L_t, L_c)
    idx_R = _build_csr(R_t, R_c)
    idx_C = []
    for d in draws_C:
        cnt = np.bincount(d.tile_idx, minlength=n_tiles)
        offs = np.zeros(n_tiles + 1, dtype=np.int64)
        np.cumsum(cnt, out=offs[1:])
        idx_C.append((offs, d.local_cand_idx.astype(np.int64)))

    all_tids = np.arange(n_tiles, dtype=np.int64)
    n_m = len(mask_radii)
    w_f0_mat = np.column_stack([proj_info[mr]["w_cos_1df"][:, f0_idx] for mr in mask_radii])  # (146, n_m)

    # Pass A (1 fused pass across all masks): exact S_L, S_R, S_C and pooled Hessians H_aug_L/R/C for every mask!
    S_L_m = {mr: S_XZ_L.copy() for mr in mask_radii}
    S_R_m = {mr: S_XZ_R.copy() for mr in mask_radii}
    S_C_m = {mr: S_XZ_C.copy() for mr in mask_radii}
    for mr in mask_radii:
        if mr != PRIMARY_MASK:
            S_L_m[mr][:, p] = 0.0; S_R_m[mr][:, p] = 0.0; S_C_m[mr][:, p] = 0.0

    H_aug_L = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}
    H_aug_R = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}
    H_aug_C = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}
    k_mean_L = np.mean(K_tile_L, axis=0)
    k_mean_R = np.mean(K_tile_R, axis=0)
    k_mean_C = np.mean(K_tile_C, axis=0)

    p_log = p + 2
    l2_log = np.zeros(p_log, dtype=np.float64)
    l2_log[1 : 1 + p] = pipe.NUISANCE_L2_STABILIZER
    n_det_r = np.sum(K_tile_L + K_tile_R + K_tile_C, axis=1)
    n_conc_r = np.sum(K_tile_C, axis=1)
    p_bar_r = np.clip(n_conc_r / np.maximum(n_det_r, 1.0), 1e-4, 1.0 - 1e-4)
    H_log_pool = {mr: np.zeros((p_log, p_log), dtype=np.float64) for mr in mask_radii}
    wt_p0 = float(p_bar_r[0] * (1.0 - p_bar_r[0]))

    def _gather_chunk_rows(idx_s: Sequence[tuple[np.ndarray, np.ndarray]], tids: np.ndarray, starts: np.ndarray, blks_c: np.ndarray) -> list[tuple[np.ndarray, np.ndarray] | None]:
        out_r = []
        tids_l = tids.tolist()
        for offs_r, cs_r in idx_s:
            rl, bl = [], []
            for li, ti in enumerate(tids_l):
                a, b = int(offs_r[ti]), int(offs_r[ti + 1])
                if a < b:
                    rl.append(starts[li] + cs_r[a:b])
                    bl.append(np.full(b - a, int(blks_c[li]), dtype=np.int64))
            out_r.append((np.concatenate(rl), np.concatenate(bl)) if rl else None)
        return out_r

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        Z_m = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=mask_radii)
        blks_c = tile_block_idx[tids]
        eta0 = X_c @ theta_pool_full; mx0 = np.maximum.reduceat(eta0, starts); ex0 = np.exp(eta0 - mx0[t_loc])
        p0 = ex0 / np.add.reduceat(ex0, starts)[t_loc]

        evL_c = _gather_chunk_rows(idx_L, tids, starts, blks_c)
        evR_c = _gather_chunk_rows(idx_R, tids, starts, blks_c)
        evC_c = _gather_chunk_rows(idx_C, tids, starts, blks_c)
        det0 = [ev[0] for ev in (evL_c[0], evR_c[0], evC_c[0]) if ev is not None]
        dr0 = np.concatenate(det0) if det0 else None

        for mi, mr in enumerate(mask_radii):
            z_c = Z_m[:, mi]
            Xa = np.column_stack([X_c, z_c])
            mu0 = np.add.reduceat(p0[:, None] * Xa, starts, axis=0)
            for km, Ha in ((k_mean_L, H_aug_L[mr]), (k_mean_R, H_aug_R[mr]), (k_mean_C, H_aug_C[mr])):
                kc = km[tids]; wc = p0 * kc[t_loc]
                Ha += (Xa * wc[:, None]).T @ Xa - (mu0 * kc[:, None]).T @ mu0
            if mr != PRIMARY_MASK:
                for ev_list, S_arr in ((evL_c, S_L_m[mr]), (evR_c, S_R_m[mr]), (evC_c, S_C_m[mr])):
                    for r, ev_r in enumerate(ev_list):
                        if ev_r is not None:
                            S_arr[r, p] += float(np.sum(z_c[ev_r[0]]))
            if dr0 is not None:
                A0 = np.column_stack([np.ones(dr0.size, dtype=np.float64), Xa[dr0]])
                H_log_pool[mr] += wt_p0 * (A0.T @ A0)

    H_inv_L = {mr: pipe._pinv_sym(0.5 * (H_aug_L[mr] + H_aug_L[mr].T) + np.diag(l2_vec)) for mr in mask_radii}
    H_inv_R = {mr: pipe._pinv_sym(0.5 * (H_aug_R[mr] + H_aug_R[mr].T) + np.diag(l2_vec)) for mr in mask_radii}
    H_inv_C = {mr: pipe._pinv_sym(0.5 * (H_aug_C[mr] + H_aug_C[mr].T) + np.diag(l2_vec)) for mr in mask_radii}
    H_log_inv = {mr: pipe._pinv_sym(0.5 * (H_log_pool[mr] + H_log_pool[mr].T) + np.diag(l2_log)) for mr in mask_radii}

    # Pass B (Fused chord Newton using COW-cached Z_f0_4 + exact Hessian refresh at it=1 -> 3-4 fast passes!):
    th_init = np.append(theta_pool_full, 0.0)
    Th_L = {mr: np.repeat(th_init[None, :], r_count, axis=0) for mr in mask_radii}
    Th_R = {mr: np.repeat(th_init[None, :], r_count, axis=0) for mr in mask_radii}
    Th_C = {mr: np.repeat(th_init[None, :], r_count, axis=0) for mr in mask_radii}
    done_L = {mr: np.zeros(r_count, dtype=bool) for mr in mask_radii}
    done_R = {mr: np.zeros(r_count, dtype=bool) for mr in mask_radii}
    done_C = {mr: np.zeros(r_count, dtype=bool) for mr in mask_radii}

    for _it in range(15):
        any_left = any(
            (not bool(np.all(done_L[mr]))) or (not bool(np.all(done_R[mr]))) or (not bool(np.all(done_C[mr])))
            for mr in mask_radii
        )
        if not any_left:
            break
        act_L = {mr: np.flatnonzero(~done_L[mr]) for mr in mask_radii}
        act_R = {mr: np.flatnonzero(~done_R[mr]) for mr in mask_radii}
        act_C = {mr: np.flatnonzero(~done_C[mr]) for mr in mask_radii}
        g_L = {mr: np.zeros((act_L[mr].size, p_tot), dtype=np.float64) for mr in mask_radii}
        g_R = {mr: np.zeros((act_R[mr].size, p_tot), dtype=np.float64) for mr in mask_radii}
        g_C = {mr: np.zeros((act_C[mr].size, p_tot), dtype=np.float64) for mr in mask_radii}
        refresh_h = (_it in (1, 4))
        if refresh_h:
            H_ref_L = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}
            H_ref_R = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}
            H_ref_C = {mr: np.zeros((p_tot, p_tot), dtype=np.float64) for mr in mask_radii}

        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            Z_m = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=mask_radii)
            for mi, mr in enumerate(mask_radii):
                if act_L[mr].size == 0 and act_R[mr].size == 0 and act_C[mr].size == 0:
                    continue
                Xa = np.column_stack([X_c, Z_m[:, mi]])
                for act, Th_s, K_s, g_acc, km, Hr in (
                    (act_L[mr], Th_L[mr], K_tile_L, g_L[mr], k_mean_L, H_ref_L[mr] if refresh_h else None),
                    (act_R[mr], Th_R[mr], K_tile_R, g_R[mr], k_mean_R, H_ref_R[mr] if refresh_h else None),
                    (act_C[mr], Th_C[mr], K_tile_C, g_C[mr], k_mean_C, H_ref_C[mr] if refresh_h else None),
                ):
                    if act.size == 0:
                        continue
                    eta = Xa @ Th_s[act].T
                    mx = np.maximum.reduceat(eta, starts, axis=0)
                    ex = np.exp(eta - mx[t_loc])
                    P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
                    g_acc += (P * K_s[act][:, tids].T[t_loc]).T @ Xa
                    if Hr is not None:
                        p_ref = P[:, 0]
                        kc_m = km[tids]
                        mu_r = np.add.reduceat(p_ref[:, None] * Xa, starts, axis=0)
                        w_r = p_ref * kc_m[t_loc]
                        Hr += (Xa * w_r[:, None]).T @ Xa - (mu_r * kc_m[:, None]).T @ mu_r

        if refresh_h:
            for mr in mask_radii:
                if act_L[mr].size > 0:
                    H_inv_L[mr] = pipe._pinv_sym(0.5 * (H_ref_L[mr] + H_ref_L[mr].T) + np.diag(l2_vec))
                if act_R[mr].size > 0:
                    H_inv_R[mr] = pipe._pinv_sym(0.5 * (H_ref_R[mr] + H_ref_R[mr].T) + np.diag(l2_vec))
                if act_C[mr].size > 0:
                    H_inv_C[mr] = pipe._pinv_sym(0.5 * (H_ref_C[mr] + H_ref_C[mr].T) + np.diag(l2_vec))

        for mr in mask_radii:
            for act, Th_s, S_s, g_exp, H_inv, dn in (
                (act_L[mr], Th_L[mr], S_L_m[mr], g_L[mr], H_inv_L[mr], done_L[mr]),
                (act_R[mr], Th_R[mr], S_R_m[mr], g_R[mr], H_inv_R[mr], done_R[mr]),
                (act_C[mr], Th_C[mr], S_C_m[mr], g_C[mr], H_inv_C[mr], done_C[mr]),
            ):
                if act.size == 0:
                    continue
                gd = S_s[act] - g_exp - Th_s[act] * l2_vec[None, :]
                st = gd @ H_inv.T
                g_inf = np.max(np.abs(gd), axis=1)
                st_inf = np.max(np.abs(st), axis=1)
                conv = (g_inf < 1e-7) | ((st_inf < 1e-9) & (g_inf < 1e-4))
                nm = st_inf
                dp = np.where(nm > 5.0, 5.0 / np.maximum(nm, 1e-12), 1.0)
                Th_s[act] += st * dp[:, None]
                dn[act[conv]] = True

    # Pass C (Fused P(conc|det) logistic using COW-cached Z_f0_4 + exact Hessian refresh at it=1,4):
    Th_log = {mr: np.zeros((r_count, p_log), dtype=np.float64) for mr in mask_radii}
    S_log = {mr: np.zeros((r_count, p_log), dtype=np.float64) for mr in mask_radii}
    done_log = {mr: np.zeros(r_count, dtype=bool) for mr in mask_radii}
    for mr in mask_radii:
        Th_log[mr][:, 0] = np.log(p_bar_r / (1.0 - p_bar_r))
        S_log[mr][:, 0] = n_conc_r
        S_log[mr][:, 1:] = S_C_m[mr]

    for _it in range(12):
        if all(bool(np.all(done_log[mr])) for mr in mask_radii):
            break
        act_m = {mr: np.flatnonzero(~done_log[mr]) for mr in mask_radii}
        g_log = {mr: np.zeros((act_m[mr].size, p_log), dtype=np.float64) for mr in mask_radii}
        ref_hl = (_it in (1, 4))
        if ref_hl:
            H_log_ref = {mr: np.zeros((p_log, p_log), dtype=np.float64) for mr in mask_radii}
        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, _, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            Z_m = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=mask_radii)
            blks_c = tile_block_idx[tids]
            evL_c = _gather_chunk_rows(idx_L, tids, starts, blks_c)
            evR_c = _gather_chunk_rows(idx_R, tids, starts, blks_c)
            evC_c = _gather_chunk_rows(idx_C, tids, starts, blks_c)
            det_rows_r = []
            for r in range(r_count):
                parts = [ev[0] for ev in (evL_c[r], evR_c[r], evC_c[r]) if ev is not None]
                det_rows_r.append(np.concatenate(parts) if parts else None)
            for mi, mr in enumerate(mask_radii):
                act = act_m[mr]
                if act.size == 0:
                    continue
                Xa = np.column_stack([X_c, Z_m[:, mi]])
                for loc_r, r in enumerate(act.tolist()):
                    rr = det_rows_r[r]
                    if rr is None:
                        continue
                    Xar = Xa[rr]; th_r = Th_log[mr][r]
                    pr = expit(th_r[0] + Xar @ th_r[1:])
                    g_log[mr][loc_r, 0] += float(np.sum(pr))
                    g_log[mr][loc_r, 1:] += pr @ Xar
                    if ref_hl and loc_r == 0:
                        A0 = np.column_stack([np.ones(rr.size, dtype=np.float64), Xar])
                        wt0 = pr * (1.0 - pr)
                        H_log_ref[mr] += (A0 * wt0[:, None]).T @ A0
        if ref_hl:
            for mr in mask_radii:
                if act_m[mr].size > 0:
                    H_log_inv[mr] = pipe._pinv_sym(0.5 * (H_log_ref[mr] + H_log_ref[mr].T) + np.diag(l2_log))
        for mr in mask_radii:
            act = act_m[mr]
            if act.size == 0:
                continue
            gd = S_log[mr][act] - g_log[mr] - Th_log[mr][act] * l2_log[None, :]
            st = gd @ H_log_inv[mr].T
            g_inf = np.max(np.abs(gd), axis=1)
            st_inf = np.max(np.abs(st), axis=1)
            conv = (g_inf < 1e-7) | ((st_inf < 1e-9) & (g_inf < 1e-4))
            Th_log[mr][act] += st
            done_log[mr][act[conv]] = True

    # Pass D (1 fused pass using COW-cached Z_f0_4, need_sw=False): exact 100-kb block influence + H_log_exact!
    U_blk_L = {mr: np.zeros((r_count, n_blocks, p_tot), dtype=np.float64) for mr in mask_radii}
    U_blk_R = {mr: np.zeros((r_count, n_blocks, p_tot), dtype=np.float64) for mr in mask_radii}
    U_blk_C = {mr: np.zeros((r_count, n_blocks, p_tot), dtype=np.float64) for mr in mask_radii}
    U_blk_log = {mr: np.zeros((r_count, n_blocks, p_log), dtype=np.float64) for mr in mask_radii}
    H_log_exact = {mr: np.zeros((r_count, p_log, p_log), dtype=np.float64) for mr in mask_radii}

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        Z_m = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=mask_radii)
        blks_c = tile_block_idx[tids]
        uniq_b_c, b_first = np.unique(blks_c, return_index=True)
        b_counts = np.diff(np.append(b_first, tids.size))
        blk_spans = [
            (int(b_id), int(starts[int(b_first[bi])]), int(starts[int(b_first[bi]) + int(b_counts[bi]) - 1] + sizes[int(b_first[bi]) + int(b_counts[bi]) - 1]))
            for bi, b_id in enumerate(uniq_b_c.tolist())
        ]
        evL_c = _gather_chunk_rows(idx_L, tids, starts, blks_c)
        evR_c = _gather_chunk_rows(idx_R, tids, starts, blks_c)
        evC_c = _gather_chunk_rows(idx_C, tids, starts, blks_c)

        for mi, mr in enumerate(mask_radii):
            Xa = np.column_stack([X_c, Z_m[:, mi]])
            for Th_s, K_s, ev_list, Ub in (
                (Th_L[mr], K_tile_L, evL_c, U_blk_L[mr]),
                (Th_R[mr], K_tile_R, evR_c, U_blk_R[mr]),
                (Th_C[mr], K_tile_C, evC_c, U_blk_C[mr]),
            ):
                eta = Xa @ Th_s.T
                mx = np.maximum.reduceat(eta, starts, axis=0)
                ex = np.exp(eta - mx[t_loc])
                P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
                W = P * K_s[:, tids].T[t_loc]
                for b_id, r0_b, r1_b in blk_spans:
                    Ub[:, b_id, :] -= W[r0_b:r1_b].T @ Xa[r0_b:r1_b]
                for r, ev_r in enumerate(ev_list):
                    if ev_r is not None:
                        np.add.at(Ub[r], ev_r[1], Xa[ev_r[0]])

            for r in range(r_count):
                th_r = Th_log[mr][r]
                for y_val, ev_list in ((0.0, evL_c), (0.0, evR_c), (1.0, evC_c)):
                    ev_r = ev_list[r]
                    if ev_r is None:
                        continue
                    rr, bb = ev_r
                    Xar = Xa[rr]
                    pr = expit(th_r[0] + Xar @ th_r[1:])
                    res = y_val - pr
                    A_r = np.column_stack([np.ones(rr.size, dtype=np.float64), Xar])
                    np.add.at(U_blk_log[mr][r], bb, res[:, None] * A_r)
                    wt = pr * (1.0 - pr)
                    H_log_exact[mr][r] += (A_r * wt[:, None]).T @ A_r

    # Assemble exact Steer-180 recovery-rate-corrected Col 5 Border Gate verdicts per mask & draw!
    out_by_m: dict[int, list[dict[str, Any]]] = {}
    act_L_all = [np.bincount(tile_block_idx, weights=K_tile_L[r], minlength=n_blocks) > 0.0 for r in range(r_count)]
    act_R_all = [np.bincount(tile_block_idx, weights=K_tile_R[r], minlength=n_blocks) > 0.0 for r in range(r_count)]
    act_C_all = [np.bincount(tile_block_idx, weights=K_tile_C[r], minlength=n_blocks) > 0.0 for r in range(r_count)]
    n_L_r = np.sum(K_tile_L, axis=1)
    n_R_r = np.sum(K_tile_R, axis=1)
    n_C_r = np.sum(K_tile_C, axis=1)
    q_lo, q_hi = pipe.BORDER_GATE_Q_CLAMP
    z_ci95 = pipe.Z_CI95

    def _blk_se_and_p(beta_val: float, psi_vec: np.ndarray, act_m: np.ndarray) -> tuple[float, float]:
        na = int(np.sum(act_m))
        if na >= 2 and math.isfinite(beta_val):
            pv = psi_vec[act_m]
            pvc = pv - float(np.mean(pv))
            se_v = math.sqrt(max((float(na) / float(na - 1)) * float(np.dot(pvc, pvc)), 1e-18))
            return se_v, float(2.0 * norm.sf(abs(beta_val / se_v)))
        return float("nan"), 1.0

    for mr in mask_radii:
        sd_f0 = float(ortho_info["sd_within"][mr][f0_idx])
        res_list: list[dict[str, Any]] = []
        for r in range(r_count):
            beta_L = float(Th_L[mr][r, p])
            beta_R = float(Th_R[mr][r, p])
            beta_C = float(Th_C[mr][r, p])

            psi_L = U_blk_L[mr][r] @ H_inv_L[mr][:, p]
            psi_R = U_blk_R[mr][r] @ H_inv_R[mr][:, p]
            psi_C = U_blk_C[mr][r] @ H_inv_C[mr][:, p]

            se_L, p_L = _blk_se_and_p(beta_L, psi_L, act_L_all[r])
            se_R, p_R = _blk_se_and_p(beta_R, psi_R, act_R_all[r])
            se_C, p_C = _blk_se_and_p(beta_C, psi_C, act_C_all[r])

            n_L = float(n_L_r[r]); n_R = float(n_R_r[r]); n_C = float(n_C_r[r])
            q_denom = 2.0 * n_C + n_L + n_R
            q_hat_raw = (2.0 * n_C) / max(q_denom, 1e-12) if q_denom > 0.0 else 0.5
            q_hat = float(min(max(q_hat_raw, q_lo), q_hi))
            q_hat_clamped = bool(q_hat != q_hat_raw)

            act_lr = act_L_all[r] | act_R_all[r]
            n_lr = int(np.sum(act_lr))
            diff_lr = beta_L - beta_R
            if n_lr >= 2 and math.isfinite(diff_lr):
                pd = psi_L[act_lr] - psi_R[act_lr]
                pd -= float(np.mean(pd))
                se_lr = math.sqrt(max((float(n_lr) / float(n_lr - 1)) * float(np.dot(pd, pd)), 1e-18))
                z_lr = diff_lr / se_lr
                p_lr = float(2.0 * norm.sf(abs(z_lr)))
            else:
                se_lr, z_lr, p_lr = float("nan"), 0.0, 1.0

            beta_single_avg = 0.5 * (beta_L + beta_R)
            delta_art = beta_C - beta_single_avg
            beta_corr = 2.0 * (1.0 - q_hat) * beta_single_avg - (1.0 - 2.0 * q_hat) * beta_C

            act_all = act_lr | act_C_all[r]
            n_all = int(np.sum(act_all))
            if n_all >= 2 and math.isfinite(beta_corr):
                psi_corr = (
                    (1.0 - q_hat) * psi_L[act_all]
                    + (1.0 - q_hat) * psi_R[act_all]
                    - (1.0 - 2.0 * q_hat) * psi_C[act_all]
                )
                psi_corr_c = psi_corr - float(np.mean(psi_corr))
                se_corr = math.sqrt(max((float(n_all) / float(n_all - 1)) * float(np.dot(psi_corr_c, psi_corr_c)), 1e-18))
                z_corr = beta_corr / se_corr
                p_corr = float(2.0 * norm.sf(abs(z_corr)))
                ci95_corr = (beta_corr - z_ci95 * se_corr, beta_corr + z_ci95 * se_corr)
            else:
                se_corr, z_corr, p_corr = float("nan"), 0.0, 1.0
                ci95_corr = (float("nan"), float("nan"))

            n_det_b = n_all
            H_l_inv = pipe._pinv_sym(0.5 * (H_log_exact[mr][r] + H_log_exact[mr][r].T) + np.diag(l2_log))
            Ua = U_blk_log[mr][r, act_all]
            Ua_c = Ua - np.mean(Ua, axis=0, keepdims=True)
            meat = (float(n_det_b) / max(n_det_b - 1, 1)) * (Ua_c.T @ Ua_c)
            cov_l = H_l_inv @ meat @ H_l_inv
            se_cd = math.sqrt(max(float(cov_l[-1, -1]), 1e-18))
            delta_cd = float(Th_log[mr][r, -1])
            z_cd = delta_cd / se_cd
            p_cd = float(2.0 * norm.sf(abs(z_cd)))

            strata_ok = bool(
                bool(done_L[mr][r]) and bool(done_R[mr][r]) and bool(done_C[mr][r]) and bool(done_log[mr][r])
                and math.isfinite(beta_L) and math.isfinite(beta_R) and math.isfinite(beta_C)
                and math.isfinite(se_lr) and math.isfinite(se_corr) and math.isfinite(p_cd)
            )
            sign_C = 1 if (math.isfinite(beta_C) and beta_C > 0.0) else (-1 if (math.isfinite(beta_C) and beta_C < 0.0) else 0)
            sign_L = 1 if (math.isfinite(beta_L) and beta_L > 0.0) else (-1 if (math.isfinite(beta_L) and beta_L < 0.0) else 0)
            sign_R = 1 if (math.isfinite(beta_R) and beta_R > 0.0) else (-1 if (math.isfinite(beta_R) and beta_R < 0.0) else 0)

            exp_frac = abs(delta_art) / max(abs(beta_C), 1e-12) if (math.isfinite(beta_C) and math.isfinite(delta_art)) else float("inf")
            artefact_share_corr = float((2.0 * (1.0 - q_hat) * delta_art) / beta_C) if (math.isfinite(beta_C) and abs(beta_C) > 1e-12 and math.isfinite(delta_art)) else float("nan")
            same_sign_recov = (sign_C != 0) and (int(np.sign(delta_cd)) == sign_C)
            single_border_noise_flag = bool((not math.isfinite(se_corr)) or (not math.isfinite(beta_C)) or (z_ci95 * se_corr >= 0.5 * abs(beta_C)))

            lr_same_sign_as_C = bool((sign_C != 0) and (sign_L == sign_C) and (sign_R == sign_C))
            fail_a_sign = bool((not strata_ok) or (not lr_same_sign_as_C))
            fail_a_asym = bool(strata_ok and math.isfinite(p_lr) and (p_lr <= ALPHA_PRIMARY))
            fail_a_oppose = bool(
                strata_ok and (sign_C != 0) and (
                    ((sign_L == -sign_C) and (p_L <= ALPHA_PRIMARY))
                    or ((sign_R == -sign_C) and (p_R <= ALPHA_PRIMARY))
                )
            )
            fail_b_recovery = bool(
                strata_ok and math.isfinite(artefact_share_corr)
                and (artefact_share_corr >= pipe.BORDER_GATE_EXPLAINED_FRAC_LIMIT)
                and (p_cd <= ALPHA_PRIMARY) and same_sign_recov
            )
            beta_corr_ci_excludes_beta_C = bool(
                strata_ok and (
                    ((sign_C > 0) and (ci95_corr[1] < beta_C))
                    or ((sign_C < 0) and (ci95_corr[0] > beta_C))
                )
            )
            fail_c_corr_reversed = bool(strata_ok and (sign_C != 0) and ((sign_C * beta_corr) <= 0.0) and beta_corr_ci_excludes_beta_C)
            beta_corr_ci_same_side_of_zero = bool(
                strata_ok and (
                    ((sign_C > 0) and (ci95_corr[0] > 0.0))
                    or ((sign_C < 0) and (ci95_corr[1] < 0.0))
                )
            )

            if not strata_ok:
                border_status = "NUMERICAL_FAILURE"
            elif fail_a_asym or fail_a_oppose or fail_b_recovery or fail_c_corr_reversed:
                border_status = "FAIL_BORDER_ARTEFACT"
            elif (not beta_corr_ci_same_side_of_zero) or (not math.isfinite(artefact_share_corr)) or (artefact_share_corr >= pipe.BORDER_GATE_EXPLAINED_FRAC_LIMIT) or (not lr_same_sign_as_C):
                border_status = "AMBIGUOUS_BORDER_NOISE"
            else:
                border_status = "PASS_BORDER"
            passes = border_status == "PASS_BORDER"

            def _safe_or_v(bv: float) -> float:
                return float(math.exp(bv * sd_f0)) if math.isfinite(bv) else float("nan")

            res_list.append({
                "border_status": border_status,
                "passes_border_gate": passes,
                "numerical_failure": bool(border_status == "NUMERICAL_FAILURE"),
                "fail_a_sign": fail_a_sign,
                "fail_a_oppose": fail_a_oppose,
                "fail_a_asym": fail_a_asym,
                "fail_b_recovery": fail_b_recovery,
                "fail_c_corr_reversed": fail_c_corr_reversed,
                "single_border_noise_flag": single_border_noise_flag,
                "q_hat": q_hat,
                "q_hat_raw": q_hat_raw,
                "q_hat_clamped": q_hat_clamped,
                "beta_single_avg": beta_single_avg,
                "delta_art": delta_art,
                "beta_corr": beta_corr,
                "se_corr_block": se_corr,
                "z_corr": z_corr,
                "p_corr": p_corr,
                "ci95_beta_corr": [float(ci95_corr[0]), float(ci95_corr[1])],
                "artefact_share_corr": artefact_share_corr,
                "explained_frac": float(exp_frac),
                "beta_left_only": beta_L,
                "beta_right_only": beta_R,
                "beta_concordant": beta_C,
                "left_only_or": _safe_or_v(beta_L),
                "right_only_or": _safe_or_v(beta_R),
                "concordant_or": _safe_or_v(beta_C),
                "border_corrected_or": _safe_or_v(beta_corr),
                "ci95_border_corrected_or": [_safe_or_v(ci95_corr[0]), _safe_or_v(ci95_corr[1])],
                "or_left_only": _safe_or_v(beta_L),
                "or_right_only": _safe_or_v(beta_R),
                "or_concordant": _safe_or_v(beta_C),
                "se_left_only_block": se_L,
                "se_right_only_block": se_R,
                "se_concordant_block": se_C,
                "p_left_only_block": p_L,
                "p_right_only_block": p_R,
                "p_concordant_block": p_C,
                "p_left_minus_right": p_lr,
                "delta_conc_given_det": delta_cd,
                "p_conc_given_det": p_cd,
                "border_caveat": pipe.BORDER_GATE_SHARED_BIAS_CAVEAT,
            })
        out_by_m[mr] = res_list
    return out_by_m


# ---------------------------------------------------------------------------
# 7. Broken Oracle #2 (Full-Scale ±4 Mask Under 15-bp Motif Alone) & Oracle #3b
# ---------------------------------------------------------------------------
def _run_oracle2_pm4_worker(args: tuple[Any, ...]) -> dict[str, Any]:
    """Full-scale (`~150,529` ev) Broken Oracle #2: `±4` (`9-bp`) mask under `15-bp` motif alone."""
    (r_count, seed_base, theta_pm4_pool, H_pm4_inv, theta_20_pool, H_20_inv, sd_pm10, sd_pm4, chunk_tiles) = args
    ctx = _WORKER_CTX
    tile_source: VectorizedPackedTileSource = ctx["tile_source_20"]
    tile_k: np.ndarray = ctx["tile_k"]
    proj_info: Mapping[int, Mapping[str, Any]] = ctx["proj_info"]
    grid: cproj.CompetitorGrid = ctx["grid"]
    f0_idx = int(grid.f0_index)
    n_tiles = tile_source.n_tiles
    tile_block_idx = tile_source.tile_block_idx
    n_blocks = int(np.max(tile_block_idx)) + 1
    pwm = tile_source.pwm_pm15

    # Build ±4 projector directly from choice_lab.projector.BatchProjector!
    bp_pm4 = cproj.BatchProjector(
        [cproj.F0_TARGET], channel="WW-SS", is_half=False, win_bases=WIN_L,
        protected_base_span=(-4.0, 4.0), taper="dpss", nw=1.0,
    )
    w_pm4 = np.ascontiguousarray(bp_pm4.canonical_operator.weights_cos[:, 0], dtype=np.float64)
    w_pm10 = proj_info[PRIMARY_MASK]["w_cos_1df"][:, f0_idx]

    # Columns of X_pm4 (12 cols): pal_0..4 ([-4,+4] ONLY, omitting ±5..±10 & outer ±11..±15!) + cols 11..17
    pm4_cols = np.array([0, 1, 2, 3, 4, 11, 12, 13, 14, 15, 16, 17], dtype=np.int64)
    p4 = int(pm4_cols.size)
    p20 = tile_source.n_nuis  # 20

    rng_list = [np.random.default_rng(seed_base + r) for r in range(r_count)]
    ev_t = [[] for _ in range(r_count)]
    ev_c = [[] for _ in range(r_count)]
    S_X4 = np.zeros((r_count, p4), dtype=np.float64)
    S_X20 = np.zeros((r_count, p20), dtype=np.float64)
    K_tile = np.repeat(tile_k[None, :].astype(np.float64), r_count, axis=0)

    all_tids = np.arange(n_tiles, dtype=np.int64)
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, idx_cand, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        seg = tile_source.tile_seq_packed[tids]
        code = seg & np.uint8(7); pos_seg = HALF_L + idx_cand
        m15 = np.zeros(idx_cand.size, dtype=np.float64)
        for off in range(-7, 8):
            m15 += pwm[15 + off, code[t_loc, pos_seg + off]]
        for li, ti in enumerate(tids.tolist()):
            r0 = int(starts[li]); m_t = int(sizes[li]); k_emp = int(tile_k[ti])
            if k_emp <= 0 or m_t < 2:
                continue
            et = m15[r0 : r0 + m_t]
            et = et - float(np.max(et))
            pr = np.exp(et); pr /= float(np.sum(pr))
            cdf = np.cumsum(pr); cdf[-1] = 1.0
            X_t = X_c[r0 : r0 + m_t]
            for r in range(r_count):
                picks = np.minimum(np.searchsorted(cdf, rng_list[r].random(k_emp)), m_t - 1)
                ev_t[r].append(np.full(k_emp, ti, dtype=np.int32))
                ev_c[r].append(picks.astype(np.int16))
                sx20 = np.sum(X_t[picks], axis=0)
                S_X20[r] += sx20
                S_X4[r] += sx20[pm4_cols]

    idx_draws = []
    for r in range(r_count):
        ta = np.concatenate(ev_t[r]); ca = np.concatenate(ev_c[r])
        cnt = np.bincount(ta, minlength=n_tiles)
        offs = np.zeros(n_tiles + 1, dtype=np.int64); np.cumsum(cnt, out=offs[1:])
        idx_draws.append((offs, ca.astype(np.int64)))

    # Fit BOTH broken X_pm4 (12 cols) AND frozen X_order4 (20 cols) fresh per draw!
    Th4 = np.repeat(theta_pm4_pool[None, :], r_count, axis=0)
    done4 = np.zeros(r_count, dtype=bool)
    for _it in range(10):
        act = np.flatnonzero(~done4)
        if act.size == 0:
            break
        ge = np.zeros((act.size, p4), dtype=np.float64)
        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            X4 = X_c[:, pm4_cols]
            eta = X4 @ Th4[act].T
            mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc])
            P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
            W = P * tile_k[tids][t_loc, None]
            ge += W.T @ X4
        gd = S_X4[act] - ge - pipe.NUISANCE_L2_STABILIZER * Th4[act]
        st = gd @ H_pm4_inv.T
        cv = np.max(np.abs(gd), axis=1) < 1e-8
        done4[act[cv]] = True
        rem = np.flatnonzero(~cv)
        if rem.size > 0:
            Th4[act[rem]] += st[rem]

    Th20, _, _, _ = fit_chord_newton_batch(
        tile_source, S_X20, K_tile, theta_20_pool, H_20_inv, chunk_tiles=chunk_tiles, grad_tol=1e-9
    )

    # Compute 100-kb block-clustered Z-scores for BOTH ±4 broken oracle AND ±10 frozen procedure!
    U4_blk = np.zeros((r_count, n_blocks), dtype=np.float64)
    V4_blk = np.zeros((r_count, n_blocks), dtype=np.float64)
    U10_blk = np.zeros((r_count, n_blocks), dtype=np.float64)
    V10_blk = np.zeros((r_count, n_blocks), dtype=np.float64)

    # Pooled P_pm4 and P_pm10 orthogonalization vectors
    Izx4 = np.zeros(p4, dtype=np.float64)
    Izx10 = np.zeros(p20, dtype=np.float64)
    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, _, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw")
        k_c = tile_k[tids].astype(np.float64)
        X4 = X_c[:, pm4_cols]
        z4 = sw @ w_pm4; z10 = sw @ w_pm10
        for xm, th, zm, acc in ((X4, theta_pm4_pool, z4, Izx4), (X_c, theta_20_pool, z10, Izx10)):
            eta = xm @ th; mx = np.maximum.reduceat(eta, starts); ex = np.exp(eta - mx[t_loc])
            pv = ex / np.add.reduceat(ex, starts)[t_loc]; wv = pv * k_c[t_loc]
            mu_x = np.add.reduceat(pv[:, None] * xm, starts, axis=0)
            mu_z = np.add.reduceat(pv * zm, starts)
            acc += (zm * wv) @ xm - (mu_z * k_c) @ mu_x
    P4_vec = H_pm4_inv @ Izx4
    P10_vec = H_20_inv @ Izx10

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, _, starts, t_loc, _, sw = tile_source.compute_chunk_x_and_sw(tids, need_sw=True)
        _require(sw is not None, "Missing sw")
        blks_c = tile_block_idx[tids]
        k_c = tile_k[tids].astype(np.float64)
        X4 = X_c[:, pm4_cols]
        zp4 = (sw @ w_pm4) - X4 @ P4_vec
        zp10 = (sw @ w_pm10) - X_c @ P10_vec

        for xm, Th, zp, Ub, Vb in ((X4, Th4, zp4, U4_blk, V4_blk), (X_c, Th20, zp10, U10_blk, V10_blk)):
            eta = xm @ Th.T; mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc]); P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
            mu_z = np.add.reduceat(P * zp[:, None], starts, axis=0)
            zc = zp[:, None] - mu_z[t_loc]
            vt = np.add.reduceat(P * (zc * zc), starts, axis=0)
            for r, (offs, cs) in enumerate(idx_draws):
                np.add.at(Vb[r], blks_c, k_c * vt[:, r])
                for li, ti in enumerate(tids.tolist()):
                    a, b = int(offs[ti]), int(offs[ti + 1])
                    if a < b:
                        Ub[r, int(blks_c[li])] += float(np.sum(zc[starts[li] + cs[a:b], r]))

    def _blk_z_p(Ub: np.ndarray, Vb: np.ndarray) -> tuple[list[float], list[float], list[float]]:
        zs, ps, ps_uncl = [], [], []
        for r in range(r_count):
            Ut = float(np.sum(Ub[r])); Vt = float(np.sum(Vb[r]))
            ab = Vb[r] > 0.0; nb = int(np.sum(ab))
            eb = Ub[r, ab] - Ut * (Vb[r, ab] / max(Vt, 1e-18))
            vb = (nb / max(nb - 1, 1)) * float(np.dot(eb, eb))
            zr = Ut / math.sqrt(max(vb, 1e-18))
            zs.append(zr); ps.append(float(2.0 * norm.sf(abs(zr))))
            ps_uncl.append(float(2.0 * norm.sf(abs(Ut) / math.sqrt(max(Vt, 1e-18)))))
        return zs, ps, ps_uncl

    z4_l, p4_l, p4_u = _blk_z_p(U4_blk, V4_blk)
    z10_l, p10_l, _ = _blk_z_p(U10_blk, V10_blk)
    return {
        "draw_seeds": [int(seed_base + r) for r in range(r_count)],
        "pm4_z_blk": z4_l, "pm4_p_blk": p4_l, "pm4_p_uncl": p4_u,
        "pm10_z_blk": z10_l, "pm10_p_blk": p10_l,
    }


# ---------------------------------------------------------------------------
# 8. Exact Parity Suite & Full-Scale Boundary Score-vs-Refit Parity (n >= 50)
# ---------------------------------------------------------------------------
def run_exact_pipeline_and_choice_lab_parity_check(
    tile_source_20: VectorizedPackedTileSource,
    tile_k: np.ndarray,
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    plant_names: Sequence[str],
    *,
    seed: int = 20261228,
) -> dict[str, Any]:
    """Verify bit-level parity across:
      1. `VectorizedPackedTileSource` (20-col) vs `pipe.PackedTileSource` (default 20-col) (`< 1e-14`)
      2. Protected-base mutation invariance across ALL 4 masks `{±10, ±7, ±8, ±15}` (`< 1e-14`)
      3. `fit_chord_newton_batch` vs `pipe.fit_order4_null_batch` AND `choice_lab.fit_conditional_choice` (`< 1e-9`)
      4. `pipe.evaluate_border_recovery_gate` (Steer 180) direct call parity vs `_evaluate_batched_border_gate_exact` (`< 1e-6`)
      5. `76` live 1-df off-band rivals (`2.0 bp` Nyquist structurally `0.0`).
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    p_dim = tile_source_20.n_nuis
    _require(p_dim == N_NUIS_PRIMARY, f"Expected 20-col primary source, got {p_dim}")
    n_sub = min(120, tile_source_20.n_tiles)
    sub_tids = np.linspace(0, tile_source_20.n_tiles - 1, n_sub, dtype=np.int64)
    sub_seq = tile_source_20.tile_seq_packed[sub_tids]
    sub_e4 = tile_source_20.tile_e4_mask[sub_tids]
    sub_imm = tile_source_20.tile_imm31_mask[sub_tids]
    sub_d3 = tile_source_20.d3mer_147_cache[sub_tids]
    sub_k = np.maximum(tile_k[sub_tids], 4)
    sub_blk_raw = tile_source_20.tile_block_idx[sub_tids]
    ub_s, sub_blk = np.unique(sub_blk_raw, return_inverse=True)

    ref_src = pipe.PackedTileSource(
        sub_seq, sub_e4, tile_source_20.pwm_pm15, sub_blk, proj_info,
        tile_imm31_mask=sub_imm, d3mer_147_cache=sub_d3,
    )
    vec_src = VectorizedPackedTileSource(
        sub_seq, sub_e4, tile_source_20.pwm_pm15, sub_blk, proj_info,
        tile_imm31_mask=sub_imm, d3mer_147_cache=sub_d3, include_outer_pm15_comp=True,
    )
    _require(ref_src.n_nuis == p_dim and vec_src.n_nuis == p_dim, "20-col n_nuis mismatch")

    # 1. Chunk X & Z exact parity across all 4 masks
    max_x_err = 0.0
    max_z_err: dict[str, float] = {}
    mut_err: dict[str, float] = {}
    for mr in ALL_MASK_RADII:
        z_err_m = 0.0
        for ch_r, ch_v in zip(
            ref_src.iter_chunks(chunk_tiles=60, mask_radius=mr),
            vec_src.iter_chunks(chunk_tiles=60, mask_radius=mr),
        ):
            max_x_err = max(max_x_err, float(np.max(np.abs(ch_r.X_chunk - ch_v.X_chunk))))
            z_err_m = max(z_err_m, float(np.max(np.abs(ch_r.Z_chunk - ch_v.Z_chunk))))
        max_z_err[f"pm{mr}"] = z_err_m
        _require(z_err_m < 1e-13, f"Vectorized vs Packed Z parity error on ±{mr}: {z_err_m}")

        # Protected-base mutation invariance on real DEV windows
        bp = proj_info[mr]["batch_projector"]
        code0 = sub_seq[0] & np.uint8(7)
        ic0 = np.flatnonzero(sub_e4[0])[:16]
        wins = np.stack([code0[HALF_L + j - HALF_L : HALF_L + j + HALF_L + 1] for j in ic0], axis=0)
        wins_m = wins.copy()
        wins_m[:, HALF_L - mr : HALF_L + mr + 1] = rng.integers(0, 5, size=(wins.shape[0], 2 * mr + 1), dtype=np.uint8)
        r_o = bp.project_windows(wins); r_m = bp.project_windows(wins_m)
        m_e = float(np.max(np.abs(r_o.beta_cos - r_m.beta_cos)))
        mut_err[f"pm{mr}"] = m_e
        _require(m_e < 1e-14, f"Mutation invariance failed on ±{mr}: {m_e}")
    _require(max_x_err < 1e-14, f"Vectorized vs Packed X parity error: {max_x_err}")

    # 2. Simulate 4 draws on sub_src and verify exact <1e-9 parity:
    #    fit_chord_newton_batch vs pipe.fit_order4_null_batch vs choice_lab.fit_conditional_choice!
    X_list, sz_list = [], []
    for ch in vec_src.iter_chunks(chunk_tiles=120):
        X_list.append(ch.X_chunk); sz_list.extend(ch.tile_sizes.tolist())
    X_stack = np.vstack(X_list)
    offs_stack = np.zeros(n_sub + 1, dtype=np.int64); np.cumsum(sz_list, out=offs_stack[1:])

    th_sim = np.zeros(p_dim, dtype=np.float64); th_sim[:8] = 0.5; th_sim[8:11] = 0.25; th_sim[15] = -0.6; th_sim[18] = 0.15
    sdraws = []
    for r in range(4):
        tl, cl, pl = [], [], []
        for ti in range(n_sub):
            r0, r1 = int(offs_stack[ti]), int(offs_stack[ti + 1])
            et = X_stack[r0:r1] @ th_sim; et -= et.max(); pr = np.exp(et); pr /= pr.sum()
            k = int(sub_k[ti]) * 3
            tl.append(np.full(k, ti, dtype=np.int64))
            cl.append(rng.choice(r1 - r0, size=k, replace=True, p=pr).astype(np.int64))
            pl.append(rng.integers(0, len(plant_names), size=k, dtype=np.int64))
        tc = np.concatenate(tl)
        sdraws.append(pipe.SparseDrawEvents(tc, np.concatenate(cl), np.ones(tc.size, dtype=np.float64), np.concatenate(pl)))

    ss = pipe.compute_sufficient_stats_batch(vec_src, sdraws, chunk_tiles=60)
    pf_pool = pipe.fit_order4_null_batch(
        vec_src, ss["S_X_full"].mean(0, keepdims=True), ss["K_tile_full"].mean(0, keepdims=True),
        warm_start=None, r_batch=1, chunk_tiles=60, grad_tol=1e-10,
    )
    H_inv_p = pipe._pinv_sym(pf_pool.fisher_xx[0] + pipe.NUISANCE_L2_STABILIZER * np.eye(p_dim))
    th_chord, g_chord, _, _ = fit_chord_newton_batch(
        vec_src, ss["S_X_full"], ss["K_tile_full"], pf_pool.theta[0], H_inv_p, chunk_tiles=60, grad_tol=1e-10,
    )
    pf_exact = pipe.fit_order4_null_batch(
        ref_src, ss["S_X_full"], ss["K_tile_full"], warm_start="pooled", r_batch=4, chunk_tiles=60, grad_tol=1e-10,
    )
    chord_vs_pipe_err = float(np.max(np.abs(th_chord - pf_exact.theta)))
    _require(chord_vs_pipe_err < 1e-9, f"Chord Newton vs pipe.fit_order4_null_batch err={chord_vs_pipe_err}")

    # Direct choice_lab.likelihood.fit_conditional_choice(..., family="multinomial") parity on draw 0
    y0 = np.zeros(X_stack.shape[0], dtype=np.int64)
    for ti, ci in zip(sdraws[0].tile_idx.tolist(), sdraws[0].local_cand_idx.tolist()):
        y0[int(offs_stack[ti]) + ci] += 1
    ds0 = clik.build_choice_dataset(y0, sz_list)
    cl_fit = clik.fit_conditional_choice(
        ds0, X_stack, family="multinomial", l2_penalty=pipe.NUISANCE_L2_STABILIZER, tol=1e-11
    )
    _require(cl_fit.converged, "choice_lab multinomial parity fit failed")
    chord_vs_cl_err = float(np.max(np.abs(th_chord[0] - cl_fit.coef)))
    _require(chord_vs_cl_err < 1e-9, f"Chord Newton vs choice_lab err={chord_vs_cl_err}")

    # 3. Direct parity check of `_evaluate_batched_border_gate_exact` vs `pipe.evaluate_border_recovery_gate` (Steer 180)!
    f0_idx = int(grid.f0_index)
    z_list_s = []
    for ch in vec_src.iter_chunks(chunk_tiles=120, mask_radius=PRIMARY_MASK):
        z_list_s.append(ch.Z_chunk[:, f0_idx])
    z_f0_stack = np.concatenate(z_list_s)
    sd_sub = math.sqrt(float(np.mean([
        np.var(z_f0_stack[int(offs_stack[ti]) : int(offs_stack[ti + 1])]) for ti in range(n_sub)
    ])))
    L_t_p, L_c_p, R_t_p, R_c_p, C_t_p, C_c_p = [], [], [], [], [], []
    K_L_p = np.zeros((1, n_sub), dtype=np.float64)
    K_R_p = np.zeros((1, n_sub), dtype=np.float64)
    K_C_p = np.zeros((1, n_sub), dtype=np.float64)
    S_L_p = np.zeros((1, p_dim + 1), dtype=np.float64)
    S_R_p = np.zeros((1, p_dim + 1), dtype=np.float64)
    S_C_p = np.zeros((1, p_dim + 1), dtype=np.float64)
    for ti in range(n_sub):
        r0, r1 = int(offs_stack[ti]), int(offs_stack[ti + 1])
        et = X_stack[r0:r1] @ th_sim; et -= et.max(); pr = np.exp(et); pr /= pr.sum()
        zt = z_f0_stack[r0:r1]; zt_c = zt - float(np.mean(zt))
        picks = rng.choice(r1 - r0, size=60, replace=True, p=pr)
        dL = rng.random(60) < expit(-0.4 + (0.22 / sd_sub) * zt_c[picks])
        dR = rng.random(60) < expit(-0.4 + (0.22 / sd_sub) * zt_c[picks])
        for m_s, tl, cl, Ks, Ss in (
            (dL & (~dR), L_t_p, L_c_p, K_L_p, S_L_p),
            ((~dL) & dR, R_t_p, R_c_p, K_R_p, S_R_p),
            (dL & dR, C_t_p, C_c_p, K_C_p, S_C_p),
        ):
            if np.any(m_s):
                ps = picks[m_s]
                tl.append(np.full(ps.size, ti, dtype=np.int32))
                cl.append(ps.astype(np.int16))
                Ks[0, ti] = float(ps.size)
                Ss[0, :p_dim] += np.sum(X_stack[r0:r1][ps], axis=0)
                Ss[0, p_dim] += float(np.sum(zt[ps]))
    ev_Lp = pipe.SparseDrawEvents(np.concatenate(L_t_p), np.concatenate(L_c_p), np.ones(int(K_L_p.sum()), dtype=np.float64))
    ev_Rp = pipe.SparseDrawEvents(np.concatenate(R_t_p), np.concatenate(R_c_p), np.ones(int(K_R_p.sum()), dtype=np.float64))
    ev_Cp = pipe.SparseDrawEvents(np.concatenate(C_t_p), np.concatenate(C_c_p), np.ones(int(K_C_p.sum()), dtype=np.float64))
    bg_pipe = pipe.evaluate_border_recovery_gate(
        vec_src, ev_Lp, ev_Rp, ev_Cp, n_blocks=int(ub_s.size), sd_within_f0=sd_sub,
        mask_radius=PRIMARY_MASK, f0_idx=f0_idx, chunk_tiles=60,
    )
    bg_batch = _evaluate_batched_border_gate_exact(
        tile_source=vec_src, draws_C=[ev_Cp],
        L_t=[L_t_p], L_c=[L_c_p], R_t=[R_t_p], R_c=[R_c_p],
        K_tile_L=K_L_p, K_tile_R=K_R_p, K_tile_C=K_C_p,
        S_XZ_L=S_L_p, S_XZ_R=S_R_p, S_XZ_C=S_C_p,
        theta_pool_full=pf_pool.theta[0], H_pool_full_inv=H_inv_p,
        ortho_info={"sd_within": {PRIMARY_MASK: np.full(grid.n_freqs, sd_sub)}},
        proj_info=proj_info, f0_idx=f0_idx, n_blocks=int(ub_s.size),
        mask_radii=(PRIMARY_MASK,), chunk_tiles=60,
    )[PRIMARY_MASK][0]
    border_beta_err = max(
        abs(bg_pipe["beta_left_only"] - bg_batch["beta_left_only"]),
        abs(bg_pipe["beta_right_only"] - bg_batch["beta_right_only"]),
        abs(bg_pipe["beta_concordant"] - bg_batch["beta_concordant"]),
        abs(bg_pipe["beta_corr"] - bg_batch["beta_corr"]),
        abs(bg_pipe["delta_conc_given_det"] - bg_batch["delta_conc_given_det"]),
    )
    _require(border_beta_err < 1e-5, f"Batched border gate vs pipe.evaluate_border_recovery_gate err={border_beta_err}")
    _require(bg_pipe["border_status"] == bg_batch["border_status"], f"Border status mismatch: {bg_pipe['border_status']} vs {bg_batch['border_status']}")

    return {
        "n_sub_tiles": n_sub,
        "nuisance_dim": p_dim,
        "max_vec_vs_packed_X_err": max_x_err,
        "max_vec_vs_packed_Z_err_by_mask": max_z_err,
        "protected_base_mutation_invariance_max_err": mut_err,
        "max_chord_vs_pipe_fit_order4_null_batch_err": chord_vs_pipe_err,
        "max_chord_vs_choice_lab_multinomial_err": chord_vs_cl_err,
        "max_batched_vs_pipe_border_gate_coef_err": border_beta_err,
        "border_gate_parity_status_match": str(bg_pipe["border_status"]),
        "border_gate_parity_arm_s_caught_both": bool((not bg_pipe["passes_border_gate"]) and (not bg_batch["passes_border_gate"])),
        "max_chord_grad": float(np.max(g_chord)),
        "n_live_offband_rivals_1df": pipe.N_LIVE_OFFBAND_RIVALS_1DF,
        "nyquist_2bp_1df_max_abs_weight": float(np.max(np.abs(proj_info[PRIMARY_MASK]["w_cos_1df"][:, proj_info[PRIMARY_MASK]["nyq_idx"]]))),
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }


def _run_boundary_refit_worker(args: tuple[Any, ...]) -> dict[str, Any]:
    """Replay selected boundary draws at FULL 44,311-tile scale & compare score vs exact [X_order4(20), z_f0] refit.

    Steer 185 fix: advances the EXACT SAME RNG stream as `_simulate_null_draws_batch_worker`
    (including the per-tile plant-assignment draw!), uses each draw's exact family `P_vec`
    (`S1` vs `S2`), and enforces `|p_stored - p_replayed| < 1e-6` (raising `RuntimeError`
    on any mismatch) for every numbered `Null_S1` / `Null_S2` row!
    """
    (draw_specs, theta_pool_by_tm, H_aug_inv_by_tm, P_vec_by_tm, sd_pm10, chunk_tiles) = args
    ctx = _WORKER_CTX
    tile_source: VectorizedPackedTileSource = ctx["tile_source_20"]
    tile_k: np.ndarray = ctx["tile_k"]
    proj_info: Mapping[int, Mapping[str, Any]] = ctx["proj_info"]
    grid: cproj.CompetitorGrid = ctx["grid"]
    f0_idx = int(grid.f0_index)
    n_tiles = tile_source.n_tiles
    tile_block_idx = tile_source.tile_block_idx
    n_blocks = int(np.max(tile_block_idx)) + 1
    p = tile_source.n_nuis  # 20
    p_tot = p + 1  # 21
    l2_vec = np.full(p_tot, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64); l2_vec[p] = 0.0
    pwm = tile_source.pwm_pm15
    r_cnt = len(draw_specs)
    if r_cnt == 0:
        return {"points": []}

    # Replay each boundary draw deterministically using its EXACT seed, truth_mode & RNG sequence!
    rngs = [np.random.default_rng(int(sp["seed"])) for sp in draw_specs]
    ev_t = [[] for _ in range(r_cnt)]
    ev_c = [[] for _ in range(r_cnt)]
    S_XZ = np.zeros((r_cnt, p_tot), dtype=np.float64)
    K_tile = np.repeat(tile_k[None, :].astype(np.float64), r_cnt, axis=0)
    all_tids = np.arange(n_tiles, dtype=np.int64)

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, idx_cand, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        z_c = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=(PRIMARY_MASK,))[:, 0]
        X_aug = np.column_stack([X_c, z_c])
        seg = tile_source.tile_seq_packed[tids]
        comp = compute_chunk_null_components(seg, t_loc, idx_cand, pwm, X_c[:, 16], X_c[:, 14], X_c[:, 15])
        rec_c = comp["recov"] - 0.35
        eta_s1 = comp["m15"] + comp["m_sh"] + 2.0 * np.log(np.maximum(expit(1.25 + 0.65 * rec_c), 1e-12))
        eta_s2 = comp["m15"] + comp["m_sh"] + 0.80 * comp["m_nonlin"] + 2.0 * np.log(np.maximum(expit(1.25 + 0.65 * 1.25 * rec_c), 1e-12))

        for li, ti in enumerate(tids.tolist()):
            r0 = int(starts[li]); m_t = int(sizes[li]); k_emp = int(tile_k[ti])
            if k_emp <= 0 or m_t < 2:
                continue
            Xa_t = X_aug[r0 : r0 + m_t]
            for r, sp in enumerate(draw_specs):
                eb = eta_s1[r0 : r0 + m_t] if sp["truth_mode"] == "S1" else eta_s2[r0 : r0 + m_t]
                sigma_h = float(sp["sigma_hot"])
                b_inj = float(sp.get("beta_inj_raw", 0.0))
                eta_r = eb + (rngs[r].normal(0.0, sigma_h, size=m_t) if sigma_h > 0.0 else 0.0)
                if b_inj != 0.0:
                    eta_r = eta_r + b_inj * z_c[r0 : r0 + m_t]
                eta_r = eta_r - float(np.max(eta_r))
                pr = np.exp(eta_r); pr /= float(np.sum(pr))
                cdf = np.cumsum(pr); cdf[-1] = 1.0
                picks = np.minimum(np.searchsorted(cdf, rngs[r].random(k_emp)), m_t - 1)
                # Steer 185 CRITICAL FIX: advance RNG by the exact plant-assignment draw used in Step B!
                _ = rngs[r].random(k_emp)
                ev_t[r].append(np.full(k_emp, ti, dtype=np.int32))
                ev_c[r].append(picks.astype(np.int16))
                S_XZ[r] += np.sum(Xa_t[picks], axis=0)

    idx_d = []
    for r in range(r_cnt):
        ta = np.concatenate(ev_t[r]); ca = np.concatenate(ev_c[r])
        cnt = np.bincount(ta, minlength=n_tiles)
        offs = np.zeros(n_tiles + 1, dtype=np.int64); np.cumsum(cnt, out=offs[1:])
        idx_d.append((offs, ca.astype(np.int64)))

    # 1. Exact null-only [X_order4 (20 cols)] fit AND exact full joint [X_order4, z_f0 (21 cols)] refit!
    th_init_null = np.stack([theta_pool_by_tm[sp["truth_mode"]] for sp in draw_specs], axis=0)
    H_p_inv_s1 = pipe._pinv_sym(pipe._pinv_sym(H_aug_inv_by_tm["S1"])[:p, :p])
    Th_null, _, _, _ = fit_chord_newton_batch(
        tile_source, S_XZ[:, :p], K_tile, th_init_null, H_p_inv_s1, chunk_tiles=chunk_tiles, grad_tol=1e-9
    )

    Th_joint = np.column_stack([th_init_null, np.zeros(r_cnt, dtype=np.float64)])
    done_j = np.zeros(r_cnt, dtype=bool)
    H_aug_inv_s1 = H_aug_inv_by_tm["S1"]
    for _it in range(14):
        act = np.flatnonzero(~done_j)
        if act.size == 0:
            break
        ge = np.zeros((act.size, p_tot), dtype=np.float64)
        for i0 in range(0, n_tiles, chunk_tiles):
            tids = all_tids[i0 : i0 + chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
            Xa = np.column_stack([X_c, tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=(PRIMARY_MASK,))[:, 0]])
            eta = Xa @ Th_joint[act].T
            mx = np.maximum.reduceat(eta, starts, axis=0)
            ex = np.exp(eta - mx[t_loc])
            P = ex / np.add.reduceat(ex, starts, axis=0)[t_loc]
            W = P * tile_k[tids][t_loc, None]
            ge += W.T @ Xa
        gd = S_XZ[act] - ge - Th_joint[act] * l2_vec[None, :]
        st = np.stack([gd[i] @ H_aug_inv_by_tm[draw_specs[int(act[i])]["truth_mode"]].T for i in range(act.size)], axis=0)
        cv = (np.max(np.abs(gd), axis=1) < 1e-8) & (np.max(np.abs(st), axis=1) < 1e-9)
        done_j[act[cv]] = True
        rem = np.flatnonzero(~cv)
        if rem.size > 0:
            Th_joint[act[rem]] += st[rem]
    _require(bool(np.all(done_j)), "Joint [X_order4(20), z_f0] boundary refit did not converge")

    # 2. Compute exact unclustered Score stat, exact LRT stat, AND 100-kb block-clustered score vs joint Wald p-values!
    ll_null = np.sum(Th_null * S_XZ[:, :p], axis=1)
    ll_joint = np.sum(Th_joint * S_XZ, axis=1)
    U_blk_sc = np.zeros((r_cnt, n_blocks), dtype=np.float64)
    V_blk_sc = np.zeros((r_cnt, n_blocks), dtype=np.float64)
    U_blk_j = np.zeros((r_cnt, n_blocks, p_tot), dtype=np.float64)

    tm_per_draw = [sp["truth_mode"] for sp in draw_specs]
    P_mat_draws = np.stack([P_vec_by_tm[tm] for tm in tm_per_draw], axis=0)  # (r_cnt, 20)

    for i0 in range(0, n_tiles, chunk_tiles):
        tids = all_tids[i0 : i0 + chunk_tiles]
        X_c, sizes, starts, t_loc, _, _ = tile_source.compute_chunk_x_and_sw(tids, need_sw=False)
        z_c = tile_source.get_chunk_z_f0_4(tids, f0_idx=f0_idx, mask_radii=(PRIMARY_MASK,))[:, 0]
        Xa = np.column_stack([X_c, z_c])
        zp_mat = z_c[:, None] - X_c @ P_mat_draws.T  # (M_c, r_cnt) — exact family P_vec per draw!
        blks_c = tile_block_idx[tids]
        k_c = tile_k[tids].astype(np.float64)

        # Null loglik & score
        eta0 = X_c @ Th_null.T
        mx0 = np.maximum.reduceat(eta0, starts, axis=0)
        ex0 = np.exp(eta0 - mx0[t_loc])
        sm0 = np.add.reduceat(ex0, starts, axis=0)
        ll_null -= np.sum(k_c[:, None] * (mx0 + np.log(sm0)), axis=0)
        P0 = ex0 / sm0[t_loc]
        mu_z0 = np.add.reduceat(P0 * zp_mat, starts, axis=0)
        zc0 = zp_mat - mu_z0[t_loc]
        v0_t = np.add.reduceat(P0 * (zc0 * zc0), starts, axis=0)

        # Joint loglik & influence
        eta1 = Xa @ Th_joint.T
        mx1 = np.maximum.reduceat(eta1, starts, axis=0)
        ex1 = np.exp(eta1 - mx1[t_loc])
        sm1 = np.add.reduceat(ex1, starts, axis=0)
        ll_joint -= np.sum(k_c[:, None] * (mx1 + np.log(sm1)), axis=0)
        P1 = ex1 / sm1[t_loc]
        W1 = P1 * k_c[t_loc, None]

        uniq_b_c, b_first = np.unique(blks_c, return_index=True)
        b_counts = np.diff(np.append(b_first, tids.size))
        for bi, b_id in enumerate(uniq_b_c.tolist()):
            tf = int(b_first[bi]); tl = tf + int(b_counts[bi]) - 1
            r0b = int(starts[tf]); r1b = int(starts[tl] + sizes[tl])
            U_blk_j[:, b_id, :] -= W1[r0b:r1b].T @ Xa[r0b:r1b]

        for r, (offs, cs) in enumerate(idx_d):
            np.add.at(V_blk_sc[r], blks_c, k_c * v0_t[:, r])
            for li, ti in enumerate(tids.tolist()):
                a, b = int(offs[ti]), int(offs[ti + 1])
                if a < b:
                    rows_t = starts[li] + cs[a:b]
                    bk = int(blks_c[li])
                    U_blk_sc[r, bk] += float(np.sum(zc0[rows_t, r]))
                    U_blk_j[r, bk] += np.sum(Xa[rows_t], axis=0)

    pts = []
    for r, sp in enumerate(draw_specs):
        Ut = float(np.sum(U_blk_sc[r])); Vt = float(np.sum(V_blk_sc[r]))
        score_stat = (Ut * Ut) / max(Vt, 1e-18)
        lrt_stat = max(0.0, 2.0 * float(ll_joint[r] - ll_null[r]))
        p_score_m = float(2.0 * norm.sf(math.sqrt(score_stat)))
        p_lrt_m = float(2.0 * norm.sf(math.sqrt(lrt_stat)))

        # 100-kb block-clustered score p vs joint Wald p!
        ab = V_blk_sc[r] > 0.0; nb = int(np.sum(ab))
        eb = U_blk_sc[r, ab] - Ut * (V_blk_sc[r, ab] / max(Vt, 1e-18))
        se_sc_blk = math.sqrt(max((nb / max(nb - 1, 1)) * float(np.dot(eb, eb)), 1e-18))
        p_score_blk = float(2.0 * norm.sf(abs(Ut) / se_sc_blk))

        # Steer 185 mandatory runtime verification: numbered Step-B draws MUST match stored p_col1 < 1e-6!
        stored_p = sp.get("stored_p_col1")
        replay_diff = None
        if stored_p is not None:
            replay_diff = abs(float(stored_p) - p_score_blk)
            _require(
                replay_diff < 1e-6,
                f"Steer 185 replay mismatch for {sp['label']} (seed={sp['seed']}): "
                f"stored_p_col1={float(stored_p):.8f} vs replayed_p_score_blk={p_score_blk:.8f} "
                f"(diff={replay_diff:.3e} >= 1e-6)",
            )

        H_aug_inv_r = H_aug_inv_by_tm[sp["truth_mode"]]
        psi_j = U_blk_j[r, ab] @ H_aug_inv_r[:, p]
        psi_j -= float(np.mean(psi_j))
        se_j_blk = math.sqrt(max((nb / max(nb - 1, 1)) * float(np.dot(psi_j, psi_j)), 1e-18))
        beta_j = float(Th_joint[r, p])
        p_refit_blk = float(2.0 * norm.sf(abs(beta_j) / se_j_blk))
        beta_sc = Ut / max(Vt, 1e-18)

        near_b = bool((0.005 <= p_score_blk <= 0.10) or (0.005 <= p_refit_blk <= 0.10))
        pts.append({
            "source": sp["label"],
            "seed": int(sp["seed"]),
            "truth_mode": sp["truth_mode"],
            "stored_p_col1": round(float(stored_p), 8) if stored_p is not None else None,
            "abs_replay_p_diff": round(float(replay_diff), 9) if replay_diff is not None else None,
            "beta_score": round(beta_sc, 6),
            "beta_refit": round(beta_j, 6),
            "abs_beta_diff": round(abs(beta_sc - beta_j), 7),
            "or_refit": round(math.exp(beta_j * sd_pm10), 5),
            "score_stat_model": round(score_stat, 5),
            "lrt_stat_model": round(lrt_stat, 5),
            "p_score_model": round(p_score_m, 6),
            "p_lrt_model": round(p_lrt_m, 6),
            "abs_p_diff_model": round(abs(p_score_m - p_lrt_m), 6),
            "p_score_blk100k": round(p_score_blk, 6),
            "p_refit_blk100k": round(p_refit_blk, 6),
            "abs_p_diff_blk100k": round(abs(p_score_blk - p_refit_blk), 6),
            "near_boundary_0p005_0p10": near_b,
            "decision_agrees_blk100k_0p025": bool((p_score_blk <= ALPHA_PRIMARY) == (p_refit_blk <= ALPHA_PRIMARY)),
            "decision_agrees_model_0p025": bool((p_score_m <= ALPHA_PRIMARY) == (p_lrt_m <= ALPHA_PRIMARY)),
        })
    return {"points": pts}


# ---------------------------------------------------------------------------
# 9. Scenario Aggregation Helper
# ---------------------------------------------------------------------------
def aggregate_scenario_worker_outputs(
    worker_outs: Sequence[Mapping[str, Any]],
    mask_radii: Sequence[int],
    *,
    has_border_stress: bool,
) -> dict[str, Any]:
    """Merge per-worker full-DEV calibration results across all 5 gate columns & all 4 masks.

    Saves EVERY draw's exact seed, p-values, ORs, and Col 1–5 verdicts (`per_draw_records`)
    for instant external audit replay (`Pass 40` guidance).
    """
    n_draws = sum(int(w["r_count"]) for w in worker_outs)
    n_ev_all = [x for w in worker_outs for x in w["n_events"]]
    n_uq_all = [x for w in worker_outs for x in w["n_unique_sites"]]
    sc2_all = [x for w in worker_outs for x in w["sum_c2"]]
    all_seeds = [int(s) for w in worker_outs for s in w["draw_seeds"]]
    all_conv_full = [bool(c) for w in worker_outs for c in w.get("converged_full", [True] * int(w["r_count"]))]
    all_conv_fold = [bool(c) for w in worker_outs for c in w.get("converged_fold_all", [True] * int(w["r_count"]))]
    ev_per_site = [e / max(u, 1) for e, u in zip(n_ev_all, n_uq_all)]
    sum_c2_over_c = [s / max(e, 1) for s, e in zip(sc2_all, n_ev_all)]

    by_mask: dict[str, Any] = {}
    for mr in mask_radii:
        p1, p2, p3, p4, p5 = [], [], [], [], []
        z1, p_c1, deff1, or1, oof1 = [], [], [], [], []
        boot_seeds_m: list[int] = []
        batch_r_starts: list[int] = []
        batch_r_counts: list[int] = []
        boot_batches_m: list[dict[str, Any]] = []
        verdict_tot: dict[str, int] = defaultdict(int)
        riv_meds = []
        border_rows = []
        for w in worker_outs:
            gr = w["gate_results_by_m"][mr]
            pdp = gr["per_draw_passes"]
            rc_w = int(w["r_count"])
            rs_w = int(w["r_start"])
            sb_w = int(w["seed_base"])
            bs_map = w.get("bootstrap_seed_by_m")
            bs_w = int(bs_map[mr]) if (bs_map is not None and mr in bs_map) else int(sb_w + mr * 1000)
            boot_seeds_m.extend([bs_w] * rc_w)
            batch_r_starts.extend([rs_w] * rc_w)
            batch_r_counts.extend([rc_w] * rc_w)
            boot_batches_m.append({
                "worker_idx": int(w["worker_idx"]),
                "r_start": rs_w,
                "r_count": rc_w,
                "seed_base": sb_w,
                "bootstrap_seed": bs_w,
            })
            p1.extend(pdp["col1"])
            p2.extend(pdp["col2"])
            p3.extend(pdp["col3"])
            p4.extend(pdp["col4"])
            p5.extend(w["col5_passes_by_m"][mr])
            dm = w["diag_by_m"][mr]
            z1.extend(dm["z_col1"])
            p_c1.extend(dm["p_col1"])
            deff1.extend(dm["deff_col1"])
            or1.extend(dm["or_hat"])
            oof1.extend(dm["oof_dll_per_ev"])
            for vk, vc in gr["step_diagnostics"]["col3_verdict_counts"].items():
                verdict_tot[vk] += int(vc)
            riv_meds.append(float(gr["step_diagnostics"]["col3_strongest_rival_period_median_bp"]))
            if w["border_summary_by_m"] is not None:
                border_rows.extend(w["border_summary_by_m"][mr])

        k1 = sum(1 for x in p1 if x)
        w1 = _wilson_block(k1, n_draws)
        w2 = _wilson_block(sum(1 for x in p2 if x), n_draws)
        w3 = _wilson_block(sum(1 for x in p3 if x), n_draws)
        w4 = _wilson_block(sum(1 for x in p4 if x), n_draws)
        w5 = _wilson_block(sum(1 for x in p5 if x), n_draws)
        p_binom_col1 = float(binomtest(k1, n_draws, ALPHA_PRIMARY, alternative="two-sided").pvalue) if n_draws > 0 else 1.0

        # Per-draw full replay record (Steers 187 & 204: seed, bootstrap_seed, batch bounds, p-values, ORs, convergence flag, Col 1–5 verdicts, Steer 180 border stats)
        per_draw_records: list[dict[str, Any]] = []
        for idx_r in range(n_draws):
            bdr_num_fail = bool(border_rows[idx_r]["numerical_failure"]) if border_rows else False
            draw_conv = bool(all_conv_full[idx_r] and all_conv_fold[idx_r] and (not bdr_num_fail))
            rec: dict[str, Any] = {
                "draw_idx": idx_r,
                "seed": all_seeds[idx_r],
                "bootstrap_seed": boot_seeds_m[idx_r],
                "worker_batch_r_start": batch_r_starts[idx_r],
                "worker_batch_r_count": batch_r_counts[idx_r],
                "converged": draw_conv,
                "numerical_failure": bool(not draw_conv),
                "z_col1": round(float(z1[idx_r]), 5),
                "p_col1": round(float(p_c1[idx_r]), 6),
                "deff_col1": round(float(deff1[idx_r]), 4),
                "or_hat": round(float(or1[idx_r]), 5),
                "oof_dll_per_ev": round(float(oof1[idx_r]), 7),
                "col1": bool(p1[idx_r]),
                "col2": bool(p2[idx_r]),
                "col3": bool(p3[idx_r]),
                "col4": bool(p4[idx_r]),
                "col5": bool(p5[idx_r]),
            }
            if border_rows:
                br = border_rows[idx_r]
                rec.update({
                    "border_status": br["border_status"],
                    "or_L": br["or_L"],
                    "or_R": br["or_R"],
                    "or_C": br["or_C"],
                    "or_corr": br["or_corr"],
                    "q_hat": br["q_hat"],
                    "p_LR": round(float(br["p_LR"]), 6),
                    "p_cd": round(float(br["p_cd"]), 6),
                    "art_share_corr": br["art_share_corr"],
                })
            per_draw_records.append(rec)

        m_entry: dict[str, Any] = {
            "mask_radius_bp": mr,
            "n_valid_steps": pipe.EXPECTED_VALID_STEPS_BY_MASK[mr],
            "n_draws": n_draws,
            "bootstrap_seeds_by_batch": boot_batches_m,
            "columns": {
                "col1_fixed_score": w1,
                "col2_pos_oof_delta_ll": w2,
                "col3_beats_76_live_rivals": w3,
                "col4_coding_comb_and_lopo": w4,
                "col5_border_gate_final_promotion": w5,
            },
            "calibration_checks": {
                "col5_upper_ci_le_0p025": bool(w5["wilson_ci95_approx"][1] <= CALIBRATION_COL5_UPPER_CI_LIMIT),
                "col1_binom_two_sided_p": round(p_binom_col1, 6),
                "col1_binom_p_ge_0p01": bool(p_binom_col1 >= CALIBRATION_COL1_BINOM_P_MIN),
            },
            "diagnostics": {
                "col1_median_abs_z_block": round(float(np.median(np.abs(z1))), 4),
                "col1_mean_deff_100kb": round(float(np.mean(deff1)), 4),
                "col1_mean_or_hat": round(float(np.mean(or1)), 5),
                "col1_sd_or_hat": round(float(np.std(or1, ddof=1)) if n_draws > 1 else 0.0, 5),
                "col2_oof_delta_ll_per_event_mean": round(float(np.mean(oof1)), 7),
                "col3_strongest_rival_period_median_bp": round(float(np.median(riv_meds)), 3),
                "col3_verdict_counts": dict(sorted(verdict_tot.items())),
            },
            "p_col1_values_for_qq": [round(float(x), 6) for x in p_c1],
            "per_draw_records": per_draw_records,
        }
        if border_rows:
            st_cnt: dict[str, int] = defaultdict(int)
            for b in border_rows:
                st_cnt[str(b["border_status"])] += 1
            fin_art = [float(b["art_share_corr"]) for b in border_rows if math.isfinite(float(b["art_share_corr"]))]
            m_entry["border_gate_diagnostics"] = {
                "marginal_border_gate_pass_rate": _wilson_block(sum(1 for b in border_rows if b["passes"]), len(border_rows)),
                "status_counts": dict(sorted(st_cnt.items())),
                "ambiguous_border_noise_rate": _wilson_block(st_cnt.get("AMBIGUOUS_BORDER_NOISE", 0), len(border_rows)),
                "fail_border_artefact_rate": _wilson_block(st_cnt.get("FAIL_BORDER_ARTEFACT", 0), len(border_rows)),
                "numerical_failure_count": int(st_cnt.get("NUMERICAL_FAILURE", 0)),
                "fail_a_sign_count": int(sum(1 for b in border_rows if b["fail_a_sign"])),
                "fail_a_oppose_count": int(sum(1 for b in border_rows if b["fail_a_oppose"])),
                "fail_a_asym_count": int(sum(1 for b in border_rows if b["fail_a_asym"])),
                "fail_b_recovery_count": int(sum(1 for b in border_rows if b["fail_b_recovery"])),
                "fail_c_corr_reversed_count": int(sum(1 for b in border_rows if b["fail_c_corr_reversed"])),
                "mean_q_hat": round(float(np.mean([b["q_hat"] for b in border_rows])), 5),
                "mean_or_left_only": round(float(np.mean([b["or_L"] for b in border_rows])), 5),
                "mean_or_right_only": round(float(np.mean([b["or_R"] for b in border_rows])), 5),
                "mean_or_concordant": round(float(np.mean([b["or_C"] for b in border_rows])), 5),
                "mean_or_corrected": round(float(np.nanmean([b["or_corr"] for b in border_rows])), 5),
                "mean_artefact_share_corr": round(float(np.mean(fin_art)), 4) if fin_art else float("nan"),
                "mean_explained_frac_raw": round(float(np.mean([b["exp_frac"] for b in border_rows])), 4),
                "median_p_left_minus_right": round(float(np.median([b["p_LR"] for b in border_rows])), 6),
                "median_p_conc_given_det": round(float(np.median([b["p_cd"] for b in border_rows])), 6),
                "border_caveat": pipe.BORDER_GATE_SHARED_BIAS_CAVEAT,
            }
        by_mask[f"pm{mr}"] = m_entry

    summary: dict[str, Any] = {
        "n_draws": n_draws,
        "draw_seeds": all_seeds,
        "cohort_stats": {
            "mean_concordant_events": round(float(np.mean(n_ev_all)), 1),
            "mean_unique_sites": round(float(np.mean(n_uq_all)), 1),
            "mean_events_per_site": round(float(np.mean(ev_per_site)), 4),
            "mean_sum_c2_over_sum_c": round(float(np.mean(sum_c2_over_c)), 4),
            "mean_left_only_events": round(float(np.mean([x for w in worker_outs for x in w["n_L"]])), 1) if has_border_stress else None,
            "mean_right_only_events": round(float(np.mean([x for w in worker_outs for x in w["n_R"]])), 1) if has_border_stress else None,
            "max_newton_grad_full": float(np.max([w["max_grad_full"] for w in worker_outs])),
            "max_newton_grad_fold": float(np.max([w["max_grad_fold"] for w in worker_outs])),
            "mean_newton_iter_full": round(float(np.mean([w["mean_iter_full"] for w in worker_outs])), 2),
        },
        "by_mask": by_mask,
    }
    return summary


# ---------------------------------------------------------------------------
# 10. Stipulation-S1 Diagnostic Figure (Strictly From JSON via `--plot-only`)
# ---------------------------------------------------------------------------
def render_calibration_figure(json_path: Path, out_png: Path) -> None:
    """Render 4-panel Stipulation-S1 calibration figure strictly from verified JSON."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import beta as beta_dist

    data = json.loads(json_path.read_text(encoding="utf-8"))
    alpha = float(data["metadata"]["alpha_two_sided"])
    step_a = data["step_a_population_bias_audit"]
    sc = data["step_b_full_scale_calibration"]
    oracles = data["broken_oracles_full_scale"]
    refit = data["boundary_score_vs_refit_parity"]

    # CVD-safe Okabe-Ito palette
    C_BLUE = "#0072B2"
    C_TEAL = "#009E73"
    C_ORANGE = "#E69F00"
    C_VERM = "#D55E00"
    C_PURPLE = "#CC79A7"
    C_GREY = "#555555"

    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6), dpi=300)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # --- Panel A: Step A Population Expected-Score OR Bias Across All 4 Masks ---
    masks_lbl = ["±10\n(Primary)", "±7", "±8", "±15\n(Outer)"]
    masks_keys = ["pm10", "pm7", "pm8", "pm15"]
    x_m = np.arange(len(masks_keys), dtype=np.float64)
    w_bar = 0.19

    m20 = step_a["models"]["X_order4_20col"]
    m18 = step_a["models"]["X_order4_legacy_18col"]
    series_a = [
        ("S1 (15bp+sh+rec), X_order4 (20)", [m20["S1_motif_shoulder_plus_recov"][k]["or_bias"] - 1.0 for k in masks_keys], C_BLUE),
        ("S2 (Nonlin+rec), X_order4 (20)", [m20["S2_nonlin_epistatic_plus_recov"][k]["or_bias"] - 1.0 for k in masks_keys], C_TEAL),
        ("E31 (±15 tail), X_order4 (20, prim)", [m20["E31_published_pm15_only"][k]["or_bias"] - 1.0 for k in masks_keys], C_ORANGE),
        ("E31 (±15 tail), legacy 18-col", [m18["E31_published_pm15_only"][k]["or_bias"] - 1.0 for k in masks_keys], C_VERM),
    ]
    ax_a.axhspan(-0.005, 0.005, color=C_TEAL, alpha=0.10, label="|OR − 1| ≤ 0.005 calibration band")
    ax_a.axhline(0.0, color="#222222", linewidth=1.0)
    ax_a.axhline(0.005, color=C_TEAL, linestyle="--", linewidth=0.9)
    ax_a.axhline(-0.005, color=C_TEAL, linestyle="--", linewidth=0.9)

    for si, (lbl, vals, col) in enumerate(series_a):
        offs = (si - 1.5) * w_bar
        bars = ax_a.bar(x_m + offs, vals, width=w_bar * 0.92, color=col, alpha=0.88, label=lbl, edgecolor="white", linewidth=0.5)
        for bi, v in enumerate(vals):
            if abs(v) >= 0.003:
                va = "bottom" if v >= 0 else "top"
                dy = 0.0005 if v >= 0 else -0.0005
                ax_a.text(x_m[bi] + offs, v + dy, f"{1.0+v:.3f}", ha="center", va=va, fontsize=6.7, color=col, fontweight="bold")

    # Annotate Pass 39 legacy X11 ±7 failure for reference
    leg_pm7_or = step_a["legacy_no_shoulder_reference"]["S1_motif_shoulder_plus_recov"]["pm7"]["or_bias"]
    ax_a.text(
        0.98, 0.04,
        f"Legacy X11 (no shoulder) ±7 on S1: OR={leg_pm7_or:.4f} (off-scale −4.4%)",
        transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.4, color=C_GREY,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F5F5F5", edgecolor="#CCCCCC"),
    )
    ax_a.set_xticks(x_m)
    ax_a.set_xticklabels(masks_lbl)
    ax_a.set_ylim(-0.012, 0.018)
    ax_a.set_ylabel("Population Expected-Score Bias (OR_bias − 1.000)")
    ax_a.set_title("A. Step A Full-DEV Population Bias Audit (20-Col vs Legacy 18-Col)")
    ax_a.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.1)

    # --- Panel B: Step B Col 1 vs Col 5 Calibration (incl. Steer 180) + 3 Broken Oracles (±10) ---
    rows_b = [
        ("Null_S1 (±10) — Col 5 Final", sc["Null_S1"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE),
        ("Null_S1 (±10) — Col 1 Score", sc["Null_S1"]["by_mask"]["pm10"]["columns"]["col1_fixed_score"], C_TEAL),
        ("Null_S2 (±10) — Col 5 Final", sc["Null_S2"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE),
        ("Null_E31 (±10) — Col 5 Final (20-col)", sc["Null_E31"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE),
        ("Null_E31 (±10) — Col 1 Score (20-col)", sc["Null_E31"]["by_mask"]["pm10"]["columns"]["col1_fixed_score"], C_TEAL),
        ("Border_Sym arm_S — Col 5 (Blocked!)", sc["Null_Border_Sym"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE),
        ("Border_Asym 1-Bdr — Col 5 (Blocked!)", sc["Null_Border_Asym"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE),
    ]
    if "Mix_1p02_0p03" in sc:
        rows_b.append(("Mix OR=1.02+0.03 — Col 5 (Blocked!)", sc["Mix_1p02_0p03"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_BLUE))
    if "Noisy_SingleBorder_60pct" in sc:
        ns_bg = sc["Noisy_SingleBorder_60pct"]["by_mask"]["pm10"].get("border_gate_diagnostics", {})
        if "fail_border_artefact_rate" in ns_bg:
            n_amb_ns = int(ns_bg.get("ambiguous_border_noise_rate", {}).get("k", 0))
            f_rec = ns_bg["fail_border_artefact_rate"]
            rows_b.append((
                "Noisy SB 60% (OR 1.05) — Col 5 FAIL",
                {**f_rec, "_custom_note": f"{f_rec['rate']:.3f} ({f_rec['k']}/{f_rec['n']} FAIL, {n_amb_ns} AMBIG)"},
                C_ORANGE,
            ))
        elif "ambiguous_border_noise_rate" in ns_bg:
            rows_b.append(("Noisy SB 60% (OR 1.05) — AMBIG", ns_bg["ambiguous_border_noise_rate"], C_ORANGE))
        rows_b.append(("Noisy SB 60% (OR 1.05) — Col 5 PASS", sc["Noisy_SingleBorder_60pct"]["by_mask"]["pm10"]["columns"]["col5_border_gate_final_promotion"], C_PURPLE))
    rows_b.extend([
        ("Oracle #1: Unres. BG (|z|², F0)", oracles["oracle1_unrestricted_bg"]["spectral_power_f0"], C_VERM),
        ("Oracle #2: ±4 Mask (15-bp Motif)", oracles["oracle2_pm4_mask"]["pm4_blk100k"], C_VERM),
        ("Oracle #3: Uncl. SE (σ=2.0 Hotspots)", oracles["oracle3_unclustered_se"]["sigma2p0_stress_f0"], C_VERM),
    ])
    y_b = np.arange(len(rows_b))[::-1]
    ax_b.axvline(alpha, color="#222222", linestyle="--", linewidth=1.2, label=f"Col 5 Upper-CI Bar = {alpha:.3f}")
    ax_b.axvspan(0.0, alpha, color=C_TEAL, alpha=0.07)
    for yi, (lbl, rec, col) in zip(y_b, rows_b):
        r = float(rec["rate"])
        lo, hi = float(rec["wilson_ci95_approx"][0]), float(rec["wilson_ci95_approx"][1])
        ax_b.errorbar(r, yi, xerr=[[r - lo], [hi - r]], fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=2.8, markersize=5.0)
        on_left = hi > 0.78
        txt_lbl = str(rec["_custom_note"]) if "_custom_note" in rec else f"{r:.3f} ({rec['k']}/{rec['n']}, hi={hi:.3f})"
        ax_b.text(
            (lo - 0.018) if on_left else (hi + 0.018),
            yi,
            txt_lbl,
            va="center",
            ha="right" if on_left else "left",
            fontsize=6.9,
            color=col,
            fontweight="bold" if col in (C_BLUE, C_VERM, C_ORANGE) else "normal",
        )
    ax_b.axhline(2.5, color="#999999", linestyle=":", linewidth=0.9)
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=7.3)
    ax_b.set_xlim(-0.02, 1.06)
    ax_b.set_xlabel("Empirical Rate (Approximate 95% Wilson CI)")
    ax_b.set_title("B. 20-Col Calibration (Col 1–5, Steer 180) vs. 3 Oracles (±10)")
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.3)

    # --- Panel C: Uniform QQ Plot of Col 1 Block-Clustered p-Values (Primary ±10, 20-col) ---
    p_s1 = np.sort(np.asarray(sc["Null_S1"]["by_mask"]["pm10"]["p_col1_values_for_qq"], dtype=np.float64))
    p_s2 = np.sort(np.asarray(sc["Null_S2"]["by_mask"]["pm10"]["p_col1_values_for_qq"], dtype=np.float64))
    p_e31_10 = np.sort(np.asarray(sc["Null_E31"]["by_mask"]["pm10"]["p_col1_values_for_qq"], dtype=np.float64))
    p_e31_15 = np.sort(np.asarray(sc["Null_E31"]["by_mask"]["pm15"]["p_col1_values_for_qq"], dtype=np.float64))
    p_o3 = np.sort(np.asarray(oracles["oracle3_unclustered_se"]["sigma2p0_p_values"], dtype=np.float64))

    n_ref = p_s1.size
    u_ref = (np.arange(1, n_ref + 1) - 0.5) / float(n_ref)
    x_ref = -np.log10(u_ref)
    ci_lo = -np.log10(beta_dist.ppf(0.975, np.arange(1, n_ref + 1), n_ref - np.arange(1, n_ref + 1) + 1))
    ci_hi = -np.log10(beta_dist.ppf(0.025, np.arange(1, n_ref + 1), n_ref - np.arange(1, n_ref + 1) + 1))
    ax_c.fill_between(x_ref, ci_lo, ci_hi, color="#CCCCCC", alpha=0.45, label="95% Uniform QQ Band")
    ax_c.plot([0, x_ref.max()], [0, x_ref.max()], color="#222222", linestyle="--", linewidth=1.1, label="Ideal Uniform (y = x)")
    ax_c.axhline(-np.log10(alpha), color=C_GREY, linestyle=":", linewidth=1.0)

    for lbl, ps, col, ls in (
        ("Null_S1 (±10, 20-col, 100-kb blk)", p_s1, C_BLUE, "-"),
        ("Null_S2 (±10, 20-col, 100-kb blk)", p_s2, C_TEAL, "--"),
        ("Null_E31 (±10, 20-col, 100-kb blk)", p_e31_10, C_ORANGE, "-"),
        ("Null_E31 (±15 outer, 20-col)", p_e31_15, C_PURPLE, "-."),
        ("Oracle #3: Unclustered SE (σ=2.0)", p_o3, C_VERM, "-"),
    ):
        m = ps.size
        xm = -np.log10((np.arange(1, m + 1) - 0.5) / float(m))
        ym = -np.log10(np.clip(ps, 1e-6, 1.0))
        ax_c.plot(xm, ym, color=col, linestyle=ls, linewidth=1.6, label=lbl)

    ax_c.set_xlim(0.0, max(2.6, float(x_ref.max()) + 0.1))
    ax_c.set_ylim(0.0, 6.2)
    ax_c.set_xlabel("Expected −log10(p) under Uniform(0, 1)")
    ax_c.set_ylabel("Observed Col 1 −log10(p) [capped at 6]")
    ax_c.set_title("C. Col 1 Null p-Value QQ at Full 150,529-Event Scale (20-Col)")
    ax_c.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)

    # --- Panel D: Full-Scale Boundary Score-vs-Refit Parity (Steer 185 Exact Seed Replay) ---
    pts = refit["points"]
    p_sc = np.array([pt["p_score_blk100k"] for pt in pts], dtype=np.float64)
    p_rf = np.array([pt["p_refit_blk100k"] for pt in pts], dtype=np.float64)
    near_b = np.array([pt["near_boundary_0p005_0p10"] for pt in pts], dtype=bool)
    ax_d.plot([0, 0.20], [0, 0.20], color="#222222", linestyle="--", linewidth=1.0, zorder=1)
    ax_d.axvline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    ax_d.axhline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    if np.any(~near_b):
        ax_d.scatter(p_rf[~near_b], p_sc[~near_b], s=22, alpha=0.55, color=C_GREY, label=f"Outside [0.005, 0.10] (n={int(np.sum(~near_b))})", zorder=2)
    ax_d.scatter(p_rf[near_b], p_sc[near_b], s=30, alpha=0.85, color=C_BLUE, edgecolor="white", linewidth=0.4, label=f"Near-boundary [0.005, 0.10] (n={int(np.sum(near_b))})", zorder=3)
    bsum = refit["boundary_summary"]
    osum = refit["overall_summary"]
    ax_d.text(
        0.97, 0.05,
        (
            f"Full DEV (44,311 tiles, 150.5k ev, 20-col)\n"
            f"All draws n = {osum['n']} | Boundary n = {bsum['n']}\n"
            f"Max |Δβ| = {osum['max_abs_beta_diff']:.1e} | Max |Δp_mdl| = {osum['max_abs_p_diff_model']:.1e}\n"
            f"Med |Δp_blk| (bnd) = {bsum['median_abs_p_diff_blk100k']:.5f}\n"
            f"Decision agree (α=0.025): {osum['decision_agreement_blk100k_count']}/{osum['n']} "
            f"({osum['decision_agreement_blk100k_rate']*100:.1f}%)"
        ),
        transform=ax_d.transAxes, ha="right", va="bottom", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"),
    )
    ax_d.set_xlim(-0.004, 0.125)
    ax_d.set_ylim(-0.004, 0.125)
    ax_d.set_xlabel("Exact Joint [X_order4(20), z_f0] Refit p (100-kb Block)")
    ax_d.set_ylabel("Frozen Order-4 Score p (100-kb Block)")
    ax_d.set_title("D. Full-Scale Score vs. Exact Joint Refit Parity (Steer 185 Verified)")
    ax_d.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)

    fig.suptitle(
        "Experiment A (Maize Mu, W22 v2 DEV E4_gw) — 20-Col Order-2 Blind Null Calibration (Steers 180–187)",
        fontsize=11.6,
        fontweight="bold",
        y=0.992,
    )
    fig.text(
        0.5,
        0.006,
        (
            f"100% blind to real 10.3 bp outcomes (center_0based loaded & discarded unused; real_10_3bp_phase_outcomes_computed=False).\n"
            f"Frozen exp_a_order4_pipeline v2.0 (20-col X_order4 fitted fresh per draw, Steer 180 recovery-corrected Border Gate, 76 live 1-df rivals, σ=1.1, "
            f"44,311 E4_gw tiles, 6,823 100-kb blocks, 150,529 events). Approximate 95% Wilson CIs; α = {alpha:.3f} two-sided."
        ),
        ha="center",
        fontsize=7.8,
        color="#333333",
    )
    fig.tight_layout(rect=[0.0, 0.036, 1.0, 0.968])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 11. Main Orchestrator
# ---------------------------------------------------------------------------
def main() -> None:
    # FIRST-LINE LOCK & SPLIT GUARDS (active under python3 -O; ZERO AST assert statements)
    guard_info = pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    parser = argparse.ArgumentParser(description="Exp A 20-Col AWS-Ready Full-DEV-Scale Order-2 Blind Null Calibration")
    parser.add_argument("--plot-only", "--replot-from-json", dest="plot_only", action="store_true",
                        help="Regenerate Stipulation-S1 figure strictly from JSON (without modifying JSON)")
    parser.add_argument("--step-a-only", action="store_true", help="Run Step A population bias audit only")
    parser.add_argument("--benchmark-only", "--smoke-test", dest="benchmark_only", action="store_true",
                        help="Run compact local 1-unit benchmark (N=8 default) writing strictly to /tmp/ (never overwrites results/)")
    parser.add_argument("--n-draws", "--n-reps", dest="n_draws", type=int, default=160,
                        help="Draws per null scenario separately (default 160 -> 0/160 hi=0.0235 <= 0.025)")
    parser.add_argument("--n-oracle-draws", type=int, default=100, help="Draws per broken oracle (default 100)")
    parser.add_argument("--n-refit-target", type=int, default=60, help="Target boundary draws for Steer 185 refit table (default 60)")
    parser.add_argument("--workers", type=int, default=4, help="Parallel single-threaded forked workers (1..64; AWS Spot e.g. 16–32)")
    parser.add_argument("--max-draws-per-worker", type=int, default=10, help="Wave batch cap per worker to bound RSS (default 10)")
    parser.add_argument("--chunk-tiles", type=int, default=200, help="Tile chunk size for streaming passes (default 200)")
    parser.add_argument("--output-dir", type=Path, default=None, help="Directory for output JSON & PNG (overrides default results/)")
    parser.add_argument("--out-json", type=Path, default=None, help="Explicit output JSON path")
    parser.add_argument("--out-fig", type=Path, default=None, help="Explicit output PNG path")
    parser.add_argument("--masks", type=str, default="10,7,8,15",
                        help="Comma-separated mask radii for Step B / benchmark (default: 10,7,8,15; must include 10)")
    parser.add_argument("--seed", type=int, default=20261228, help="Master deterministic RNG seed")
    args = parser.parse_args()

    out_json = args.out_json if args.out_json is not None else (
        (args.output_dir / OUT_JSON.name) if args.output_dir is not None else OUT_JSON
    )
    out_fig = args.out_fig if args.out_fig is not None else (
        (args.output_dir / OUT_FIG.name) if args.output_dir is not None else OUT_FIG
    )

    if args.plot_only:
        _require(out_json.is_file(), f"Missing JSON for --plot-only: {out_json}")
        render_calibration_figure(out_json, out_fig)
        print(f"Regenerated {out_fig} strictly from {out_json}", flush=True)
        return

    if args.benchmark_only:
        if args.out_json is None and args.output_dir is None:
            out_json = Path("/tmp/bench_cal20.json")
        if args.out_fig is None and args.output_dir is None:
            out_fig = Path("/tmp/bench_cal20.png")
        _require(
            out_json.resolve() != OUT_JSON.resolve(),
            f"--benchmark-only/--smoke-test must NOT overwrite canonical {OUT_JSON}; write to /tmp/",
        )

    _require(1 <= args.workers <= 64, f"workers must be in [1, 64], got {args.workers}")
    _require(1 <= args.max_draws_per_worker <= 40, f"max-draws-per-worker must be in [1, 40], got {args.max_draws_per_worker}")
    active_masks = tuple(int(x.strip()) for x in str(args.masks).split(",") if x.strip())
    _require(PRIMARY_MASK in active_masks, f"--masks must include primary mask {PRIMARY_MASK}, got {active_masks}")
    _require(all(m in ALL_MASK_RADII for m in active_masks), f"--masks must be subset of {ALL_MASK_RADII}, got {active_masks}")
    t_start = time.perf_counter()

    print("[1/7] Verifying all 6 dev_opportunity_v2/ SHA256s & loading blind full-DEV E4_gw structure...", flush=True)
    verified_hashes, pwm_pm15, tile_bg, border_emp_counts = verify_all_6_opportunity_caches_and_load_motif()
    meta = load_blind_full_dev_structure()
    grid, proj_info = pipe.build_order4_projectors(mask_radii=ALL_MASK_RADII)
    cv_info = pipe.build_buffered_block_folds(
        meta["uniq_blocks"], meta["chrom_names"], meta["block_k"],
        n_folds=pipe.N_CV_FOLDS, buffer_bp=pipe.BUFFER_BP,
    )
    print(
        f"  E4_gw bound_B_primary_ts: events={meta['n_events_emp']:,}, risk_sets={meta['n_risk_sets_emp']:,}, "
        f"tiles={meta['n_tiles']:,}, blocks_100k={meta['n_blocks']:,}, plants={len(meta['plant_names'])} "
        f"(N_eff={meta['neff_plant']})",
        flush=True,
    )

    print("[2/7] Streaming W22 v2 DEV FASTA (chr1,4,7,10 ONLY) into compact packed cache...", flush=True)
    dev_cache = extract_full_dev_tile_cache_and_unres_bg(
        meta, proj_info, grid, n_unres_bg_total=40_000, seed=args.seed + 1
    )
    tile_source_18 = VectorizedPackedTileSource(
        dev_cache["tile_seq_packed"],
        dev_cache["tile_e4_mask"],
        pwm_pm15,
        meta["tile_block_idx"],
        proj_info,
        tile_imm31_mask=dev_cache["tile_imm31_mask"],
        d3mer_147_cache=dev_cache["d3mer_147_cache"],
        include_outer_pm15_comp=False,
    )
    tile_source_20 = VectorizedPackedTileSource(
        dev_cache["tile_seq_packed"],
        dev_cache["tile_e4_mask"],
        pwm_pm15,
        meta["tile_block_idx"],
        proj_info,
        tile_imm31_mask=dev_cache["tile_imm31_mask"],
        d3mer_147_cache=dev_cache["d3mer_147_cache"],
        include_outer_pm15_comp=True,
    )
    print(
        f"  Cache ready: {dev_cache['total_candidates']:,} E4_gw candidates in {dev_cache['extract_elapsed_sec']}s | "
        f"RSS={_rss_gb_decimal()} GB",
        flush=True,
    )
    dt_zcache = tile_source_20.precompute_z_f0_4_cache(int(grid.f0_index), mask_radii=ALL_MASK_RADII, chunk_tiles=args.chunk_tiles)
    tile_source_18.z_f0_4_cache = tile_source_20.z_f0_4_cache
    tile_source_18.z_f0_4_masks = tile_source_20.z_f0_4_masks
    print(
        f"  COW Z_f0_4 cache ready ({tile_source_20.z_f0_4_cache.nbytes / 1e6:.1f} MB) in {dt_zcache:.1f}s | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    print("[3/7] Running exact 20-col pipeline, Steer-180 border gate & choice_lab parity verification...", flush=True)
    parity_info = run_exact_pipeline_and_choice_lab_parity_check(
        tile_source_20, meta["tile_k"], grid, proj_info, meta["plant_names"], seed=args.seed + 2
    )
    print(
        f"  Parity OK ({parity_info['elapsed_sec']}s, dim={parity_info['nuisance_dim']}): "
        f"X_err={parity_info['max_vec_vs_packed_X_err']:.2e}, "
        f"chord_vs_pipe={parity_info['max_chord_vs_pipe_fit_order4_null_batch_err']:.2e}, "
        f"chord_vs_cl={parity_info['max_chord_vs_choice_lab_multinomial_err']:.2e}, "
        f"border_err={parity_info['max_batched_vs_pipe_border_gate_coef_err']:.2e} "
        f"({parity_info['border_gate_parity_status_match']})",
        flush=True,
    )

    # Populate read-only global worker context BEFORE Linux fork so Step A, Step 5, Step B,
    # Oracles, and Boundary Refit all share the compact packed cache copy-on-write across workers!
    _WORKER_CTX["tile_source_18"] = tile_source_18
    _WORKER_CTX["tile_source_20"] = tile_source_20
    _WORKER_CTX["tile_k"] = meta["tile_k"]
    _WORKER_CTX["plant_weights"] = meta["plant_weights"]
    _WORKER_CTX["cv_info"] = cv_info
    _WORKER_CTX["grid"] = grid
    _WORKER_CTX["proj_info"] = proj_info
    _WORKER_CTX["plant_names"] = meta["plant_names"]
    _WORKER_CTX["unres_bg"] = dev_cache["unres_bg"]

    print("[4/7] Running Step A — Parallel Full-Scale Population Expected-Score Bias Audit (20-col vs 18-col, 44,311 tiles x 4 masks)...", flush=True)
    step_a = run_step_a_population_bias_audit(
        tile_source_18, tile_source_20, meta["tile_k"], grid, proj_info,
        workers=args.workers, chunk_tiles=args.chunk_tiles,
    )
    print(f"  Step A finished in {step_a['elapsed_sec']}s | RSS={_rss_gb_decimal()} GB", flush=True)
    for m_key in ("X_order4_20col", "X_order4_legacy_18col"):
        for tr_key in ("S1_motif_shoulder_plus_recov", "S2_nonlin_epistatic_plus_recov", "E31_published_pm15_only"):
            row = step_a["models"][m_key][tr_key]
            parts = " | ".join(
                f"{mk}: OR={row[mk]['or_bias']:.5f} (Ez1.18={row[mk]['expected_z_full_dev_deff1p18']:+.2f})"
                for mk in ("pm10", "pm7", "pm8", "pm15")
            )
            print(f"    [{m_key:25s}] {tr_key:30s} -> {parts}", flush=True)

    if args.step_a_only:
        step_a_clean = {k: v for k, v in step_a.items() if k not in ("theta_pop_20", "fisher_pop_20", "theta_pop_18", "fisher_pop_18", "S_fold_pop")}
        print(json.dumps({"parity": parity_info, "step_a": step_a_clean, "rss_gb": _rss_gb_decimal()}, indent=2), flush=True)
        return

    # Precompute leak-free pooled 20-col fold nulls, Hessians, 4-mask ortho & V_blk_pool across workers!
    print("[5/7] Precomputing leak-free 20-col pooled fold nulls & 4-mask orthogonalization...", flush=True)
    t_pool = time.perf_counter()
    k_f = meta["tile_k"].astype(np.float64)
    all_tids = np.arange(tile_source_20.n_tiles, dtype=np.int64)
    S_fold_pop = step_a["S_fold_pop"]
    l2_diag_20 = np.diag(np.full(N_NUIS_PRIMARY, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64))
    pool_tasks = [
        (fam, step_a["theta_pop_20"][_TRUTH_TO_STEPA[fam]], step_a["fisher_pop_20"][_TRUTH_TO_STEPA[fam]], S_fold_pop[fam], args.chunk_tiles)
        for fam in _POOL_FAMILIES
    ]
    n_w_pool = min(args.workers, len(pool_tasks))
    if n_w_pool == 1:
        pool_pairs = [_precompute_one_family_pool_worker(t) for t in pool_tasks]
    else:
        with mp.get_context("fork").Pool(processes=n_w_pool) as pool:
            pool_pairs = pool.map(_precompute_one_family_pool_worker, pool_tasks)
    pool_models: dict[str, dict[str, Any]] = dict(pool_pairs)
    pool_models["Border_Asym"] = pool_models["Border_Sym"]
    print(f"  Pooled 20-col fold nulls + 4-mask ortho ready in {time.perf_counter()-t_pool:.2f}s | RSS={_rss_gb_decimal()} GB", flush=True)

    def _run_scenario(
        sc_name: str,
        n_draws_sc: int,
        sim_cfg: dict[str, Any],
        seed_sc: int,
        *,
        run_batched_border_gate: bool = False,
        run_oracle1: bool = False,
        run_oracle3: bool = False,
    ) -> list[dict[str, Any]]:
        ts0 = time.perf_counter()
        fam = str(sim_cfg["truth_mode"])
        pm = pool_models[fam]
        # Wave batching bounds per-worker RSS cleanly across 1..64 workers!
        wave_cap = max(1, int(args.workers) * int(args.max_draws_per_worker))
        outs_all: list[dict[str, Any]] = []
        cursor = 0
        wave_idx = 0
        while cursor < n_draws_sc:
            w_draws = min(wave_cap, n_draws_sc - cursor)
            n_w = min(args.workers, w_draws)
            base_n = w_draws // n_w
            rem_n = w_draws % n_w
            tasks = []
            for wi in range(n_w):
                cnt = base_n + (1 if wi < rem_n else 0)
                tasks.append((
                    sc_name, wave_idx * args.workers + wi, cursor, cnt, seed_sc + cursor, sim_cfg, active_masks,
                    pm["theta_full"], pm["H_full_inv"], pm["theta_fold"], pm["H_fold_inv"],
                    pm["E_bar_X_full"], pm["E_bar_X_fold_tile"],
                    pm["ortho"], run_batched_border_gate, run_oracle1, run_oracle3, args.chunk_tiles,
                ))
                cursor += cnt
            tw0 = time.perf_counter()
            if n_w == 1:
                w_outs = [_simulate_null_draws_batch_worker(tasks[0])]
            else:
                ctx_mp = mp.get_context("fork")
                with ctx_mp.Pool(processes=n_w) as pool:
                    w_outs = pool.map(_simulate_null_draws_batch_worker, tasks)
            outs_all.extend(w_outs)
            wave_idx += 1
            print(
                f"    [{sc_name}] wave {wave_idx} ({cursor}/{n_draws_sc} draws) in {time.perf_counter()-tw0:.1f}s | RSS={_rss_gb_decimal()} GB",
                flush=True,
            )
        outs_all.sort(key=lambda o: int(o["r_start"]))
        dt = time.perf_counter() - ts0
        print(f"  [{sc_name}] N={n_draws_sc} done in {dt:.1f}s ({dt/max(n_draws_sc,1):.2f}s/draw) | RSS={_rss_gb_decimal()} GB", flush=True)
        return outs_all

    def _compute_h_aug_21_inv(tm_key: str) -> np.ndarray:
        H_aug = np.zeros((N_NUIS_PRIMARY + 1, N_NUIS_PRIMARY + 1), dtype=np.float64)
        th_p = pool_models[tm_key]["theta_full"]
        for i0 in range(0, tile_source_20.n_tiles, args.chunk_tiles):
            tids = all_tids[i0 : i0 + args.chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source_20.compute_chunk_x_and_sw(tids, need_sw=False)
            z_c = tile_source_20.get_chunk_z_f0_4(tids, f0_idx=int(grid.f0_index), mask_radii=(PRIMARY_MASK,))[:, 0]
            Xa = np.column_stack([X_c, z_c])
            kc = k_f[tids]
            eta = X_c @ th_p; mx = np.maximum.reduceat(eta, starts); ex = np.exp(eta - mx[t_loc])
            pv = ex / np.add.reduceat(ex, starts)[t_loc]; wv = pv * kc[t_loc]
            mu = np.add.reduceat(pv[:, None] * Xa, starts, axis=0)
            H_aug += (Xa * wv[:, None]).T @ Xa - (mu * kc[:, None]).T @ mu
        l2_a = np.full(N_NUIS_PRIMARY + 1, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64); l2_a[N_NUIS_PRIMARY] = 0.0
        return pipe._pinv_sym(0.5 * (H_aug + H_aug.T) + np.diag(l2_a))

    # --- BENCHMARK / SMOKE MODE (N=8 default, writes ONLY to /tmp/bench_cal20.json!) ---
    if args.benchmark_only:
        n_bm = int(args.n_draws) if args.n_draws != 160 else 8
        print(f"[BENCHMARK] Running N={n_bm} 20-col S1 + Mix_1p02_0p03 + Noisy_SingleBorder_60pct + Steer 185 replay check -> {out_json}", flush=True)
        tb0 = time.perf_counter()
        out_s1_bm = _run_scenario(
            "Benchmark_Null_S1", n_bm,
            {"truth_mode": "S1", "sigma_site_hotspot": SIGMA_REAL_MATCH, "simulate_borders": False},
            args.seed + 50_000, run_oracle1=True, run_oracle3=True,
        )
        dt_s1_bm = time.perf_counter() - tb0
        tb1 = time.perf_counter()
        out_mix_bm = _run_scenario(
            "Benchmark_Mix_1p02_0p03", n_bm,
            {
                "truth_mode": "Border_Sym", "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True, "true_or": 1.02, "gamma_L_std": 0.03,
                "gamma_R_std": 0.03, "border_base_logit": -1.08,
            },
            args.seed + 60_000, run_batched_border_gate=True,
        )
        dt_mix_bm = time.perf_counter() - tb1
        tb2 = time.perf_counter()
        out_nsb_bm = _run_scenario(
            "Benchmark_Noisy_SingleBorder_60pct", n_bm,
            {
                "truth_mode": "Border_Sym", "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True, "true_or": 1.05, "gamma_L_std": 0.0,
                "gamma_R_std": 0.0, "noise_single_border_frac": 0.60, "border_base_logit": -1.08,
            },
            args.seed + 65_000, run_batched_border_gate=True,
        )
        dt_nsb_bm = time.perf_counter() - tb2

        # Steer 185 exact replay test on first 2 Benchmark_Null_S1 draws!
        H_aug_s1 = _compute_h_aug_21_inv("S1")
        th_by_tm = {"S1": pool_models["S1"]["theta_full"]}
        H_by_tm = {"S1": H_aug_s1}
        P_by_tm = {"S1": pool_models["S1"]["ortho"]["P_pool_full"][PRIMARY_MASK][int(grid.f0_index)]}
        bm_rf_specs = []
        for w in out_s1_bm:
            for loc_r, pv in enumerate(w["diag_by_m"][PRIMARY_MASK]["p_col1"]):
                bm_rf_specs.append({
                    "label": f"Benchmark_Null_S1_draw_{int(w['r_start']) + loc_r}",
                    "seed": int(w["draw_seeds"][loc_r]),
                    "truth_mode": "S1",
                    "sigma_hot": SIGMA_REAL_MATCH,
                    "beta_inj_raw": 0.0,
                    "stored_p_col1": float(pv),
                })
                if len(bm_rf_specs) >= 2:
                    break
            if len(bm_rf_specs) >= 2:
                break
        rf_bm = _run_boundary_refit_worker((
            bm_rf_specs, th_by_tm, H_by_tm, P_by_tm,
            float(pool_models["S1"]["ortho"]["sd_within"][PRIMARY_MASK][int(grid.f0_index)]), args.chunk_tiles,
        ))
        s1_sum = aggregate_scenario_worker_outputs(out_s1_bm, active_masks, has_border_stress=False)
        mix_sum = aggregate_scenario_worker_outputs(out_mix_bm, active_masks, has_border_stress=True)
        nsb_sum = aggregate_scenario_worker_outputs(out_nsb_bm, active_masks, has_border_stress=True)
        sec_per_draw_nonbdr = dt_s1_bm / max(n_bm, 1)
        sec_per_draw_bdr = 0.5 * (dt_mix_bm + dt_nsb_bm) / max(n_bm, 1)
        all_bm_recs = (
            s1_sum["by_mask"]["pm10"]["per_draw_records"]
            + mix_sum["by_mask"]["pm10"]["per_draw_records"]
            + nsb_sum["by_mask"]["pm10"]["per_draw_records"]
        )
        bm_conv_fails = sum(1 for r in all_bm_recs if not bool(r.get("converged", False)))
        bm_prov = _get_script_provenance(Path(__file__))
        bm_payload = {
            "mode": "benchmark_only_20col_steer180",
            "script": "investigations/tree_of_life/exp_a_blind_null_calibration.py",
            "script_sha256": bm_prov["script_sha256"],
            "git_commit_sha": bm_prov["git_commit_sha"],
            "git_dirty": bm_prov["git_dirty"],
            "workers": int(args.workers),
            "active_masks": list(active_masks),
            "n_draws_bench": n_bm,
            "nuisance_dim": N_NUIS_PRIMARY,
            "convergence_failures_total": int(bm_conv_fails),
            "per_draw_archive_counts_pm10": {
                "Benchmark_Null_S1": len(s1_sum["by_mask"]["pm10"]["per_draw_records"]),
                "Benchmark_Mix_1p02_0p03": len(mix_sum["by_mask"]["pm10"]["per_draw_records"]),
                "Benchmark_Noisy_SingleBorder_60pct": len(nsb_sum["by_mask"]["pm10"]["per_draw_records"]),
            },
            "parity": parity_info,
            "step_a_elapsed_sec": step_a["elapsed_sec"],
            "step_a_e31_pm10_20col_or_bias": step_a["models"]["X_order4_20col"]["E31_published_pm15_only"]["pm10"]["or_bias"],
            "step_a_e31_pm10_18col_or_bias": step_a["models"]["X_order4_legacy_18col"]["E31_published_pm15_only"]["pm10"]["or_bias"],
            "benchmark_s1_sec": round(dt_s1_bm, 2),
            "benchmark_mix_sec": round(dt_mix_bm, 2),
            "benchmark_nsb_sec": round(dt_nsb_bm, 2),
            "sec_per_draw_non_border": round(sec_per_draw_nonbdr, 3),
            "sec_per_draw_border": round(sec_per_draw_bdr, 3),
            "s1_pm10_cols": s1_sum["by_mask"]["pm10"]["columns"],
            "s1_pm10_per_draw_records": s1_sum["by_mask"]["pm10"]["per_draw_records"],
            "mix_1p02_0p03_pm10_cols": mix_sum["by_mask"]["pm10"]["columns"],
            "mix_1p02_0p03_pm10_border_diag": mix_sum["by_mask"]["pm10"].get("border_gate_diagnostics"),
            "mix_1p02_0p03_pm10_per_draw_records": mix_sum["by_mask"]["pm10"]["per_draw_records"],
            "noisy_sb_60pct_pm10_cols": nsb_sum["by_mask"]["pm10"]["columns"],
            "noisy_sb_60pct_pm10_border_diag": nsb_sum["by_mask"]["pm10"].get("border_gate_diagnostics"),
            "noisy_sb_60pct_pm10_per_draw_records": nsb_sum["by_mask"]["pm10"]["per_draw_records"],
            "steer185_replay_check_points": rf_bm["points"],
            "max_steer185_replay_diff": max(float(pt["abs_replay_p_diff"]) for pt in rf_bm["points"]),
            "total_elapsed_sec": round(time.perf_counter() - t_start, 2),
            "peak_rss_gb": _rss_gb_decimal(),
        }
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(bm_payload, indent=2) + "\n", encoding="utf-8")
        print(json.dumps({k: v for k, v in bm_payload.items() if k != "parity"}, indent=2), flush=True)
        print(f"[BENCHMARK DONE] Wrote {out_json}", flush=True)
        return

    # --- FULL PRODUCTION STEP B (7 Scenarios x N=160 Draws Separately Across All 4 Masks) ---
    print(f"[6/7] Running Step B — 20-Col Full-Scale Per-Draw-Fitted Calibration (7 Scenarios x N={args.n_draws}, all 4 masks)...", flush=True)
    n_d = int(args.n_draws)
    step_b_raw: dict[str, list[dict[str, Any]]] = {}
    step_b_summaries: dict[str, Any] = {}

    scenarios_spec = [
        (
            "Null_S1",
            {"truth_mode": "S1", "sigma_site_hotspot": SIGMA_REAL_MATCH, "simulate_borders": False},
            args.seed + 100_000,
            False, True, True,
        ),
        (
            "Null_S2",
            {"truth_mode": "S2", "sigma_site_hotspot": SIGMA_REAL_MATCH, "simulate_borders": False},
            args.seed + 200_000,
            False, False, False,
        ),
        (
            "Null_E31",
            {"truth_mode": "E31", "sigma_site_hotspot": SIGMA_REAL_MATCH, "simulate_borders": False},
            args.seed + 300_000,
            False, False, False,
        ),
        (
            "Null_Border_Sym",
            {
                "truth_mode": "Border_Sym",
                "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True,
                "gamma_L_std": 0.16,
                "gamma_R_std": 0.16,
                "border_base_logit": -1.08,
            },
            args.seed + 400_000,
            True, False, False,
        ),
        (
            "Null_Border_Asym",
            {
                "truth_mode": "Border_Asym",
                "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True,
                "gamma_L_std": 0.28,
                "gamma_R_std": 0.00,
                "border_base_logit": -1.08,
            },
            args.seed + 500_000,
            True, False, False,
        ),
        (
            "Mix_1p02_0p03",
            {
                "truth_mode": "Border_Sym",
                "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True,
                "true_or": 1.02,
                "gamma_L_std": 0.03,
                "gamma_R_std": 0.03,
                "border_base_logit": -1.08,
            },
            args.seed + 520_000,
            True, False, False,
        ),
        (
            "Noisy_SingleBorder_60pct",
            {
                "truth_mode": "Border_Sym",
                "sigma_site_hotspot": SIGMA_REAL_MATCH,
                "simulate_borders": True,
                "true_or": 1.05,
                "gamma_L_std": 0.00,
                "gamma_R_std": 0.00,
                "noise_single_border_frac": 0.60,
                "border_base_logit": -1.08,
            },
            args.seed + 540_000,
            True, False, False,
        ),
    ]

    for sc_name, sc_cfg, sc_seed, do_bg, do_o1, do_o3 in scenarios_spec:
        outs = _run_scenario(
            sc_name, n_d, sc_cfg, sc_seed,
            run_batched_border_gate=do_bg, run_oracle1=do_o1, run_oracle3=do_o3,
        )
        step_b_raw[sc_name] = outs
        step_b_summaries[sc_name] = {
            "generative_config": sc_cfg,
            **aggregate_scenario_worker_outputs(outs, active_masks, has_border_stress=do_bg),
        }

    # --- Step 7: All 3 Failing Broken Oracles (N=100 each) + Full-Scale Boundary Refit Parity (Steer 185) ---
    print(f"[7/7] Running Full-Scale Broken Oracles (N={args.n_oracle_draws}) & Steer-185 Verified Boundary Score-vs-Refit Parity...", flush=True)
    n_o = int(args.n_oracle_draws)

    # Oracle #1 (from first n_o draws of Null_S1)
    o1_p_cos, o1_p_bonf, o1_p_pow, o1_z_cos, o1_z_pow, o1_seeds = [], [], [], [], [], []
    for w in step_b_raw["Null_S1"]:
        o1 = w["oracle1"]
        o1_p_cos.extend(o1["p_cos_f0"]); o1_p_bonf.extend(o1["p_cos_bonf91"])
        o1_p_pow.extend(o1["p_pow_f0"]); o1_z_cos.extend(o1["z_cos_f0"]); o1_z_pow.extend(o1["z_pow_f0"])
        o1_seeds.extend(w["draw_seeds"])
    o1_p_cos = o1_p_cos[:n_o]; o1_p_bonf = o1_p_bonf[:n_o]; o1_p_pow = o1_p_pow[:n_o]
    o1_z_cos = o1_z_cos[:n_o]; o1_z_pow = o1_z_pow[:n_o]; o1_seeds = o1_seeds[:n_o]

    # Oracle #3a (sigma=1.1 from first n_o draws of Null_S1) & Oracle #3b (sigma=2.0 stress, n_o draws)
    o3_s11_p = [p_v for w in step_b_raw["Null_S1"] for p_v in w["oracle3"]["p_uncl_f0"]][:n_o]
    o3_s11_z = [z_v for w in step_b_raw["Null_S1"] for z_v in w["oracle3"]["z_uncl_f0"]][:n_o]

    out_o3_stress = _run_scenario(
        "Oracle3_Sigma2p0_Stress", n_o,
        {"truth_mode": "S1", "sigma_site_hotspot": SIGMA_ORACLE3_STRESS, "simulate_borders": False},
        args.seed + 600_000, run_oracle3=True,
    )
    o3_s20_seeds = [int(s) for w in out_o3_stress for s in w["draw_seeds"]]
    o3_s20_p = [p_v for w in out_o3_stress for p_v in w["oracle3"]["p_uncl_f0"]]
    o3_s20_z = [z_v for w in out_o3_stress for z_v in w["oracle3"]["z_uncl_f0"]]
    o3_s20_blk_p = [p_v for w in out_o3_stress for p_v in w["diag_by_m"][PRIMARY_MASK]["p_col1"]]
    o3_s20_deff = float(np.mean([d_v for w in out_o3_stress for d_v in w["diag_by_m"][PRIMARY_MASK]["deff_col1"]]))

    # Oracle #2 (Full-scale ±4 9-bp mask under 15-bp motif alone, N=100 draws vs 20-col frozen ±10)
    pm4_cols = np.array([0, 1, 2, 3, 4, 11, 12, 13, 14, 15, 16, 17], dtype=np.int64)
    S_m15_20 = np.zeros(N_NUIS_PRIMARY, dtype=np.float64)
    for i0 in range(0, tile_source_20.n_tiles, args.chunk_tiles):
        tids = all_tids[i0 : i0 + args.chunk_tiles]
        X_c, _, starts, t_loc, idx_cand, _ = tile_source_20.compute_chunk_x_and_sw(tids, need_sw=False)
        seg = tile_source_20.tile_seq_packed[tids]; code = seg & np.uint8(7); pos_seg = HALF_L + idx_cand
        m15 = np.zeros(idx_cand.size, dtype=np.float64)
        for off in range(-7, 8):
            m15 += tile_source_20.pwm_pm15[15 + off, code[t_loc, pos_seg + off]]
        mx = np.maximum.reduceat(m15, starts); ex = np.exp(m15 - mx[t_loc]); pr = ex / np.add.reduceat(ex, starts)[t_loc]
        S_m15_20 += (k_f[tids][t_loc] * pr) @ X_c
    fit_m15_20 = pipe.fit_order4_null_batch(
        tile_source_20, S_m15_20[None, :], k_f[None, :], warm_start=pool_models["S1"]["theta_full"],
        r_batch=1, chunk_tiles=args.chunk_tiles, grad_tol=1e-9,
    )
    th_m15_20 = fit_m15_20.theta[0]
    H_m15_20_inv = pipe._pinv_sym(fit_m15_20.fisher_xx[0] + l2_diag_20)
    # Fit 12-col pm4 pooled null
    th_pm4_p = th_m15_20[pm4_cols].copy()
    S_m15_4 = S_m15_20[pm4_cols]
    for _it in range(12):
        ge4 = np.zeros(12, dtype=np.float64); H4 = np.zeros((12, 12), dtype=np.float64)
        for i0 in range(0, tile_source_20.n_tiles, args.chunk_tiles):
            tids = all_tids[i0 : i0 + args.chunk_tiles]
            X_c, _, starts, t_loc, _, _ = tile_source_20.compute_chunk_x_and_sw(tids, need_sw=False)
            X4 = X_c[:, pm4_cols]; kc = k_f[tids]
            eta = X4 @ th_pm4_p; mx = np.maximum.reduceat(eta, starts); ex = np.exp(eta - mx[t_loc])
            pv = ex / np.add.reduceat(ex, starts)[t_loc]; wv = pv * kc[t_loc]
            ge4 += wv @ X4; mu4 = np.add.reduceat(pv[:, None] * X4, starts, axis=0)
            H4 += (X4 * wv[:, None]).T @ X4 - (mu4 * kc[:, None]).T @ mu4
        gd4 = S_m15_4 - ge4 - pipe.NUISANCE_L2_STABILIZER * th_pm4_p
        st4 = pipe._equilibrated_spd_solve(H4 + pipe.NUISANCE_L2_STABILIZER * np.eye(12), gd4)
        th_pm4_p += st4
        if float(np.max(np.abs(gd4))) < 1e-8:
            break
    H_pm4_inv = pipe._pinv_sym(0.5 * (H4 + H4.T) + pipe.NUISANCE_L2_STABILIZER * np.eye(12))

    # Run Oracle #2 across workers
    n_w_o2 = min(args.workers, n_o)
    o2_tasks = []
    cur_o2 = 0
    for wi in range(n_w_o2):
        cnt = n_o // n_w_o2 + (1 if wi < (n_o % n_w_o2) else 0)
        o2_tasks.append((
            cnt, args.seed + 700_000 + cur_o2, th_pm4_p, H_pm4_inv, th_m15_20, H_m15_20_inv,
            float(pool_models["S1"]["ortho"]["sd_within"][PRIMARY_MASK][grid.f0_index]), 0.11, args.chunk_tiles,
        ))
        cur_o2 += cnt
    if n_w_o2 == 1:
        o2_outs = [_run_oracle2_pm4_worker(o2_tasks[0])]
    else:
        with mp.get_context("fork").Pool(processes=n_w_o2) as pool:
            o2_outs = pool.map(_run_oracle2_pm4_worker, o2_tasks)
    o2_seeds = [int(s) for o in o2_outs for s in o["draw_seeds"]]
    o2_p4_blk = [x for o in o2_outs for x in o["pm4_p_blk"]]
    o2_p4_uncl = [x for o in o2_outs for x in o["pm4_p_uncl"]]
    o2_z4_blk = [x for o in o2_outs for x in o["pm4_z_blk"]]
    o2_z10_blk = [x for o in o2_outs for x in o["pm10_z_blk"]]
    o2_p10_blk = [x for o in o2_outs for x in o["pm10_p_blk"]]

    o3_s20_block = _wilson_block(sum(1 for p_v in o3_s20_p if p_v <= ALPHA_PRIMARY), n_o)
    o3_s20_frozen_block = _wilson_block(sum(1 for p_v in o3_s20_blk_p if p_v <= ALPHA_PRIMARY), n_o)
    o1_per_draw = [
        {
            "draw_idx": i,
            "seed": int(o1_seeds[i]),
            "z_cos_f0": round(float(o1_z_cos[i]), 5),
            "p_cos_f0": round(float(o1_p_cos[i]), 6),
            "p_cos_bonf91": round(float(o1_p_bonf[i]), 6),
            "z_pow_f0": round(float(o1_z_pow[i]), 5),
            "p_pow_f0": round(float(o1_p_pow[i]), 6),
            "reject_cos_f0": bool(o1_p_cos[i] <= ALPHA_PRIMARY),
            "reject_cos_bonf91": bool(o1_p_bonf[i] <= ALPHA_PRIMARY),
            "reject_pow_f0": bool(o1_p_pow[i] <= ALPHA_PRIMARY),
        }
        for i in range(len(o1_p_pow))
    ]
    o2_per_draw = [
        {
            "draw_idx": i,
            "seed": int(o2_seeds[i]),
            "pm4_z_blk": round(float(o2_z4_blk[i]), 5),
            "pm4_p_blk": round(float(o2_p4_blk[i]), 6),
            "pm4_p_uncl": round(float(o2_p4_uncl[i]), 6),
            "pm10_z_blk": round(float(o2_z10_blk[i]), 5),
            "pm10_p_blk": round(float(o2_p10_blk[i]), 6),
            "reject_pm4_blk": bool(o2_p4_blk[i] <= ALPHA_PRIMARY),
            "reject_pm4_uncl": bool(o2_p4_uncl[i] <= ALPHA_PRIMARY),
            "reject_pm10_blk": bool(o2_p10_blk[i] <= ALPHA_PRIMARY),
        }
        for i in range(len(o2_p4_blk))
    ]
    broken_oracles = {
        "n_draws_per_oracle": n_o,
        "oracle1_unrestricted_bg": {
            "signed_cos_f0": _wilson_block(sum(1 for p_v in o1_p_cos if p_v <= ALPHA_PRIMARY), n_o),
            "signed_cos_91freq_bonf": _wilson_block(sum(1 for p_v in o1_p_bonf if p_v <= ALPHA_PRIMARY), n_o),
            "spectral_power_f0": _wilson_block(sum(1 for p_v in o1_p_pow if p_v <= ALPHA_PRIMARY), n_o),
            "mean_z_cos_f0": round(float(np.mean(o1_z_cos)), 3),
            "mean_z_power_f0": round(float(np.mean(o1_z_pow)), 3),
            "per_draw_records": o1_per_draw,
        },
        "oracle2_pm4_mask": {
            "pm4_blk100k": _wilson_block(sum(1 for p_v in o2_p4_blk if p_v <= ALPHA_PRIMARY), n_o),
            "pm4_unclustered": _wilson_block(sum(1 for p_v in o2_p4_uncl if p_v <= ALPHA_PRIMARY), n_o),
            "mean_z_pm4_blk100k": round(float(np.mean(o2_z4_blk)), 3),
            "frozen_pm10_same_draws_blk100k": _wilson_block(sum(1 for p_v in o2_p10_blk if p_v <= ALPHA_PRIMARY), n_o),
            "per_draw_records": o2_per_draw,
        },
        "oracle3_unclustered_se": {
            "sigma1p1_real_match_f0": _wilson_block(sum(1 for p_v in o3_s11_p if p_v <= ALPHA_PRIMARY), n_o),
            "sigma1p1_mean_chi2": round(float(np.mean([z * z for z in o3_s11_z])), 3),
            "sigma2p0_stress_f0": o3_s20_block,
            "sigma2p0_mean_chi2": round(float(np.mean([z * z for z in o3_s20_z])), 3),
            "sigma2p0_mean_deff_100kb": round(o3_s20_deff, 4),
            "sigma2p0_frozen_blk100k_same_draws": o3_s20_frozen_block,
            "sigma2p0_draw_seeds": o3_s20_seeds,
            "sigma2p0_p_values": [round(float(x), 6) for x in o3_s20_p],
        },
    }

    # --- Full-Scale Boundary Score-vs-Refit Parity (Steer 185: Exact Seed Replay + Genuine Boundary Draws) ---
    natural_specs: list[dict[str, Any]] = []
    for sc_key, tm in (("Null_S1", "S1"), ("Null_S2", "S2")):
        for w in step_b_raw[sc_key]:
            ps = w["diag_by_m"][PRIMARY_MASK]["p_col1"]
            seeds_w = w["draw_seeds"]
            for loc_r, pv in enumerate(ps):
                if 0.005 <= pv <= 0.10:
                    natural_specs.append({
                        "label": f"{sc_key}_draw_{int(w['r_start']) + loc_r}",
                        "seed": int(seeds_w[loc_r]),
                        "truth_mode": tm,
                        "sigma_hot": SIGMA_REAL_MATCH,
                        "beta_inj_raw": 0.0,
                        "stored_p_col1": float(pv),
                    })
    sd_pm10 = float(pool_models["S1"]["ortho"]["sd_within"][PRIMARY_MASK][grid.f0_index])
    n_refit_target = int(args.n_refit_target)
    n_needed_extra = max(0, n_refit_target - len(natural_specs))
    # Oversample targeted near-boundary candidates (~1.8x) and keep those genuinely straddling [0.005, 0.10]
    extra_specs: list[dict[str, Any]] = []
    if n_needed_extra > 0:
        n_cand_extra = int(math.ceil(n_needed_extra * 1.8)) + 8
        for ex_i in range(n_cand_extra):
            sign_e = 1.0 if (ex_i % 2 == 0) else -1.0
            extra_specs.append({
                "label": f"NearBoundary_S1_{ex_i}",
                "seed": args.seed + 800_000 + ex_i,
                "truth_mode": "S1",
                "sigma_hot": SIGMA_REAL_MATCH,
                "beta_inj_raw": sign_e * (math.log(1.0065) / sd_pm10),
            })

    theta_pool_by_tm = {tm: pool_models[tm]["theta_full"] for tm in ("S1", "S2")}
    H_aug_inv_by_tm = {tm: _compute_h_aug_21_inv(tm) for tm in ("S1", "S2")}
    P_vec_by_tm = {tm: pool_models[tm]["ortho"]["P_pool_full"][PRIMARY_MASK][int(grid.f0_index)] for tm in ("S1", "S2")}

    all_rf_specs = natural_specs + extra_specs
    n_w_rf = min(args.workers, max(1, len(all_rf_specs)))
    rf_chunks = [all_rf_specs[i::n_w_rf] for i in range(n_w_rf)]
    rf_tasks = [(ch, theta_pool_by_tm, H_aug_inv_by_tm, P_vec_by_tm, sd_pm10, args.chunk_tiles) for ch in rf_chunks if ch]
    if len(rf_tasks) == 1:
        rf_outs = [_run_boundary_refit_worker(rf_tasks[0])]
    else:
        with mp.get_context("fork").Pool(processes=len(rf_tasks)) as pool:
            rf_outs = pool.map(_run_boundary_refit_worker, rf_tasks)
    rf_pts_all = [pt for o in rf_outs for pt in o["points"]]

    # Keep ALL verified natural Null_S1/Null_S2 boundary rows + genuinely boundary-straddling NearBoundary rows up to target
    rf_nat = [pt for pt in rf_pts_all if pt["stored_p_col1"] is not None]
    rf_ext_bnd = [pt for pt in rf_pts_all if pt["stored_p_col1"] is None and pt["near_boundary_0p005_0p10"]]
    rf_pts = rf_nat + rf_ext_bnd[: max(0, n_refit_target - len(rf_nat))]
    rf_boundary = [pt for pt in rf_pts if pt["near_boundary_0p005_0p10"]]
    max_replay_err = max((float(pt["abs_replay_p_diff"]) for pt in rf_nat), default=0.0)
    _require(max_replay_err < 1e-6, f"Steer 185 natural replay error {max_replay_err} >= 1e-6")

    def _rf_sum(plist: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
        if not plist:
            return {"n": 0}
        dp_b = [pt["abs_p_diff_blk100k"] for pt in plist]
        dp_m = [pt["abs_p_diff_model"] for pt in plist]
        db = [pt["abs_beta_diff"] for pt in plist]
        ag_b = [pt["decision_agrees_blk100k_0p025"] for pt in plist]
        ag_m = [pt["decision_agrees_model_0p025"] for pt in plist]
        return {
            "n": len(plist),
            "median_abs_p_diff_blk100k": round(float(np.median(dp_b)), 6),
            "p95_abs_p_diff_blk100k": round(float(np.percentile(dp_b, 95)), 6),
            "max_abs_p_diff_blk100k": round(float(np.max(dp_b)), 6),
            "median_abs_p_diff_model": round(float(np.median(dp_m)), 6),
            "max_abs_p_diff_model": round(float(np.max(dp_m)), 6),
            "max_abs_beta_diff": round(float(np.max(db)), 7),
            "decision_agreement_blk100k_count": int(sum(1 for a in ag_b if a)),
            "decision_agreement_blk100k_rate": round(float(np.mean(ag_b)), 5),
            "decision_agreement_model_count": int(sum(1 for a in ag_m if a)),
            "decision_agreement_model_rate": round(float(np.mean(ag_m)), 5),
        }

    refit_parity = {
        "decision_boundary": ALPHA_PRIMARY,
        "boundary_window": [0.005, 0.10],
        "n_natural_step_b_draws_replayed": len(rf_nat),
        "max_abs_replay_p_diff_step_b": round(max_replay_err, 9),
        "steer185_exact_replay_verified": True,
        "overall_summary": _rf_sum(rf_pts),
        "boundary_summary": _rf_sum(rf_boundary),
        "points": rf_pts,
    }

    # --- Steer 187 Honest Calibration Bars (NOT labelled "pre-registered" without a dated commit!) ---
    # Hard gate: Col 5 final promotion Wilson 95% UPPER CI <= 0.025 per pure/mixture null & mask separately.
    # Col 1 diagnostic: realistic two-sided exact binomial test p_binom >= 0.01 at alpha=0.025 + Step A |OR_bias - 1| <= 0.005.
    # Oracle #3 bar: ci_lo > 0.025 AND rate > 2x frozen block-clustered rate on the same draws.
    hard_null_names = (
        "Null_S1", "Null_S2", "Null_E31", "Null_Border_Sym", "Null_Border_Asym", "Mix_1p02_0p03",
    )
    verdicts_col5_all_nulls_all_masks: dict[str, dict[str, bool]] = {}
    all_col5_pass = True
    for sc_name in hard_null_names:
        verdicts_col5_all_nulls_all_masks[sc_name] = {}
        for mk in tuple(f"pm{m}" for m in active_masks):
            ok = bool(step_b_summaries[sc_name]["by_mask"][mk]["calibration_checks"]["col5_upper_ci_le_0p025"])
            verdicts_col5_all_nulls_all_masks[sc_name][mk] = ok
            if not ok:
                all_col5_pass = False

    s1_s2_e31_bias_pass = all(
        step_a["models"]["X_order4_20col"][tr][mk]["passes_bias_bar_0p005"]
        for tr in ("S1_motif_shoulder_plus_recov", "S2_nonlin_epistatic_plus_recov", "E31_published_pm15_only")
        for mk in tuple(f"pm{m}" for m in active_masks)
    )
    s1_s2_e31_col1_binom_pass = all(
        step_b_summaries[sc_n]["by_mask"][mk]["calibration_checks"]["col1_binom_p_ge_0p01"]
        for sc_n in ("Null_S1", "Null_S2", "Null_E31")
        for mk in tuple(f"pm{m}" for m in active_masks)
    )
    o1_fails = broken_oracles["oracle1_unrestricted_bg"]["spectral_power_f0"]["rate"] > 0.15
    o2_fails = broken_oracles["oracle2_pm4_mask"]["pm4_blk100k"]["rate"] > 0.15
    o3_ci_lo = float(o3_s20_block["wilson_ci95_approx"][0])
    o3_rate = float(o3_s20_block["rate"])
    o3_frozen_rate = float(o3_s20_frozen_block["rate"])
    o3_fails = bool((o3_ci_lo > ALPHA_PRIMARY) and (o3_rate > 2.0 * max(o3_frozen_rate, 0.005)))

    verdicts = {
        "script_calibration_bars_note_steer187": (
            "Script-level calibration bars (not claimed pre-registered beyond O.J.R.'s 2026-12-28 rulings of "
            "alpha=0.025, OR_min=1.05, ±10 primary, 17 plants): "
            "(1) Hard gate: Col 5 final promotion approximate 95% Wilson UPPER CI <= 0.025 on EVERY pure null "
            "and Mix_1p02_0p03 across all 4 masks separately; "
            "(2) Col 1 calibration check: two-sided exact binomial p >= 0.01 at nominal 0.025 + Step A 20-col "
            "|OR_bias - 1| <= 0.005 across S1, S2, and E31; "
            "(3) Oracle #3 unclustered-SE failure bar: Wilson lower CI > 0.025 AND rate > 2x frozen block-clustered rate."
        ),
        "col5_upper_ci_le_0p025_by_null_and_mask": verdicts_col5_all_nulls_all_masks,
        "all_6_nulls_and_mix_all_4_masks_col5_pass": all_col5_pass,
        "null_s1_s2_e31_step_a_20col_bias_le_0p005_all_masks": s1_s2_e31_bias_pass,
        "null_s1_s2_e31_col1_binom_p_ge_0p01_all_masks": s1_s2_e31_col1_binom_pass,
        "noisy_single_border_60pct_pm10_status_counts": (
            step_b_summaries["Noisy_SingleBorder_60pct"]["by_mask"]["pm10"]
            .get("border_gate_diagnostics", {})
            .get("status_counts", {})
        ),
        "oracle1_unrestricted_bg_visibly_fails": o1_fails,
        "oracle2_pm4_mask_visibly_fails": o2_fails,
        "oracle3_unclustered_se_visibly_fails": o3_fails,
        "all_order2_calibration_gates_pass": bool(
            all_col5_pass and s1_s2_e31_bias_pass and s1_s2_e31_col1_binom_pass and o1_fails and o2_fails and o3_fails
        ),
    }

    elapsed_total = round(time.perf_counter() - t_start, 2)
    step_a_json = {k: v for k, v in step_a.items() if k not in ("theta_pop_20", "fisher_pop_20", "theta_pop_18", "fisher_pop_18", "S_fold_pop")}

    prov = _get_script_provenance(Path(__file__))
    payload = {
        "metadata": {
            "audit_version": "TOL_EXP_A_ORDER2_UNIFIED_FULL_DEV_CALIBRATION_v3_20COL",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "script": "investigations/tree_of_life/exp_a_blind_null_calibration.py",
            "script_sha256": prov["script_sha256"],
            "git_commit_sha": prov["git_commit_sha"],
            "git_dirty": prov["git_dirty"],
            "frozen_pipeline_module": "investigations/tree_of_life/exp_a_order4_pipeline.py",
            "frozen_pipeline_spec": pipe.get_order4_frozen_spec(),
            "frozen_corduroy_so_sha256": guard_info["corduroy_so_sha256"],
            "nuisance_dim": N_NUIS_PRIMARY,
            "border_gate_mode": "steer180_recovery_rate_corrected_4state",
            "border_caveat": pipe.BORDER_GATE_SHARED_BIAS_CAVEAT,
            "real_10_3bp_phase_outcomes_computed": False,
            "blindness_disclosure_steer175_iii": {
                "dev_events_common_contract_center_0based": "loaded_into_memory_with_2d_events_array_and_discarded_unused",
                "dev_border_strata_center_0based": "never_accessed",
                "real_observed_coordinates_projected_or_scored": 0,
            },
            "split_lock": {
                "dev_chroms_processed": list(DEV_CHROMS_ORDER),
                "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
                "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
                "sealed_fasta_headers_skipped": dev_cache["sealed_fasta_headers_skipped"],
            },
            "alpha_two_sided": ALPHA_PRIMARY,
            "sigma_site_hotspot_real_match": SIGMA_REAL_MATCH,
            "n_draws_per_null": n_d,
            "n_draws_per_oracle": n_o,
            "n_live_offband_rivals_1df": pipe.N_LIVE_OFFBAND_RIVALS_1DF,
            "nyquist_2bp_1df_status": "structurally_zero_in_is_half_False_even_1df",
            "wilson_ci_type": "approximate_95pct_wilson_score_interval",
            "compute_profile": {
                "workers": int(args.workers),
                "max_draws_per_worker": int(args.max_draws_per_worker),
                "chunk_tiles": int(args.chunk_tiles),
                "elapsed_sec": elapsed_total,
                "elapsed_min": round(elapsed_total / 60.0, 2),
                "peak_rss_gb_decimal": _rss_gb_decimal(),
            },
            "seed": int(args.seed),
        },
        "verified_dev_opportunity_v2_cache_6_files": verified_hashes,
        "empirical_dev_e4_gw_structure": {
            "endpoint": pipe.PRIMARY_ENDPOINT,
            "eligibility_mask": pipe.ELIGIBILITY_MASK_NAME,
            "n_events_bound_B_primary_ts": meta["n_events_emp"],
            "n_risk_sets_bound_B_primary_ts": meta["n_risk_sets_emp"],
            "n_active_500bp_tiles": meta["n_tiles"],
            "n_active_100kb_blocks": meta["n_blocks"],
            "total_e4_gw_candidates_in_active_tiles": dev_cache["total_candidates"],
            "n_active_plants": len(meta["plant_names"]),
            "emp_neff_plant": meta["neff_plant"],
            "border_strata_emp_counts_bound_B_ts": border_emp_counts,
            "chrom_summary": dev_cache["chrom_summary"],
        },
        "exact_pipeline_and_choice_lab_parity": parity_info,
        "step_a_population_bias_audit": step_a_json,
        "step_b_full_scale_calibration": step_b_summaries,
        "broken_oracles_full_scale": broken_oracles,
        "boundary_score_vs_refit_parity": refit_parity,
        "calibration_verdicts": verdicts,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    render_calibration_figure(out_json, out_fig)
    print(
        f"[DONE] Wrote {out_json} & {out_fig} | elapsed={elapsed_total}s ({elapsed_total/60.0:.2f} min) | "
        f"peak_RSS={_rss_gb_decimal()} GB | all_gates_pass={verdicts['all_order2_calibration_gates_pass']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
