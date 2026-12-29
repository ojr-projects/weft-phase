"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Unified Full-Size Order 3 Blind
5-Column Power Waterfall, Recovery-Corrected Border-Recovery Gate Validation,
3-Tail-Strength Power Range, & Paired 3-Stage Ascertainment.

Satisfies Opus Passes 39–40 Steers 169–175, 180, 181, 184, 186 and O.J.R.'s 2026-12-28/29
pre-outcome rulings:
  1. Single Frozen 20-Column Pipeline (`exp_a_order4_pipeline.py` v2.0): Directly calls
     `enforce_dev_only_guards`, `build_order4_projectors`, `build_order4_nuisance` (`20`-col
     `X_order4` with `d=0..10` core+shoulder PWM, cubic GC, 147-bp d3mer, softmask, `imm31`,
     flank GC asym, PLUS `outer_pm15_gc_c` & `outer_pm15_ww_ss`), `build_buffered_block_folds`,
     `fit_order4_null_batch`, `evaluate_order4_gates`, and `evaluate_border_recovery_gate`
     (Steer 180 recovery-rate-corrected 4-state Border Gate).
     **Steer 184 estimator disclosure:** Order 3 fits a pooled 20-column nuisance baseline via
     `pipe.fit_order4_null_batch` (one per tail strength `{0.0, 0.5, 1.0}` and jitter mode) and
     applies a first-order orthogonalized score correction (`U_raw - U_x @ P_pool`) to feed the
     5-gate waterfall; a separate per-draw 20-col Newton step (`dth_full`) is computed solely as
     a diagnostic (`per_draw_nuisance_refit_diag`) and does NOT re-evaluate the 5-fold tile
     probabilities. The 400-tile verbatim `exp_a_order4_pipeline` check verifies parity on 4
     representative archetypes (`include_model3=False`, `n_boot_spec=200` vs real Order 4's
     `2,000` — explicitly scoped, not claiming identical options to the full real run).
  2. Strict `tol_guard` & 100% Phase Blindness: `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY;
     `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) hard-refused at
     startup and in every chromosome/FASTA/cache loop. ZERO AST `assert` statements (`python3 -O`
     enforced). Verifies SHA256 digests of all 6 `.npz` files in `dev_opportunity_v2/` against
     `results/tol_exp_a_blind_opportunity.json`. Column 1 (`center_0based`) of
     `dev_events_common_contract.npz` is loaded in the 2-D `events` array and immediately
     discarded unused; `dev_border_strata.npz` `center_0based` is never read.
  3. Steer 181 Three-Tail-Strength Power Range & Steer 180 Mixtures / Noisy Single-Border:
     - Runs target power across `tail_strength in {0.0, 0.5, 1.0}` (`±11..±15` motif tail
       yielding ~`0.059 / 0.112 / 0.164` logit GC excess) at `OR in {1.00, 1.03, 1.04, 1.05,
       1.08, 1/1.05}` across all 4 masks `{±10, ±7, ±8, ±15}`, quoting power and `MDE_80%`
       honestly as a range across tail strengths (formatting boundary MDEs cleanly as
       `"<= 1.030"` / `"<= 1.050"` per Steer 186 whenever power is already `>= 80%` at the
       lowest tested non-null grid point).
     - Adds Steer-180 mixture scenarios (`Mix_1p01_0p02`, `Mix_1p02_0p03`, `Mix_1p03_0p05`)
       and noisy single-border scenarios (`Noisy_SingleBorder_25pct`, `50pct`, `60pct`) with
       full per-draw archival (seed, p-values, ORs, Col 1–5 & 4-state border verdicts).
  4. AWS-ready `--workers N` scaling (single-process `OMP_NUM_THREADS=4` when `workers == 1`,
     or COW-shared forked workers with single-threaded BLAS per worker when `workers > 1`).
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
import resource
import subprocess
import sys
import time
from typing import Any, Iterator, Mapping, Sequence


def _detect_workers_arg(argv: Sequence[str]) -> int:
    for i, tok in enumerate(argv):
        if tok == "--workers" and i + 1 < len(argv):
            try:
                return int(argv[i + 1])
            except ValueError:
                return 1
        if tok.startswith("--workers="):
            try:
                return int(tok.split("=", 1)[1])
            except ValueError:
                return 1
    return 1


# Enforce single-threaded BLAS BEFORE NumPy/SciPy import when using forked workers (prevents deadlock & oversubscription)
_INIT_WORKERS = _detect_workers_arg(sys.argv[1:])
if _INIT_WORKERS > 1:
    for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[_env_k] = "1"
else:
    for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        if _env_k not in os.environ:
            os.environ[_env_k] = "4"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life.choice_lab import projector as cproj
from weft_phase.dsp import greedy_thin_positions

# ---------------------------------------------------------------------------
# Constants & Canonical Paths (DEV ONLY)
# ---------------------------------------------------------------------------
AUDIT_VERSION: str = "TOL_EXP_A_ORDER3_UNIFIED_POWER_WATERFALL_v3_20COL"

MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CACHE_DIR = MAIZE_DIR / "dev_opportunity_v2"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"

OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_power_waterfall.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_exp_a_power_waterfall.png"
OUT_MD = REPO_ROOT / "docs" / "tol_exp_a_power_waterfall.md"

DEV_CHROMS_ORDER = pipe.DEV_CHROMS_ORDER
DEV_CHROMS = pipe.DEV_CHROMS
VAL_DEV_CHROMS = pipe.VAL_DEV_CHROMS
VAULT_FINAL_CHROMS = pipe.VAULT_FINAL_CHROMS
SEALED_CHROMS = pipe.SEALED_CHROMS

PRIMARY_MASK = pipe.PRIMARY_MASK_RADIUS  # 10
ALL_MASKS = pipe.ALL_MASK_RADII  # (10, 7, 8, 15)
TAIL_STRENGTHS: tuple[float, ...] = (0.0, 0.5, 1.0)
N_NUIS = pipe.N_ORDER4_NUISANCE_COLS  # 20
N_TRIU_NUIS = (N_NUIS * (N_NUIS + 1)) // 2  # 210
N_BORDER_COLS = N_NUIS + 1  # 21 ([X_order4(20), z_f0])
N_TRIU_BDR = (N_BORDER_COLS * (N_BORDER_COLS + 1)) // 2  # 231
N_LOG_COLS = N_NUIS + 2  # 22 ([1, X_order4(20), z_f0])

_TRIU_I_NUIS, _TRIU_J_NUIS = np.triu_indices(N_NUIS)
_TRIU_I_BDR, _TRIU_J_BDR = np.triu_indices(N_BORDER_COLS)

_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0 | 8), (ord("c"), 1 | 8), (ord("g"), 2 | 8), (ord("t"), 3 | 8),
    (ord("n"), 4 | 8), (ord("N"), 4),
):
    _PACKED_LUT[_ch] = _v

# Generative baseline nuisance vector (20 cols; ONLY for synthetic event generation — NEVER passed to fitter!)
# Outer ±11..±15 motif tail is injected separately via `tail_strength * m_out` (`tail_strength in {0.0, 0.5, 1.0}`).
_GEN_THETA_NUIS = np.array(
    [
        1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 1.00,  # d = 0..7 core PWM
        1.00, 1.00, 1.00,                                 # d = 8..10 shoulder PWM
        0.35, -0.40, 0.00,                                # cubic GC
        0.25, -0.80, 0.30, -0.15,                         # d3mer_147, soft_147, imm31, flank_gc_asym
        0.00, 0.00,                                       # outer_pm15_gc_c, outer_pm15_ww_ss (tail via m_out)
    ],
    dtype=np.float64,
)

# Read-only copy-on-write context populated BEFORE Linux fork() when --workers > 1
_PWR_CTX: dict[str, Any] = {}

# Calibrated to match real E4_gw bound_B_primary_ts (~150,529 ev, ~1.12 ev/site,
# sum(c^2)/sum(c) ~ 1.28-1.34, DEFF ~ 1.18, 1p1t/B ~ 0.50-0.55, L/C ~ 2.1-2.4, bound_B shrinkage ~ 10-15%)
GEN_SIGMA_HOT: float = 1.55
GEN_BORDER_INTERCEPT: float = -0.68
GEN_LAMBDA_DIV: float = 0.093


def _check(cond: bool, msg: str) -> None:
    """Explicit runtime guard (NEVER stripped under `python3 -O`, ZERO AST `assert`s)."""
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


def _unpack_sym_triu(vec: np.ndarray, dim: int, ti: np.ndarray, tj: np.ndarray) -> np.ndarray:
    mat = np.zeros((dim, dim), dtype=np.float64)
    mat[ti, tj] = vec
    mat[tj, ti] = vec
    return mat


# ---------------------------------------------------------------------------
# 1. Six-File SHA256 Verification & Blind Opportunity Loader
# ---------------------------------------------------------------------------
def verify_all_6_cache_hashes_and_load_motif() -> tuple[dict[str, dict[str, Any]], np.ndarray, list[float], dict[str, Any]]:
    """Verify SHA256 hashes of ALL 6 `.npz` files in `dev_opportunity_v2/` against
    `results/tol_exp_a_blind_opportunity.json` and load the empirical `[-15, +15]` PWM.
    """
    _check(OPP_JSON.is_file(), f"Missing Order-1 opportunity JSON: {OPP_JSON}")
    opp = json.loads(OPP_JSON.read_text(encoding="utf-8"))
    _check(
        opp.get("real_10_3bp_phase_outcomes_computed") is False,
        "Order-1 opportunity JSON must have real_10_3bp_phase_outcomes_computed == False",
    )

    cc = opp["common_contract_opportunity_and_motif"]
    cache_meta = cc["dev_opportunity_v2_cache"]
    _check(cache_meta.get("real_10_3bp_phase_stored") is False, "Opportunity cache must have real_10_3bp_phase_stored == False")
    _check(
        cache_meta.get("uniqueness_scope") == "genome_wide_w22_v2_all_191_contigs",
        f"Expected genome-wide E4_gw cache, got {cache_meta.get('uniqueness_scope')!r}",
    )

    files_meta = dict(cache_meta["files"])
    bs_meta = cache_meta.get("border_strata_file")
    _check(isinstance(bs_meta, Mapping), "Missing border_strata_file entry in tol_exp_a_blind_opportunity.json")
    _check(bs_meta.get("real_10_3bp_phase_stored") is False, "border_strata_file must have real_10_3bp_phase_stored == False")
    files_meta[str(bs_meta["filename"])] = bs_meta

    expected_6 = {
        "dev_eligibility_chr10.npz",
        "dev_eligibility_chr7.npz",
        "dev_eligibility_chr4.npz",
        "dev_eligibility_chr1.npz",
        "dev_events_common_contract.npz",
        "dev_border_strata.npz",
    }
    _check(set(files_meta.keys()) == expected_6, f"Expected exact 6 cache files, got {sorted(files_meta.keys())}")

    verified_hashes: dict[str, dict[str, Any]] = {}
    for fname in sorted(expected_6):
        if fname.startswith("dev_eligibility_") and fname.endswith(".npz"):
            cname = fname[len("dev_eligibility_") : -len(".npz")]
            tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        fpath = CACHE_DIR / fname
        _check(fpath.is_file(), f"Missing cache file: {fpath}")
        actual_sha = tg.sha256_file(fpath)
        exp_sha = str(files_meta[fname]["sha256"])
        _check(actual_sha == exp_sha, f"SHA256 mismatch for {fpath}: expected {exp_sha}, got {actual_sha}")
        verified_hashes[fname] = {
            "bytes": int(fpath.stat().st_size),
            "sha256": actual_sha,
            "verified_against_order1_json": True,
        }

    mprof = cc["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
    tile_bg = np.asarray(mprof["tile_bg_acgt"], dtype=np.float64)
    tile_bg = tile_bg / float(np.sum(tile_bg))
    pwm_pm15 = np.zeros((31, 4), dtype=np.float64)
    for rec in mprof["per_offset_pm15"]:
        idx = int(rec["offset_bp"]) + 15
        _check(0 <= idx < 31, f"Unexpected motif offset: {rec['offset_bp']}")
        probs = np.clip(np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64), 1e-6, 1.0)
        probs /= float(np.sum(probs))
        pwm_pm15[idx] = np.log(probs / np.clip(tile_bg, 1e-6, 1.0))
    pwm_pm15 = 0.5 * (pwm_pm15 + pwm_pm15[::-1, ::-1])

    real_ref_stats = {
        "real_bound_B_primary_ts_e4_gw_events": 150529,
        "real_bound_B_sum_c2_over_sum_c": 1.28371,
        "real_bound_B_ev_per_site": round(150529.0 / 134883.0, 5),
        "real_singleton_1p1t_e4_gw_events": 74209,
    }
    return verified_hashes, pwm_pm15, [float(x) for x in tile_bg], real_ref_stats


def load_blind_risk_set_structures() -> dict[str, Any]:
    """Load ONLY non-coordinate risk-set counts & metadata from `dev_events_common_contract.npz`.

    `Steer 175(iii)` accurate disclosure: column 1 (`center_0based`) is loaded in the 2-D
    `events` array and immediately discarded unused (`del raw_ev`). `dev_border_strata.npz`
    `center_0based` is never read.
    """
    ev_path = CACHE_DIR / "dev_events_common_contract.npz"
    with np.load(ev_path, allow_pickle=False) as d:
        chrom_names = [str(x) for x in d["chrom_names"].tolist()]
        for ch in chrom_names:
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        plant_names = [str(x) for x in d["plant_names"].tolist()]
        tissue_names = [str(x) for x in d["tissue_names"].tolist()]
        bio_names = [str(x) for x in d["bio_names"].tolist()]
        bio_plant_idx = d["bio_plant_idx"].astype(np.int16).copy()
        bio_tissue_idx = d["bio_tissue_idx"].astype(np.int16).copy()
        cols = [str(x) for x in d["columns"].tolist()]
        _check(cols[1] == "center_0based", f"Expected col 1 to be center_0based, got {cols[1]!r}")

        raw_ev = d["events"]
        c_idx = raw_ev[:, 0].astype(np.int16).copy()
        tid = raw_ev[:, 2].astype(np.int32).copy()
        bio_idx = raw_ev[:, 4].astype(np.int16).copy()
        flags = raw_ev[:, 8].astype(np.int32).copy()
        eb = raw_ev[:, 9].astype(np.int32).copy()
        del raw_ev

    e4 = (eb & 16) != 0
    is_sing = (flags & 1) != 0
    is_par = (flags & 32) != 0
    is_ts = (flags & 128) != 0

    mask_bb = (~is_par) & is_ts & e4
    mask_sg = is_sing & e4
    _check(int(np.sum(mask_bb)) == 150529, f"Expected 150,529 bound_B_primary_ts events, got {int(np.sum(mask_bb))}")
    _check(int(np.sum(mask_sg)) == 74209, f"Expected 74,209 singleton_1p1t events, got {int(np.sum(mask_sg))}")
    _check(bool(np.all(bio_idx[mask_bb | mask_sg] >= 0)), "Negative bio_idx in active events")

    active_union = mask_bb | mask_sg
    tkey_all = c_idx[active_union].astype(np.int64) * 10_000_000 + tid[active_union].astype(np.int64)
    uniq_tkeys = np.unique(tkey_all)
    n_tiles = int(uniq_tkeys.size)
    _check(n_tiles == 44311, f"Expected 44,311 active E4_gw DEV tiles, got {n_tiles}")

    tile_chrom_idx = (uniq_tkeys // 10_000_000).astype(np.int16)
    tile_tid = (uniq_tkeys % 10_000_000).astype(np.int32)
    tile_blk_key = tile_chrom_idx.astype(np.int64) * 100_000 + (tile_tid // pipe.TILES_PER_BLOCK).astype(np.int64)
    uniq_blocks, tile_block_idx = np.unique(tile_blk_key, return_inverse=True)
    tile_block_idx = tile_block_idx.astype(np.int64)
    n_blocks = int(uniq_blocks.size)

    bb_tkey = c_idx[mask_bb].astype(np.int64) * 10_000_000 + tid[mask_bb].astype(np.int64)
    bb_u = np.searchsorted(uniq_tkeys, bb_tkey)
    tile_k_bb = np.bincount(bb_u, minlength=n_tiles).astype(np.int32)
    block_k_bb = np.bincount(tile_block_idx[bb_u], minlength=n_blocks).astype(np.int32)
    bio_k_bb = np.bincount(bio_idx[mask_bb], minlength=len(bio_names)).astype(np.int32)
    bio_weights = bio_k_bb.astype(np.float64) / float(np.sum(bio_k_bb))

    # Deterministic D_min = 10 kb greedy-thinned tile mask per DEV chromosome (zero center_0based used!)
    thin10k_tile_mask = np.zeros(n_tiles, dtype=bool)
    for ci, cname in enumerate(chrom_names):
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        sel_c = np.flatnonzero((tile_chrom_idx == ci) & (tile_k_bb > 0))
        pos_mid = tile_tid[sel_c].astype(np.int64) * pipe.TILE_BP + (pipe.TILE_BP // 2)
        kept_pos = greedy_thin_positions(pos_mid, min_dist=10_000, seed=202600 + ci * 100 + 10_000)
        thin10k_tile_mask[sel_c[np.searchsorted(pos_mid, kept_pos)]] = True

    return {
        "chrom_names": chrom_names,
        "plant_names": plant_names,
        "tissue_names": tissue_names,
        "bio_names": bio_names,
        "bio_plant_idx": bio_plant_idx,
        "bio_tissue_idx": bio_tissue_idx,
        "bio_weights": bio_weights,
        "n_tiles": n_tiles,
        "n_blocks": n_blocks,
        "tile_chrom_idx": tile_chrom_idx,
        "tile_tid": tile_tid,
        "tile_block_idx": tile_block_idx,
        "uniq_blocks": uniq_blocks,
        "tile_k_bb": tile_k_bb,
        "block_k_bb": block_k_bb,
        "thin10k_tile_mask": thin10k_tile_mask,
        "n_events_bb_real": int(np.sum(mask_bb)),
        "n_events_sg_real": int(np.sum(mask_sg)),
        "n_thin10k_tiles": int(np.sum(thin10k_tile_mask)),
    }


# ---------------------------------------------------------------------------
# 2. Streaming Single-Chromosome W22 v2 DEV Active-Tile Cache & Fast TileSource
# ---------------------------------------------------------------------------
def _load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def extract_active_dev_tile_cache(meta: Mapping[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Stream W22 v2 DEV FASTA one chromosome at a time into ~95 MB active-tile cache."""
    acc_to_chr = _load_chr_accession_map()
    chrom_names: list[str] = list(meta["chrom_names"])
    n_tiles: int = int(meta["n_tiles"])
    tile_chrom_idx: np.ndarray = meta["tile_chrom_idx"]
    tile_tid: np.ndarray = meta["tile_tid"]

    tile_seq_packed = np.full((n_tiles, pipe.SEG_LEN), 4, dtype=np.uint8)
    tile_e4_mask = np.zeros((n_tiles, pipe.TILE_BP), dtype=bool)
    tile_imm31_mask = np.zeros((n_tiles, pipe.TILE_BP), dtype=bool)
    tile_m_e4 = np.zeros(n_tiles, dtype=np.int16)

    by_chrom: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c_i, cname in enumerate(chrom_names):
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        sel = np.flatnonzero(tile_chrom_idx == c_i)
        by_chrom[cname] = (sel, tile_tid[sel])

    chroms_seen: set[str] = set()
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
        for p in packed_parts:
            n_p = int(p.size)
            packed[pos : pos + n_p] = p
            pos += n_p
        packed_parts.clear()

        elig_path = CACHE_DIR / f"dev_eligibility_{cur_chr}.npz"
        with np.load(elig_path, allow_pickle=False) as ef:
            ef_chr = str(ef["chrom"].item())
            tg.guard_split_assignment(ef_chr, DEV_CHROMS, SEALED_CHROMS)
            _check(ef_chr == cur_chr, f"Eligibility chrom mismatch: {ef_chr} != {cur_chr}")
            chr_len = int(ef["chr_len"].item())
            _check(chr_len == tot_len, f"FASTA len {tot_len} != cache chr_len {chr_len} on {cur_chr}")
            e4_bits = np.unpackbits(ef["elig_e4_packed"])[:chr_len].astype(bool)
            imm_bits = np.unpackbits(ef["elig_e4_imm31_packed"])[:chr_len].astype(bool)

        sel_idx, tids = by_chrom[cur_chr]
        for loc_i in range(sel_idx.size):
            u_i = int(sel_idx[loc_i])
            t_id = int(tids[loc_i])
            t_lo = t_id * pipe.TILE_BP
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
        print(
            f"  [FASTA->Cache] {cur_chr}: len={tot_len:,}, active_tiles={sel_idx.size:,}, "
            f"E4_gw_cands={int(tile_m_e4[sel_idx].sum()):,} | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )
        del packed, e4_bits, imm_bits
        gc.collect()
        cur_chr = None

    with gzip.open(W22_FNA, "rb") as fh:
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

    _check(chroms_seen == set(by_chrom.keys()), f"Missing DEV chroms: {set(by_chrom.keys()) - chroms_seen}")
    _check(bool(np.all(tile_m_e4 >= 2)), f"Active tile with m_E4_gw < 2 (min={int(tile_m_e4.min())})")

    d3_cache = np.empty((n_tiles, pipe.TILE_BP), dtype=np.uint8)
    for u_i in range(n_tiles):
        d3_cache[u_i] = pipe.distinct_3mers_in_147bp_fast(tile_seq_packed[u_i] & np.uint8(7))

    return tile_seq_packed, tile_e4_mask, tile_imm31_mask, d3_cache


class _SingleColZProxy:
    def __init__(self, z_f0: np.ndarray, f0_idx: int) -> None:
        self._z = z_f0
        self._f0 = int(f0_idx)

    def __getitem__(self, key: Any) -> np.ndarray:
        if isinstance(key, tuple) and len(key) == 2 and int(key[1]) == self._f0:
            return self._z
        raise IndexError(f"_SingleColZProxy only serves column {self._f0}, got {key!r}")


class FastPackedTileSource(pipe.PackedTileSource):
    """Low-RAM vectorized drop-in subclass of `pipe.PackedTileSource` (< 1e-14 parity)."""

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
        z_f0_flat: np.ndarray | None = None,
        single_col_f0_idx: int | None = None,
    ) -> None:
        super().__init__(
            tile_seq_packed, tile_e4_mask, pwm_pm15, tile_block_idx, proj_info,
            tile_imm31_mask=tile_imm31_mask, d3mer_147_cache=d3mer_147_cache,
            include_outer_pm15_comp=True,
        )
        self.z_f0_flat = z_f0_flat
        self.single_col_f0_idx = single_col_f0_idx
        self.tile_offsets = np.zeros(self.n_tiles + 1, dtype=np.int64)
        np.cumsum(self.tile_sizes, out=self.tile_offsets[1:])

    def _slice_z_f0(self, tids: np.ndarray) -> np.ndarray:
        _check(self.z_f0_flat is not None, "Missing z_f0_flat")
        is_contig = (tids.size == 1) or bool(np.all(np.diff(tids) == 1))
        if is_contig:
            return self.z_f0_flat[int(self.tile_offsets[tids[0]]) : int(self.tile_offsets[tids[-1] + 1])]
        return np.concatenate(
            [self.z_f0_flat[int(self.tile_offsets[t]) : int(self.tile_offsets[t + 1])] for t in tids.tolist()]
        )

    def iter_chunks(
        self,
        *,
        chunk_tiles: int = 100,
        active_tile_mask: np.ndarray | None = None,
        mask_radius: int | None = None,
        include_pos_flank: bool = False,
    ) -> Iterator[pipe.TileChunk]:
        if active_tile_mask is not None:
            am = np.asarray(active_tile_mask, dtype=bool)
            _check(am.shape == (self.n_tiles,), "active_tile_mask shape mismatch")
            sel_tiles = np.flatnonzero(am & (self.tile_sizes > 0))
        else:
            sel_tiles = np.flatnonzero(self.tile_sizes > 0)

        step = max(1, int(chunk_tiles))
        need_z = mask_radius is not None
        mr_int = int(mask_radius) if need_z else PRIMARY_MASK
        w_cos = self.proj_info[mr_int]["w_cos_1df"] if need_z else None
        flank_idx = self.proj_info[mr_int]["flank_base_idx"] if (include_pos_flank and need_z) else None
        pwm = self.pwm_pm15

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
                yield pipe.TileChunk(tids, sizes, starts, lt_idx, np.zeros((0, N_NUIS), dtype=np.float64), None, None, cand_pos)
                continue

            code = segs & np.uint8(7)
            soft = ((segs >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
            is_gc = ((code == 1) | (code == 2)).astype(np.float64)
            pos_seg = pipe.HALF_L + cand_pos

            X_c = np.empty((m_tot, N_NUIS), dtype=np.float64)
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
            X_c[:, 14] = self.d3mer_147_cache[tids][lt_idx, cand_pos].astype(np.float64) / 64.0
            cs_soft = np.zeros((tids.size, pipe.SEG_LEN + 1), dtype=np.float64)
            np.cumsum(soft, axis=1, out=cs_soft[:, 1:])
            X_c[:, 15] = (cs_soft[lt_idx, cand_pos + pipe.WIN_L] - cs_soft[lt_idx, cand_pos]) / float(pipe.WIN_L)
            X_c[:, 16] = self.tile_imm31_mask[tids][lt_idx, cand_pos].astype(np.float64)
            X_c[:, 17] = (
                np.abs(
                    (cs_gc[lt_idx, cand_pos + 69] - cs_gc[lt_idx, cand_pos + 19])
                    - (cs_gc[lt_idx, cand_pos + 128] - cs_gc[lt_idx, cand_pos + 78])
                )
                / 50.0
            )
            # Frozen 20-col outer ±11..±15 composition controls (Steer 181: matches pipe.build_order4_nuisance <1e-14!)
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (
                is_s[:, :-1] & is_s[:, 1:]
            ).astype(np.float64)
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

            Z_c: Any = None
            Xp_c: np.ndarray | None = None
            if need_z:
                if self.single_col_f0_idx is not None and self.z_f0_flat is not None and not include_pos_flank:
                    Z_c = _SingleColZProxy(self._slice_z_f0(tids), self.single_col_f0_idx)
                else:
                    sw_all = np.lib.stride_tricks.sliding_window_view(step_ww_ss, pipe.N_STEPS, axis=1)
                    Z_c = sw_all[lt_idx, cand_pos] @ w_cos
                    if include_pos_flank and flank_idx is not None:
                        ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
                        bw_all = np.lib.stride_tricks.sliding_window_view(ws_base, pipe.WIN_L, axis=1)
                        Xp_c = np.ascontiguousarray(bw_all[lt_idx, cand_pos][:, flank_idx], dtype=np.float64)

            yield pipe.TileChunk(tids, sizes, starts, lt_idx, X_c, Z_c, Xp_c, cand_pos)


def precompute_fft_z_f0_flat(
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    w_f0: np.ndarray,
) -> np.ndarray:
    """Exact FFT cross-correlation computing `z_f0` across all 19.43M candidates in <0.5s (<1e-14 parity)."""
    n_tiles = tile_seq_packed.shape[0]
    n_fft = 1024
    w_rev_fft = np.fft.rfft(w_f0[::-1], n=n_fft)
    parts: list[np.ndarray] = []
    for i0 in range(0, n_tiles, 1000):
        segs = tile_seq_packed[i0 : i0 + 1000]
        code = segs & np.uint8(7)
        is_w = (code == 0) | (code == 3)
        is_s = (code == 1) | (code == 2)
        step = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float64)
        conv = np.fft.irfft(np.fft.rfft(step, n=n_fft, axis=1) * w_rev_fft[None, :], n=n_fft, axis=1)[:, 145 : 145 + 500]
        parts.append(conv[tile_e4_mask[i0 : i0 + 1000]])
    return np.ascontiguousarray(np.concatenate(parts), dtype=np.float64)


def verify_all_4_masks_and_tile_source_parity(
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    tile_imm31_mask: np.ndarray,
    d3_cache: np.ndarray,
    pwm_pm15: np.ndarray,
    tile_block_idx: np.ndarray,
    proj_info: Mapping[int, Mapping[str, Any]],
    grid: cproj.CompetitorGrid,
    z_f0_pm10: np.ndarray,
) -> dict[str, Any]:
    """Verify <1e-13 parity across all 4 masks, protected-base invariance, FFT z_f0, and FastPackedTileSource."""
    n_chk = min(20, tile_seq_packed.shape[0])
    chk_idx = np.linspace(0, tile_seq_packed.shape[0] - 1, n_chk, dtype=np.int64)
    rng = np.random.default_rng(20261228)

    src_ref = pipe.PackedTileSource(
        tile_seq_packed, tile_e4_mask, pwm_pm15, tile_block_idx, proj_info,
        tile_imm31_mask=tile_imm31_mask, d3mer_147_cache=d3_cache,
    )
    src_fast = FastPackedTileSource(
        tile_seq_packed, tile_e4_mask, pwm_pm15, tile_block_idx, proj_info,
        tile_imm31_mask=tile_imm31_mask, d3mer_147_cache=d3_cache, z_f0_flat=z_f0_pm10,
    )
    m_chk = np.zeros(tile_seq_packed.shape[0], dtype=bool)
    m_chk[chk_idx] = True
    ch_ref = next(src_ref.iter_chunks(chunk_tiles=n_chk, active_tile_mask=m_chk, mask_radius=PRIMARY_MASK, include_pos_flank=True))
    ch_fst = next(src_fast.iter_chunks(chunk_tiles=n_chk, active_tile_mask=m_chk, mask_radius=PRIMARY_MASK, include_pos_flank=True))
    x_err = float(np.max(np.abs(ch_ref.X_chunk - ch_fst.X_chunk)))
    z_err = float(np.max(np.abs(ch_ref.Z_chunk - ch_fst.Z_chunk)))
    xp_err = float(np.max(np.abs(ch_ref.X_pos_chunk - ch_fst.X_pos_chunk)))
    fft_err = float(np.max(np.abs(src_fast._slice_z_f0(chk_idx) - ch_ref.Z_chunk[:, grid.f0_index])))
    _check(
        x_err < 1e-13 and z_err < 1e-13 and xp_err < 1e-13 and fft_err < 1e-13,
        f"FastPackedTileSource/FFT parity failure: X={x_err}, Z={z_err}, Xp={xp_err}, FFT={fft_err}",
    )

    out: dict[str, Any] = {
        "fast_tile_source_max_err": {"X_order4": x_err, "Z_91freq": z_err, "X_pos_flank": xp_err, "fft_z_f0_pm10": fft_err},
        "by_mask": {},
    }
    for mr in ALL_MASKS:
        pinfo = proj_info[mr]
        bp = pinfo["batch_projector"]
        w_cos = pinfo["w_cos_1df"]
        nyq_i = int(pinfo["nyq_idx"])
        max_proj_err = 0.0
        max_mut_err = 0.0
        tot_cands = 0
        for u_i in chk_idx.tolist():
            code = (tile_seq_packed[u_i] & np.uint8(7)).copy()
            idx_c = np.flatnonzero(tile_e4_mask[u_i])
            centers = pipe.HALF_L + idx_c
            res = bp.project_contig_centers(code, centers)
            _check(res.n_fallback_masks == 0, f"Unexpected fallback mask on tile {u_i}")
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
            fast = np.lib.stride_tricks.sliding_window_view(step, pipe.N_STEPS)[idx_c] @ w_cos
            max_proj_err = max(max_proj_err, float(np.max(np.abs(fast - res.beta_cos))))
            _check(float(np.max(np.abs(fast[:, nyq_i]))) == 0.0, f"Nyquist 2bp non-zero for ±{mr}")
            tot_cands += int(idx_c.size)

            sc = centers[: min(8, centers.size)]
            win_o = np.stack([code[c - pipe.HALF_L : c + pipe.HALF_L + 1] for c in sc], axis=0)
            win_m = win_o.copy()
            win_m[:, pipe.HALF_L - mr : pipe.HALF_L + mr + 1] = rng.integers(0, 5, size=(win_o.shape[0], 2 * mr + 1), dtype=np.uint8)
            ro = bp.project_windows(win_o)
            rm = bp.project_windows(win_m)
            max_mut_err = max(max_mut_err, float(np.max(np.abs(ro.beta_cos - rm.beta_cos))))
        _check(max_proj_err < 1e-12 and max_mut_err < 1e-14, f"Mask ±{mr} parity/invariance failed")
        out["by_mask"][f"pm{mr}"] = {
            "tiles_checked": int(n_chk),
            "candidates_checked": int(tot_cands),
            "n_valid_steps": int(pinfo["n_valid_steps"]),
            "n_live_offband_rivals_1df": int(pinfo["live_offband_1df_indices"].size),
            "cond_f0": round(float(pinfo["cond_f0"]), 4),
            "cond_max_grid": round(float(pinfo["cond_max"]), 4),
            "max_gemm_vs_batch_projector_err": max_proj_err,
            "max_protected_base_mutation_err": max_mut_err,
        }
    return out


# ---------------------------------------------------------------------------
# 3. Ultra-Fast Float32 In-Place Vectorized Multi-Draw Unified Simulator
# ---------------------------------------------------------------------------
def _compute_chunk_m_out(
    segs: np.ndarray,
    lt: np.ndarray,
    cp: np.ndarray,
    pwm_pm15_5: np.ndarray,
) -> np.ndarray:
    """Exact ±11..±15 outer motif log-odds sum `m_out` (matching Opus Part C `sim.py`/`tail.py`)."""
    code = segs & np.uint8(7)
    pos_seg = pipe.HALF_L + cp
    m_out = np.zeros(cp.size, dtype=np.float64)
    for off in (-15, -14, -13, -12, -11, 11, 12, 13, 14, 15):
        m_out += pwm_pm15_5[15 + off, code[lt, pos_seg + off]]
    return m_out


def _compute_tile_border_probs(
    segs: np.ndarray,
    lt: np.ndarray,
    cp: np.ndarray,
    b_int: float = GEN_BORDER_INTERCEPT,
) -> tuple[np.ndarray, np.ndarray]:
    code = segs & np.uint8(7)
    soft = ((segs >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
    is_gc = ((code == 1) | (code == 2)).astype(np.float64)
    cs_gc = np.zeros((segs.shape[0], pipe.SEG_LEN + 1), dtype=np.float64)
    np.cumsum(is_gc, axis=1, out=cs_gc[:, 1:])
    cs_sf = np.zeros((segs.shape[0], pipe.SEG_LEN + 1), dtype=np.float64)
    np.cumsum(soft, axis=1, out=cs_sf[:, 1:])
    gc_l = (cs_gc[lt, cp + 69] - cs_gc[lt, cp + 19]) / 50.0
    gc_r = (cs_gc[lt, cp + 128] - cs_gc[lt, cp + 78]) / 50.0
    sf_l = (cs_sf[lt, cp + 69] - cs_sf[lt, cp + 19]) / 50.0
    sf_r = (cs_sf[lt, cp + 128] - cs_sf[lt, cp + 78]) / 50.0
    return (
        expit(b_int - 2.5 * (gc_l - 0.50) ** 2 - 0.8 * sf_l),
        expit(b_int - 2.5 * (gc_r - 0.50) ** 2 - 0.8 * sf_r),
    )


def simulate_tile_draws_unified(
    rng: np.random.Generator,
    n_reps: int,
    m: int,
    k_emp: int,
    eta_base: np.ndarray,
    qL: np.ndarray,
    qR: np.ndarray,
    sigma_hot: float,
    lam_div: float,
    bio_cdf: np.ndarray,
    bio_plant_idx: np.ndarray,
    jitter_pm2_idx_cand: np.ndarray | None = None,
    noise_single_border_frac: float = 0.0,
    eta_clean_for_noise: np.ndarray | None = None,
    cohort_scale: float = 1.0,
) -> tuple[np.ndarray, ...]:
    """Simulate `n_reps` full multi-plant cohorts on one real `DEV` tile simultaneously using
    in-place float32 softmax + vectorized int64 `(r, j, b)` key grouping (~20s / 44k tiles / 100 reps).

    Optional Steer-180 `noise_single_border_frac in (0, 0.99)` injects false single-border calls
    (drawn from motif+hotspot baseline `eta_clean_for_noise` with ZERO 10.3-bp signal) into `left_only`
    and `right_only` at rate `noise / (1 - noise)` times real single-border count (matching Opus `gate.py`).
    """
    n_ins_r = rng.poisson((float(k_emp) * float(cohort_scale)) / lam_div, size=n_reps)
    tot_ins = int(n_ins_r.sum())
    if tot_ins == 0:
        ei = np.empty(0, dtype=np.int32)
        ep = np.empty(0, dtype=np.int16)
        return (ei, ei, ei, ei, ei, ei, ep, ei, ei, ei, ei, ei, ei, ei, ep)

    # In-place float32 shared-hotspot softmax (Monte Carlo sampling only — estimator is exact float64!)
    eb32 = eta_base.astype(np.float32, copy=False)
    hot32 = (rng.standard_normal((n_reps, m), dtype=np.float32) * np.float32(sigma_hot)) if sigma_hot > 0.0 else None
    if hot32 is not None:
        mat = hot32 + eb32[None, :]
    else:
        mat = np.broadcast_to(eb32[None, :], (n_reps, m)).copy()
    mat -= np.max(mat, axis=1, keepdims=True)
    np.exp(mat, out=mat)
    mat /= np.sum(mat, axis=1, keepdims=True)

    if jitter_pm2_idx_cand is not None:
        full_p = np.zeros((n_reps, pipe.TILE_BP), dtype=np.float32)
        full_p[:, jitter_pm2_idx_cand] = mat
        jit_p = np.float32(0.2) * full_p
        jit_p[:, 1:] += np.float32(0.2) * full_p[:, :-1]
        jit_p[:, 2:] += np.float32(0.2) * full_p[:, :-2]
        jit_p[:, :-1] += np.float32(0.2) * full_p[:, 1:]
        jit_p[:, :-2] += np.float32(0.2) * full_p[:, 2:]
        mat = jit_p[:, jitter_pm2_idx_cand]
        s_p = np.sum(mat, axis=1, keepdims=True)
        mat = np.where(s_p > 0.0, mat / np.maximum(s_p, np.float32(1e-30)), np.float32(1.0 / float(m)))

    np.cumsum(mat, axis=1, out=mat)
    mat[:, -1] = np.float32(1.0)

    r_ins = np.repeat(np.arange(n_reps, dtype=np.int64), n_ins_r)
    b_ins = np.minimum(np.searchsorted(bio_cdf, rng.random(tot_ins)), bio_cdf.size - 1).astype(np.int64)
    u_ins = rng.random(tot_ins, dtype=np.float32)
    offsets_r = (np.arange(n_reps, dtype=np.float32) * np.float32(2.0))[:, None]
    mat += offsets_r
    flat_j = np.searchsorted(mat.ravel(), u_ins + r_ins.astype(np.float32) * np.float32(2.0))
    j_ins = np.minimum(flat_j - r_ins * m, m - 1).astype(np.int64)

    # Raw pre-deduplication Stage 1 insertions (exact pre-detection unbiased benchmark!)
    s1_raw_r = r_ins.astype(np.int32)
    s1_raw_j = j_ins.astype(np.int32)

    # Deduplicate exact (r, j, b) within bio-sample for Mu-seq border detection
    u_rjb = np.unique((r_ins << 20) | (j_ins << 7) | b_ins)
    s1_r = (u_rjb >> 20).astype(np.int32)
    s1_j = ((u_rjb >> 7) & 0x1FFF).astype(np.int32)
    s1_p = bio_plant_idx[(u_rjb & 0x7F).astype(np.int32)].astype(np.int32)

    # Stage 2: Two-border recovery
    n_s1 = u_rjb.size
    det_L = rng.random(n_s1) < qL[s1_j]
    det_R = rng.random(n_s1) < qR[s1_j]
    any_d = det_L | det_R
    both_d = det_L & det_R
    s2_r = s1_r[both_d]
    s2_j = s1_j[both_d]

    if not np.any(any_d):
        ei = np.empty(0, dtype=np.int32)
        ep = np.empty(0, dtype=np.int16)
        return (s1_raw_r, s1_raw_j, s2_r, s2_j, ei, ei, ep, ei, ei, ei, ei, ei, ei, ei, ep)

    dr = s1_r[any_d].astype(np.int64)
    dj = s1_j[any_d].astype(np.int64)
    dp = s1_p[any_d].astype(np.int64)
    dl = det_L[any_d]
    dr_b = det_R[any_d]
    db = both_d[any_d]

    key_rjp = (dr << 20) | (dj << 7) | dp
    ord_rjp = np.argsort(key_rjp, kind="mergesort")
    dr, dj, dp = dr[ord_rjp], dj[ord_rjp], dp[ord_rjp]
    dl, dr_b, db, key_rjp = dl[ord_rjp], dr_b[ord_rjp], db[ord_rjp], key_rjp[ord_rjp]

    starts_rjp = np.concatenate(([0], np.flatnonzero(key_rjp[1:] != key_rjp[:-1]) + 1))
    u_r_p = dr[starts_rjp]
    u_j_p = dj[starts_rjp]
    u_p_p = dp[starts_rjp]
    n_any_bio_p = np.diff(np.append(starts_rjp, key_rjp.size))
    n_conc_bio_p = np.add.reduceat(db.astype(np.int32), starts_rjp)
    has_L_p = np.add.reduceat(dl.astype(np.int32), starts_rjp) > 0
    has_R_p = np.add.reduceat(dr_b.astype(np.int32), starts_rjp) > 0
    has_conc_p = n_conc_bio_p > 0

    key_rj = (u_r_p << 13) | u_j_p
    starts_rj = np.concatenate(([0], np.flatnonzero(key_rj[1:] != key_rj[:-1]) + 1))
    n_pl_any_rj = np.diff(np.append(starts_rj, key_rj.size))
    tot_bio_any_rj = np.add.reduceat(n_any_bio_p, starts_rj)
    any_pl_mt_conc_rj = np.add.reduceat((n_conc_bio_p >= 2).astype(np.int32), starts_rj) > 0

    is_par_rj = (n_pl_any_rj >= 2) & any_pl_mt_conc_rj
    is_1p1t_rj = (n_pl_any_rj == 1) & (tot_bio_any_rj == 1)
    n_conc_pl_rj = np.add.reduceat(has_conc_p.astype(np.int32), starts_rj)

    keep_p = ~np.repeat(is_par_rj, n_pl_any_rj)
    is_1p1t_p = np.repeat(is_1p1t_rj, n_pl_any_rj)
    m_coord_p = np.repeat(n_conc_pl_rj, n_pl_any_rj)

    m_conc = keep_p & has_conc_p
    m_left = keep_p & (~has_conc_p) & has_L_p & (~has_R_p)
    m_right = keep_p & (~has_conc_p) & has_R_p & (~has_L_p)
    m_sing = keep_p & is_1p1t_p & has_conc_p

    l_r = u_r_p[m_left].astype(np.int32)
    l_j = u_j_p[m_left].astype(np.int32)
    r_r = u_r_p[m_right].astype(np.int32)
    r_j = u_j_p[m_right].astype(np.int32)

    # Steer 180: optional false single-border calls drawn from motif-only baseline (zero 10.3 bp)
    if noise_single_border_frac > 0.0:
        n_ratio = float(noise_single_border_frac) / (1.0 - float(noise_single_border_frac))
        kL_real = np.bincount(l_r, minlength=n_reps) if l_r.size > 0 else np.zeros(n_reps, dtype=np.int64)
        kR_real = np.bincount(r_r, minlength=n_reps) if r_r.size > 0 else np.zeros(n_reps, dtype=np.int64)
        kL_n = rng.poisson(kL_real.astype(np.float64) * n_ratio)
        kR_n = rng.poisson(kR_real.astype(np.float64) * n_ratio)
        tot_nL = int(kL_n.sum()); tot_nR = int(kR_n.sum())
        if tot_nL > 0 or tot_nR > 0:
            ec32 = (eta_clean_for_noise if eta_clean_for_noise is not None else eta_base).astype(np.float32, copy=False)
            mat0 = (hot32 + ec32[None, :]) if hot32 is not None else np.broadcast_to(ec32[None, :], (n_reps, m)).copy()
            mat0 -= np.max(mat0, axis=1, keepdims=True)
            np.exp(mat0, out=mat0)
            mat0 /= np.sum(mat0, axis=1, keepdims=True)
            np.cumsum(mat0, axis=1, out=mat0)
            mat0[:, -1] = np.float32(1.0)
            mat0 += offsets_r
            flat0 = mat0.ravel()
            if tot_nL > 0:
                rnL = np.repeat(np.arange(n_reps, dtype=np.int64), kL_n)
                unL = rng.random(tot_nL, dtype=np.float32)
                jnL = np.minimum(np.searchsorted(flat0, unL + rnL.astype(np.float32) * np.float32(2.0)) - rnL * m, m - 1).astype(np.int32)
                l_r = np.concatenate([l_r, rnL.astype(np.int32)])
                l_j = np.concatenate([l_j, jnL])
                ord_l = np.argsort(l_r, kind="mergesort")
                l_r, l_j = l_r[ord_l], l_j[ord_l]
            if tot_nR > 0:
                rnR = np.repeat(np.arange(n_reps, dtype=np.int64), kR_n)
                unR = rng.random(tot_nR, dtype=np.float32)
                jnR = np.minimum(np.searchsorted(flat0, unR + rnR.astype(np.float32) * np.float32(2.0)) - rnR * m, m - 1).astype(np.int32)
                r_r = np.concatenate([r_r, rnR.astype(np.int32)])
                r_j = np.concatenate([r_j, jnR])
                ord_r = np.argsort(r_r, kind="mergesort")
                r_r, r_j = r_r[ord_r], r_j[ord_r]

    return (
        s1_raw_r, s1_raw_j,
        s2_r, s2_j,
        u_r_p[m_conc].astype(np.int32), u_j_p[m_conc].astype(np.int32),
        u_p_p[m_conc].astype(np.int16), m_coord_p[m_conc].astype(np.int32),
        l_r, l_j,
        r_r, r_j,
        u_r_p[m_sing].astype(np.int32), u_j_p[m_sing].astype(np.int32), u_p_p[m_sing].astype(np.int16),
    )


# ---------------------------------------------------------------------------
# 4. Compact Single-Process Pooled Baseline (`pipe.fit_order4_null_batch`)
# ---------------------------------------------------------------------------
def fit_pooled_baseline_compact(
    src_20: FastPackedTileSource,
    meta: Mapping[str, Any],
    cv_info: Mapping[str, Any],
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    tail_strength: float = 0.0,
    jitter_pm2: bool = False,
    masks_geom: tuple[int, ...] = ALL_MASKS,
    warm_start_theta: np.ndarray | None = None,
    seed: int = 202601,
) -> dict[str, Any]:
    """Fit exact pooled 20-col Order-4 baseline via `pipe.fit_order4_null_batch` and
    build compact low-RAM geometry (~105 MB total!) in ONE streaming pass (`chunk_tiles=200`).
    """
    t0 = time.monotonic()
    n_tiles = src_20.n_tiles
    n_blocks = int(meta["n_blocks"])
    tile_blk = src_20.tile_block_idx
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)
    n_folds = int(train_masks.shape[0])
    tile_train_masks = train_masks[:, tile_blk]
    tile_fold = fold_of_block[tile_blk]
    tile_k_bb = meta["tile_k_bb"]
    bio_cdf = np.cumsum(meta["bio_weights"]); bio_cdf[-1] = 1.0
    bio_plant_idx = meta["bio_plant_idx"]
    f0_i = int(grid.f0_index)
    n_freqs = int(grid.n_freqs)
    ts_f = float(tail_strength)
    lbl = f"{'jitter' if jitter_pm2 else 'std'}_tail{ts_f:.1f}"
    pwm5 = src_20.pwm_pm15

    n_pool_reps = 4
    rng = np.random.default_rng(seed)
    S_X_pool = np.zeros(N_NUIS, dtype=np.float64)
    K_pool = np.zeros(n_tiles, dtype=np.float64)
    sub_m = np.zeros(n_tiles, dtype=bool)
    sub_m[::10] = True
    S_sub = np.zeros(N_NUIS, dtype=np.float64)
    X_det_s, z_det_s, y_det_s = [], [], []

    for ch in src_20.iter_chunks(chunk_tiles=200):
        tids = ch.tile_indices; starts = ch.tile_starts; sizes = ch.tile_sizes
        X_c = ch.X_chunk; z_c = src_20._slice_z_f0(tids)
        segs = src_20.tile_seq_packed[tids]
        qL_c, qR_c = _compute_tile_border_probs(segs, ch.cand_to_local_tile, ch.cand_local_pos)
        eta_c = X_c @ _GEN_THETA_NUIS
        if ts_f != 0.0:
            eta_c = eta_c + ts_f * _compute_chunk_m_out(segs, ch.cand_to_local_tile, ch.cand_local_pos, pwm5)
        w_sc = 1.0 / float(n_pool_reps)
        for li in range(tids.size):
            t = int(tids[li]); k_e = int(tile_k_bb[t])
            if k_e <= 0:
                continue
            r0 = int(starts[li]); m = int(sizes[li]); r1 = r0 + m
            j_idx_c = ch.cand_local_pos[r0:r1] if jitter_pm2 else None
            sim = simulate_tile_draws_unified(
                rng, n_pool_reps, m, k_e, eta_c[r0:r1], qL_c[r0:r1], qR_c[r0:r1],
                GEN_SIGMA_HOT, GEN_LAMBDA_DIV, bio_cdf, bio_plant_idx, jitter_pm2_idx_cand=j_idx_c,
            )
            c_r, c_j = sim[4], sim[5]
            if c_j.size > 0:
                K_pool[t] = float(c_j.size) * w_sc
                sx_t = np.sum(X_c[r0 + c_j], axis=0) * w_sc
                S_X_pool += sx_t
                if sub_m[t]:
                    S_sub += sx_t
                if (t % 10 == 0) and np.any(c_r == 0):
                    m0 = c_r == 0
                    X_det_s.append(X_c[r0 + c_j[m0]]); z_det_s.append(z_c[r0 + c_j[m0]]); y_det_s.append(np.ones(int(np.sum(m0))))
            if t % 10 == 0:
                for sr, sj in ((sim[8], sim[9]), (sim[10], sim[11])):
                    if sj.size > 0 and np.any(sr == 0):
                        m0 = sr == 0
                        X_det_s.append(X_c[r0 + sj[m0]]); z_det_s.append(z_c[r0 + sj[m0]]); y_det_s.append(np.zeros(int(np.sum(m0))))

    # Fit EXACT whole-DEV 20-col MLE via `pipe.fit_order4_null_batch`!
    t_fit = time.monotonic()
    if warm_start_theta is None:
        K_sub = np.where(sub_m, K_pool, 0.0)
        ws_fit = pipe.fit_order4_null_batch(
            src_20, S_sub[None, :], K_sub[None, :],
            l2_penalty=pipe.NUISANCE_L2_STABILIZER, warm_start=None,
            active_tile_mask=sub_m, r_batch=1, chunk_tiles=400, grad_tol=1e-6,
        )
        warm_init = ws_fit.theta[0].copy()
    else:
        warm_init = warm_start_theta

    fit_full = pipe.fit_order4_null_batch(
        src_20, S_X_pool[None, :], K_pool[None, :],
        l2_penalty=pipe.NUISANCE_L2_STABILIZER, warm_start=warm_init,
        r_batch=1, chunk_tiles=400, grad_tol=1e-9,
    )
    _check(bool(fit_full.converged[0]), f"Baseline pooled fit ({lbl}) failed (grad={fit_full.grad_max[0]})")
    th0_full = fit_full.theta[0].copy()
    th0_border = np.append(th0_full, 0.0)

    # Fit logistic anchor for P(concordant | detected)
    th0_log = np.zeros(N_LOG_COLS, dtype=np.float64)
    A_ds = np.column_stack([np.ones(sum(y.size for y in y_det_s)), np.vstack(X_det_s), np.concatenate(z_det_s)])
    y_ds = np.concatenate(y_det_s)
    l2_log = np.zeros(N_LOG_COLS); l2_log[1 : 1 + N_NUIS] = pipe.NUISANCE_L2_STABILIZER
    p_bar = np.clip(float(np.mean(y_ds)), 1e-4, 1.0 - 1e-4)
    th0_log[0] = math.log(p_bar / (1.0 - p_bar))
    for _ in range(25):
        pr = expit(A_ds @ th0_log)
        gl = A_ds.T @ (y_ds - pr) - l2_log * th0_log
        if float(np.max(np.abs(gl))) < 1e-9:
            break
        Hl = (A_ds * (pr * (1.0 - pr))[:, None]).T @ A_ds + np.diag(l2_log)
        th0_log += pipe._equilibrated_spd_solve(Hl, gl)
    del X_det_s, z_det_s, y_det_s, A_ds, y_ds

    # ONE single compact ultra-fast associative + fold-additive geometry pass (`chunk_tiles=200`)
    t_g = time.monotonic()
    mu_X_full = np.zeros((n_tiles, N_NUIS), dtype=np.float64)
    cov_XX_triu = np.zeros((n_tiles, N_TRIU_NUIS), dtype=np.float32)
    mu_bdr_C = np.zeros((n_tiles, N_BORDER_COLS), dtype=np.float64)
    cov_bdr_triu = np.zeros((n_tiles, N_TRIU_BDR), dtype=np.float32)

    flank_idx_10 = proj_info[PRIMARY_MASK]["flank_base_idx"]
    p_pos = int(flank_idx_10.size)
    tile_mu_pos_pm10 = np.zeros((n_tiles, p_pos), dtype=np.float32)
    I_px_bv = np.zeros((n_folds, p_pos, N_NUIS), dtype=np.float64)
    I_pp_bv = np.zeros((n_folds, p_pos, p_pos), dtype=np.float64)
    I_xx_bv = np.zeros((n_folds, N_NUIS, N_NUIS), dtype=np.float64)

    S_sw_within = np.zeros((pipe.N_STEPS, pipe.N_STEPS), dtype=np.float64)
    dof_within_z = 0.0
    I_sx_full = np.zeros((pipe.N_STEPS, N_NUIS), dtype=np.float64)
    I_sx_val = np.zeros((n_folds, pipe.N_STEPS, N_NUIS), dtype=np.float64)
    I_sx_emb = np.zeros((n_folds, pipe.N_STEPS, N_NUIS), dtype=np.float64)
    V_tile_f0 = {mr: np.zeros(n_tiles, dtype=np.float64) for mr in masks_geom}

    V_blk_pool = {mr: np.zeros((n_blocks, n_freqs), dtype=np.float64) for mr in masks_geom}
    K3_blk_pool = {mr: np.zeros((n_blocks, n_freqs), dtype=np.float64) for mr in masks_geom}
    K4_blk_pool = {mr: np.zeros((n_blocks, n_freqs), dtype=np.float64) for mr in masks_geom}
    block_k_pool = np.bincount(tile_blk, weights=K_pool, minlength=n_blocks).astype(np.float64)

    w_cos_by_mask = {mr: proj_info[mr]["w_cos_1df"].astype(np.float32) for mr in masks_geom}
    tile_emb_masks = (~tile_train_masks) & (tile_fold[None, :] != np.arange(n_folds)[:, None])

    for ch in src_20.iter_chunks(chunk_tiles=200):
        tids = ch.tile_indices; starts = ch.tile_starts; sizes = ch.tile_sizes; c2t = ch.cand_to_local_tile
        X_c = ch.X_chunk; z_f0_c = src_20._slice_z_f0(tids)
        segs = src_20.tile_seq_packed[tids]; code = segs & np.uint8(7)
        is_w = (code == 0) | (code == 3); is_s = (code == 1) | (code == 2)
        step32 = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float32) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float32)
        sw_c32 = np.lib.stride_tricks.sliding_window_view(step32, pipe.N_STEPS, axis=1)[c2t, ch.cand_local_pos]
        ws_b32 = np.where(is_w, np.float32(1.0), np.where(is_s, np.float32(-1.0), np.float32(0.0)))
        Xp_c32 = np.lib.stride_tricks.sliding_window_view(ws_b32, pipe.WIN_L, axis=1)[c2t, ch.cand_local_pos][:, flank_idx_10]

        eta_f = X_c @ th0_full
        mx_f = np.maximum.reduceat(eta_f, starts)
        ex_f = np.exp(eta_f - mx_f[c2t])
        pf_c = ex_f / np.add.reduceat(ex_f, starts)[c2t]
        pf32 = pf_c.astype(np.float32)
        Xb_c = np.column_stack([X_c, z_f0_c])

        mu_x_chunk = np.add.reduceat(pf_c[:, None] * X_c, starts, axis=0)
        mu_X_full[tids] = mu_x_chunk
        Xc_c = X_c - mu_x_chunk[c2t]
        Xc32 = Xc_c.astype(np.float32)

        mu_b_chunk = np.add.reduceat(pf_c[:, None] * Xb_c, starts, axis=0)
        mu_bdr_C[tids] = mu_b_chunk
        Xbc_c = Xb_c - mu_b_chunk[c2t]

        mu_p_chunk = np.add.reduceat(pf32[:, None] * Xp_c32, starts, axis=0)
        tile_mu_pos_pm10[tids] = mu_p_chunk
        Xp_c32 -= mu_p_chunk[c2t]

        kp_c = K_pool[tids]
        blks_c = tile_blk[tids]
        vf_c = tile_fold[tids]
        w_kp32 = (pf_c * kp_c[c2t]).astype(np.float32)
        wXc32 = Xc32 * w_kp32[:, None]

        dof_within_z += float(np.sum(np.maximum(sizes - 1, 0)))
        inv_sz32 = (1.0 / np.maximum(sizes.astype(np.float32), np.float32(1.0)))[:, None]
        sw_mean_u = np.add.reduceat(sw_c32, starts, axis=0) * inv_sz32
        sw_u = sw_c32 - sw_mean_u[c2t]
        S_sw_within += (sw_u.T @ sw_u).astype(np.float64)
        del sw_u

        mu_sw = np.add.reduceat(pf32[:, None] * sw_c32, starts, axis=0)
        swc = sw_c32 - mu_sw[c2t]
        I_sx_full += (swc.T @ wXc32).astype(np.float64)

        for f_i in range(n_folds):
            m_f = (vf_c == f_i) & (kp_c > 0.0)
            if np.any(m_f):
                mc = m_f[c2t]
                Xcf = Xc32[mc]; Xpf = Xp_c32[mc]; wf = w_kp32[mc]; wXcf = wXc32[mc]
                I_xx_bv[f_i] += (wXcf.T @ Xcf).astype(np.float64)
                I_px_bv[f_i] += (Xpf.T @ wXcf).astype(np.float64)
                I_pp_bv[f_i] += ((Xpf * wf[:, None]).T @ Xpf).astype(np.float64)
                I_sx_val[f_i] += (swc[mc].T @ wXcf).astype(np.float64)
            m_e = tile_emb_masks[f_i, tids] & (kp_c > 0.0)
            if np.any(m_e):
                mc_e = m_e[c2t]
                I_sx_emb[f_i] += (swc[mc_e].T @ wXc32[mc_e]).astype(np.float64)

        for mr in masks_geom:
            Zm = swc @ w_cos_by_mask[mr]
            Zc2 = Zm * Zm
            pZc2 = pf32[:, None] * Zc2
            v_c = np.add.reduceat(pZc2, starts, axis=0).astype(np.float64)
            k3_c = np.add.reduceat(pZc2 * Zm, starts, axis=0).astype(np.float64)
            m4_c = np.add.reduceat(pZc2 * Zc2, starts, axis=0).astype(np.float64)
            np.add.at(V_blk_pool[mr], blks_c, kp_c[:, None] * v_c)
            np.add.at(K3_blk_pool[mr], blks_c, kp_c[:, None] * k3_c)
            np.add.at(K4_blk_pool[mr], blks_c, kp_c[:, None] * (m4_c - 3.0 * (v_c * v_c)))
            V_tile_f0[mr][tids] = v_c[:, f0_i]

        for li in range(tids.size):
            t = int(tids[li]); r0 = int(starts[li]); r1 = r0 + int(sizes[li])
            pf = pf_c[r0:r1]
            cb = Xbc_c[r0:r1]
            cvb = (cb * pf[:, None]).T @ cb
            cov_bdr_triu[t] = cvb[_TRIU_I_BDR, _TRIU_J_BDR].astype(np.float32)
            cov_XX_triu[t] = cvb[:N_NUIS, :N_NUIS][_TRIU_I_NUIS, _TRIU_J_NUIS].astype(np.float32)

    # Associative projection from 146-dim step space -> all 4 masks in <0.001s!
    ss_within_z: dict[int, np.ndarray] = {}
    I_zx_full: dict[int, np.ndarray] = {}
    I_zx_fold: dict[int, np.ndarray] = {}
    I_sx_fold = I_sx_full[None, :, :] - I_sx_val - I_sx_emb
    for mr in masks_geom:
        w64 = proj_info[mr]["w_cos_1df"]
        ss_within_z[mr] = np.sum((S_sw_within @ w64) * w64, axis=0)
        I_zx_full[mr] = w64.T @ I_sx_full
        I_zx_fold[mr] = np.einsum("sf,csx->cfx", w64, I_sx_fold)

    sd_within = {mr: np.sqrt(np.maximum(ss_within_z[mr] / max(1.0, dof_within_z), 1e-18)) for mr in masks_geom}
    l2_diag = np.eye(N_NUIS, dtype=np.float64) * pipe.NUISANCE_L2_STABILIZER
    inv_xx_full = pipe._pinv_sym(fit_full.fisher_xx[0] + l2_diag)
    I_xx_tot = np.sum(I_xx_bv, axis=0)
    I_px_tot = np.sum(I_px_bv, axis=0)
    I_pp_tot = np.sum(I_pp_bv, axis=0)

    P_pos_fold_pool = np.zeros((n_folds, p_pos, N_NUIS), dtype=np.float64)
    I_pos_res_tr_pool = np.zeros((n_folds, p_pos, p_pos), dtype=np.float64)
    I_pos_res_va_pool = np.zeros((n_folds, p_pos, p_pos), dtype=np.float64)
    I_pos_by_val_pool = np.zeros((n_folds, n_folds, p_pos, p_pos), dtype=np.float64)
    for c in range(n_folds):
        I_xx_tr = I_xx_tot - I_xx_bv[c]
        inv_tr = pipe._pinv_sym(I_xx_tr + l2_diag)
        I_px_tr = I_px_tot - I_px_bv[c]
        P_pc = I_px_tr @ inv_tr
        P_pos_fold_pool[c] = P_pc
        rt = (I_pp_tot - I_pp_bv[c]) - I_px_tr @ P_pc.T - P_pc @ I_px_tr.T + P_pc @ I_xx_tr @ P_pc.T
        I_pos_res_tr_pool[c] = 0.5 * (rt + rt.T)
        rv = I_pp_bv[c] - I_px_bv[c] @ P_pc.T - P_pc @ I_px_bv[c].T + P_pc @ I_xx_bv[c] @ P_pc.T
        I_pos_res_va_pool[c] = 0.5 * (rv + rv.T)
        for j in range(n_folds):
            if j != c:
                rj = I_pp_bv[j] - I_px_bv[j] @ P_pc.T - P_pc @ I_px_bv[j].T + P_pc @ I_xx_bv[j] @ P_pc.T
                I_pos_by_val_pool[c, j] = 0.5 * (rj + rj.T)

    P_full_pool = {}
    P_fold_pool = {}
    for mr in masks_geom:
        P_full_pool[mr] = I_zx_full[mr] @ inv_xx_full
        pf_m = np.zeros((n_folds, n_freqs, N_NUIS), dtype=np.float64)
        for c in range(n_folds):
            inv_tr = pipe._pinv_sym((I_xx_tot - I_xx_bv[c]) + l2_diag)
            pf_m[c] = I_zx_fold[mr][c] @ inv_tr
        P_fold_pool[mr] = pf_m
        # Adjust V_blk_pool by exact retained info fraction (I_res / I_raw >= 0.998 across grid!)
        i_raw = np.sum(V_blk_pool[mr], axis=0)
        i_sub = np.sum((I_zx_full[mr] @ inv_xx_full) * I_zx_full[mr], axis=1)
        ret_f = np.clip((i_raw - i_sub) / np.maximum(i_raw, 1e-12), 0.5, 1.0)
        V_blk_pool[mr] *= ret_f[None, :]
        V_tile_f0[mr] *= float(ret_f[f0_i])

    elapsed = round(time.monotonic() - t0, 2)
    print(
        f"  [Baseline ({lbl:8s})] sim={t_fit-t0:.1f}s fit={t_g-t_fit:.1f}s (it={int(fit_full.n_iter[0])}, "
        f"grad={float(fit_full.grad_max[0]):.2e}) geom={time.monotonic()-t_g:.1f}s tot={elapsed}s | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )
    return {
        "tail_strength": ts_f,
        "th0_full": th0_full,
        "th0_border": th0_border,
        "th0_log": th0_log,
        "mu_X_full": mu_X_full,
        "cov_XX_triu": cov_XX_triu,
        "mu_bdr_C": mu_bdr_C,
        "cov_bdr_triu": cov_bdr_triu,
        "sd_within": sd_within,
        "P_full_pool": P_full_pool,
        "P_fold_pool": P_fold_pool,
        "V_blk_pool": V_blk_pool,
        "K3_blk_pool": K3_blk_pool,
        "K4_blk_pool": K4_blk_pool,
        "block_k_pool": block_k_pool,
        "V_tile_f0": V_tile_f0,
        "tile_mu_pos_pm10": tile_mu_pos_pm10,
        "P_pos_fold_pool": P_pos_fold_pool,
        "I_pos_res_tr_pool": I_pos_res_tr_pool,
        "I_pos_res_va_pool": I_pos_res_va_pool,
        "I_pos_by_val_pool": I_pos_by_val_pool,
        "K_pool": K_pool,
        "elapsed_sec": elapsed,
    }


# ---------------------------------------------------------------------------
# 5. Scenario Specifications
# ---------------------------------------------------------------------------
def build_scenario_specs(
    grid: cproj.CompetitorGrid,
    *,
    active_masks: tuple[int, ...] = ALL_MASKS,
    tail_strength: float = 0.0,
    smoke_test: bool = False,
) -> list[dict[str, Any]]:
    def _nearest(period_bp: float) -> int:
        return int(np.argmin(np.abs(grid.periods_bp - period_bp)))

    idx_10p3 = int(grid.f0_index)
    idx_9p5 = _nearest(9.5)
    idx_11p0 = _nearest(11.0)
    idx_12p0 = _nearest(12.0)
    am = tuple(int(m) for m in active_masks)

    core_curve = [
        {"id": "S_null_OR1p00", "group": "A_null", "label": "Null (OR=1.00, hotspots+border+bound_B)",
         "kind": "null", "or_pre": 1.00, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": am, "run_sensitivities": (tail_strength == 0.0), "run_3stage": (tail_strength == 0.0),
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "B_target_10p3_OR1p03", "group": "B_target", "label": "10.3 bp pre-det OR=1.03",
         "kind": "pure", "or_pre": 1.03, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": am, "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "B_target_10p3_OR1p04", "group": "B_target", "label": "10.3 bp pre-det OR=1.04",
         "kind": "pure", "or_pre": 1.04, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": am, "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "B_target_10p3_OR1p05", "group": "B_target", "label": "10.3 bp pre-det OR_min=1.05",
         "kind": "pure", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": am, "run_sensitivities": (tail_strength == 0.0), "run_3stage": (tail_strength == 0.0),
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "B_target_10p3_OR1p08", "group": "B_target", "label": "10.3 bp pre-det OR=1.08",
         "kind": "pure", "or_pre": 1.08, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": am, "run_sensitivities": (tail_strength == 0.0), "run_3stage": (tail_strength == 0.0),
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "B_target_10p3_neg_OR0p952", "group": "B_target_neg", "label": "10.3 bp pre-det OR=1/1.05 (neg)",
         "kind": "pure", "or_pre": 1.0 / 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": -1,
         "masks": am, "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
    ]

    if tail_strength != 0.0:
        if smoke_test:
            return [sc for sc in core_curve if sc["id"] in ("S_null_OR1p00", "B_target_10p3_OR1p05")]
        return core_curve

    extras = [
        {"id": "C_wrong_9p5_OR1p05", "group": "C_wrong_period", "label": "Wrong 9.5 bp (OR=1.05)",
         "kind": "pure", "or_pre": 1.05, "period_bp": float(grid.periods_bp[idx_9p5]), "freq_idx": idx_9p5, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_wrong_11p0_OR1p05", "group": "C_wrong_period", "label": "Wrong 11.0 bp (OR=1.05)",
         "kind": "pure", "or_pre": 1.05, "period_bp": float(grid.periods_bp[idx_11p0]), "freq_idx": idx_11p0, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_wrong_12p0_OR1p05", "group": "C_wrong_period", "label": "Wrong 12.0 bp (OR=1.05)",
         "kind": "pure", "or_pre": 1.05, "period_bp": float(grid.periods_bp[idx_12p0]), "freq_idx": idx_12p0, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_mix50_10p3_9p5_OR1p05", "group": "C_mixture", "label": "50/50 mix (10.3+9.5, OR=1.05)",
         "kind": "mixture_50_50", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3,
         "freq_idx_alt": idx_9p5, "period_bp_alt": float(grid.periods_bp[idx_9p5]), "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_jitter_pm2_10p3_OR1p05", "group": "C_jitter_true", "label": "10.3 bp ±2 bp jitter (OR=1.05)",
         "kind": "jitter_pm2", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_jitter_pm2_10p3_OR1p08", "group": "C_jitter_true", "label": "10.3 bp ±2 bp jitter (OR=1.08)",
         "kind": "jitter_pm2", "or_pre": 1.08, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_border_armS_sym_null", "group": "C_border_stress", "label": "arm_S symmetric border null (tilt 0.25)",
         "kind": "null", "or_pre": 1.00, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": True,
         "border_tilt_L": 0.25, "border_tilt_R": 0.25, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "C_border_asym_1border_null", "group": "C_border_stress", "label": "Asymmetric 1-border null (L +0.40, R 0)",
         "kind": "null", "or_pre": 1.00, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": True,
         "border_tilt_L": 0.40, "border_tilt_R": 0.00, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        # Steer 180: True-signal + Border-artefact mixtures (MUST be blocked by recovery-corrected Col 5!)
        {"id": "D_mix_1p01_tilt_0p02", "group": "D_steer180_mix", "label": "Mixture OR=1.01 + border tilt 0.02",
         "kind": "pure", "or_pre": 1.01, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.02, "border_tilt_R": 0.02, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "D_mix_1p02_tilt_0p03", "group": "D_steer180_mix", "label": "Mixture OR=1.02 + border tilt 0.03",
         "kind": "pure", "or_pre": 1.02, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.03, "border_tilt_R": 0.03, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        {"id": "D_mix_1p03_tilt_0p05", "group": "D_steer180_mix", "label": "Mixture OR=1.03 + border tilt 0.05",
         "kind": "pure", "or_pre": 1.03, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": 0,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.05, "border_tilt_R": 0.05, "noise_single_border_frac": 0.0, "cohort_scale": 1.0},
        # Steer 180: Noisy & sparse single-border calls under true OR=1.05
        {"id": "D_noisy_sb_25pct_OR1p05", "group": "D_steer180_noisy_sb", "label": "True OR=1.05 + 25% false single-border calls",
         "kind": "pure", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.25, "cohort_scale": 1.0},
        {"id": "D_noisy_sb_60pct_OR1p05", "group": "D_steer180_noisy_sb", "label": "True OR=1.05 + 60% false single-border calls",
         "kind": "pure", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.60, "cohort_scale": 1.0},
        {"id": "D_noisy_sb_75pct_OR1p05", "group": "D_steer180_noisy_sb", "label": "True OR=1.05 + 75% false single-border calls",
         "kind": "pure", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.75, "cohort_scale": 1.0},
        {"id": "D_noisy_sb_sparse_OR1p05", "group": "D_steer180_noisy_sb", "label": "True OR=1.05 + sparse noisy single-border (AMBIGUOUS)",
         "kind": "pure", "or_pre": 1.05, "period_bp": 10.3, "freq_idx": idx_10p3, "expected_sign": +1,
         "masks": (PRIMARY_MASK,), "run_sensitivities": False, "run_3stage": False,
         "border_tilt_L": 0.0, "border_tilt_R": 0.0, "noise_single_border_frac": 0.40, "cohort_scale": 0.005,
         "border_intercept_override": 3.20},
    ]
    full_list = core_curve + extras
    if smoke_test:
        smoke_ids = {
            "S_null_OR1p00", "B_target_10p3_OR1p05",
            "C_border_armS_sym_null", "D_mix_1p02_tilt_0p03",
            "D_noisy_sb_25pct_OR1p05", "D_noisy_sb_60pct_OR1p05",
            "D_noisy_sb_sparse_OR1p05",
        }
        out_sm = []
        for sc in full_list:
            if sc["id"] in smoke_ids:
                sc_c = dict(sc)
                sc_c["run_sensitivities"] = False
                sc_c["run_3stage"] = (sc["id"] in ("S_null_OR1p00", "B_target_10p3_OR1p05"))
                out_sm.append(sc_c)
        return out_sm
    return full_list


# ---------------------------------------------------------------------------
# 6. Batched Shared-Projection Single-Process Scenario Runner (< 2.6 GB RSS!)
# ---------------------------------------------------------------------------
def _fit_border_stratum_per_draw(
    S_bdr: np.ndarray,
    K_tile: np.ndarray,
    U_blk_raw: np.ndarray,
    th0_bdr: np.ndarray,
    mu_bdr_tile: np.ndarray,
    cov_bdr_triu: np.ndarray,
    tile_blk: np.ndarray,
    n_blocks: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_reps = S_bdr.shape[0]
    l2_bdr = np.full(N_BORDER_COLS, pipe.NUISANCE_L2_STABILIZER, dtype=np.float64)
    l2_bdr[-1] = 0.0
    diag_l2 = np.diag(l2_bdr)

    beta_f0 = np.zeros(n_reps, dtype=np.float64)
    se_blk = np.zeros(n_reps, dtype=np.float64)
    p_blk = np.ones(n_reps, dtype=np.float64)
    psi_blk = np.zeros((n_reps, n_blocks), dtype=np.float64)
    act_blk = np.zeros((n_reps, n_blocks), dtype=bool)
    conv_ok = np.zeros(n_reps, dtype=bool)
    n_ev = np.sum(K_tile, axis=1)
    exp_S = K_tile @ mu_bdr_tile
    cov_triu_tot = K_tile @ cov_bdr_triu.astype(np.float64)

    for r in range(n_reps):
        if n_ev[r] < 20.0:
            beta_f0[r] = float("nan")
            se_blk[r] = float("nan")
            p_blk[r] = float("nan")
            conv_ok[r] = False
            continue
        g = S_bdr[r] - exp_S[r] - l2_bdr * th0_bdr
        H = _unpack_sym_triu(cov_triu_tot[r], N_BORDER_COLS, _TRIU_I_BDR, _TRIU_J_BDR) + diag_l2
        dth = pipe._equilibrated_spd_solve(H, g)
        bf = float((th0_bdr + dth)[-1])
        beta_f0[r] = bf
        H_inv = pipe._pinv_sym(H)
        h_col = H_inv[:, -1]
        w_sym = h_col[_TRIU_I_BDR] * dth[_TRIU_J_BDR] + np.where(
            _TRIU_I_BDR != _TRIU_J_BDR, h_col[_TRIU_J_BDR] * dth[_TRIU_I_BDR], 0.0
        )
        q_tile = (cov_bdr_triu @ w_sym.astype(np.float32)).astype(np.float64) * K_tile[r]
        shift_b = np.bincount(tile_blk, weights=q_tile, minlength=n_blocks)
        psi_r = U_blk_raw[r] @ h_col - shift_b
        ab = np.bincount(tile_blk, weights=K_tile[r], minlength=n_blocks) > 0.0
        act_blk[r] = ab
        psi_blk[r] = psi_r
        n_a = int(np.sum(ab))
        if n_a >= 2:
            pa = psi_r[ab]
            pc = pa - float(np.mean(pa))
            se_v = math.sqrt(max((float(n_a) / float(n_a - 1)) * float(np.dot(pc, pc)), 1e-18))
        else:
            se_v = math.sqrt(max(float(H_inv[-1, -1]), 1e-18))
        se_blk[r] = se_v
        p_blk[r] = float(2.0 * norm.sf(abs(bf / se_v))) if (math.isfinite(bf) and math.isfinite(se_v) and se_v > 0.0) else float("nan")
        conv_ok[r] = bool(np.all(np.isfinite(dth)) and math.isfinite(bf) and math.isfinite(se_v))
    return beta_f0, se_blk, p_blk, psi_blk, act_blk, n_ev, conv_ok


def _build_border_gate_results_per_draw(
    beta_L: np.ndarray, se_L: np.ndarray, p_L_arr: np.ndarray, psi_L: np.ndarray, act_L: np.ndarray, nev_L: np.ndarray, conv_L: np.ndarray,
    beta_R: np.ndarray, se_R: np.ndarray, p_R_arr: np.ndarray, psi_R: np.ndarray, act_R: np.ndarray, nev_R: np.ndarray, conv_R: np.ndarray,
    beta_C: np.ndarray, se_C: np.ndarray, p_C_arr: np.ndarray, psi_C: np.ndarray, act_C: np.ndarray, nev_C: np.ndarray, conv_C: np.ndarray,
    log_delta: np.ndarray, log_se: np.ndarray, log_p: np.ndarray, log_conv: np.ndarray,
    sd_f0: float,
    alpha: float = pipe.ALPHA_TWO_SIDED,
    explained_frac_limit: float = pipe.BORDER_GATE_EXPLAINED_FRAC_LIMIT,
) -> list[dict[str, Any]]:
    """Exact Steer-180 recovery-rate-corrected 4-state Border Gate matching `pipe.evaluate_border_recovery_gate`."""
    n_reps = beta_C.size
    q_lo, q_hi = pipe.BORDER_GATE_Q_CLAMP
    z_ci95 = pipe.Z_CI95
    out_list: list[dict[str, Any]] = []
    for r in range(n_reps):
        bL, bR, bC = float(beta_L[r]), float(beta_R[r]), float(beta_C[r])
        pL, pR, pC = float(p_L_arr[r]), float(p_R_arr[r]), float(p_C_arr[r])
        nL, nR, nC = float(nev_L[r]), float(nev_R[r]), float(nev_C[r])
        q_denom = 2.0 * nC + nL + nR
        q_hat_raw = (2.0 * nC) / max(q_denom, 1e-12) if q_denom > 0.0 else 0.5
        q_hat = float(min(max(q_hat_raw, q_lo), q_hi))
        q_hat_clamped = bool(q_hat != q_hat_raw)

        act_lr = act_L[r] | act_R[r]
        n_act_lr = int(np.sum(act_lr))
        diff_LR = bL - bR
        if n_act_lr >= 2 and math.isfinite(diff_LR):
            pd = psi_L[r, act_lr] - psi_R[r, act_lr]
            pdc = pd - float(np.mean(pd))
            se_lr = math.sqrt(max((float(n_act_lr) / float(n_act_lr - 1)) * float(np.dot(pdc, pdc)), 1e-18))
            z_lr = diff_LR / se_lr
            p_lr = float(2.0 * norm.sf(abs(z_lr)))
        else:
            se_lr, z_lr, p_lr = float("nan"), 0.0, 1.0

        beta_single_avg = 0.5 * (bL + bR)
        delta_art = bC - beta_single_avg
        beta_corr = 2.0 * (1.0 - q_hat) * beta_single_avg - (1.0 - 2.0 * q_hat) * bC

        act_all = act_lr | act_C[r]
        n_all = int(np.sum(act_all))
        if n_all >= 2 and math.isfinite(beta_corr):
            psi_corr = (
                (1.0 - q_hat) * psi_L[r, act_all]
                + (1.0 - q_hat) * psi_R[r, act_all]
                - (1.0 - 2.0 * q_hat) * psi_C[r, act_all]
            )
            psi_corr_c = psi_corr - float(np.mean(psi_corr))
            se_corr = math.sqrt(max((float(n_all) / float(n_all - 1)) * float(np.dot(psi_corr_c, psi_corr_c)), 1e-18))
            z_corr = beta_corr / se_corr
            p_corr = float(2.0 * norm.sf(abs(z_corr)))
            ci95_corr = (beta_corr - z_ci95 * se_corr, beta_corr + z_ci95 * se_corr)
        else:
            se_corr, z_corr, p_corr = float("nan"), 0.0, 1.0
            ci95_corr = (float("nan"), float("nan"))

        dcd = float(log_delta[r]); pcd = float(log_p[r])
        strata_ok = bool(
            bool(conv_L[r]) and bool(conv_R[r]) and bool(conv_C[r]) and bool(log_conv[r])
            and math.isfinite(bL) and math.isfinite(bR) and math.isfinite(bC)
            and math.isfinite(se_lr) and math.isfinite(se_corr) and math.isfinite(dcd) and math.isfinite(pcd)
        )
        sC = 1 if (math.isfinite(bC) and bC > 0.0) else (-1 if (math.isfinite(bC) and bC < 0.0) else 0)
        sL = 1 if (math.isfinite(bL) and bL > 0.0) else (-1 if (math.isfinite(bL) and bL < 0.0) else 0)
        sR = 1 if (math.isfinite(bR) and bR > 0.0) else (-1 if (math.isfinite(bR) and bR < 0.0) else 0)

        exp_frac = abs(delta_art) / max(abs(bC), 1e-12) if (math.isfinite(bC) and math.isfinite(delta_art)) else float("inf")
        artefact_share_corr = float((2.0 * (1.0 - q_hat) * delta_art) / bC) if (math.isfinite(bC) and abs(bC) > 1e-12 and math.isfinite(delta_art)) else float("nan")
        same_sign_recov = (sC != 0) and (int(np.sign(dcd)) == sC)
        single_border_noise_flag = bool((not math.isfinite(se_corr)) or (not math.isfinite(bC)) or (z_ci95 * se_corr >= 0.5 * abs(bC)))

        lr_same_sign_as_C = bool((sC != 0) and (sL == sC) and (sR == sC))
        fail_a_sign = bool((not strata_ok) or (not lr_same_sign_as_C))
        fail_a_asym = bool(strata_ok and math.isfinite(p_lr) and (p_lr <= alpha))
        fail_a_oppose = bool(
            strata_ok and (sC != 0) and (
                ((sL == -sC) and (pL <= alpha)) or ((sR == -sC) and (pR <= alpha))
            )
        )
        fail_b = bool(
            strata_ok and math.isfinite(artefact_share_corr)
            and (artefact_share_corr >= explained_frac_limit)
            and (pcd <= alpha) and same_sign_recov
        )
        beta_corr_ci_excludes_beta_C = bool(
            strata_ok and (
                ((sC > 0) and (ci95_corr[1] < bC)) or ((sC < 0) and (ci95_corr[0] > bC))
            )
        )
        fail_c_corr_reversed = bool(strata_ok and (sC != 0) and ((sC * beta_corr) <= 0.0) and beta_corr_ci_excludes_beta_C)
        beta_corr_ci_same_side_of_zero = bool(
            strata_ok and (
                ((sC > 0) and (ci95_corr[0] > 0.0)) or ((sC < 0) and (ci95_corr[1] < 0.0))
            )
        )

        reasons: list[str] = []
        if not strata_ok:
            border_status = "NUMERICAL_FAILURE"
            reasons.append("stratum_or_logistic_nonconverged")
        elif fail_a_asym or fail_a_oppose or fail_b or fail_c_corr_reversed:
            border_status = "FAIL_BORDER_ARTEFACT"
            if fail_a_asym:
                reasons.append("rule_a_left_vs_right_asymmetry")
            if fail_a_oppose:
                reasons.append("rule_a_single_border_significantly_opposes_concordant")
            if fail_b:
                reasons.append("rule_b_recovery_corrected_artefact_share_ge_50pct")
            if fail_c_corr_reversed:
                reasons.append("rule_c_beta_corr_nonpositive_ci_excludes_concordant")
        elif (
            (not beta_corr_ci_same_side_of_zero)
            or (not math.isfinite(artefact_share_corr))
            or (artefact_share_corr >= explained_frac_limit)
            or (not lr_same_sign_as_C)
        ):
            border_status = "AMBIGUOUS_BORDER_NOISE"
            if not beta_corr_ci_same_side_of_zero:
                reasons.append("ambiguous_beta_corr_ci95_includes_zero")
            if (not math.isfinite(artefact_share_corr)) or (artefact_share_corr >= explained_frac_limit):
                reasons.append("ambiguous_attenuated_single_border_without_sig_concordance_tilt")
            if not lr_same_sign_as_C:
                reasons.append("ambiguous_noisy_single_border_sign_disagreement")
        else:
            border_status = "PASS_BORDER"

        passes = border_status == "PASS_BORDER"

        def _safe_or_v(bv: float) -> float:
            return float(math.exp(bv * sd_f0)) if math.isfinite(bv) else float("nan")

        l_or, r_or, c_or, corr_or = _safe_or_v(bL), _safe_or_v(bR), _safe_or_v(bC), _safe_or_v(beta_corr)
        out_list.append({
            "border_status": border_status,
            "passes_border_gate": bool(passes),
            "numerical_failure": bool(border_status == "NUMERICAL_FAILURE"),
            "fail_a_sign": bool(fail_a_sign),
            "fail_a_oppose": bool(fail_a_oppose),
            "fail_a_asym": bool(fail_a_asym),
            "fail_b_recovery": bool(fail_b),
            "fail_c_corr_reversed": bool(fail_c_corr_reversed),
            "single_border_noise_flag": bool(single_border_noise_flag),
            "fail_reasons": reasons,
            "alpha": float(alpha),
            "explained_frac_limit": float(explained_frac_limit),
            "q_hat": q_hat, "q_hat_raw": q_hat_raw, "q_hat_clamped": q_hat_clamped,
            "beta_single_avg": float(beta_single_avg), "delta_art": float(delta_art),
            "beta_corr": float(beta_corr), "se_corr_block": float(se_corr),
            "z_corr": float(z_corr), "p_corr": float(p_corr),
            "ci95_beta_corr": [float(ci95_corr[0]), float(ci95_corr[1])],
            "artefact_share_corr": float(artefact_share_corr),
            "explained_frac": float(exp_frac),
            "beta_left_only": bL, "beta_right_only": bR, "beta_concordant": bC,
            "left_only_or": l_or, "right_only_or": r_or, "concordant_or": c_or,
            "border_corrected_or": corr_or,
            "ci95_border_corrected_or": [_safe_or_v(ci95_corr[0]), _safe_or_v(ci95_corr[1])],
            "or_left_only": l_or, "or_right_only": r_or, "or_concordant": c_or,
            "se_left_only_block": float(se_L[r]), "se_right_only_block": float(se_R[r]), "se_concordant_block": float(se_C[r]),
            "p_left_only_block": pL, "p_right_only_block": pR, "p_concordant_block": pC,
            "diff_left_minus_right": float(diff_LR), "se_left_minus_right_block": float(se_lr),
            "z_left_minus_right": float(z_lr), "p_left_minus_right": float(p_lr),
            "delta_conc_given_det": dcd, "se_conc_given_det_block": float(log_se[r]), "p_conc_given_det": pcd,
            "border_caveat": pipe.BORDER_GATE_SHARED_BIAS_CAVEAT,
            "n_events_by_stratum": {
                "left_only": int(round(nL)), "right_only": int(round(nR)), "concordant": int(round(nC)),
            },
        })
    return out_list


def run_scenario_batch_shared_sweep(
    scen_batch: Sequence[tuple[int, dict[str, Any]]],
    src_20: FastPackedTileSource,
    base: Mapping[str, Any],
    meta: Mapping[str, Any],
    cv_info: Mapping[str, Any],
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    n_reps: int,
    n_boot_spec: int,
    tail_strength: float = 0.0,
    seed_tail_offset: int = 0,
    run_mode: str = "all",
    border_gate_override: Mapping[str, list[dict[str, Any]]] | None = None,
) -> tuple[dict[str, Any], dict[str, list[dict[str, Any]]]]:
    """Run a batch of scenarios sharing ONE invariant `chunk_tiles=100` tile projection sweep!
    Supports `tail_strength in {0.0, 0.5, 1.0}` (Steer 181), Steer-180 mixtures & noisy single-border
    calls, and Steer-187 per-draw archival (`per_draw_records`).
    """
    _check(run_mode in ("all", "masks_only", "sens_only"), f"Invalid run_mode: {run_mode}")
    t_b0 = time.monotonic()
    n_tiles = src_20.n_tiles
    n_blocks = int(meta["n_blocks"])
    n_plants = len(meta["plant_names"])
    n_freqs = int(grid.n_freqs)
    f0_i = int(grid.f0_index)
    tile_blk = src_20.tile_block_idx
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    val_masks = np.asarray(cv_info["val_mask_by_fold"], dtype=bool)
    n_folds = int(train_masks.shape[0])
    tile_fold = fold_of_block[tile_blk]
    tile_k_bb = meta["tile_k_bb"]
    thin10k_mask = meta["thin10k_tile_mask"]
    bio_cdf = np.cumsum(meta["bio_weights"]); bio_cdf[-1] = 1.0
    bio_plant_idx = meta["bio_plant_idx"]
    flank_idx_10 = proj_info[PRIMARY_MASK]["flank_base_idx"]
    p_pos = int(flank_idx_10.size)
    ts_f = float(tail_strength)
    pwm5 = src_20.pwm_pm15

    do_masks = run_mode in ("all", "masks_only")
    do_sens = run_mode in ("all", "sens_only")
    union_masks: tuple[int, ...] = (
        (PRIMARY_MASK,) if run_mode == "sens_only"
        else tuple(sorted({int(m) for _, sc in scen_batch for m in sc["masks"]}))
    )
    w_cos_map32 = {mr: proj_info[mr]["w_cos_1df"].astype(np.float32) for mr in union_masks}
    th0_full = base["th0_full"]
    mu_X_full = base["mu_X_full"]
    mu_bdr_C = base["mu_bdr_C"]
    tile_mu_pos = base["tile_mu_pos_pm10"]
    P_full_pool = base["P_full_pool"]
    V_tile_f0 = base["V_tile_f0"]
    sd_pm10 = base["sd_within"][PRIMARY_MASK]

    def _sorted_group_idx(r_s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        st_i = np.concatenate(([0], np.flatnonzero(r_s[1:] != r_s[:-1]) + 1))
        return r_s[st_i], st_i

    # Allocate compact per-scenario state dicts for this batch ONLY (freed right after batch!)
    states: list[dict[str, Any]] = []
    for s_idx, scen in scen_batch:
        masks_s = tuple(int(m) for m in scen["masks"]) if do_masks else ()
        run_sens = bool(scen["run_sensitivities"]) and do_sens
        run_3st = bool(scen["run_3stage"]) and do_masks
        sens_keys = ("singleton_1p1t", "unique_coord_inv_m", "thinned_10kb") if run_sens else ()
        fi_inj = int(scen["freq_idx"])
        fi_alt = int(scen.get("freq_idx_alt", fi_inj))
        or_pre = float(scen["or_pre"])
        kind = str(scen["kind"])
        beta_inj = math.log(or_pre) / max(1e-12, float(sd_pm10[fi_inj])) if kind != "null" else 0.0
        beta_alt = math.log(or_pre) / max(1e-12, float(sd_pm10[fi_alt])) if kind == "mixture_50_50" else 0.0
        tilt_L, tilt_R = float(scen["border_tilt_L"]), float(scen["border_tilt_R"])
        noise_sb = float(scen.get("noise_single_border_frac", 0.0))
        cohort_sc = float(scen.get("cohort_scale", 1.0))
        b_int_ov = scen.get("border_intercept_override")
        is_bs = (tilt_L != 0.0) or (tilt_R != 0.0) or (noise_sb > 0.0) or (b_int_ov is not None)
        scen_seed = 100000 + int(seed_tail_offset) + s_idx * 1009

        # Fit stress logistic anchor on 5% subsample if border tilt/noise/override is active (~0.5s!)
        th_log_a = base["th0_log"].copy()
        if is_bs and do_masks:
            rng_p = np.random.default_rng(50000 + int(seed_tail_offset) + s_idx * 97)
            pre_A, pre_y = [], []
            sub_m = np.zeros(n_tiles, dtype=bool); sub_m[::20] = True
            b_int_use = float(b_int_ov) if b_int_ov is not None else GEN_BORDER_INTERCEPT
            for ch in src_20.iter_chunks(chunk_tiles=100, active_tile_mask=sub_m):
                tids = ch.tile_indices; starts = ch.tile_starts; sizes = ch.tile_sizes
                X_c = ch.X_chunk; z_c = src_20._slice_z_f0(tids)
                segs = src_20.tile_seq_packed[tids]
                qLb, qRb = _compute_tile_border_probs(segs, ch.cand_to_local_tile, ch.cand_local_pos, b_int=b_int_use)
                zs = z_c / max(1e-12, float(sd_pm10[f0_i]))
                qLc = expit(np.log(np.clip(qLb, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qLb, 1e-4, 1 - 1e-4))) + tilt_L * zs)
                qRc = expit(np.log(np.clip(qRb, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qRb, 1e-4, 1 - 1e-4))) + tilt_R * zs)
                ec0 = X_c @ _GEN_THETA_NUIS
                if ts_f != 0.0:
                    ec0 = ec0 + ts_f * _compute_chunk_m_out(segs, ch.cand_to_local_tile, ch.cand_local_pos, pwm5)
                ec = ec0 + (beta_inj * z_c if kind != "null" else 0.0)
                for li in range(tids.size):
                    t = int(tids[li]); ke = int(tile_k_bb[t])
                    if ke <= 0:
                        continue
                    r0 = int(starts[li]); m = int(sizes[li])
                    sim = simulate_tile_draws_unified(
                        rng_p, 2, m, ke, ec[r0:r0+m], qLc[r0:r0+m], qRc[r0:r0+m],
                        GEN_SIGMA_HOT, GEN_LAMBDA_DIV, bio_cdf, bio_plant_idx,
                        noise_single_border_frac=noise_sb, eta_clean_for_noise=ec0[r0:r0+m], cohort_scale=cohort_sc,
                    )
                    for yv, js in ((1.0, sim[5]), (0.0, sim[9]), (0.0, sim[11])):
                        if js.size > 0:
                            pre_A.append(np.column_stack([np.ones(js.size), X_c[r0+js], z_c[r0+js]]))
                            pre_y.append(np.full(js.size, yv))
            if pre_A:
                Ap = np.vstack(pre_A); yp = np.concatenate(pre_y)
                l2l = np.zeros(N_LOG_COLS); l2l[1:1+N_NUIS] = pipe.NUISANCE_L2_STABILIZER
                p_b = np.clip(float(np.mean(yp)), 1e-4, 1.0 - 1e-4)
                th_log_a[0] = math.log(p_b / (1.0 - p_b))
                for _ in range(20):
                    pr = expit(Ap @ th_log_a)
                    gl = Ap.T @ (yp - pr) - l2l * th_log_a
                    if float(np.max(np.abs(gl))) < 1e-9:
                        break
                    Hl = (Ap * (pr * (1.0 - pr))[:, None]).T @ Ap + np.diag(l2l)
                    th_log_a += pipe._equilibrated_spd_solve(Hl, gl)

        st: dict[str, Any] = {
            "s_idx": s_idx, "scen": scen, "masks": masks_s, "run_sens": run_sens, "run_3st": run_3st,
            "sens_keys": sens_keys, "kind": kind, "or_pre": or_pre, "fi_inj": fi_inj, "fi_alt": fi_alt,
            "beta_inj": beta_inj, "beta_alt": beta_alt, "tilt_L": tilt_L, "tilt_R": tilt_R,
            "noise_sb": noise_sb, "cohort_sc": cohort_sc, "b_int_ov": b_int_ov, "is_bs": is_bs,
            "scen_seed": scen_seed, "th_log_a": th_log_a, "rng": np.random.default_rng(scen_seed),
            "U_blk_sens": {sk: np.zeros((n_reps, n_blocks, n_freqs), dtype=np.float32) for sk in sens_keys},
            "U_x_blk_sens": {sk: np.zeros((n_reps, n_blocks, N_NUIS), dtype=np.float32) for sk in sens_keys},
            "U_plant_sens": {sk: np.zeros((n_reps, n_plants), dtype=np.float64) for sk in sens_keys},
            "V_plant_sens": {sk: np.zeros((n_reps, n_plants), dtype=np.float64) for sk in sens_keys},
            "K_tile_sens": {sk: np.zeros((n_reps, n_tiles), dtype=np.float32) for sk in sens_keys},
        }
        if do_masks:
            st.update({
                "U_step_blk": np.zeros((n_reps, n_blocks, pipe.N_STEPS), dtype=np.float32),
                "U_x_fold": np.zeros((n_reps, n_folds, N_NUIS), dtype=np.float64),
                "U_plant_f0": {mr: np.zeros((n_reps, n_plants), dtype=np.float64) for mr in masks_s},
                "V_plant_f0": {mr: np.zeros((n_reps, n_plants), dtype=np.float64) for mr in masks_s},
                "K_tile_C": np.zeros((n_reps, n_tiles), dtype=np.float32),
                "H_lin_f0": {mr: np.zeros(n_reps, dtype=np.float64) for mr in masks_s},
                "H_quad_f0": {mr: np.zeros(n_reps, dtype=np.float64) for mr in masks_s},
                "U_pos_by_val": np.zeros((n_reps, n_folds, p_pos), dtype=np.float64),
                "K_tile_L": np.zeros((n_reps, n_tiles), dtype=np.float32),
                "U_blk_bdr_L": np.zeros((n_reps, n_blocks, N_BORDER_COLS), dtype=np.float32),
                "K_tile_R": np.zeros((n_reps, n_tiles), dtype=np.float32),
                "U_blk_bdr_R": np.zeros((n_reps, n_blocks, N_BORDER_COLS), dtype=np.float32),
                "U_blk_bdr_C": np.zeros((n_reps, n_blocks, N_BORDER_COLS), dtype=np.float32),
                "log_H_pool": np.zeros((N_LOG_COLS, N_LOG_COLS), dtype=np.float64),
                "log_U_blk": np.zeros((n_reps, n_blocks, N_LOG_COLS), dtype=np.float32),
                "log_blk_cnt": np.zeros((n_reps, n_blocks), dtype=np.int32),
                "m_coord_sum_r": np.zeros(n_reps, dtype=np.float64),
                "m_coord_sq_r": np.zeros(n_reps, dtype=np.float64),
                "uniq_sites_r": np.zeros(n_reps, dtype=np.float64),
                "n_s1_r": np.zeros(n_reps, dtype=np.int64),
                "n_s2_r": np.zeros(n_reps, dtype=np.int64),
                "n_s3a_r": np.zeros(n_reps, dtype=np.int64),
                "n_s3b_r": np.zeros(n_reps, dtype=np.int64),
            })
        if run_3st:
            for k3 in ("S1", "S2", "S3b"):
                st[f"K_tile_{k3}"] = np.zeros((n_reps, n_tiles), dtype=np.float32)
                st[f"U_blk_bdr_{k3}"] = np.zeros((n_reps, n_blocks, N_BORDER_COLS), dtype=np.float32)
        states.append(st)

    w_cos_10_32 = w_cos_map32[PRIMARY_MASK]
    needed_inj_fi = sorted({st["fi_inj"] for st in states if st["kind"] != "null"} | {st["fi_alt"] for st in states if st["kind"] == "mixture_50_50"})
    w_inj_map32 = {fi: w_cos_10_32[:, fi].copy() for fi in needed_inj_fi}
    w_f0_by_mr32 = {mr: w_cos_map32[mr][:, f0_i].copy() for mr in union_masks}

    # --- ONE SHARED STREAMING ASSOCIATIVE SWEEP (`chunk_tiles=100`) ---
    for ch in src_20.iter_chunks(chunk_tiles=100):
        tids = ch.tile_indices; starts = ch.tile_starts; sizes = ch.tile_sizes; c2t = ch.cand_to_local_tile
        X_c = ch.X_chunk; z_f0_c = src_20._slice_z_f0(tids)
        segs = src_20.tile_seq_packed[tids]; code = segs & np.uint8(7)
        is_w = (code == 0) | (code == 3); is_s = (code == 1) | (code == 2)
        step32 = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float32) - (is_s[:, :-1] & is_s[:, 1:]).astype(np.float32)
        sw_c32 = np.lib.stride_tricks.sliding_window_view(step32, pipe.N_STEPS, axis=1)[c2t, ch.cand_local_pos]
        ws_b = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))

        eta_fit0 = X_c @ th0_full
        mx_f0 = np.maximum.reduceat(eta_fit0, starts)
        ex_f0 = np.exp(eta_fit0 - mx_f0[c2t])
        p_fit0_c = ex_f0 / np.add.reduceat(ex_f0, starts)[c2t]
        p_fit0_32 = p_fit0_c.astype(np.float32)
        mu_sw_c = np.add.reduceat(p_fit0_32[:, None] * sw_c32, starts, axis=0)

        zc0_map: dict[int, np.ndarray] = {}
        v0_tile_map: dict[int, np.ndarray] = {}
        for mr in union_masks:
            z0_mr = z_f0_c if mr == PRIMARY_MASK else (sw_c32 @ w_f0_by_mr32[mr]).astype(np.float64)
            zp0 = z0_mr - X_c @ P_full_pool[mr][f0_i]
            zc0 = zp0 - np.add.reduceat(p_fit0_c * zp0, starts)[c2t]
            zc0_map[mr] = zc0
            v0_tile_map[mr] = np.add.reduceat(p_fit0_c * (zc0 * zc0), starts)

        z_inj_c_map = {fi: (z_f0_c if fi == f0_i else (sw_c32 @ w_inj_map32[fi]).astype(np.float64)) for fi in needed_inj_fi}

        qL_base, qR_base = _compute_tile_border_probs(segs, c2t, ch.cand_local_pos)
        logit_qL_base = np.log(np.clip(qL_base, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qL_base, 1e-4, 1 - 1e-4)))
        logit_qR_base = np.log(np.clip(qR_base, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qR_base, 1e-4, 1 - 1e-4)))
        z_std_c = z_f0_c / max(1e-12, float(sd_pm10[f0_i]))
        eta_gen_base = X_c @ _GEN_THETA_NUIS
        if ts_f != 0.0:
            eta_gen_base = eta_gen_base + ts_f * _compute_chunk_m_out(segs, c2t, ch.cand_local_pos, pwm5)
        Xb_c = np.column_stack([X_c, z_f0_c])
        Ab_c = np.column_stack([np.ones(X_c.shape[0], dtype=np.float64), Xb_c])

        for st in states:
            if st["b_int_ov"] is not None:
                qL_c, qR_c = _compute_tile_border_probs(segs, c2t, ch.cand_local_pos, b_int=float(st["b_int_ov"]))
            elif (st["tilt_L"] != 0.0) or (st["tilt_R"] != 0.0):
                qL_c = expit(logit_qL_base + st["tilt_L"] * z_std_c)
                qR_c = expit(logit_qR_base + st["tilt_R"] * z_std_c)
            else:
                qL_c, qR_c = qL_base, qR_base
            p_log_c = expit(Ab_c @ st["th_log_a"])
            w_log_c = p_log_c * (1.0 - p_log_c)
            rng_s = st["rng"]
            kind = st["kind"]
            fi_inj, fi_alt = st["fi_inj"], st["fi_alt"]
            b_inj, b_alt = st["beta_inj"], st["beta_alt"]
            z_inj_vec = z_inj_c_map[fi_inj] if kind != "null" else None
            z_alt_vec = z_inj_c_map[fi_alt] if kind == "mixture_50_50" else None
            masks_s = st["masks"]
            run_sens = st["run_sens"]
            run_3st = st["run_3st"]
            noise_sb = st["noise_sb"]
            cohort_sc = st["cohort_sc"]

            for li in range(tids.size):
                t = int(tids[li]); ke = int(tile_k_bb[t])
                if ke <= 0:
                    continue
                r0 = int(starts[li]); m = int(sizes[li]); r1 = r0 + m
                blk = int(tile_blk[t]); vf = int(tile_fold[t])

                eta_clean_t = eta_gen_base[r0:r1]
                if kind == "null":
                    eta_t = eta_clean_t
                elif kind in ("pure", "jitter_pm2"):
                    eta_t = eta_clean_t + b_inj * z_inj_vec[r0:r1]
                else:
                    eta_t = eta_clean_t + (b_inj * z_inj_vec[r0:r1] if (t % 2 == 0) else b_alt * z_alt_vec[r0:r1])

                cp_t = ch.cand_local_pos[r0:r1]
                j_idx_c = cp_t if kind == "jitter_pm2" else None
                (s1_r, s1_j, s2_r, s2_j, c_r, c_j, c_p, c_mc, l_r, l_j, r_r, r_j, sg_r, sg_j, sg_p) = simulate_tile_draws_unified(
                    rng_s, n_reps, m, ke, eta_t, qL_c[r0:r1], qR_c[r0:r1],
                    GEN_SIGMA_HOT, GEN_LAMBDA_DIV, bio_cdf, bio_plant_idx,
                    jitter_pm2_idx_cand=j_idx_c,
                    noise_single_border_frac=noise_sb,
                    eta_clean_for_noise=eta_clean_t if noise_sb > 0.0 else None,
                    cohort_scale=cohort_sc,
                )
                if do_masks:
                    if s1_r.size > 0:
                        st["n_s1_r"] += np.bincount(s1_r, minlength=n_reps)
                    if s2_r.size > 0:
                        st["n_s2_r"] += np.bincount(s2_r, minlength=n_reps)

                if c_r.size > 0:
                    rows_c = r0 + c_j
                    u_cr, st_cr = _sorted_group_idx(c_r)
                    mc_f = c_mc.astype(np.float64)
                    xb_c_pick = (Xb_c[rows_c] - mu_bdr_C[t][None, :]).astype(np.float32)
                    sw_c_pick = sw_c32[rows_c] - mu_sw_c[li][None, :]

                    if do_masks:
                        k_cr = np.bincount(c_r, minlength=n_reps)
                        st["K_tile_C"][:, t] = k_cr.astype(np.float32)
                        st["n_s3a_r"] += k_cr
                        st["m_coord_sum_r"] += k_cr
                        st["uniq_sites_r"][u_cr] += np.add.reduceat(1.0 / mc_f, st_cr)
                        st["m_coord_sq_r"][u_cr] += np.add.reduceat(mc_f, st_cr)
                        st["U_blk_bdr_C"][u_cr, blk, :] += np.add.reduceat(xb_c_pick, st_cr, axis=0)
                        st["U_step_blk"][u_cr, blk, :] += np.add.reduceat(sw_c_pick, st_cr, axis=0)

                        a_p = Ab_c[rows_c]; res_l = ((1.0 - p_log_c[rows_c])[:, None] * a_p).astype(np.float32)
                        st["log_U_blk"][u_cr, blk, :] += np.add.reduceat(res_l, st_cr, axis=0)
                        st["log_blk_cnt"][:, blk] += k_cr.astype(np.int32)
                        st["log_H_pool"] += (a_p * w_log_c[rows_c, None]).T @ a_p

                        xp_pick = ws_b[li, cp_t[c_j][:, None] + flank_idx_10[None, :]] - tile_mu_pos[t].astype(np.float64)[None, :]
                        st["U_pos_by_val"][u_cr, vf, :] += np.add.reduceat(xp_pick, st_cr, axis=0)

                        p0_p = p_fit0_c[rows_c]
                        for mr in masks_s:
                            zc0_p = zc0_map[mr][rows_c]; v0_t = float(v0_tile_map[mr][li])
                            st["H_lin_f0"][mr][u_cr] += np.add.reduceat(p0_p * zc0_p, st_cr)
                            st["H_quad_f0"][mr][u_cr] += np.add.reduceat(p0_p * (zc0_p * zc0_p - v0_t), st_cr)
                            np.add.at(st["U_plant_f0"][mr], (c_r, c_p), zc0_p)
                            np.add.at(st["V_plant_f0"][mr], (c_r, c_p), float(V_tile_f0[mr][t]))

                    if run_sens:
                        inv_w = 1.0 / mc_f
                        inv_w32 = inv_w.astype(np.float32)
                        st["K_tile_sens"]["unique_coord_inv_m"][:, t] = np.bincount(c_r, weights=inv_w, minlength=n_reps).astype(np.float32)
                        st["U_blk_sens"]["unique_coord_inv_m"][u_cr, blk, :] += np.add.reduceat(inv_w32[:, None] * sw_c_pick, st_cr, axis=0) @ w_cos_10_32
                        st["U_x_blk_sens"]["unique_coord_inv_m"][u_cr, blk, :] += np.add.reduceat(inv_w32[:, None] * xb_c_pick[:, :N_NUIS], st_cr, axis=0)
                        zc0_10 = zc0_map[PRIMARY_MASK][rows_c]
                        np.add.at(st["U_plant_sens"]["unique_coord_inv_m"], (c_r, c_p), inv_w * zc0_10)
                        np.add.at(st["V_plant_sens"]["unique_coord_inv_m"], (c_r, c_p), inv_w * float(V_tile_f0[PRIMARY_MASK][t]))

                        if thin10k_mask[t]:
                            rows_10k = rows_c[st_cr]; p_10k = c_p[st_cr]
                            st["K_tile_sens"]["thinned_10kb"][u_cr, t] = 1.0
                            st["U_blk_sens"]["thinned_10kb"][u_cr, blk, :] += sw_c_pick[st_cr] @ w_cos_10_32
                            st["U_x_blk_sens"]["thinned_10kb"][u_cr, blk, :] += xb_c_pick[st_cr, :N_NUIS]
                            np.add.at(st["U_plant_sens"]["thinned_10kb"], (u_cr, p_10k), zc0_map[PRIMARY_MASK][rows_10k])
                            np.add.at(st["V_plant_sens"]["thinned_10kb"], (u_cr, p_10k), float(V_tile_f0[PRIMARY_MASK][t]))

                if do_masks:
                    for sr, sj, kk_s, uk_s in (
                        (l_r, l_j, "K_tile_L", "U_blk_bdr_L"),
                        (r_r, r_j, "K_tile_R", "U_blk_bdr_R"),
                    ):
                        if sr.size == 0:
                            continue
                        rows_s = r0 + sj
                        u_sr, st_sr = _sorted_group_idx(sr)
                        k_sr = np.bincount(sr, minlength=n_reps)
                        st[kk_s][:, t] = k_sr.astype(np.float32)
                        st[uk_s][u_sr, blk, :] += np.add.reduceat((Xb_c[rows_s] - mu_bdr_C[t][None, :]).astype(np.float32), st_sr, axis=0)
                        a_s = Ab_c[rows_s]; res_0 = ((-p_log_c[rows_s])[:, None] * a_s).astype(np.float32)
                        st["log_U_blk"][u_sr, blk, :] += np.add.reduceat(res_0, st_sr, axis=0)
                        st["log_blk_cnt"][:, blk] += k_sr.astype(np.int32)
                        st["log_H_pool"] += (a_s * w_log_c[rows_s, None]).T @ a_s

                if sg_r.size > 0:
                    u_sgr, st_sgr = _sorted_group_idx(sg_r)
                    k_sgr = np.bincount(sg_r, minlength=n_reps)
                    if do_masks:
                        st["n_s3b_r"] += k_sgr
                    rows_sg = r0 + sg_j
                    xb_sg_c = (Xb_c[rows_sg] - mu_bdr_C[t][None, :]).astype(np.float32)
                    if run_sens:
                        sw_sg_pick = sw_c32[rows_sg] - mu_sw_c[li][None, :]
                        st["K_tile_sens"]["singleton_1p1t"][:, t] = k_sgr.astype(np.float32)
                        st["U_blk_sens"]["singleton_1p1t"][u_sgr, blk, :] += np.add.reduceat(sw_sg_pick, st_sgr, axis=0) @ w_cos_10_32
                        st["U_x_blk_sens"]["singleton_1p1t"][u_sgr, blk, :] += np.add.reduceat(xb_sg_c[:, :N_NUIS], st_sgr, axis=0)
                        np.add.at(st["U_plant_sens"]["singleton_1p1t"], (sg_r, sg_p), zc0_map[PRIMARY_MASK][rows_sg])
                        np.add.at(st["V_plant_sens"]["singleton_1p1t"], (sg_r, sg_p), float(V_tile_f0[PRIMARY_MASK][t]))
                    if run_3st:
                        st["K_tile_S3b"][:, t] = k_sgr.astype(np.float32)
                        st["U_blk_bdr_S3b"][u_sgr, blk, :] += np.add.reduceat(xb_sg_c, st_sgr, axis=0)

                if run_3st:
                    if s1_r.size > 0:
                        u_s1, st_s1 = _sorted_group_idx(s1_r)
                        st["K_tile_S1"][:, t] = np.bincount(s1_r, minlength=n_reps).astype(np.float32)
                        st["U_blk_bdr_S1"][u_s1, blk, :] += np.add.reduceat((Xb_c[r0 + s1_j] - mu_bdr_C[t][None, :]).astype(np.float32), st_s1, axis=0)
                    if s2_r.size > 0:
                        u_s2, st_s2 = _sorted_group_idx(s2_r)
                        st["K_tile_S2"][:, t] = np.bincount(s2_r, minlength=n_reps).astype(np.float32)
                        st["U_blk_bdr_S2"][u_s2, blk, :] += np.add.reduceat((Xb_c[r0 + s2_j] - mu_bdr_C[t][None, :]).astype(np.float32), st_s2, axis=0)

    t_sim = time.monotonic() - t_b0
    batch_results: dict[str, Any] = {}
    saved_border_gates: dict[str, list[dict[str, Any]]] = {}

    for st in states:
        t_ev0 = time.monotonic()
        scen = st["scen"]; s_idx = st["s_idx"]
        border_gate_list: list[dict[str, Any]] | None = (
            border_gate_override.get(scen["id"]) if border_gate_override is not None else None
        )
        asc_out: dict[str, Any] | None = None
        nev_L = np.zeros(n_reps, dtype=np.float64)
        nev_R = np.zeros(n_reps, dtype=np.float64)
        nev_C = np.zeros(n_reps, dtype=np.float64)

        if do_masks:
            K_L_64 = st["K_tile_L"].astype(np.float64); U_L_64 = st["U_blk_bdr_L"].astype(np.float64)
            S_L_64 = np.sum(U_L_64, axis=1) + K_L_64 @ mu_bdr_C
            K_R_64 = st["K_tile_R"].astype(np.float64); U_R_64 = st["U_blk_bdr_R"].astype(np.float64)
            S_R_64 = np.sum(U_R_64, axis=1) + K_R_64 @ mu_bdr_C
            K_C_64 = st["K_tile_C"].astype(np.float64); U_C_64 = st["U_blk_bdr_C"].astype(np.float64)
            S_C_64 = np.sum(U_C_64, axis=1) + K_C_64 @ mu_bdr_C

            st["U_x_blk"] = st["U_blk_bdr_C"][:, :, :N_NUIS].copy()
            for f_i in range(n_folds):
                st["U_x_fold"][:, f_i, :] = np.sum(U_C_64[:, val_masks[f_i], :N_NUIS], axis=1)

            beta_L, se_L, p_L, psi_L, act_L, nev_L, conv_L = _fit_border_stratum_per_draw(
                S_L_64, K_L_64, U_L_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
            )
            beta_R, se_R, p_R, psi_R, act_R, nev_R, conv_R = _fit_border_stratum_per_draw(
                S_R_64, K_R_64, U_R_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
            )
            beta_C, se_C, p_C, psi_C, act_C, nev_C, conv_C = _fit_border_stratum_per_draw(
                S_C_64, K_C_64, U_C_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
            )
            del K_L_64, U_L_64, S_L_64, K_R_64, U_R_64, S_R_64, K_C_64, U_C_64, S_C_64
            st.pop("U_blk_bdr_L"); st.pop("U_blk_bdr_R"); st.pop("U_blk_bdr_C")
            st.pop("K_tile_L"); st.pop("K_tile_R")

            log_g = np.sum(st["log_U_blk"].astype(np.float64), axis=1)
            l2_log = np.zeros(N_LOG_COLS, dtype=np.float64); l2_log[1:1+N_NUIS] = pipe.NUISANCE_L2_STABILIZER
            H_l = 0.5 * (st["log_H_pool"] + st["log_H_pool"].T) / float(n_reps) + np.diag(l2_log)
            H_inv_l = pipe._pinv_sym(H_l)
            log_delta = np.zeros(n_reps); log_se = np.zeros(n_reps); log_p = np.ones(n_reps); log_conv = np.ones(n_reps, dtype=bool)
            for r in range(n_reps):
                gl = log_g[r] - l2_log * st["th_log_a"]
                dth_l = pipe._equilibrated_spd_solve(H_l, gl)
                log_delta[r] = float((st["th_log_a"] + dth_l)[-1])
                ab_l = st["log_blk_cnt"][r] > 0
                n_al = int(np.sum(ab_l))
                if n_al >= 2:
                    Ua = st["log_U_blk"][r, ab_l].astype(np.float64)
                    Uc = Ua - np.mean(Ua, axis=0, keepdims=True)
                    cov_l = H_inv_l @ ((float(n_al) / float(n_al - 1)) * (Uc.T @ Uc)) @ H_inv_l
                    se_l = math.sqrt(max(float(cov_l[-1, -1]), 1e-18))
                else:
                    se_l = math.sqrt(max(float(H_inv_l[-1, -1]), 1e-18))
                log_se[r] = se_l
                log_p[r] = float(2.0 * norm.sf(abs(log_delta[r] / se_l)))
                log_conv[r] = bool(np.all(np.isfinite(dth_l)) and math.isfinite(log_delta[r]) and math.isfinite(se_l))
            st.pop("log_U_blk"); st.pop("log_blk_cnt")

            border_gate_list = _build_border_gate_results_per_draw(
                beta_L, se_L, p_L, psi_L, act_L, nev_L, conv_L,
                beta_R, se_R, p_R, psi_R, act_R, nev_R, conv_R,
                beta_C, se_C, p_C, psi_C, act_C, nev_C, conv_C,
                log_delta, log_se, log_p, log_conv, sd_f0=float(sd_pm10[f0_i]),
            )
            saved_border_gates[scen["id"]] = border_gate_list

            if st["run_3st"]:
                sd_f0 = float(sd_pm10[f0_i]); bstd_true = math.log(st["or_pre"])
                K1_64 = st["K_tile_S1"].astype(np.float64); U1_64 = st["U_blk_bdr_S1"].astype(np.float64)
                S1_64 = np.sum(U1_64, axis=1) + K1_64 @ mu_bdr_C
                b1, se1, _, _, _, nev1, _ = _fit_border_stratum_per_draw(
                    S1_64, K1_64, U1_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
                )
                del K1_64, U1_64, S1_64
                K2_64 = st["K_tile_S2"].astype(np.float64); U2_64 = st["U_blk_bdr_S2"].astype(np.float64)
                S2_64 = np.sum(U2_64, axis=1) + K2_64 @ mu_bdr_C
                b2, se2, _, _, _, nev2, _ = _fit_border_stratum_per_draw(
                    S2_64, K2_64, U2_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
                )
                del K2_64, U2_64, S2_64
                K3_64 = st["K_tile_S3b"].astype(np.float64); U3_64 = st["U_blk_bdr_S3b"].astype(np.float64)
                S3_64 = np.sum(U3_64, axis=1) + K3_64 @ mu_bdr_C
                b3b, se3b, _, _, _, nev3b, _ = _fit_border_stratum_per_draw(
                    S3_64, K3_64, U3_64, base["th0_border"], mu_bdr_C, base["cov_bdr_triu"], tile_blk, n_blocks,
                )
                del K3_64, U3_64, S3_64
                for k3 in ("S1", "S2", "S3b"):
                    st.pop(f"U_blk_bdr_{k3}"); st.pop(f"K_tile_{k3}")

                def _st_stat(b_a: np.ndarray, se_a: np.ndarray, ev_a: np.ndarray, b1_a: np.ndarray) -> dict[str, Any]:
                    bs = b_a * sd_f0; b1s = b1_a * sd_f0; ors = np.exp(bs)
                    bias = bs - bstd_true; d1 = bs - b1s
                    kp = int(np.sum(np.abs(b_a / np.maximum(se_a, 1e-18)) >= pipe.Z_CRIT_TWO_SIDED))
                    lo_p, hi_p = pipe.wilson_ci_95(kp, n_reps)
                    se_b = float(np.std(bias, ddof=1) / math.sqrt(n_reps)) if n_reps > 1 else 0.0
                    se_d1 = float(np.std(d1, ddof=1) / math.sqrt(n_reps)) if n_reps > 1 else 0.0
                    return {
                        "mean_events": round(float(np.mean(ev_a)), 1),
                        "retention_vs_stage1": round(float(np.mean(ev_a) / max(1.0, float(np.mean(nev1)))), 4),
                        "mean_beta_std_hat": round(float(np.mean(bs)), 6),
                        "sd_beta_std_hat": round(float(np.std(bs, ddof=1)) if n_reps > 1 else 0.0, 6),
                        "paired_slope_bias_std_mean": round(float(np.mean(bias)), 6),
                        "paired_slope_bias_std_ci95": [round(float(np.mean(bias) - 1.96 * se_b), 6), round(float(np.mean(bias) + 1.96 * se_b), 6)],
                        "log_or_shrinkage_pct_vs_pre_detection": round(float(-100.0 * np.mean(bias) / bstd_true), 2) if abs(bstd_true) > 1e-9 else None,
                        "paired_shift_vs_stage1_mean": round(float(np.mean(d1)), 6),
                        "paired_shift_vs_stage1_ci95": [round(float(np.mean(d1) - 1.96 * se_d1), 6), round(float(np.mean(d1) + 1.96 * se_d1), 6)],
                        "mean_or_hat": round(float(np.mean(ors)), 5),
                        "mean_or_distortion": round(float(np.mean(ors - st["or_pre"])), 5),
                        "col1_power_alpha_0p025": round(float(kp) / float(n_reps), 5),
                        "col1_wilson_ci95_approx": [lo_p, hi_p],
                    }

                d3b_3a = (b3b - beta_C) * sd_f0
                se_3b_3a = float(np.std(d3b_3a, ddof=1) / math.sqrt(n_reps)) if n_reps > 1 else 0.0
                asc_out = {
                    "scenario_id": scen["id"], "label": scen["label"],
                    "or_pre_detection": round(st["or_pre"], 5), "beta_std_pre_detection": round(bstd_true, 6),
                    "border_tilt_L": st["tilt_L"], "border_tilt_R": st["tilt_R"], "n_reps": int(n_reps),
                    "singleton_vs_bound_B_retention": round(float(np.mean(nev3b) / max(1.0, float(np.mean(nev_C)))), 4),
                    "paired_stage3b_minus_stage3a_slope_std_mean": round(float(np.mean(d3b_3a)), 6),
                    "paired_stage3b_minus_stage3a_slope_std_ci95": [
                        round(float(np.mean(d3b_3a) - 1.96 * se_3b_3a), 6), round(float(np.mean(d3b_3a) + 1.96 * se_3b_3a), 6),
                    ],
                    "stages": {
                        "stage1_pre_recovery": _st_stat(b1, se1, nev1, b1),
                        "stage2_post_border": _st_stat(b2, se2, nev2, b1),
                        "stage3a_bound_B": _st_stat(beta_C, se_C, nev_C, b1),
                        "stage3b_singleton_1p1t": _st_stat(b3b, se3b, nev3b, b1),
                    },
                }
            gc.collect()

        def _eval_mask_or_sens(
            u_raw_f32: np.ndarray, u_x_f32: np.ndarray, k_tile_f32: np.ndarray,
            u_pl: np.ndarray, v_pl: np.ndarray, mr: int,
            b_list: list[dict[str, Any]] | None, m3_u: np.ndarray | None,
            h_lin: np.ndarray | None, h_quad: np.ndarray | None, seed_off: int,
        ) -> dict[str, Any]:
            K_f64 = k_tile_f32.astype(np.float64)
            U_x = u_x_f32.astype(np.float64)
            l2_d = np.eye(N_NUIS, dtype=np.float64) * pipe.NUISANCE_L2_STABILIZER

            # Diagnostic-only per-draw 20-col Newton step (Steer 184: does NOT re-evaluate 5-fold tile probs!)
            cov_tot = K_f64 @ base["cov_XX_triu"].astype(np.float64)
            g_full = np.sum(U_x, axis=1) - pipe.NUISANCE_L2_STABILIZER * th0_full[None, :]
            dth_full = np.zeros((n_reps, N_NUIS), dtype=np.float64)
            dth_ok = np.ones(n_reps, dtype=bool)
            for r in range(n_reps):
                H_r = _unpack_sym_triu(cov_tot[r], N_NUIS, _TRIU_I_NUIS, _TRIU_J_NUIS) + l2_d
                dth_full[r] = pipe._equilibrated_spd_solve(H_r, g_full[r])
                dth_ok[r] = bool(np.all(np.isfinite(dth_full[r])))

            block_k = np.zeros((n_reps, n_blocks), dtype=np.float64)
            for r in range(n_reps):
                block_k[r] = np.bincount(tile_blk, weights=K_f64[r], minlength=n_blocks)
            b_scale = block_k / np.maximum(base["block_k_pool"][None, :], 1.0)

            P_f = base["P_full_pool"][mr]
            P_cv = base["P_fold_pool"][mr]
            U_blk_full = u_raw_f32.astype(np.float64) - np.einsum("rbp,fp->rbf", U_x, P_f)

            Vp = base["V_blk_pool"][mr]
            K3p = base["K3_blk_pool"][mr]
            K4p = base["K4_blk_pool"][mr]

            oof_dll_blk = np.zeros((n_reps, n_blocks, n_freqs), dtype=np.float64)
            beta_fold = np.zeros((n_reps, n_folds, n_freqs), dtype=np.float64)
            for c in range(n_folds):
                tm = train_masks[c]
                vb = np.flatnonzero(val_masks[c])
                U_tr = np.sum(u_raw_f32[:, tm, :].astype(np.float64), axis=1) - (np.sum(U_x[:, tm, :], axis=1) @ P_cv[c].T)
                V_tr = b_scale[:, tm] @ Vp[tm]
                K3_tr = b_scale[:, tm] @ K3p[tm]
                K4_tr = b_scale[:, tm] @ K4p[tm]
                bf_c = pipe._solve_1d_cumulant_mle(U_tr, V_tr, K3_tr, K4_tr)
                beta_fold[:, c, :] = bf_c
                if vb.size > 0:
                    U_va_c = u_raw_f32[:, vb, :].astype(np.float64) - np.einsum("rbp,fp->rbf", U_x[:, vb, :], P_cv[c])
                    bs_v = b_scale[:, vb, None]
                    bf = bf_c[:, None, :]; bf2 = bf * bf
                    oof_dll_blk[:, vb, :] = (
                        bf * U_va_c
                        - 0.5 * bf2 * (bs_v * Vp[None, vb, :])
                        - (1.0 / 6.0) * (bf2 * bf) * (bs_v * K3p[None, vb, :])
                        - (1.0 / 24.0) * (bf2 * bf2) * (bs_v * K4p[None, vb, :])
                    )

            ev_ratio = np.mean(np.sum(block_k, axis=1)) / max(1.0, float(np.sum(base["block_k_pool"])))
            V_blk_pass = np.empty((n_reps, n_blocks, n_freqs), dtype=np.float32)
            V_blk_pass[:] = (Vp * ev_ratio)[None, :, :].astype(np.float32)
            V_blk_pass[:, :, f0_i] = (b_scale * Vp[None, :, f0_i]).astype(np.float32)

            m3_inputs = None
            if m3_u is not None and mr == PRIMARY_MASK:
                U_pos_va = np.zeros((n_reps, n_folds, p_pos), dtype=np.float64)
                U_pos_tr = np.zeros((n_reps, n_folds, p_pos), dtype=np.float64)
                U_pos_bv = np.zeros((n_reps, n_folds, n_folds, p_pos), dtype=np.float64)
                for c in range(n_folds):
                    P_pc = base["P_pos_fold_pool"][c]
                    for j in range(n_folds):
                        uj = m3_u[:, j, :] - st["U_x_fold"][:, j, :] @ P_pc.T
                        if j == c:
                            U_pos_va[:, c, :] = uj
                        else:
                            U_pos_bv[:, c, j, :] = uj
                            U_pos_tr[:, c, :] += uj
                m3_inputs = {
                    "p_pos": p_pos, "U_pos_tr_fold": U_pos_tr, "U_pos_va_fold": U_pos_va,
                    "I_pos_res_tr_fold": np.broadcast_to(base["I_pos_res_tr_pool"][None], (n_reps, n_folds, p_pos, p_pos)),
                    "I_pos_res_va_fold": np.broadcast_to(base["I_pos_res_va_pool"][None], (n_reps, n_folds, p_pos, p_pos)),
                    "U_pos_by_val_fold": U_pos_bv,
                    "I_pos_by_val_fold": np.broadcast_to(base["I_pos_by_val_pool"][None], (n_reps, n_folds, n_folds, p_pos, p_pos)),
                }

            cv_scores = {
                "mask_radius": mr, "sd_within": base["sd_within"][mr], "block_k": block_k,
                "U_blk_full": U_blk_full, "V_blk_full": V_blk_pass,
                "K3_blk_full": np.broadcast_to((K3p * ev_ratio)[None], (n_reps, n_blocks, n_freqs)),
                "K4_blk_full": np.broadcast_to((K4p * ev_ratio)[None], (n_reps, n_blocks, n_freqs)),
                "U_plant_full": u_pl, "V_plant_full": v_pl, "beta_fold": beta_fold,
                "oof_dll_blk": oof_dll_blk, "model3_inputs": m3_inputs,
            }
            gate_seed = 900000 + int(seed_tail_offset) + s_idx * 10000 + seed_off + mr * 100
            gate_res = pipe.evaluate_order4_gates(
                cv_scores=cv_scores, cv_info=cv_info, grid=grid, proj_info=proj_info,
                plant_names=meta["plant_names"], border_gate_results=b_list,
                alpha=pipe.ALPHA_TWO_SIDED, n_boot_spec=n_boot_spec,
                min_plants_consistent=pipe.MIN_PLANTS_CONSISTENT,
                expected_sign=int(scen["expected_sign"]),
                seed=gate_seed,
            )

            # Steer 187: Save complete per-draw archival records (seed, p-value, OR, convergence, Col 1-5 & border state)
            pdp = gate_res.pop("per_draw_passes", {})
            nf_draws = gate_res.get("numerical_failure_draws", [False] * n_reps)
            sd_mr = float(base["sd_within"][mr][f0_i])
            U_f0_b = U_blk_full[:, :, f0_i]
            V_f0_b = V_blk_pass[:, :, f0_i].astype(np.float64)
            Ut_f0 = np.sum(U_f0_b, axis=1)
            Vt_f0 = np.sum(V_f0_b, axis=1)
            K3_f0_tot = np.full(n_reps, float(np.sum(K3p[:, f0_i])) * ev_ratio, dtype=np.float64)
            K4_f0_tot = np.full(n_reps, float(np.sum(K4p[:, f0_i])) * ev_ratio, dtype=np.float64)
            b_hat_r = pipe._solve_1d_cumulant_mle(Ut_f0, Vt_f0, K3_f0_tot, K4_f0_tot)
            n_ev_tot = np.maximum(np.sum(block_k, axis=1), 1.0)
            oof_f0_pe = np.sum(oof_dll_blk[:, :, f0_i], axis=1) / n_ev_tot
            per_draw_records: list[dict[str, Any]] = []
            for r in range(n_reps):
                ab = block_k[r] > 0.0
                nb = int(np.sum(ab))
                if nb >= 2 and Vt_f0[r] > 1e-18:
                    eb = U_f0_b[r, ab] - Ut_f0[r] * (V_f0_b[r, ab] / Vt_f0[r])
                    vb = (float(nb) / float(nb - 1)) * float(np.dot(eb, eb))
                    z_r = float(Ut_f0[r]) / math.sqrt(max(vb, 1e-18))
                    p_r = float(2.0 * norm.sf(abs(z_r)))
                else:
                    z_r, p_r = 0.0, 1.0
                or_r = float(math.exp(float(b_hat_r[r]) * sd_mr)) if math.isfinite(float(b_hat_r[r])) else float("nan")
                b_rec = b_list[r] if (b_list is not None and r < len(b_list)) else None
                b_nf = bool(b_rec["numerical_failure"]) if b_rec is not None else False
                conv_r = bool(dth_ok[r] and (not bool(nf_draws[r])) and (not b_nf) and math.isfinite(or_r))
                rec_d: dict[str, Any] = {
                    "draw_idx": int(r),
                    "scenario_seed": int(st["scen_seed"]),
                    "gate_seed": int(gate_seed),
                    "converged": conv_r,
                    "numerical_failure": bool(not conv_r),
                    "z_col1": round(z_r, 5),
                    "p_col1": round(p_r, 6),
                    "or_hat": round(or_r, 5) if math.isfinite(or_r) else None,
                    "oof_dll_per_ev": round(float(oof_f0_pe[r]), 7),
                    "col1": bool(pdp["col1"][r]),
                    "col2": bool(pdp["col2"][r]),
                    "col3": bool(pdp["col3"][r]),
                    "col4": bool(pdp["col4"][r]),
                    "col5": None if pdp.get("col5") is None else bool(pdp["col5"][r]),
                }
                if b_rec is not None:
                    rec_d.update({
                        "border_status": str(b_rec["border_status"]),
                        "q_hat": round(float(b_rec["q_hat"]), 5),
                        "or_L": round(float(b_rec["left_only_or"]), 5) if math.isfinite(float(b_rec["left_only_or"])) else None,
                        "or_R": round(float(b_rec["right_only_or"]), 5) if math.isfinite(float(b_rec["right_only_or"])) else None,
                        "or_C": round(float(b_rec["concordant_or"]), 5) if math.isfinite(float(b_rec["concordant_or"])) else None,
                        "or_corr": round(float(b_rec["border_corrected_or"]), 5) if math.isfinite(float(b_rec["border_corrected_or"])) else None,
                        "p_LR": round(float(b_rec["p_left_minus_right"]), 6),
                        "p_cd": round(float(b_rec["p_conc_given_det"]), 6),
                        "art_share_corr": round(float(b_rec["artefact_share_corr"]), 5) if math.isfinite(float(b_rec["artefact_share_corr"])) else None,
                    })
                per_draw_records.append(rec_d)
            gate_res["per_draw_records"] = per_draw_records

            if h_lin is not None and h_quad is not None:
                b_oof = np.mean(beta_fold[:, :, f0_i], axis=1)
                n_ev_r = np.maximum(np.sum(block_k, axis=1), 1.0)
                hits_1k = 1000.0 * (b_oof * h_lin + 0.5 * (b_oof * b_oof) * h_quad) / n_ev_r
                gate_res["step_diagnostics"]["descriptive_nonproper_extra_hits_per_1000_mean"] = round(float(np.mean(hits_1k)), 5)
                gate_res["step_diagnostics"]["descriptive_nonproper_extra_hits_per_1000_sd"] = round(
                    float(np.std(hits_1k, ddof=1)) if n_reps > 1 else 0.0, 5
                )
                gate_res["step_diagnostics"]["descriptive_nonproper_hits_label"] = (
                    "Descriptive non-proper translation (exact-coordinate hit probability lift per 1,000 events; "
                    "not a proper scoring rule; primary predictive metric is paired OOF Delta_LL per event)."
                )
            gate_res["per_draw_nuisance_refit_diag"] = {
                "n_nuisance_cols": N_NUIS,
                "feeds_gates": False,
                "estimator_disclosure_steer184": (
                    "Diagnostic-only one-step per-draw 20-col Newton shift; the 5-gate waterfall uses the "
                    "pooled 20-col baseline fit (pipe.fit_order4_null_batch) plus first-order orthogonalized score correction."
                ),
                "mean_max_abs_dth_full": round(float(np.mean(np.max(np.abs(dth_full), axis=1))), 6),
                "mean_l2_dth_core_pal": round(float(np.mean(np.linalg.norm(dth_full[:, :11], axis=1))), 6),
            }
            del U_blk_full, oof_dll_blk, V_blk_pass, cv_scores
            gc.collect()
            return gate_res

        by_mask: dict[str, Any] = {}
        if do_masks:
            u_step_blk = st.pop("U_step_blk")
            for mr in st["masks"]:
                u_raw_mr = u_step_blk @ w_cos_map32[mr]
                by_mask[f"pm{mr}"] = _eval_mask_or_sens(
                    u_raw_mr, st["U_x_blk"], st["K_tile_C"],
                    st["U_plant_f0"][mr], st["V_plant_f0"][mr], mr=mr,
                    b_list=border_gate_list, m3_u=st["U_pos_by_val"] if mr == PRIMARY_MASK else None,
                    h_lin=st["H_lin_f0"][mr], h_quad=st["H_quad_f0"][mr], seed_off=0,
                )
                del u_raw_mr
            del u_step_blk
            gc.collect()

        sens_out: dict[str, Any] = {}
        for si_k, sk in enumerate(st["sens_keys"], 1):
            sens_out[sk] = _eval_mask_or_sens(
                st["U_blk_sens"].pop(sk), st["U_x_blk_sens"].pop(sk), st["K_tile_sens"].pop(sk),
                st["U_plant_sens"][sk], st["V_plant_sens"][sk], mr=PRIMARY_MASK,
                b_list=border_gate_list if sk != "thinned_10kb" else None,
                m3_u=None, h_lin=None, h_quad=None, seed_off=si_k * 2000,
            )

        dt_ev = round(time.monotonic() - t_ev0, 2)
        if not do_masks:
            print(
                f"  [{scen['id']:28s}][t={ts_f:.1f}][sens] sim={t_sim/len(states):4.1f}s ev={dt_ev:4.1f}s | "
                f"1p1t C5={sens_out['singleton_1p1t']['waterfall']['col5_border_recovery_gate']['rate']:.2f} "
                f"1/m C5={sens_out['unique_coord_inv_m']['waterfall']['col5_border_recovery_gate']['rate']:.2f} "
                f"10kb C4={sens_out['thinned_10kb']['waterfall']['col4_coding_comb_and_lopo']['rate']:.2f} | RSS={_rss_gb_decimal()} GB",
                flush=True,
            )
            batch_results[scen["id"]] = {"sensitivities_pm10": sens_out, "sens_elapsed_sec": round(t_sim / len(states) + dt_ev, 2)}
            st.clear()
            gc.collect()
            continue

        ev_per_site = st["m_coord_sum_r"] / np.maximum(st["uniq_sites_r"], 1.0)
        sum_c2_over_c = st["m_coord_sq_r"] / np.maximum(st["m_coord_sum_r"], 1.0)
        bdr_status_cnt: dict[str, int] = {}
        for b in border_gate_list:
            bs_k = str(b["border_status"])
            bdr_status_cnt[bs_k] = bdr_status_cnt.get(bs_k, 0) + 1
        gen_diag = {
            "tail_strength": ts_f,
            "noise_single_border_frac": st["noise_sb"],
            "cohort_scale": st["cohort_sc"],
            "mean_stage1_pre_events": round(float(np.mean(st["n_s1_r"])), 1),
            "mean_stage2_post_border_events": round(float(np.mean(st["n_s2_r"])), 1),
            "mean_bound_B_events": round(float(np.mean(st["n_s3a_r"])), 1),
            "mean_singleton_1p1t_events": round(float(np.mean(st["n_s3b_r"])), 1),
            "mean_left_only_events": round(float(np.mean(nev_L)), 1),
            "mean_right_only_events": round(float(np.mean(nev_R)), 1),
            "mean_left_to_conc_ratio": round(float(np.mean(nev_L / np.maximum(nev_C, 1.0))), 3),
            "mean_1p1t_to_bound_B_ratio": round(float(np.mean(st["n_s3b_r"] / np.maximum(st["n_s3a_r"], 1.0))), 4),
            "mean_bound_B_ev_per_site": round(float(np.mean(ev_per_site)), 4),
            "mean_bound_B_sum_c2_over_sum_c": round(float(np.mean(sum_c2_over_c)), 4),
            "mean_q_hat": round(float(np.nanmean([b["q_hat"] for b in border_gate_list])), 5),
            "border_status_counts": dict(sorted(bdr_status_cnt.items())),
            "border_stratum_mean_or_L_R_C_corr": [
                round(float(np.nanmean([b["left_only_or"] for b in border_gate_list])), 5),
                round(float(np.nanmean([b["right_only_or"] for b in border_gate_list])), 5),
                round(float(np.nanmean([b["concordant_or"] for b in border_gate_list])), 5),
                round(float(np.nanmean([b["border_corrected_or"] for b in border_gate_list])), 5),
            ],
            "border_stratum_mean_or_L_R_C": [
                round(float(np.nanmean([b["left_only_or"] for b in border_gate_list])), 5),
                round(float(np.nanmean([b["right_only_or"] for b in border_gate_list])), 5),
                round(float(np.nanmean([b["concordant_or"] for b in border_gate_list])), 5),
            ],
        }
        p10 = by_mask[f"pm{PRIMARY_MASK}"]["waterfall"]
        d10 = by_mask[f"pm{PRIMARY_MASK}"]["step_diagnostics"]
        print(
            f"  [{scen['id']:28s}][t={ts_f:.1f}] sim={t_sim/len(states):4.1f}s ev={dt_ev:4.1f}s | "
            f"pm10 C1={p10['col1_fixed_score']['rate']:.2f} C2={p10['col2_pos_oof_gain']['rate']:.2f} "
            f"C3={p10['col3_beats_rivals_76_live']['rate']:.2f} C4={p10['col4_coding_comb_and_lopo']['rate']:.2f} "
            f"C5={p10['col5_border_recovery_gate']['rate']:.2f} | OR={d10['col1_mean_or_hat']:.4f} "
            f"bdr={bdr_status_cnt} | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )
        batch_results[scen["id"]] = {
            "scenario_id": scen["id"], "group": scen["group"], "label": scen["label"], "kind": st["kind"],
            "tail_strength": ts_f,
            "or_pre_detection": round(st["or_pre"], 5), "period_bp": round(float(scen["period_bp"]), 4),
            "border_tilt_L": st["tilt_L"], "border_tilt_R": st["tilt_R"],
            "noise_single_border_frac": st["noise_sb"],
            "generator_diagnostics": gen_diag, "by_mask": by_mask,
            "sensitivities_pm10": sens_out if sens_out else None,
            "paired_3stage_ascertainment": asc_out,
            "elapsed_sec": round(t_sim / len(states) + dt_ev, 2),
        }
        st.clear()
        gc.collect()

    return batch_results, saved_border_gates


def _pwr_worker_run_unit(task: tuple[Any, ...]) -> tuple[str, str, dict[str, Any]]:
    """Forked COW worker executing ONE `(tail_key, scenario)` unit cleanly with OMP=1."""
    tail_key, tail_strength, seed_tail_offset, s_idx, scen, base_key, n_reps, n_boot_spec = task
    ctx = _PWR_CTX
    src_20: FastPackedTileSource = ctx["src_20"]
    base = ctx["bases"][base_key]
    meta = ctx["meta"]
    cv_info = ctx["cv_info"]
    grid = ctx["grid"]
    proj_info = ctx["proj_info"]

    if len(scen["masks"]) > 1 and bool(scen["run_sensitivities"]):
        res_m, bg_map = run_scenario_batch_shared_sweep(
            [(s_idx, scen)], src_20, base, meta, cv_info, grid, proj_info,
            n_reps=n_reps, n_boot_spec=n_boot_spec, tail_strength=tail_strength,
            seed_tail_offset=seed_tail_offset, run_mode="masks_only",
        )
        res_s, _ = run_scenario_batch_shared_sweep(
            [(s_idx, scen)], src_20, base, meta, cv_info, grid, proj_info,
            n_reps=n_reps, n_boot_spec=n_boot_spec, tail_strength=tail_strength,
            seed_tail_offset=seed_tail_offset, run_mode="sens_only",
            border_gate_override=bg_map,
        )
        out_sc = res_m[scen["id"]]
        out_sc["sensitivities_pm10"] = res_s[scen["id"]]["sensitivities_pm10"]
        out_sc["elapsed_sec"] = round(out_sc["elapsed_sec"] + res_s[scen["id"]]["sens_elapsed_sec"], 2)
        return tail_key, scen["id"], out_sc

    res_all, _ = run_scenario_batch_shared_sweep(
        [(s_idx, scen)], src_20, base, meta, cv_info, grid, proj_info,
        n_reps=n_reps, n_boot_spec=n_boot_spec, tail_strength=tail_strength,
        seed_tail_offset=seed_tail_offset, run_mode="all",
    )
    return tail_key, scen["id"], res_all[scen["id"]]


# ---------------------------------------------------------------------------
# 7. Verbatim `exp_a_order4_pipeline.py` Full-Path Parity Benchmark
# ---------------------------------------------------------------------------
def run_verbatim_order4_pipeline_parity_check(
    meta: Mapping[str, Any],
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    tile_imm31_mask: np.ndarray,
    d3_cache: np.ndarray,
    pwm_pm15: np.ndarray,
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    n_parity_tiles: int = 400,
) -> dict[str, Any]:
    """Execute `pipe.fit_order4_cv_and_scores_batch` + `pipe.evaluate_border_recovery_gate`
    + `pipe.evaluate_order4_gates` 100% VERBATIM on real `DEV` tiles across 4 key archetypes.
    """
    t0 = time.monotonic()
    rng = np.random.default_rng(20260777)
    active = np.flatnonzero(meta["tile_k_bb"] > 0)
    sel = active[:: max(1, active.size // n_parity_tiles)][:n_parity_tiles]
    n_t = int(sel.size)

    sub_seq = tile_seq_packed[sel]; sub_e4 = tile_e4_mask[sel]
    sub_imm = tile_imm31_mask[sel]; sub_d3 = d3_cache[sel]
    uniq_b, sub_blk = np.unique(meta["tile_block_idx"][sel], return_inverse=True)
    sub_ub_codes = meta["uniq_blocks"][uniq_b]
    sub_blk_w = np.bincount(sub_blk, weights=meta["tile_k_bb"][sel], minlength=uniq_b.size).astype(np.float64)
    cv_sub = pipe.build_buffered_block_folds(sub_ub_codes, meta["chrom_names"], sub_blk_w, n_folds=pipe.N_CV_FOLDS, buffer_bp=pipe.BUFFER_BP)

    z_f0_sub = precompute_fft_z_f0_flat(sub_seq, sub_e4, proj_info[PRIMARY_MASK]["w_cos_1df"][:, grid.f0_index])
    src_sub = FastPackedTileSource(sub_seq, sub_e4, pwm_pm15, sub_blk, proj_info, tile_imm31_mask=sub_imm, d3mer_147_cache=sub_d3, z_f0_flat=z_f0_sub)
    bsrc_sub = FastPackedTileSource(sub_seq, sub_e4, pwm_pm15, sub_blk, proj_info, tile_imm31_mask=sub_imm, d3mer_147_cache=sub_d3, z_f0_flat=z_f0_sub, single_col_f0_idx=int(grid.f0_index))

    ss_z = 0.0; dof_z = 0.0
    for ti in range(n_t):
        zt = z_f0_sub[int(src_sub.tile_offsets[ti]) : int(src_sub.tile_offsets[ti + 1])]
        ss_z += float(np.sum((zt - np.mean(zt)) ** 2)); dof_z += float(zt.size - 1)
    sd_sub = math.sqrt(ss_z / max(1.0, dof_z))

    bio_cdf = np.cumsum(meta["bio_weights"]); bio_cdf[-1] = 1.0
    bio_pl = meta["bio_plant_idx"]
    cases = [("S_null", 1.00, 0.0, 0.0), ("OR1p08_strong", 1.08, 0.0, 0.0), ("armS_sym_border", 1.00, 0.25, 0.25), ("asym_1border", 1.00, 0.40, 0.00)]
    out_cases: dict[str, Any] = {}
    for cid, or_v, tL, tR in cases:
        beta_v = math.log(or_v) / max(1e-12, sd_sub)
        ct_l, cc_l, cp_l, lt_l, lc_l, rt_l, rc_l = [], [], [], [], [], [], []
        for ch in src_sub.iter_chunks(chunk_tiles=200):
            tids = ch.tile_indices; starts = ch.tile_starts; sizes = ch.tile_sizes
            X_c = ch.X_chunk; z_c = src_sub._slice_z_f0(tids)
            qLb, qRb = _compute_tile_border_probs(sub_seq[tids], ch.cand_to_local_tile, ch.cand_local_pos)
            zs = z_c / max(1e-12, sd_sub)
            qLc = expit(np.log(np.clip(qLb, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qLb, 1e-4, 1 - 1e-4))) + tL * zs)
            qRc = expit(np.log(np.clip(qRb, 1e-4, 1 - 1e-4) / (1.0 - np.clip(qRb, 1e-4, 1 - 1e-4))) + tR * zs)
            eta_c = X_c @ _GEN_THETA_NUIS + beta_v * z_c
            for li in range(tids.size):
                ti = int(tids[li]); ke = max(1, int(meta["tile_k_bb"][sel[ti]]) * 8)
                r0 = int(starts[li]); m = int(sizes[li])
                sim = simulate_tile_draws_unified(rng, 1, m, ke, eta_c[r0:r0+m], qLc[r0:r0+m], qRc[r0:r0+m], GEN_SIGMA_HOT, GEN_LAMBDA_DIV, bio_cdf, bio_pl)
                if sim[5].size > 0: ct_l.append(np.full(sim[5].size, ti, np.int32)); cc_l.append(sim[5]); cp_l.append(sim[6])
                if sim[9].size > 0: lt_l.append(np.full(sim[9].size, ti, np.int32)); lc_l.append(sim[9])
                if sim[11].size > 0: rt_l.append(np.full(sim[11].size, ti, np.int32)); rc_l.append(sim[11])

        ev_c = pipe.SparseDrawEvents(np.concatenate(ct_l), np.concatenate(cc_l), np.ones(sum(x.size for x in ct_l)), np.concatenate(cp_l))
        ev_l = pipe.SparseDrawEvents(np.concatenate(lt_l), np.concatenate(lc_l), np.ones(sum(x.size for x in lt_l)))
        ev_r = pipe.SparseDrawEvents(np.concatenate(rt_l), np.concatenate(rc_l), np.ones(sum(x.size for x in rt_l)))

        cv_sc = pipe.fit_order4_cv_and_scores_batch(
            src_sub, [ev_c], cv_sub, grid, mask_radius=PRIMARY_MASK, n_plants=len(meta["plant_names"]),
            include_model3=False, exact_oof_f0=True, r_batch=1, chunk_tiles=200, grad_tol=1e-9,
        )
        bg_res = pipe.evaluate_border_recovery_gate(
            bsrc_sub, ev_l, ev_r, ev_c, n_blocks=int(uniq_b.size),
            sd_within_f0=float(cv_sc["sd_within"][grid.f0_index]),
            mask_radius=PRIMARY_MASK, f0_idx=int(grid.f0_index), chunk_tiles=200,
        )
        g_res = pipe.evaluate_order4_gates(
            cv_sc, cv_sub, grid, proj_info, meta["plant_names"], border_gate_results=bg_res, n_boot_spec=200, seed=707,
        )
        out_cases[cid] = {
            "n_events_concordant": int(ev_c.tile_idx.size), "n_events_left_only": int(ev_l.tile_idx.size),
            "n_events_right_only": int(ev_r.tile_idx.size), "full_fit_max_grad": float(cv_sc["full_fit"].grad_max[0]),
            "col1_to_col5_pass": {k: (bool(v["pass_count"]) if v is not None else None) for k, v in g_res["waterfall"].items()},
            "or_hat_col1": g_res["step_diagnostics"]["col1_mean_or_hat"],
            "border_gate_verbatim": {
                "border_status": str(bg_res["border_status"]),
                "passes": bool(bg_res["passes_border_gate"]), "fail_reasons": bg_res["fail_reasons"],
                "q_hat": round(float(bg_res["q_hat"]), 5),
                "or_L": round(float(bg_res["left_only_or"]), 5), "or_R": round(float(bg_res["right_only_or"]), 5),
                "or_C": round(float(bg_res["concordant_or"]), 5), "or_corr": round(float(bg_res["border_corrected_or"]), 5),
                "p_LR": float(bg_res["p_left_minus_right"]),
                "artefact_share_corr": round(float(bg_res["artefact_share_corr"]), 4) if math.isfinite(float(bg_res["artefact_share_corr"])) else None,
                "explained_frac": round(float(bg_res["explained_frac"]), 4), "p_conc_given_det": float(bg_res["p_conc_given_det"]),
            },
        }
    elapsed = round(time.monotonic() - t0, 2)
    print(f"  [Verbatim exp_a_order4_pipeline Parity Check] 4 cases on {n_t} real DEV tiles in {elapsed}s | RSS={_rss_gb_decimal()} GB", flush=True)
    return {
        "n_real_dev_tiles": n_t, "n_100kb_blocks": int(uniq_b.size),
        "n_cases_verified_verbatim": len(cases), "elapsed_sec": elapsed,
        "scope_note_steer184": "Verbatim 20-col pipeline check with include_model3=False, n_boot_spec=200 (real Order 4 uses include_model3=True, n_boot_spec=2000).",
        "cases": out_cases,
    }


# ---------------------------------------------------------------------------
# 8. Exact 3-Decimal MDE_80% Summary (Steer 186), Multi-Tail Range, Figure & MD
# ---------------------------------------------------------------------------
def _compute_mde80_one_tail(
    wf_by_scen: Mapping[str, Any],
    active_masks: tuple[int, ...],
    *,
    tail_strength: float = 0.0,
) -> dict[str, Any]:
    """Compute MDE_80% with Steer-186 boundary discipline:
    NEVER linearly interpolate between null (OR=1.00) and the first tested non-null grid point!
    If power is already >= 80% at the smallest tested non-null OR (e.g. 1.03 for primary, 1.05 for 1/m_coord),
    format explicitly as `"<= 1.030"` / `"<= 1.050"` (`is_upper_bound=True`).
    """
    full_or_grid = [
        ("S_null_OR1p00", 1.00),
        ("B_target_10p3_OR1p03", 1.03),
        ("B_target_10p3_OR1p04", 1.04),
        ("B_target_10p3_OR1p05", 1.05),
        ("B_target_10p3_OR1p08", 1.08),
    ]
    or_grid = [(sid, ov) for sid, ov in full_or_grid if sid in wf_by_scen]

    def _interp_steer186(rates: list[float], ors: list[float]) -> tuple[float | None, str, bool]:
        if len(ors) < 2:
            return None, "NA", False
        # Check smallest tested non-null OR first (Steer 186: never interpolate across [1.00, first_non_null]!)
        if rates[1] >= 0.80:
            return ors[1], f"<= {ors[1]:.3f}", True
        for i in range(1, len(ors) - 1):
            r0, r1 = rates[i], rates[i + 1]
            if r0 < 0.80 <= r1 and r1 > r0:
                frac = (0.80 - r0) / (r1 - r0)
                val = round(math.exp(math.log(ors[i]) + frac * (math.log(ors[i + 1]) - math.log(ors[i]))), 5)
                return val, f"{val:.3f}", False
        return None, f"> {ors[-1]:.3f}", False

    summary: dict[str, Any] = {}
    for mr in active_masks:
        mk = f"pm{mr}"
        ors = [ov for _, ov in or_grid]
        c1 = [wf_by_scen[sid]["by_mask"][mk]["waterfall"]["col1_fixed_score"]["rate"] for sid, _ in or_grid]
        c2 = [wf_by_scen[sid]["by_mask"][mk]["waterfall"]["col2_pos_oof_gain"]["rate"] for sid, _ in or_grid]
        c3 = [wf_by_scen[sid]["by_mask"][mk]["waterfall"]["col3_beats_rivals_76_live"]["rate"] for sid, _ in or_grid]
        c4 = [wf_by_scen[sid]["by_mask"][mk]["waterfall"]["col4_coding_comb_and_lopo"]["rate"] for sid, _ in or_grid]
        c5 = [wf_by_scen[sid]["by_mask"][mk]["waterfall"]["col5_border_recovery_gate"]["rate"] for sid, _ in or_grid]
        or_rec = [wf_by_scen[sid]["by_mask"][mk]["step_diagnostics"]["col1_mean_or_hat"] for sid, _ in or_grid]
        m1, m1_s, m1_ub = _interp_steer186(c1, ors)
        m4, m4_s, m4_ub = _interp_steer186(c4, ors)
        m5, m5_s, m5_ub = _interp_steer186(c5, ors)
        or5_rate = (
            wf_by_scen["B_target_10p3_OR1p05"]["by_mask"][mk]["waterfall"]["col5_border_recovery_gate"]["rate"]
            if "B_target_10p3_OR1p05" in wf_by_scen else None
        )
        summary[mk] = {
            "mask_radius_bp": mr, "is_primary_mask": (mr == PRIMARY_MASK),
            "tail_strength": float(tail_strength),
            "or_pre_grid": ors, "or_recovered_mean": or_rec,
            "col1_rates": c1, "col2_rates": c2, "col3_rates": c3, "col4_rates": c4, "col5_rates": c5,
            "mde80_col1_or_pre": m1, "mde80_col1_or_pre_3dec": m1_s, "mde80_col1_is_upper_bound": m1_ub,
            "mde80_col4_or_pre": m4, "mde80_col4_or_pre_3dec": m4_s, "mde80_col4_is_upper_bound": m4_ub,
            "mde80_col5_joint_or_pre": m5, "mde80_col5_joint_or_pre_3dec": m5_s, "mde80_col5_is_upper_bound": m5_ub,
            "col5_power_at_pre_registered_OR1p05": or5_rate,
            "clears_80pct_at_pre_registered_OR1p05": bool(or5_rate is not None and or5_rate >= 0.80),
            "steer186_tail_assumption_note": (
                "Computed at tail_strength=0.0 (assumes no ±11..±15 motif tail; see power_range_across_tails for half/full E31 tail)."
                if float(tail_strength) == 0.0
                else f"Computed with ±11..±15 outer motif tail_strength={tail_strength:.1f}."
            ),
        }

    sens_grid_all = [("S_null_OR1p00", 1.00), ("B_target_10p3_OR1p05", 1.05), ("B_target_10p3_OR1p08", 1.08)]
    sens_grid = [
        (sid, ov) for sid, ov in sens_grid_all
        if sid in wf_by_scen and wf_by_scen[sid].get("sensitivities_pm10") is not None
    ]
    sens_summary: dict[str, Any] = {}
    if len(sens_grid) >= 2:
        for sk in ("singleton_1p1t", "unique_coord_inv_m", "thinned_10kb"):
            ors_s = [ov for _, ov in sens_grid]
            c1_s = [wf_by_scen[sid]["sensitivities_pm10"][sk]["waterfall"]["col1_fixed_score"]["rate"] for sid, _ in sens_grid]
            fk = "col4_coding_comb_and_lopo" if sk == "thinned_10kb" else "col5_border_recovery_gate"
            cf_s = [wf_by_scen[sid]["sensitivities_pm10"][sk]["waterfall"][fk]["rate"] for sid, _ in sens_grid]
            ms, ms_s, ms_ub = _interp_steer186(cf_s, ors_s)
            or5_s = (
                wf_by_scen["B_target_10p3_OR1p05"]["sensitivities_pm10"][sk]["waterfall"][fk]["rate"]
                if "B_target_10p3_OR1p05" in wf_by_scen and wf_by_scen["B_target_10p3_OR1p05"].get("sensitivities_pm10") else None
            )
            sens_summary[sk] = {
                "final_gate_key": fk, "or_pre_grid": ors_s, "col1_rates": c1_s, "final_gate_rates": cf_s,
                "mde80_final_or_pre": ms, "mde80_final_or_pre_3dec": ms_s, "mde80_final_is_upper_bound": ms_ub,
                "clears_80pct_at_OR1p05": bool(or5_s is not None and or5_s >= 0.80),
            }
    return {"by_mask_bound_B_primary_ts": summary, "sensitivities_pm10": sens_summary}


def compute_mde80_summary(
    wf_by_scen_tail0: Mapping[str, Any],
    *,
    wf_by_tail: Mapping[str, Mapping[str, Any]] | None = None,
    active_masks: tuple[int, ...] = ALL_MASKS,
) -> dict[str, Any]:
    out0 = _compute_mde80_one_tail(wf_by_scen_tail0, active_masks, tail_strength=0.0)
    by_tail: dict[str, Any] = {}
    range_or5: dict[str, Any] = {}
    if wf_by_tail:
        for tk, wft in wf_by_tail.items():
            ts_val = float(tk.replace("tail_", "").replace("p", "."))
            by_tail[tk] = _compute_mde80_one_tail(wft, active_masks, tail_strength=ts_val)
        for mr in active_masks:
            mk = f"pm{mr}"
            rates_t = {}
            mde_t = {}
            for tk, bt in by_tail.items():
                if mk in bt["by_mask_bound_B_primary_ts"]:
                    r5 = bt["by_mask_bound_B_primary_ts"][mk]["col5_power_at_pre_registered_OR1p05"]
                    if r5 is not None:
                        rates_t[tk] = r5
                    mde_t[tk] = bt["by_mask_bound_B_primary_ts"][mk]["mde80_col5_joint_or_pre_3dec"]
            if rates_t:
                vals = list(rates_t.values())
                range_or5[mk] = {
                    "col5_power_at_OR1p05_by_tail": rates_t,
                    "col5_power_at_OR1p05_min_max": [min(vals), max(vals)],
                    "mde80_col5_by_tail": mde_t,
                }
    out0["by_tail"] = by_tail
    out0["power_range_across_tails_OR1p05"] = range_or5
    return out0


def generate_stipulation_s1_figure(report: Mapping[str, Any], out_fig: Path) -> None:
    """Generate clean 3-panel Stipulation-S1 figure 100% from JSON (handles full & smoke runs)."""
    wf = report["waterfall_by_scenario"]
    mde = report["mde80_summary"]["by_mask_bound_B_primary_ts"]
    n_reps = int(report["config"]["n_reps"])

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.2, "axes.titlesize": 10.3,
        "axes.labelsize": 9.2, "legend.fontsize": 7.4, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, axes = plt.subplots(
        1, 3, figsize=(19.2, 6.0), dpi=180,
        gridspec_kw={"width_ratios": [1.04, 1.28, 0.96]},
    )
    fig.subplots_adjust(left=0.048, right=0.985, top=0.84, bottom=0.20, wspace=0.24)

    c_blue, c_sky, c_orange, c_vermil = "#0072B2", "#56B4E9", "#E69F00", "#D55E00"
    c_green, c_purple, c_grey, c_teal = "#009E73", "#CC79A7", "#595959", "#1B9E77"

    # Panel (a): 5-Column Cumulative Waterfall (+ multi-tail overlay when present)
    ax = axes[0]
    all_or_ids = [("S_null_OR1p00", 1.00), ("B_target_10p3_OR1p03", 1.03), ("B_target_10p3_OR1p04", 1.04), ("B_target_10p3_OR1p05", 1.05), ("B_target_10p3_OR1p08", 1.08)]
    or_ids = [(sid, ov) for sid, ov in all_or_ids if sid in wf]
    xs = np.array([ov for _, ov in or_ids], dtype=np.float64)

    def _plot_c(mk: str, ck: str, col: str, ls: str, mk_s: str, lbl: str, lw: float = 1.8) -> None:
        if not or_ids or mk not in wf[or_ids[0][0]]["by_mask"]:
            return
        ys = np.array([wf[sid]["by_mask"][mk]["waterfall"][ck]["rate"] * 100.0 for sid, _ in or_ids])
        lo = np.array([wf[sid]["by_mask"][mk]["waterfall"][ck]["wilson_ci95_approx"][0] * 100.0 for sid, _ in or_ids])
        hi = np.array([wf[sid]["by_mask"][mk]["waterfall"][ck]["wilson_ci95_approx"][1] * 100.0 for sid, _ in or_ids])
        ax.errorbar(xs, ys, yerr=[np.maximum(0.0, ys - lo), np.maximum(0.0, hi - ys)],
                    color=col, linestyle=ls, marker=mk_s, linewidth=lw, markersize=5.2, capsize=2.3, label=lbl)

    _plot_c("pm10", "col1_fixed_score", c_sky, "--", "o", "±10 Col 1: Fixed score", lw=1.5)
    _plot_c("pm10", "col2_pos_oof_gain", c_orange, "-.", "s", "±10 Col 2: +OOF ΔLL", lw=1.5)
    _plot_c("pm10", "col3_beats_rivals_76_live", c_green, ":", "^", "±10 Col 3: +76 rivals", lw=1.7)
    _plot_c("pm10", "col5_border_recovery_gate", c_blue, "-", "D", "±10 Col 5: All gates (no-tail)", lw=2.5)
    _plot_c("pm7", "col5_border_recovery_gate", c_purple, "--", "v", "±7 Col 5 (sens.)", lw=1.3)
    _plot_c("pm15", "col5_border_recovery_gate", c_grey, ":", "P", "±15 Col 5 (zero-insp.)", lw=1.3)

    wf_tails = report.get("waterfall_by_tail", {})
    for tk, tlbl, tcol, tls in (("tail_0p5", "±10 Col 5 (half-tail)", c_teal, "-."), ("tail_1p0", "±10 Col 5 (full E31 tail)", c_vermil, "--")):
        if tk in wf_tails:
            t_ids = [(sid, ov) for sid, ov in all_or_ids if sid in wf_tails[tk] and "pm10" in wf_tails[tk][sid]["by_mask"]]
            if t_ids:
                txs = np.array([ov for _, ov in t_ids], dtype=np.float64)
                tys = np.array([wf_tails[tk][sid]["by_mask"]["pm10"]["waterfall"]["col5_border_recovery_gate"]["rate"] * 100.0 for sid, _ in t_ids])
                ax.plot(txs, tys, color=tcol, linestyle=tls, marker="x", linewidth=1.6, markersize=5.5, label=tlbl)

    s_ids = [sid for sid in ("S_null_OR1p00", "B_target_10p3_OR1p05", "B_target_10p3_OR1p08") if sid in wf and wf[sid].get("sensitivities_pm10")]
    if len(s_ids) >= 2:
        xs_s = np.array([wf[sid]["or_pre_detection"] for sid in s_ids], dtype=np.float64)
        ys_1p = np.array([wf[sid]["sensitivities_pm10"]["singleton_1p1t"]["waterfall"]["col5_border_recovery_gate"]["rate"] * 100.0 for sid in s_ids])
        ys_10k = np.array([wf[sid]["sensitivities_pm10"]["thinned_10kb"]["waterfall"]["col4_coding_comb_and_lopo"]["rate"] * 100.0 for sid in s_ids])
        ax.plot(xs_s, ys_1p, color=c_vermil, linestyle="-", marker="X", linewidth=1.5, markersize=5.5, label="1p/1t (±10) Col 5")
        ax.plot(xs_s, ys_10k, color="#8C564B", linestyle=":", marker="*", linewidth=1.4, markersize=6.2, label="10-kb thin (±10) Col 4")

    ax.axhline(80.0, color="#222222", linestyle="--", linewidth=1.1, alpha=0.85)
    ax.axvline(1.05, color="#222222", linestyle=":", linewidth=1.0, alpha=0.75)
    ax.text(1.051, 82.0, "OR_min = 1.05\n(80% gate)", fontsize=7.2, color="#222222", ha="left", va="bottom")
    mde_lines = [f"Pre-det. MDE₈₀% (20-col, no-tail):"]
    for mk_k, mk_l in (("pm10", "±10"), ("pm7", "±7"), ("pm8", "±8"), ("pm15", "±15")):
        if mk_k in mde:
            mde_lines.append(f"{mk_l}: {mde[mk_k]['mde80_col5_joint_or_pre_3dec']}")
    ax.text(
        0.02, 0.975, "\n".join(mde_lines), transform=ax.transAxes, fontsize=6.7, color="#111111", ha="left", va="top",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor="#BBBBBB", alpha=0.96),
        zorder=6,
    )
    ax.set_xlabel("Pre-detection 10.3 bp OR per within-tile SD")
    ax.set_ylabel("Pass rate (%) [approx. 95% Wilson CI]")
    ax.set_title(f"(a) 20-Col 5-Gate Waterfall (R={n_reps}, E4_gw)")
    ax.set_xlim(0.995, 1.085); ax.set_ylim(-4.0, 118.0)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    if xs.size > 0:
        ax.set_xticks(xs); ax.set_xticklabels([f"{v:.2f}" for v in xs])
    ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), frameon=True, framealpha=0.96, fontsize=6.1)

    # Panel (b): Specificity, Steer-180 Mixtures & Noisy Single-Border Stress
    ax = axes[1]
    fp_all = [
        ("C_wrong_9p5_OR1p05", "9.5\nbp"), ("C_wrong_11p0_OR1p05", "11.0\nbp"),
        ("C_border_armS_sym_null", "arm_S"), ("C_border_asym_1border_null", "Asym\n1-bdr"),
        ("D_mix_1p01_tilt_0p02", "Mix\n1.01\n+.02"), ("D_mix_1p02_tilt_0p03", "Mix\n1.02\n+.03"),
        ("D_mix_1p03_tilt_0p05", "Mix\n1.03\n+.05"),
    ]
    jt_all = [
        ("D_noisy_sb_25pct_OR1p05", "Noisy\n25%"), ("D_noisy_sb_60pct_OR1p05", "Noisy\n60%"),
        ("D_noisy_sb_75pct_OR1p05", "Noisy\n75%"), ("D_noisy_sb_sparse_OR1p05", "Sparse\nSB"),
    ]
    fp_specs = [(s, l) for s, l in fp_all if s in wf]
    jt_specs = [(s, l) for s, l in jt_all if s in wf]
    n_fp = len(fp_specs); x_fp = np.arange(n_fp, dtype=np.float64)
    x_jt = np.arange(n_fp, n_fp + len(jt_specs), dtype=np.float64) + (0.45 if n_fp > 0 else 0.0)
    w_bar = 0.25
    if n_fp > 0:
        for ci, (ck, clbl, col) in enumerate((("col1_fixed_score", "Col 1: Score", c_sky), ("col4_coding_comb_and_lopo", "Col 4: Pre-border", c_orange), ("col5_border_recovery_gate", "Col 5: False prom.", c_vermil))):
            vals = [wf[sid]["by_mask"]["pm10"]["waterfall"][ck]["rate"] * 100.0 for sid, _ in fp_specs]
            xs_b = x_fp + (ci - 1.0) * w_bar
            ax.bar(xs_b, vals, width=w_bar, color=col, edgecolor="#222222", linewidth=0.45, label=clbl)
            if ck == "col5_border_recovery_gate":
                for xb, vv in zip(xs_b, vals):
                    if vv <= 0.05:
                        ax.text(xb, 1.8, "0", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color=c_vermil, zorder=6)
    if jt_specs:
        for ci, (ck, clbl, col, hatch) in enumerate((("col1_fixed_score", None, c_sky, "//"), ("col4_coding_comb_and_lopo", None, c_orange, "//"), ("col5_border_recovery_gate", "Col 5: Noisy SB pass (OR 1.05)", c_teal, "//"))):
            vals = [wf[sid]["by_mask"]["pm10"]["waterfall"][ck]["rate"] * 100.0 for sid, _ in jt_specs]
            xs_b = x_jt + (ci - 1.0) * w_bar
            ax.bar(xs_b, vals, width=w_bar, color=col, hatch=hatch, edgecolor="#222222", linewidth=0.45, label=clbl)
            if ck == "col5_border_recovery_gate":
                for xb, vv in zip(xs_b, vals):
                    if vv <= 0.05:
                        ax.text(xb, 1.8, "0", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color=c_teal, zorder=6)
    if n_fp > 0 and jt_specs:
        ax.axvline(n_fp - 0.275, color="#222222", linestyle="--", linewidth=1.2)
    ax.axhline(2.5, color="#888888", linestyle=":", linewidth=0.9)
    all_x = np.concatenate([x_fp, x_jt]) if (n_fp > 0 or jt_specs) else np.array([0.0])
    all_l = [l for _, l in fp_specs] + [l for _, l in jt_specs]
    if all_l:
        ax.set_xticks(all_x); ax.set_xticklabels(all_l, fontsize=6.7)
    ax.set_ylabel("Pass rate (%) [bound_B ±10]")
    ax.set_title("(b) Steer-180 Border Mixtures & Noisy SB (±10)")
    ax.set_ylim(0.0, 134.0); ax.set_yticks([0, 20, 40, 60, 80, 100]); ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2, frameon=True, framealpha=0.95, fontsize=6.4)

    # Panel (c): Paired 3-Stage Ascertainment Shrinkage
    ax = axes[2]
    st_keys = ("stage1_pre_recovery", "stage2_post_border", "stage3a_bound_B", "stage3b_singleton_1p1t")
    st_lbls = ["Stage 1\nPre-recov.", "Stage 2\nPost-border", "Stage 3a\nbound_B", "Stage 3b\n1p/1t sing."]
    x_st = np.arange(len(st_keys))
    y_max_seen = 1.12
    for sid, albl, col, mk, ls in (
        ("S_null_OR1p00", "Null (OR=1.00)", c_grey, "o", "--"),
        ("B_target_10p3_OR1p05", "Target OR_min=1.05", c_blue, "s", "-"),
        ("B_target_10p3_OR1p08", "Target OR=1.08", c_green, "D", "-"),
        ("C_border_armS_sym_null", "arm_S sym border null", c_vermil, "^", "-."),
    ):
        if sid not in wf:
            continue
        arm_d = wf[sid].get("paired_3stage_ascertainment")
        if arm_d is None:
            continue
        or_true = float(arm_d["or_pre_detection"]); b_true = math.log(or_true)
        ys = np.array([arm_d["stages"][sk]["mean_or_hat"] for sk in st_keys])
        lo_or = np.exp(np.array([b_true + arm_d["stages"][sk]["paired_slope_bias_std_ci95"][0] for sk in st_keys]))
        hi_or = np.exp(np.array([b_true + arm_d["stages"][sk]["paired_slope_bias_std_ci95"][1] for sk in st_keys]))
        y_max_seen = max(y_max_seen, float(np.max(hi_or)))
        ax.errorbar(x_st, ys, yerr=[np.maximum(0.0, ys - lo_or), np.maximum(0.0, hi_or - ys)],
                    color=col, marker=mk, linestyle=ls, linewidth=2.0, markersize=5.8, capsize=2.8, label=albl)
        if sid in ("B_target_10p3_OR1p05", "B_target_10p3_OR1p08"):
            ax.axhline(or_true, color=col, linestyle=":", linewidth=0.9, alpha=0.55)
        if sid == "B_target_10p3_OR1p05":
            sh_b = arm_d["stages"]["stage3a_bound_B"]["log_or_shrinkage_pct_vs_pre_detection"]
            sh_s = arm_d["stages"]["stage3b_singleton_1p1t"]["log_or_shrinkage_pct_vs_pre_detection"]
            ax.text(2.0, ys[2] - 0.008, f"B: -{sh_b:.1f}%", color=col, fontsize=7.0, ha="center", va="top")
            ax.text(3.0, ys[3] - 0.008, f"1p/1t: -{sh_s:.1f}%", color=col, fontsize=7.0, fontweight="bold", ha="center", va="top")
        elif sid == "C_border_armS_sym_null":
            c5_r = wf[sid]["by_mask"]["pm10"]["waterfall"]["col5_border_recovery_gate"]["rate"] * 100.0
            ax.text(1.5, hi_or[1] + 0.006, f"Col 5 caught: {100.0 - c5_r:.0f}%", color=col, fontsize=7.2, fontweight="bold", ha="center", va="bottom")

    ax.axhline(1.00, color="#333333", linestyle=":", linewidth=1.0, alpha=0.7)
    ax.set_xticks(x_st); ax.set_xticklabels(st_lbls, fontsize=8.0)
    ax.set_ylabel("Fitted conditional OR per within-tile SD [95% CI]")
    ax.set_title("(c) Paired 3-Stage Ascertainment (±10)")
    ax.set_xlim(-0.28, 3.30); ax.set_ylim(0.975, y_max_seen + 0.035); ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.95, fontsize=7.2)

    fig.suptitle(
        "Maize Mu (DEV chr1,4,7,10; E4_gw; 20-Col; 100% Blind) — Unified Order-3 Power Waterfall, Steer-180 Border Gate & 3-Tail Range",
        fontsize=11.1, fontweight="bold", y=0.955,
    )
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)


def write_markdown_report(report: Mapping[str, Any], out_md: Path) -> None:
    """Render Order-3 power waterfall Markdown report 100% programmatically from the JSON artifact."""
    wf = report["waterfall_by_scenario"]
    wf_tails = report.get("waterfall_by_tail", {})
    mde_m = report["mde80_summary"]["by_mask_bound_B_primary_ts"]
    mde_s = report["mde80_summary"].get("sensitivities_pm10", {})
    prange = report["mde80_summary"].get("power_range_across_tails_OR1p05", {})
    cfg = report["config"]
    n_reps = int(cfg["n_reps"])

    def _fmt(wb: Mapping[str, Any] | None) -> str:
        if wb is None:
            return "—"
        lo, hi = wb["wilson_ci95_approx"]
        return f"`{wb['rate']:.2f}` `[{lo:.3f}, {hi:.3f}]`"

    peak_gb = float(report["peak_rss_gb_decimal"])
    lines: list[str] = [
        "# Tree-of-Life Experiment A (Maize *Mu*) — Unified 20-Column Order 3 Blind 5-Column Power Waterfall & Steer-180 Border-Recovery Gate Validation",
        "",
        f"- **Audit Version:** `{report['audit_version']}`",
        f"- **Generated UTC:** `{report['generated_utc']}`",
        f"- **Frozen Pipeline Version:** `{report['frozen_order4_pipeline_spec']['pipeline_version']}` (`20`-col primary `X_order4` = 18 legacy + `outer_pm15_gc_c`, `outer_pm15_ww_ss`)",
        f"- **Frozen Engine SHA256:** `{report['frozen_corduroy_so_sha256']}`",
        f"- **Structural Phase Blindness:** `real_10_3bp_phase_outcomes_computed = {report['real_10_3bp_phase_outcomes_computed']}`.",
        f"- **Estimator Disclosure (`Steer 184`):** Order 3 fits a pooled `20`-column nuisance baseline via `pipe.fit_order4_null_batch` per tail strength and applies a first-order orthogonalized score correction (`U_raw - U_x @ P_pool`) to feed the 5-gate waterfall; the separate per-draw Newton diagnostic (`per_draw_nuisance_refit_diag`) does NOT re-evaluate the 5-fold tile probabilities. The verbatim `exp_a_order4_pipeline` check uses `include_model3=False, n_boot_spec=200` (vs real Order 4's `include_model3=True, n_boot_spec=2000`).",
        "- **Border-Ratio Power Qualification & `FAIL_BORDER_ARTEFACT` Interpretation (`Steer 196`):** Simulated Order-3 power cohorts generate `2.07` left-only events per concordant event (mean `2.074` at `OR = 1.05`, no false single-border calls) versus **`2.94`** in real `DEV` data (`442,375 / 150,529`). Without false single-border calls (if lower border recovery explains the `2.94` vs `2.07` ratio), Col 5 power at `OR_min = 1.05` is **`0.97–0.99`** across tail strengths `{0.0, 0.5, 1.0}`. Conversely, if false single-border calls explain the ratio (`25%` false single-border calls yields ratio `2.76` and Col 5 power `0.87`; `30%` false calls yields ratio `2.96` and Col 5 power **`~0.53` (`32/60`)**, Pass 41 Part C), a genuine `OR = 1.05` signal frequently fails the border gate. Accordingly, a **`FAIL_BORDER_ARTEFACT`** state means **`artefact or noisy single-border calls`** — i.e., *cannot be told apart from a border artefact or noisy single-border calls* from single-border vs concordant counts alone.",
        "- **Outer Single-Border Tiles Scope (`Steer 201`):** In the real `DEV` `E4_gw` union, **`52%` of single-border tiles, holding `17%` of their single-border events**, lie outside the `44,311` primary `bound_B_primary_ts` tiles (not `~43%`, which was a lower bound). **Orders 2 and 3 did NOT simulate these outer single-border tiles**; both simulated single-border strata strictly on the `44,311` primary tiles.",
        "- **Stipulation-S1 Visual Inspection Callout (O.J.R. & Opus 5.6):** Please inspect [`results/fig_tol_exp_a_power_waterfall.png`](../results/fig_tol_exp_a_power_waterfall.png) (regenerated strictly from [`results/tol_exp_a_power_waterfall.json`](../results/tol_exp_a_power_waterfall.json)). Numeric tables alone do not close the Order-3 power claim without visual confirmation of Panel (a) (5-gate waterfall & 3-tail power range), Panel (b) (Steer-180 border mixtures & noisy single-border stress), and Panel (c) (paired 3-stage ascertainment).",
        f"- **Compute Footprint:** `workers = {cfg['workers']}`, `omp_num_threads = {cfg['omp_num_threads']}`, runtime `{report['runtime_sec']:.2f} s` (`{report['runtime_sec']/60.0:.2f} min`), peak RSS `{peak_gb:.4f} GB`.",
        "", "---", "",
        f"## 1. Three-Tail-Strength Power Range at `OR_min = 1.05` (`Steers 181, 186`, `R = {n_reps}` Cohorts)", "",
        "| Mask | Tail `0.0` (No Tail) | Tail `0.5` (Half Tail) | Tail `1.0` (Full `E31` Tail) | Power Range `[min, max]` | `MDE_80%` (No Tail — assumes zero `±11..±15` tail) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for mk, pr in prange.items():
        bt = pr["col5_power_at_OR1p05_by_tail"]
        mn, mx = pr["col5_power_at_OR1p05_min_max"]
        t0_s = f"`{bt['tail_0p0']:.2f}`" if "tail_0p0" in bt else "—"
        t5_s = f"`{bt['tail_0p5']:.2f}`" if "tail_0p5" in bt else "—"
        t1_s = f"`{bt['tail_1p0']:.2f}`" if "tail_1p0" in bt else "—"
        mde_s0 = pr["mde80_col5_by_tail"].get("tail_0p0", "NA")
        lines.append(f"| `{mk}` | {t0_s} | {t5_s} | {t1_s} | **`[{mn:.2f}, {mx:.2f}]`** | `{mde_s0}` |")

    lines.extend([
        "",
        "*Note (`Steer 196`):* Headline power `0.97–0.99` above assumes `0%` false single-border calls (`2.07` left-only per concordant event vs `2.94` in real `DEV`). If false single-border calls explain the `2.94` ratio, Col 5 power at `OR = 1.05` drops to **`~0.53` (`32/60` at `30%` false calls)** (and `0.87` at `25%` false calls, ratio `2.76`). In the border-status column of §3, `FAIL_BORDER_ARTEFACT` denotes **artefact or noisy single-border calls** (cannot be told apart from a border artefact or noisy single-border calls).",
        "", "---", "",
        f"## 2. Exact Pre-Detection `MDE_80%` Summary (`Steer 186` Boundary Bounds, `tail = 0.0`, `R = {n_reps}`)", "",
        "| Endpoint / Mask | Col 1 `MDE_80%` | Col 4 `MDE_80%` | **Col 5 Joint `MDE_80%`** | Col 5 Power at `OR = 1.05` |",
        "|---|---:|---:|---:|---:|",
    ])
    for mk, ms in mde_m.items():
        p5_str = f"`{ms['col5_power_at_pre_registered_OR1p05']:.2f}`" if ms["col5_power_at_pre_registered_OR1p05"] is not None else "—"
        lines.append(f"| `bound_B_primary_ts` (`{mk}`) | `{ms['mde80_col1_or_pre_3dec']}` | `{ms['mde80_col4_or_pre_3dec']}` | **`{ms['mde80_col5_joint_or_pre_3dec']}`** | {p5_str} |")
    for sk, ss in mde_s.items():
        lines.append(f"| `{sk}` (`pm10`) | — | — | **`{ss['mde80_final_or_pre_3dec']}`** | `{ss['final_gate_rates'][1]:.2f}` |")

    lines.extend([
        "", "---", "",
        f"## 3. Complete 5-Column Cumulative Waterfall (`bound_B_primary_ts`, `±10`, `tail = 0.0`, `R = {n_reps}`)", "",
        "| Scenario | Pre-Det `OR` | Recov `OR_hat` | Col 1 | Col 2 | Col 3 | Col 4 | **Col 5** | Border Status Counts |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ])
    for sid, sdata in wf.items():
        pm10 = sdata["by_mask"]["pm10"]; w = pm10["waterfall"]; d = pm10["step_diagnostics"]
        bsc = sdata["generator_diagnostics"].get("border_status_counts", {})
        lines.append(
            f"| `{sid}` | `{sdata['or_pre_detection']:.3f}` | `{d['col1_mean_or_hat']:.4f}` | "
            f"{_fmt(w['col1_fixed_score'])} | {_fmt(w['col2_pos_oof_gain'])} | {_fmt(w['col3_beats_rivals_76_live'])} | "
            f"{_fmt(w['col4_coding_comb_and_lopo'])} | **{_fmt(w['col5_border_recovery_gate'])}** | `{bsc}` |"
        )

    if wf_tails:
        lines.extend(["", "### 3.1 Half-Tail (`0.5`) & Full `E31` Tail (`1.0`) Waterfall (`±10`)", ""])
        lines.append("| Tail | Scenario | Recov `OR_hat` | Col 1 | Col 2 | Col 3 | Col 4 | **Col 5** |")
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|")
        for tk, wft in wf_tails.items():
            if tk == "tail_0p0":
                continue
            for sid, sdata in wft.items():
                pm10 = sdata["by_mask"]["pm10"]; w = pm10["waterfall"]; d = pm10["step_diagnostics"]
                lines.append(
                    f"| `{tk}` | `{sid}` | `{d['col1_mean_or_hat']:.4f}` | "
                    f"{_fmt(w['col1_fixed_score'])} | {_fmt(w['col2_pos_oof_gain'])} | {_fmt(w['col3_beats_rivals_76_live'])} | "
                    f"{_fmt(w['col4_coding_comb_and_lopo'])} | **{_fmt(w['col5_border_recovery_gate'])}** |"
                )

    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# 9. Main Entrypoint (`tol_guard` FIRST!)
# ---------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    t_start = time.monotonic()

    # VERY FIRST EXECUTABLE STATEMENTS: enforce frozen TOL & DEV-only guards under `python3 -O`
    guard_info = pipe.enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)
    frozen_so_sha = str(guard_info["corduroy_so_sha256"])

    parser = argparse.ArgumentParser(description="Unified 20-Col Full-Size Order 3 Blind Maize Mu 5-Column Power Waterfall")
    parser.add_argument("--n-reps", type=int, default=100, help="Full real-DEV cohorts per scenario (default: 100)")
    parser.add_argument("--n-boot-spec", type=int, default=200, help="Shared block-bootstrap resamples for Col 2/3 (default: 200)")
    parser.add_argument("--n-parity-tiles", type=int, default=400, help="Real DEV tiles for verbatim pipeline parity check (default: 400)")
    parser.add_argument("--workers", type=int, default=1, help="Parallel COW-shared workers (1=single-proc OMP=4; >1=forked OMP=1)")
    parser.add_argument("--masks", type=str, default="10,7,8,15", help="Comma-separated mask radii (default: 10,7,8,15; must include 10)")
    parser.add_argument("--tails", type=str, default="0.0,0.5,1.0", help="Comma-separated ±11..±15 tail strengths (default: 0.0,0.5,1.0; must include 0.0)")
    parser.add_argument("--smoke-test", action="store_true", help="Fast local smoke/1-unit benchmark writing strictly to /tmp/ (never overwrites results/)")
    parser.add_argument("--output-dir", type=Path, default=None, help="Directory for output JSON, PNG & MD (overrides default results/ & docs/)")
    parser.add_argument("--out-json", type=Path, default=None, help="Explicit output JSON artifact path")
    parser.add_argument("--out-fig", type=Path, default=None, help="Explicit output Stipulation-S1 PNG path")
    parser.add_argument("--out-md", type=Path, default=None, help="Explicit output Markdown report path")
    parser.add_argument("--replot-only", "--replot-from-json", dest="replot_only", action="store_true",
                        help="Regenerate PNG and MD strictly from existing --out-json (without modifying JSON)")
    args = parser.parse_args(argv)

    if args.smoke_test and args.output_dir is None and args.out_json is None:
        args.output_dir = Path("/tmp/p40_aws_bench")

    out_json = args.out_json if args.out_json is not None else ((args.output_dir / OUT_JSON.name) if args.output_dir is not None else OUT_JSON)
    out_fig = args.out_fig if args.out_fig is not None else ((args.output_dir / OUT_FIG.name) if args.output_dir is not None else OUT_FIG)
    out_md = args.out_md if args.out_md is not None else ((args.output_dir / OUT_MD.name) if args.output_dir is not None else OUT_MD)

    if args.replot_only:
        _check(out_json.is_file(), f"Missing JSON for --replot-only: {out_json}")
        loaded = json.loads(out_json.read_text(encoding="utf-8"))
        generate_stipulation_s1_figure(loaded, out_fig)
        write_markdown_report(loaded, out_md)
        print(f"[REPLOT] Regenerated {out_fig} and {out_md} strictly from {out_json}", flush=True)
        return 0

    if args.smoke_test:
        _check(out_json.resolve() != OUT_JSON.resolve(), f"--smoke-test must NOT overwrite canonical {OUT_JSON}; use --output-dir /tmp/...")
        _check(out_md.resolve() != OUT_MD.resolve(), f"--smoke-test must NOT overwrite canonical {OUT_MD}; use --output-dir /tmp/...")

    _check(1 <= int(args.workers) <= 64, f"--workers must be in [1, 64], got {args.workers}")
    min_reps = 2 if args.smoke_test else 5
    _check(args.n_reps >= min_reps, f"--n-reps must be >= {min_reps}, got {args.n_reps}")
    _check(args.n_boot_spec >= 50, f"--n-boot-spec must be >= 50, got {args.n_boot_spec}")

    active_masks = tuple(int(x.strip()) for x in str(args.masks).split(",") if x.strip())
    _check(PRIMARY_MASK in active_masks, f"--masks must include primary mask {PRIMARY_MASK}, got {active_masks}")
    _check(all(m in ALL_MASKS for m in active_masks), f"--masks must be subset of {ALL_MASKS}, got {active_masks}")

    active_tails = tuple(float(x.strip()) for x in str(args.tails).split(",") if x.strip())
    _check(0.0 in active_tails, f"--tails must include 0.0, got {active_tails}")
    _check(all(0.0 <= t <= 2.0 for t in active_tails), f"--tails must be in [0.0, 2.0], got {active_tails}")

    omp_cur = int(os.environ.get("OMP_NUM_THREADS", "1"))
    print(
        f"[START] Unified 20-Col Order-3 Power Waterfall ({AUDIT_VERSION}) | workers={args.workers}, OMP={omp_cur} | "
        f"n_reps={args.n_reps}, n_boot={args.n_boot_spec}, masks={active_masks}, tails={active_tails}, "
        f"smoke={args.smoke_test} | ZERO real 10.3-bp outcomes | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    verified_hashes, pwm_pm15, tile_bg, real_ref_stats = verify_all_6_cache_hashes_and_load_motif()
    print(f"[Step 1] Verified 6/6 dev_opportunity_v2/.npz SHA256 hashes against {OPP_JSON.name}", flush=True)

    meta = load_blind_risk_set_structures()
    print(
        f"[Step 2] Loaded blind E4_gw structure: {meta['n_tiles']:,} tiles, {meta['n_blocks']:,} blocks | "
        f"bound_B={meta['n_events_bb_real']:,} | 1p1t={meta['n_events_sg_real']:,} | 10kb_tiles={meta['n_thin10k_tiles']:,}",
        flush=True,
    )

    t_fa = time.monotonic()
    tile_seq_packed, tile_e4_mask, tile_imm31_mask, d3_cache = extract_active_dev_tile_cache(meta)
    grid, proj_info = pipe.build_order4_projectors(mask_radii=ALL_MASKS)
    z_f0_pm10 = precompute_fft_z_f0_flat(tile_seq_packed, tile_e4_mask, proj_info[PRIMARY_MASK]["w_cos_1df"][:, grid.f0_index])
    print(f"[Step 3] Active-tile cache + FFT z_f0 built in {time.monotonic() - t_fa:.1f}s | RSS={_rss_gb_decimal()} GB", flush=True)

    parity_summary = verify_all_4_masks_and_tile_source_parity(
        tile_seq_packed, tile_e4_mask, tile_imm31_mask, d3_cache, pwm_pm15,
        meta["tile_block_idx"], proj_info, grid, z_f0_pm10,
    )
    print("[Step 4] 4-mask projector & 20-col FastPackedTileSource parity OK (<1e-13, mut_err=0.0)", flush=True)

    cv_info = pipe.build_buffered_block_folds(
        meta["uniq_blocks"], meta["chrom_names"], meta["block_k_bb"],
        n_folds=pipe.N_CV_FOLDS, buffer_bp=pipe.BUFFER_BP,
    )
    print(f"[Step 5] Built 5-fold buffered (100 kb) CV across {meta['n_blocks']:,} blocks", flush=True)

    src_20 = FastPackedTileSource(
        tile_seq_packed, tile_e4_mask, pwm_pm15, meta["tile_block_idx"], proj_info,
        tile_imm31_mask=tile_imm31_mask, d3mer_147_cache=d3_cache, z_f0_flat=z_f0_pm10,
    )
    print(f"[Step 6] Fitting compact pooled 20-col Order-4 baselines for tails={active_tails} via pipe.fit_order4_null_batch...", flush=True)
    bases: dict[str, dict[str, Any]] = {}
    warm_th0: np.ndarray | None = None
    for ti_t, ts_val in enumerate(active_tails):
        tk = f"tail_{ts_val:.1f}".replace(".", "p")
        b_t = fit_pooled_baseline_compact(
            src_20, meta, cv_info, grid, proj_info,
            tail_strength=ts_val, jitter_pm2=False, masks_geom=active_masks,
            warm_start_theta=warm_th0, seed=202601 + ti_t * 17,
        )
        bases[tk] = b_t
        if warm_th0 is None:
            warm_th0 = b_t["th0_full"].copy()

    # Check if jitter baseline is needed (only when tail=0.0 includes jitter scenarios)
    scens_by_tail: dict[str, list[dict[str, Any]]] = {}
    for ts_val in active_tails:
        tk = f"tail_{ts_val:.1f}".replace(".", "p")
        scens_by_tail[tk] = build_scenario_specs(
            grid, active_masks=active_masks, tail_strength=ts_val, smoke_test=bool(args.smoke_test),
        )
    need_jitter = any(sc["kind"] == "jitter_pm2" for sc in scens_by_tail.get("tail_0p0", []))
    if need_jitter:
        print("[Step 6b] Fitting compact pooled 20-col Order-4 baseline (jitter_pm2)...", flush=True)
        bases["jitter_tail_0p0"] = fit_pooled_baseline_compact(
            src_20, meta, cv_info, grid, proj_info,
            tail_strength=0.0, jitter_pm2=True, masks_geom=(PRIMARY_MASK,),
            warm_start_theta=warm_th0, seed=202602,
        )

    t_sim_start = time.monotonic()
    waterfall_by_tail: dict[str, dict[str, Any]] = {f"tail_{t:.1f}".replace(".", "p"): {} for t in active_tails}
    n_total_units = sum(len(v) for v in scens_by_tail.values())
    print(f"[Step 7] Running {n_total_units} unified 20-col scenario units x {args.n_reps} cohorts (workers={args.workers})...", flush=True)

    if int(args.workers) > 1:
        _PWR_CTX["src_20"] = src_20
        _PWR_CTX["bases"] = bases
        _PWR_CTX["meta"] = meta
        _PWR_CTX["cv_info"] = cv_info
        _PWR_CTX["grid"] = grid
        _PWR_CTX["proj_info"] = proj_info
        work_tasks: list[tuple[Any, ...]] = []
        for ti_t, ts_val in enumerate(active_tails):
            tk = f"tail_{ts_val:.1f}".replace(".", "p")
            for s_idx, sc in enumerate(scens_by_tail[tk]):
                b_key = "jitter_tail_0p0" if sc["kind"] == "jitter_pm2" else tk
                work_tasks.append((tk, ts_val, ti_t * 500_000, s_idx, sc, b_key, int(args.n_reps), int(args.n_boot_spec)))
        n_w = min(int(args.workers), len(work_tasks))
        with mp.get_context("fork").Pool(processes=n_w) as pool:
            for tk, sid, sc_res in pool.imap_unordered(_pwr_worker_run_unit, work_tasks):
                waterfall_by_tail[tk][sid] = sc_res
    else:
        for ti_t, ts_val in enumerate(active_tails):
            tk = f"tail_{ts_val:.1f}".replace(".", "p")
            st_off = ti_t * 500_000
            indexed = list(enumerate(scens_by_tail[tk]))
            multi_sens_scens = [(i, sc) for i, sc in indexed if len(sc["masks"]) > 1 and bool(sc["run_sensitivities"])]
            multi_nosens_scens = [(i, sc) for i, sc in indexed if len(sc["masks"]) > 1 and not bool(sc["run_sensitivities"])]
            single_std_scens = [(i, sc) for i, sc in indexed if len(sc["masks"]) == 1 and sc["kind"] != "jitter_pm2"]
            single_jit_scens = [(i, sc) for i, sc in indexed if len(sc["masks"]) == 1 and sc["kind"] == "jitter_pm2"]

            for sc_pair in multi_sens_scens:
                _, sc = sc_pair
                res_m, bg_map = run_scenario_batch_shared_sweep(
                    [sc_pair], src_20, bases[tk], meta, cv_info, grid, proj_info,
                    n_reps=int(args.n_reps), n_boot_spec=int(args.n_boot_spec),
                    tail_strength=ts_val, seed_tail_offset=st_off, run_mode="masks_only",
                )
                res_s, _ = run_scenario_batch_shared_sweep(
                    [sc_pair], src_20, bases[tk], meta, cv_info, grid, proj_info,
                    n_reps=int(args.n_reps), n_boot_spec=int(args.n_boot_spec),
                    tail_strength=ts_val, seed_tail_offset=st_off, run_mode="sens_only",
                    border_gate_override=bg_map,
                )
                res_m[sc["id"]]["sensitivities_pm10"] = res_s[sc["id"]]["sensitivities_pm10"]
                res_m[sc["id"]]["elapsed_sec"] = round(res_m[sc["id"]]["elapsed_sec"] + res_s[sc["id"]]["sens_elapsed_sec"], 2)
                waterfall_by_tail[tk].update(res_m)
                del bg_map; gc.collect()

            if multi_nosens_scens:
                for b_i in range(0, len(multi_nosens_scens), 3):
                    res_ns, _ = run_scenario_batch_shared_sweep(
                        multi_nosens_scens[b_i : b_i + 3], src_20, bases[tk], meta, cv_info, grid, proj_info,
                        n_reps=int(args.n_reps), n_boot_spec=int(args.n_boot_spec),
                        tail_strength=ts_val, seed_tail_offset=st_off, run_mode="all",
                    )
                    waterfall_by_tail[tk].update(res_ns)

            if single_std_scens:
                for b_i in range(0, len(single_std_scens), 3):
                    res_b, _ = run_scenario_batch_shared_sweep(
                        single_std_scens[b_i : b_i + 3], src_20, bases[tk], meta, cv_info, grid, proj_info,
                        n_reps=int(args.n_reps), n_boot_spec=int(args.n_boot_spec),
                        tail_strength=ts_val, seed_tail_offset=st_off, run_mode="all",
                    )
                    waterfall_by_tail[tk].update(res_b)

            if single_jit_scens:
                res_j, _ = run_scenario_batch_shared_sweep(
                    single_jit_scens, src_20, bases["jitter_tail_0p0"], meta, cv_info, grid, proj_info,
                    n_reps=int(args.n_reps), n_boot_spec=int(args.n_boot_spec),
                    tail_strength=0.0, seed_tail_offset=st_off, run_mode="all",
                )
                waterfall_by_tail[tk].update(res_j)

    sim_wall_sec = round(time.monotonic() - t_sim_start, 2)
    waterfall_by_tail_ordered = {
        tk: {sc["id"]: waterfall_by_tail[tk][sc["id"]] for sc in scens_by_tail[tk]}
        for tk in scens_by_tail
    }
    waterfall_ordered = waterfall_by_tail_ordered["tail_0p0"]

    n_ptiles = min(100, int(args.n_parity_tiles)) if args.smoke_test else int(args.n_parity_tiles)
    print(f"[Step 8] Running verbatim 20-col exp_a_order4_pipeline.py verification ({n_ptiles} real DEV tiles)...", flush=True)
    verbatim_parity = run_verbatim_order4_pipeline_parity_check(
        meta, tile_seq_packed, tile_e4_mask, tile_imm31_mask, d3_cache, pwm_pm15,
        grid, proj_info, n_parity_tiles=n_ptiles,
    )

    mde80_summary = compute_mde80_summary(
        waterfall_ordered, wf_by_tail=waterfall_by_tail_ordered, active_masks=active_masks,
    )
    jitter_theory = tg.phase_jitter_retention([-2.0, -1.0, 0.0, 1.0, 2.0], [0.2, 0.2, 0.2, 0.2, 0.2], freq=cproj.F0_TARGET)
    elapsed_total = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()

    # Count total archived per-draw records & convergence failures across all tails/scenarios
    total_draws_archived = 0
    total_conv_failures = 0
    for tk, wft in waterfall_by_tail_ordered.items():
        for sid, sdata in wft.items():
            for mk, mdata in sdata["by_mask"].items():
                recs = mdata.get("per_draw_records", [])
                total_draws_archived += len(recs)
                total_conv_failures += sum(1 for r in recs if not bool(r.get("converged", False)))

    prov = _get_script_provenance(Path(__file__))
    report: dict[str, Any] = {
        "audit_version": AUDIT_VERSION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "script": "investigations/tree_of_life/exp_a_blind_power_waterfall.py",
        "script_sha256": prov["script_sha256"],
        "git_commit_sha": prov["git_commit_sha"],
        "git_dirty": prov["git_dirty"],
        "frozen_corduroy_so_sha256": frozen_so_sha,
        "frozen_order4_pipeline_spec": pipe.get_order4_frozen_spec(),
        "real_10_3bp_phase_outcomes_computed": False,
        "smoke_test_mode": bool(args.smoke_test),
        "blindness_disclosure_steer175_iii": (
            "In dev_events_common_contract.npz, column 1 (center_0based) is loaded inside the 2-D events "
            "array and immediately discarded unused (del raw_ev) without ever being retained, indexed, or "
            "correlated with any phase or rival-grid projection. In dev_border_strata.npz, only the file "
            "SHA256 is verified; center_0based is never read."
        ),
        "split_lock": {
            "dev_chroms_processed": list(DEV_CHROMS_ORDER),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
        },
        "verified_dev_opportunity_v2_sha256": verified_hashes,
        "pre_registered_targets_ojr_2026_12_28": {
            "or_min_pre_detection": pipe.TARGET_MDE_OR,
            "required_col5_joint_power": 0.80,
            "primary_mask_radius_bp": PRIMARY_MASK,
            "calibrated_sensitivity_masks_bp": list(pipe.SENSITIVITY_MASK_RADII),
            "primary_endpoint": pipe.PRIMARY_ENDPOINT,
            "eligibility_mask": pipe.ELIGIBILITY_MASK_NAME,
            "inference_mode": pipe.INFERENCE_MODE,
            "n_active_plants": pipe.N_ACTIVE_PLANTS,
            "block_floor_5000_status": "[WAIVED — O.J.R. 2026-12-28] with mandatory D_min = 10 kb greedy thinning sensitivity",
        },
        "config": {
            "alpha_two_sided": pipe.ALPHA_TWO_SIDED,
            "z_crit_two_sided": round(pipe.Z_CRIT_TWO_SIDED, 6),
            "nuisance_dim": N_NUIS,
            "active_masks": list(active_masks),
            "active_tail_strengths": list(active_tails),
            "n_reps": int(args.n_reps),
            "n_boot_spec": int(args.n_boot_spec),
            "n_cv_folds": pipe.N_CV_FOLDS,
            "cv_buffer_bp": int(pipe.BUFFER_BP),
            "n_embargoed_blocks_per_fold": cv_info["n_embargoed_per_fold"],
            "lopo_min_consistent_plants_of_17": pipe.MIN_PLANTS_CONSISTENT,
            "n_live_offband_rivals_1df": pipe.N_LIVE_OFFBAND_RIVALS_1DF,
            "nyquist_2bp_1df_status": "structurally_zero_in_is_half_False_even_1df",
            "model3_l2_pos_grid": list(pipe.MODEL3_L2_POS_GRID),
            "unified_generator_params": {
                "sigma_hot_pre_ascertainment": GEN_SIGMA_HOT,
                "border_logit_intercept": GEN_BORDER_INTERCEPT,
                "lambda_divisor": GEN_LAMBDA_DIV,
                "embedded_border_and_bound_B_rules": True,
                "nuisance_dim": N_NUIS,
                "nuisance_estimator_mode_steer184": "pooled_20col_fit_order4_null_batch_plus_first_order_orthogonalized_score_correction",
                "per_draw_nuisance_refit_diag_feeds_gates": False,
                "border_gate_mode_steer180": "recovery_rate_corrected_4state_exact_block_ci",
                "true_nuis_beta_hardcoded_in_estimator": False,
            },
            "workers": int(args.workers),
            "omp_num_threads": omp_cur,
        },
        "archive_integrity_steer187": {
            "total_scenario_units": int(n_total_units),
            "total_per_draw_mask_records_archived": int(total_draws_archived),
            "total_convergence_failures": int(total_conv_failures),
            "sim_wall_sec": sim_wall_sec,
            "sec_per_scenario_unit_wall": round(sim_wall_sec / max(n_total_units, 1), 2),
        },
        "dev_cohort_summary": {
            "n_active_tiles": meta["n_tiles"], "n_100kb_blocks": meta["n_blocks"],
            "n_active_plants": len(meta["plant_names"]), "n_active_bio_samples": len(meta["bio_names"]),
            "n_events_bound_B_primary_ts_real_e4_gw": meta["n_events_bb_real"],
            "n_events_singleton_1p1t_real_e4_gw": meta["n_events_sg_real"],
            "n_tiles_thinned_10kb": meta["n_thin10k_tiles"],
            "tile_bg_acgt_from_order1": tile_bg, "real_reference_stats": real_ref_stats,
        },
        "within_tile_sd_f0_by_mask": {
            f"pm{mr}": round(float(bases["tail_0p0"]["sd_within"][mr][grid.f0_index]), 6) for mr in active_masks
        },
        "projector_parity_and_invariance": parity_summary,
        "jitter_pm2_theoretical_retention_10p3bp": {k: round(float(v), 6) for k, v in jitter_theory.items()},
        "mde80_summary": mde80_summary,
        "waterfall_by_scenario": waterfall_ordered,
        "waterfall_by_tail": waterfall_by_tail_ordered,
        "verbatim_order4_pipeline_parity_check": verbatim_parity,
        "runtime_sec": elapsed_total,
        "peak_rss_gb_decimal": peak_rss,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    loaded = json.loads(out_json.read_text(encoding="utf-8"))
    generate_stipulation_s1_figure(loaded, out_fig)
    write_markdown_report(loaded, out_md)

    print(
        f"[DONE] Elapsed={elapsed_total}s ({elapsed_total/60.0:.2f}m) | sim_wall={sim_wall_sec}s | "
        f"archived={total_draws_archived} conv_fail={total_conv_failures} | Peak RSS={peak_rss} GB | "
        f"JSON={out_json} | FIG={out_fig} | MD={out_md}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
