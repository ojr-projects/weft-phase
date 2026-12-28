"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 2 Real-DEV-Support
Blind Null Calibration, 3-Comparator Oracle-Fail Suite, Full-Grid Shared Resampling,
and Boundary Score-vs-Refit Parity.

STRICT GOVERNANCE & BLINDNESS CONTRACT:
1. First-line split & lock guards (`tol_guard`) active under `python3 -O` (ZERO AST `assert`s):
   `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY. `VAL_DEV` (`chr2, chr5, chr8`) and
   `VAULT_FINAL` (`chr3, chr6, chr9`) are hard-refused at startup AND in every chromosome,
   FASTA header, and cache loop.
2. 100% BLIND TO REAL `10.3 bp` EVENT OUTCOMES:
   - Verifies SHA256 hashes of all 5 files in `dev_opportunity_v2/` against
     `results/tol_exp_a_blind_opportunity.json`.
   - Column `1` (`center_0based`, real observed Mu coordinates `j_obs`) is NEVER read or
     retained from `dev_events_common_contract.npz`. Only tile/plant/bio-sample structural
     counts and eligibility metadata are extracted.
   - Real empirical `[-15, +15]` motif profile is read from `results/tol_exp_a_blind_opportunity.json`
     (computed strictly inside `[-15, +15]` with zero flanking harmonic transforms).
   - Every outcome `Y_sim` evaluated against `10.3 bp` or the 91-frequency rival grid is
     generated strictly from independent generative null models on the real `DEV` candidate
     supports.
3. Direct reuse of `investigations/tree_of_life/choice_lab/` (`projector.py`, `likelihood.py`,
   `clustered_cv.py`) — zero forks or re-implementations.
4. Compute cap: `<= 4` CPU threads (`OMP_NUM_THREADS=4` single-process or 4 single-threaded
   forked workers), `< 3.5 GB` peak RAM, target runtime `<= 15–20 min`.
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
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

# Prevent OpenBLAS multi-thread fork() deadlock on Linux when using <= 4 forked workers:
# enforce single-threaded BLAS per worker before importing numpy/scipy so total threads <= workers <= 4.
if "--workers" not in sys.argv or (
    "--workers" in sys.argv and sys.argv[sys.argv.index("--workers") + 1] != "1"
):
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
from investigations.tree_of_life.choice_lab.clustered_cv import (
    InFoldStandardizer,
    assign_buffered_block_folds,
    independent_block_bootstrap,
    independent_cluster_sign_flip_test,
    paired_oof_two_way_inference,
    run_three_model_cv,
    simultaneous_specificity_test,
    two_way_sandwich_covariance,
)
from investigations.tree_of_life.choice_lab.likelihood import (
    ChoiceDataset,
    FitNullOnceScanner,
    benchmark_score_vs_refit,
    build_choice_dataset,
    evaluate_dataset_likelihood,
    evaluate_set_state,
    fit_conditional_choice,
    fit_effect_from_model,
)
from investigations.tree_of_life.choice_lab.projector import (
    F0_TARGET,
    MU_MOTIF_SPAN_15BP,
    MU_MOTIF_SPAN_21BP,
    BatchProjector,
    CompetitorGrid,
    build_competitor_grid,
)

# ---------------------------------------------------------------------------
# Constants & Canonical Paths
# ---------------------------------------------------------------------------
DEV_CHROMS_ORDER: tuple[str, ...] = ("chr10", "chr7", "chr4", "chr1")
DEV_CHROMS: frozenset[str] = frozenset(DEV_CHROMS_ORDER)
VAL_DEV_CHROMS: frozenset[str] = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS: frozenset[str] = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS: frozenset[str] = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CACHE_DIR = MAIZE_DIR / "dev_opportunity_v2"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"
OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_null_calibration.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_exp_a_blind_null_calibration.png"

ALPHA_PRIMARY: float = 0.025  # Two-sided Exp A allocation (Exp A / Exp B family preserved)
Z_CRIT_PRIMARY: float = float(norm.ppf(1.0 - ALPHA_PRIMARY / 2.0))
CHI2_CRIT_1DF: float = float(chi2.ppf(1.0 - ALPHA_PRIMARY, df=1))
TILE_BP: int = 500
WIN_L: int = 147
HALF_L: int = 73
BLK_25K_TILES: int = 50   # 50 * 500 bp = 25,000 bp
BLK_100K_TILES: int = 200  # 200 * 500 bp = 100,000 bp

_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _val in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 8 | 0), (ord("c"), 8 | 1), (ord("g"), 8 | 2), (ord("t"), 8 | 3),
    (ord("n"), 8 | 4), (ord("N"), 4),
):
    _PACKED_LUT[_ch] = _val

_POP16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)

# Global read-only worker context populated prior to Linux fork (copy-on-write shared memory)
_WORKER_CTX: dict[str, Any] = {}


def _require(cond: bool, msg: str) -> None:
    """Explicit runtime guard (never stripped under `python3 -O`, zero AST `assert`)."""
    if not cond:
        raise RuntimeError(msg)


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> dict[str, Any]:
    """Exact Wilson 95% confidence interval for empirical rejection/FWER rate."""
    if n <= 0:
        return {"k": 0, "n": 0, "rate": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan")}
    p = float(k) / float(n)
    z2 = z * z
    denom = 1.0 + z2 / float(n)
    center = (p + z2 / (2.0 * float(n))) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * float(n))) / float(n))
    return {
        "k": int(k),
        "n": int(n),
        "rate": round(p, 5),
        "ci_lo": round(max(0.0, center - half), 5),
        "ci_hi": round(min(1.0, center + half), 5),
    }


# ---------------------------------------------------------------------------
# 1. Cache SHA256 Verification & W22 v2 DEV Streaming Loader
# ---------------------------------------------------------------------------
def verify_opportunity_cache_and_load_motif() -> tuple[dict[str, Any], np.ndarray, np.ndarray]:
    """Verify SHA256 checksums of all 5 dev_opportunity_v2 files and load [-15,+15] motif PWM."""
    _require(OPP_JSON.is_file(), f"Missing Order-1 opportunity audit JSON: {OPP_JSON}")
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

    verified_hashes: dict[str, dict[str, Any]] = {}
    for fname, info in sorted(cache_meta["files"].items()):
        # Guard chromosome cache files before touching them
        if fname.startswith("dev_eligibility_") and fname.endswith(".npz"):
            cname = fname[len("dev_eligibility_") : -len(".npz")]
            tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        fpath = CACHE_DIR / fname
        _require(fpath.is_file(), f"Missing dev_opportunity_v2 cache file: {fpath}")
        actual_sha = tg.sha256_file(fpath)
        expected_sha = str(info["sha256"])
        _require(
            actual_sha == expected_sha,
            f"SHA256 mismatch for {fpath}: expected {expected_sha}, got {actual_sha}",
        )
        verified_hashes[fname] = {
            "bytes": int(fpath.stat().st_size),
            "sha256": actual_sha,
            "verified_against_order1_json": True,
        }

    # Load empirical [-15, +15] motif profile (bound_B unique coords, computed strictly inside [-15,+15])
    mprof = cc["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]
    tile_bg = np.asarray(mprof["tile_bg_acgt"], dtype=np.float64)
    tile_bg = tile_bg / float(np.sum(tile_bg))
    pwm_pm15 = np.zeros((31, 4), dtype=np.float64)
    for rec in mprof["per_offset_pm15"]:
        off = int(rec["offset_bp"])
        idx = off + 15
        _require(0 <= idx < 31, f"Unexpected motif offset {off}")
        probs = np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64)
        probs = np.clip(probs, 1e-6, 1.0)
        probs = probs / float(np.sum(probs))
        pwm_pm15[idx] = np.log(probs / np.clip(tile_bg, 1e-6, 1.0))

    # Enforce exact reverse-complement palindrome symmetry on generative PWM (matches empirical RMSE=0.00155)
    pwm_pm15 = 0.5 * (pwm_pm15 + pwm_pm15[::-1, ::-1])
    return verified_hashes, pwm_pm15, tile_bg


def load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def load_single_dev_chrom(
    target_chr: str,
    acc_to_chr: Mapping[str, str],
) -> tuple[np.ndarray, list[str]]:
    """Stream W22 v2 FASTA reading ONLY `target_chr` into one packed uint8 array ((soft<<3)|base)."""
    tg.guard_split_assignment(target_chr, DEV_CHROMS, SEALED_CHROMS)
    parts: list[np.ndarray] = []
    buf = bytearray()
    reading = False
    sealed_skipped: list[str] = []
    flush_bytes = 8 * 1024 * 1024

    def _flush() -> None:
        if buf:
            a = np.frombuffer(buf, dtype=np.uint8)
            parts.append(_PACKED_LUT[a].copy())
            del a
            buf.clear()

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if reading:
                    _flush()
                    break
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in SEALED_CHROMS:
                    sealed_skipped.append(cname)
                    reading = False
                    continue
                if cname == target_chr:
                    tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                    reading = True
                else:
                    reading = False
            elif reading:
                buf.extend(line.rstrip(b"\r\n"))
                if len(buf) >= flush_bytes:
                    _flush()
        if reading:
            _flush()

    _require(len(parts) > 0, f"Target DEV chrom {target_chr!r} not found in {W22_FNA}")
    tot_len = sum(int(p.size) for p in parts)
    packed = np.empty(tot_len, dtype=np.uint8)
    pos = 0
    for p in parts:
        packed[pos : pos + p.size] = p
        pos += p.size
    parts.clear()
    return packed, sealed_skipped


def _unpack_bit_slice(packed_bits: np.ndarray, lo: int, hi: int) -> np.ndarray:
    """Unpack boolean eligibility bits strictly over [lo, hi) without allocating full chrom bool array."""
    b_lo = lo // 8
    b_hi = (hi + 7) // 8
    bits = np.unpackbits(packed_bits[b_lo:b_hi])
    off = lo - b_lo * 8
    return bits[off : off + (hi - lo)].astype(bool)


def _distinct_3mers_batch(win_acgt: np.ndarray) -> np.ndarray:
    """Exact count of distinct ACGT 3-mers per window (shape (N, L) uint8 -> (N,) float64)."""
    n, l = win_acgt.shape
    _require(l >= 3, "Window length must be >= 3 for 3-mer counting")
    b0 = win_acgt[:, :-2]
    b1 = win_acgt[:, 1:-1]
    b2 = win_acgt[:, 2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    code = (b0.astype(np.uint64) << 4) | (b1.astype(np.uint64) << 2) | b2.astype(np.uint64)
    # Accumulate 64-bit presence mask across the L-2 positions
    bits = np.zeros(n, dtype=np.uint64)
    one = np.uint64(1)
    for pos in range(l - 2):
        v = valid[:, pos]
        if np.any(v):
            bits[v] |= (one << code[v, pos])
    c0 = _POP16[(bits & np.uint64(0xFFFF)).astype(np.uint32)]
    c1 = _POP16[((bits >> np.uint64(16)) & np.uint64(0xFFFF)).astype(np.uint32)]
    c2 = _POP16[((bits >> np.uint64(32)) & np.uint64(0xFFFF)).astype(np.uint32)]
    c3 = _POP16[((bits >> np.uint64(48)) & np.uint64(0xFFFF)).astype(np.uint32)]
    return (c0.astype(np.float64) + c1 + c2 + c3)


# ---------------------------------------------------------------------------
# 2. Build Real-DEV-Support Panel (Zero j_obs Reads!)
# ---------------------------------------------------------------------------
def build_real_dev_support_panel(
    target_chroms: Sequence[str],
    n_blocks_100k_target: int,
    max_tiles_per_100k_block: int,
    n_unres_bg_total: int,
    pwm_pm15: np.ndarray,
    grid: CompetitorGrid,
    seed: int = 20260401,
) -> dict[str, Any]:
    """Load real W22 v2 DEV sequences & build 100%-blind tile/candidate feature panel.

    NEVER accesses column 1 (`center_0based`, real observed coordinates `j_obs`) of
    `dev_events_common_contract.npz`.
    """
    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    t0 = time.perf_counter()
    ev_npz = np.load(CACHE_DIR / "dev_events_common_contract.npz", allow_pickle=False)
    cache_chrom_names = [str(x) for x in ev_npz["chrom_names"]]
    plant_names = [str(x) for x in ev_npz["plant_names"]]
    tissue_names = [str(x) for x in ev_npz["tissue_names"]]
    bio_names = [str(x) for x in ev_npz["bio_names"]]
    bio_plant_idx = ev_npz["bio_plant_idx"].astype(np.int64)
    bio_tissue_idx = ev_npz["bio_tissue_idx"].astype(np.int64)
    cols = [str(x) for x in ev_npz["columns"]]
    _require(cols[1] == "center_0based", f"Unexpected cache schema column 1: {cols[1]}")

    # STRUCTURAL BLINDNESS BARRIER: extract ONLY non-coordinate columns [0, 2, 3, 4, 8, 9]
    ev_full = ev_npz["events"]
    ev_chrom = ev_full[:, 0].copy()
    ev_tile = ev_full[:, 2].copy()
    ev_plant = ev_full[:, 3].copy()
    ev_bio = ev_full[:, 4].copy()
    ev_flags = ev_full[:, 8].copy()
    ev_elig = ev_full[:, 9].copy()
    del ev_full
    ev_npz.close()

    # Validate every chrom name in cache against tol_guard
    for cname in cache_chrom_names:
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)

    # Extract real empirical plant & bio-sample depth heterogeneity (from bound_B_primary_ts E4)
    mask_b_ts = ((ev_flags & 32) == 0) & ((ev_flags & 128) != 0) & ((ev_elig & 16) != 0) & (ev_bio >= 0)
    bio_counts_emp = np.bincount(ev_bio[mask_b_ts], minlength=len(bio_names)).astype(np.float64)
    plant_counts_emp = np.bincount(ev_plant[mask_b_ts], minlength=len(plant_names)).astype(np.float64)
    bio_weights_emp = bio_counts_emp / float(np.sum(bio_counts_emp))
    neff_plant_emp = float((plant_counts_emp.sum() ** 2) / np.sum(plant_counts_emp ** 2))
    neff_bio_emp = float((bio_counts_emp.sum() ** 2) / np.sum(bio_counts_emp ** 2))

    # Map each target chrom to its occupied E4 tiles & empirical bound_B tile burden
    chrom_to_cache_idx = {name: idx for idx, name in enumerate(cache_chrom_names)}
    per_chrom_tile_burden: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    per_chrom_n_blk100k: dict[str, int] = {}
    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        ci = chrom_to_cache_idx[c]
        el = np.load(CACHE_DIR / f"dev_eligibility_{c}.npz", allow_pickle=False)
        tile_m_e4 = el["tile_m_e4"]
        el.close()
        m_c = mask_b_ts & (ev_chrom == ci)
        ut, ucnt = np.unique(ev_tile[m_c], return_counts=True)
        ok = tile_m_e4[ut] >= 2
        ut, ucnt = ut[ok], ucnt[ok]
        per_chrom_tile_burden[c] = (ut, ucnt)
        per_chrom_n_blk100k[c] = int(np.unique(ut // BLK_100K_TILES).size)

    # Allocate n_blocks_100k_target proportionally across target_chroms
    tot_blk_avail = sum(per_chrom_n_blk100k.values())
    _require(tot_blk_avail >= n_blocks_100k_target, "Not enough occupied 100-kb blocks available")
    blk_alloc: dict[str, int] = {}
    rem_blk = n_blocks_100k_target
    for idx_c, c in enumerate(target_chroms):
        if idx_c == len(target_chroms) - 1:
            alloc = min(rem_blk, per_chrom_n_blk100k[c])
        else:
            alloc = max(1, int(round(n_blocks_100k_target * per_chrom_n_blk100k[c] / tot_blk_avail)))
            alloc = min(alloc, per_chrom_n_blk100k[c], rem_blk - (len(target_chroms) - 1 - idx_c))
        blk_alloc[c] = alloc
        rem_blk -= alloc

    # Pre-build BatchProjectors directly from choice_lab.projector
    proj_pm7 = BatchProjector(
        grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_15BP
    )
    proj_pm10 = BatchProjector(
        grid.freqs, channel="WW-SS", is_half=False, protected_base_span=MU_MOTIF_SPAN_21BP
    )
    proj_pm4 = BatchProjector(
        [F0_TARGET], channel="WW-SS", is_half=False, protected_base_span=(-4.0, 4.0)
    )

    acc_to_chr = load_chr_accession_map()
    rng = np.random.default_rng(seed)

    # Accumulators across selected real DEV tiles (unique genomic candidate table!)
    tile_records: list[dict[str, Any]] = []
    cand_X_nuis_list: list[np.ndarray] = []
    cand_X_nuis_pm4_list: list[np.ndarray] = []
    cand_X_pos_flank_list: list[np.ndarray] = []
    cand_m15_list: list[np.ndarray] = []
    cand_m_sh_list: list[np.ndarray] = []
    cand_m_nonlin_list: list[np.ndarray] = []
    cand_recov_list: list[np.ndarray] = []
    cand_z7_cos_list: list[np.ndarray] = []
    cand_z7_sin_f0_list: list[np.ndarray] = []
    cand_z10_cos_list: list[np.ndarray] = []
    cand_z4_cos_f0_list: list[np.ndarray] = []

    # Unrestricted clean 147-bp genomic controls (for Broken Oracle #1)
    unres_z7_cos_f0_list: list[np.ndarray] = []
    unres_z7_pow_f0_list: list[np.ndarray] = []
    unres_z7_cos_grid_list: list[np.ndarray] = []

    offs_147 = np.arange(-HALF_L, HALF_L + 1, dtype=np.int64)[None, :]
    offs_31 = np.arange(-15, 16, dtype=np.int64)[None, :]
    pos_idx_31 = np.arange(31, dtype=np.int64)[None, :]
    # Flank step indices outside [-7, +7] on 146-step axis (130 steps; subsampled 26 even-binned positional features for Model 3 check)
    flank_pos_offsets = np.concatenate([np.arange(-70, -7, 5), np.arange(10, 73, 5)]).astype(np.int64)

    mutation_invariance_max_err = {"pm7": 0.0, "pm10": 0.0}
    chrom_summary: dict[str, dict[str, Any]] = {}
    cand_cursor = 0

    for c in target_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        t_c0 = time.perf_counter()
        seq_pk, sealed_skipped = load_single_dev_chrom(c, acc_to_chr)
        n_bp = int(seq_pk.size)

        el = np.load(CACHE_DIR / f"dev_eligibility_{c}.npz", allow_pickle=False)
        _require(int(el["chr_len"]) == n_bp, f"Length mismatch on {c}: cache vs FASTA")
        e4_packed = el["elig_e4_packed"]
        e4_imm_packed = el["elig_e4_imm31_packed"]
        el.close()

        ut, ucnt = per_chrom_tile_burden[c]
        blk100_of_t = ut // BLK_100K_TILES
        uniq_b100 = np.unique(blk100_of_t)

        # Stratified selection of real occupied 100-kb blocks by block total burden
        b100_burden = np.array([int(ucnt[blk100_of_t == b].sum()) for b in uniq_b100], dtype=np.int64)
        order_b = np.argsort(b100_burden, kind="mergesort")
        n_sel_b = blk_alloc[c]
        # Systematic quantile-stratified sampling across burden distribution (captures low, medium, and high hotspot blocks!)
        q_edges = np.linspace(0, uniq_b100.size, n_sel_b + 1, dtype=np.int64)
        sel_b100_list: list[int] = []
        for qi in range(n_sel_b):
            lo_q, hi_q = int(q_edges[qi]), max(int(q_edges[qi]) + 1, int(q_edges[qi + 1]))
            pick = int(rng.integers(lo_q, min(hi_q, uniq_b100.size)))
            sel_b100_list.append(int(uniq_b100[order_b[pick]]))
        sel_b100 = np.unique(np.asarray(sel_b100_list, dtype=np.int64))

        # Within each selected 100-kb block, retain up to max_tiles_per_100k_block occupied 500-bp tiles
        # prioritizing high-burden hotspot tiles alongside typical tiles
        sel_tiles_c: list[tuple[int, int]] = []
        for b100 in sel_b100.tolist():
            idxs = np.flatnonzero(blk100_of_t == b100)
            if idxs.size <= max_tiles_per_100k_block:
                chosen = idxs
            else:
                # Always include the hottest tile in the 100-kb block plus random other occupied tiles
                hot_i = idxs[int(np.argmax(ucnt[idxs]))]
                others = idxs[idxs != hot_i]
                extra = rng.choice(others, size=max_tiles_per_100k_block - 1, replace=False)
                chosen = np.sort(np.concatenate([[hot_i], extra]))
            for idx_t in chosen.tolist():
                sel_tiles_c.append((int(ut[idx_t]), int(ucnt[idx_t])))
        sel_tiles_c.sort(key=lambda x: x[0])

        # Gather ALL E4-eligible candidates in every selected 500-bp tile (zero within-tile subsampling!)
        centers_chunks: list[np.ndarray] = []
        imm31_chunks: list[np.ndarray] = []
        tile_local_meta: list[tuple[int, int, int, int]] = []
        for tid, emp_cnt in sel_tiles_c:
            lo = tid * TILE_BP
            hi = min(lo + TILE_BP, n_bp)
            e4_sl = _unpack_bit_slice(e4_packed, lo, hi)
            offs = np.flatnonzero(e4_sl)
            if offs.size < 2:
                continue
            imm_sl = _unpack_bit_slice(e4_imm_packed, lo, hi)
            centers_chunks.append(lo + offs.astype(np.int64))
            imm31_chunks.append(imm_sl[offs].astype(np.float64))
            tile_local_meta.append((tid, emp_cnt, int(offs.size), lo + TILE_BP // 2))

        _require(len(centers_chunks) > 0, f"No eligible tiles selected on {c}")
        centers = np.concatenate(centers_chunks)
        imm31 = np.concatenate(imm31_chunks)
        n_c = int(centers.size)

        # Extract 147-bp windows & 31-bp motif windows from packed array
        win147_pk = seq_pk[centers[:, None] + offs_147]
        win147_b = (win147_pk & np.uint8(7)).astype(np.uint8)
        win147_s = ((win147_pk >> np.uint8(3)) & np.uint8(1)).astype(np.uint8)
        win31_b = (seq_pk[centers[:, None] + offs_31] & np.uint8(7)).astype(np.uint8)
        del win147_pk
        _require(not np.any(win147_b >= 4), f"E4 candidate on {c} contained non-ACGT base")

        # Project directly using choice_lab.projector.BatchProjector (exact step-axis masked GLS!)
        res7 = proj_pm7.project_windows(win147_b)
        res10 = proj_pm10.project_windows(win147_b)
        res4 = proj_pm4.project_windows(win147_b)
        _require(bool(np.all(res7.valid)), f"Invalid ±7 projection on clean E4 windows ({c})")
        _require(bool(np.all(res10.valid)), f"Invalid ±10 projection on clean E4 windows ({c})")
        _require(bool(np.all(res4.valid)), f"Invalid ±4 projection on clean E4 windows ({c})")

        # Spot-check protected-base mutation invariance on first 64 real DEV windows of chr10
        if c == target_chroms[0] and n_c >= 64:
            sub_w = win147_b[:64].copy()
            sub_m7 = sub_w.copy()
            sub_m7[:, HALF_L - 7 : HALF_L + 8] = rng.integers(0, 4, size=(64, 15), dtype=np.uint8)
            r7_orig = proj_pm7.project_windows(sub_w)
            r7_mut = proj_pm7.project_windows(sub_m7)
            mutation_invariance_max_err["pm7"] = float(np.max(np.abs(r7_orig.beta_cos - r7_mut.beta_cos)))
            _require(mutation_invariance_max_err["pm7"] < 1e-14, "±7 protected-base mutation invariance failed")

            sub_m10 = sub_w.copy()
            sub_m10[:, HALF_L - 10 : HALF_L + 11] = rng.integers(0, 4, size=(64, 21), dtype=np.uint8)
            r10_orig = proj_pm10.project_windows(sub_w)
            r10_mut = proj_pm10.project_windows(sub_m10)
            mutation_invariance_max_err["pm10"] = float(np.max(np.abs(r10_orig.beta_cos - r10_mut.beta_cos)))
            _require(mutation_invariance_max_err["pm10"] < 1e-14, "±10 protected-base mutation invariance failed")

        # Motif log-odds per position inside [-15, +15]
        pwm_pos = pwm_pm15[pos_idx_31, win31_b]  # (n_c, 31)
        m15 = np.sum(pwm_pos[:, 8:23], axis=1)   # [-7, +7]
        m_sh = np.sum(pwm_pos[:, [5, 6, 7, 23, 24, 25]], axis=1)  # ±8..±10 minor shoulder

        # Palindromic-folded position scores (|d| = 0..10)
        pal_cols = [pwm_pos[:, 15]]  # d = 0
        for d_off in range(1, 11):
            pal_cols.append(pwm_pos[:, 15 - d_off] + pwm_pos[:, 15 + d_off])
        pal_mat = np.column_stack(pal_cols)  # (n_c, 11): cols 0..7 are [-7,+7], cols 8..10 are ±8..±10

        # Misspecified nonlinear + pairwise epistatic motif stress term (NOT in fitted X_nuisance!)
        c_m6_g_p6 = ((win31_b[:, 15 - 6] == 1) & (win31_b[:, 15 + 6] == 2)).astype(np.float64)
        c_m7_g_p7 = ((win31_b[:, 15 - 7] == 1) & (win31_b[:, 15 + 7] == 2)).astype(np.float64)
        cg_m4_p4 = (
            ((win31_b[:, 15 - 4] == 1) | (win31_b[:, 15 - 4] == 2))
            & ((win31_b[:, 15 + 4] == 1) | (win31_b[:, 15 + 4] == 2))
        ).astype(np.float64)
        m15_z = (m15 - float(np.mean(m15))) / max(float(np.std(m15)), 1e-6)
        m_nonlin = (
            0.70 * np.tanh(0.8 * m15_z)
            + 0.25 * (m15_z * m15_z - 1.0)
            + 0.65 * c_m6_g_p6
            + 0.55 * c_m7_g_p7
            + 0.40 * cg_m4_p4
        )

        # Composition cubic (GC, GC^2, GC^3), complexity (distinct 3-mers), softmask, & two-border recoverability
        is_gc = (win147_b == 1) | (win147_b == 2)
        gc_147 = np.mean(is_gc, axis=1).astype(np.float64)
        gc_c = gc_147 - 0.50
        gc_l50 = np.mean(is_gc[:, HALF_L - 54 : HALF_L - 4], axis=1).astype(np.float64)
        gc_r50 = np.mean(is_gc[:, HALF_L + 5 : HALF_L + 55], axis=1).astype(np.float64)
        flank_gc_mean = 0.5 * (gc_l50 + gc_r50)
        flank_gc_asym = np.abs(gc_l50 - gc_r50)
        soft_147 = np.mean(win147_s, axis=1).astype(np.float64)
        d3mer_147 = _distinct_3mers_batch(win147_b) / 64.0

        # Realistic nonlinear two-border recoverability log-odds (PCR GC optimum + immediate 31mer + softmask + complexity)
        recov_2border = (
            0.85 * imm31
            - 4.0 * ((gc_l50 - 0.52) ** 2 + (gc_r50 - 0.52) ** 2)
            - 1.8 * soft_147
            + 0.60 * d3mer_147
        )

        # Fitted baseline nuisance matrix X_nuisance (p = 18 columns: linear/additive, excludes m_nonlin & nonlinear PCR GC^2)
        X_nuis = np.column_stack([
            pal_mat,           # 11 cols: [-7,+7] (8) + ±8..±10 shoulder (3)
            gc_c,              # GC linear
            gc_c ** 2,         # GC quadratic
            gc_c ** 3,         # GC cubic (Rule 8)
            d3mer_147,         # trivial 3-mer complexity baseline (Rule 7d)
            soft_147,          # repeat/softmask fraction
            imm31,             # immediate 31-bp both-flank uniqueness proxy
            flank_gc_asym,     # flank GC asymmetry
        ]).astype(np.float64)

        # Broken Oracle #2 nuisance matrix: 9-bp TSD (|d|=0..4, 5 cols) + composition/complexity/recoverability ONLY
        X_nuis_pm4 = np.column_stack([
            pal_mat[:, :5],    # 5 cols: [-4, +4] ONLY (omits ±5, ±6, ±7!)
            gc_c,
            gc_c ** 2,
            gc_c ** 3,
            d3mer_147,
            soft_147,
            imm31,
            flank_gc_asym,
        ]).astype(np.float64)

        # Compact free-position flank W-S additive basis for Model 3 (26 flank positions outside [-7,+7])
        flank_b = win147_b[:, HALF_L + flank_pos_offsets]
        X_pos_flank = np.where((flank_b == 0) | (flank_b == 3), 1.0, -1.0).astype(np.float64)

        # Record tile slices in global unique-candidate table
        loc_ptr = 0
        for tid, emp_cnt, m_e4_t, mid_bp in tile_local_meta:
            tile_records.append({
                "chrom": c,
                "tile_id": tid,
                "coord_bp": mid_bp,
                "blk25k": f"{c}:b25k_{tid // BLK_25K_TILES}",
                "blk100k": f"{c}:b100k_{tid // BLK_100K_TILES}",
                "emp_bound_b_cnt": emp_cnt,
                "m_e4": m_e4_t,
                "cand_start": cand_cursor + loc_ptr,
                "cand_end": cand_cursor + loc_ptr + m_e4_t,
            })
            loc_ptr += m_e4_t
        cand_cursor += n_c

        cand_X_nuis_list.append(X_nuis)
        cand_X_nuis_pm4_list.append(X_nuis_pm4)
        cand_X_pos_flank_list.append(X_pos_flank)
        cand_m15_list.append(m15.astype(np.float64))
        cand_m_sh_list.append(m_sh.astype(np.float64))
        cand_m_nonlin_list.append(m_nonlin.astype(np.float64))
        cand_recov_list.append(recov_2border.astype(np.float64))
        cand_z7_cos_list.append(res7.beta_cos.astype(np.float32))
        cand_z7_sin_f0_list.append(res7.beta_sin[:, grid.f0_index].astype(np.float32))
        cand_z10_cos_list.append(res10.beta_cos.astype(np.float32))
        cand_z4_cos_f0_list.append(res4.beta_cos[:, 0].astype(np.float32))

        # Unrestricted clean 147-bp genomic background controls (for Broken Oracle #1)
        n_bg_c = max(2000, int(round(n_unres_bg_total * blk_alloc[c] / n_blocks_100k_target)))
        raw_bg = rng.integers(HALF_L + 5, n_bp - HALF_L - 5, size=int(n_bg_c * 1.15))
        bg_win = (seq_pk[raw_bg[:, None] + offs_147] & np.uint8(7)).astype(np.uint8)
        r7_bg = proj_pm7.project_windows(bg_win)
        del bg_win
        ok_bg = r7_bg.valid[:, grid.f0_index] & (r7_bg.n_valid_steps == 130)
        idx_ok = np.flatnonzero(ok_bg)[:n_bg_c]
        unres_z7_cos_f0_list.append(r7_bg.beta_cos[idx_ok, grid.f0_index].astype(np.float64))
        unres_z7_pow_f0_list.append((np.abs(r7_bg.z[idx_ok, grid.f0_index]) ** 2).astype(np.float64))
        unres_z7_cos_grid_list.append(r7_bg.beta_cos[idx_ok, :].astype(np.float32))

        chrom_summary[c] = {
            "length_bp": n_bp,
            "occupied_100kb_blocks_available": per_chrom_n_blk100k[c],
            "selected_100kb_blocks": int(sel_b100.size),
            "selected_500bp_tiles": len(tile_local_meta),
            "selected_e4_candidates": n_c,
            "unrestricted_bg_controls": int(idx_ok.size),
            "sealed_fasta_headers_skipped_before_break": sealed_skipped,
            "elapsed_sec": round(time.perf_counter() - t_c0, 2),
        }
        del seq_pk, e4_packed, e4_imm_packed, win147_b, win147_s, win31_b, res7, res10, res4, r7_bg
        gc.collect()

    z7_cos = np.vstack(cand_z7_cos_list)
    z7_sin_f0 = np.concatenate(cand_z7_sin_f0_list)
    z10_cos = np.vstack(cand_z10_cos_list)
    z4_cos_f0 = np.concatenate(cand_z4_cos_f0_list)
    unres_cos_f0 = np.concatenate(unres_z7_cos_f0_list)
    unres_pow_f0 = np.concatenate(unres_z7_pow_f0_list)
    unres_cos_grid = np.vstack(unres_z7_cos_grid_list)

    n_blk25_sel = len({tr["blk25k"] for tr in tile_records})
    n_blk100_sel = len({tr["blk100k"] for tr in tile_records})

    # Precompute tile burden weights (preserving exact empirical heavy-tailed hotspot overdispersion)
    emp_burdens = np.array([tr["emp_bound_b_cnt"] for tr in tile_records], dtype=np.float64)
    tile_burden_weights = emp_burdens / float(np.sum(emp_burdens))

    return {
        "tile_records": tile_records,
        "tile_burden_weights": tile_burden_weights,
        "plant_names": plant_names,
        "tissue_names": tissue_names,
        "bio_names": bio_names,
        "bio_plant_idx": bio_plant_idx,
        "bio_tissue_idx": bio_tissue_idx,
        "bio_weights_emp": bio_weights_emp,
        "neff_plant_emp": round(neff_plant_emp, 3),
        "neff_bio_emp": round(neff_bio_emp, 3),
        "X_nuis": np.vstack(cand_X_nuis_list),
        "X_nuis_pm4": np.vstack(cand_X_nuis_pm4_list),
        "X_pos_flank": np.vstack(cand_X_pos_flank_list),
        "m15": np.concatenate(cand_m15_list),
        "m_sh": np.concatenate(cand_m_sh_list),
        "m_nonlin": np.concatenate(cand_m_nonlin_list),
        "recov_2border": np.concatenate(cand_recov_list),
        "z7_cos": z7_cos,
        "z7_sin_f0": z7_sin_f0,
        "z7_pow_f0": (z7_cos[:, grid.f0_index].astype(np.float64) ** 2 + z7_sin_f0.astype(np.float64) ** 2),
        "z10_cos": z10_cos,
        "z4_cos_f0": z4_cos_f0,
        "unres_bg": {
            "n_controls": int(unres_cos_f0.size),
            "cos_f0_mean": float(np.mean(unres_cos_f0)),
            "cos_f0_var": float(np.var(unres_cos_f0, ddof=1)),
            "pow_f0_mean": float(np.mean(unres_pow_f0)),
            "pow_f0_var": float(np.var(unres_pow_f0, ddof=1)),
            "cos_grid_mean": np.mean(unres_cos_grid, axis=0).astype(np.float64),
            "cos_grid_var": np.var(unres_cos_grid, axis=0, ddof=1).astype(np.float64),
        },
        "mutation_invariance_max_err": mutation_invariance_max_err,
        "chrom_summary": chrom_summary,
        "panel_summary": {
            "n_chroms": len(target_chroms),
            "chroms": list(target_chroms),
            "n_100kb_blocks": n_blk100_sel,
            "n_25kb_blocks": n_blk25_sel,
            "n_500bp_tiles": len(tile_records),
            "n_unique_e4_candidates": int(cand_cursor),
            "median_m_e4_per_tile": int(np.median([tr["m_e4"] for tr in tile_records])),
            "n_active_plants": len(plant_names),
            "n_active_bio_samples": len(bio_names),
            "emp_neff_plant": round(neff_plant_emp, 3),
            "emp_neff_bio": round(neff_bio_emp, 3),
            "n_unrestricted_bg_controls": int(unres_cos_f0.size),
            "load_and_project_sec": round(time.perf_counter() - t0, 2),
            "rss_gb_after_panel": _rss_gb_decimal(),
        },
    }


# ---------------------------------------------------------------------------
# 3. Real-DEV-Support Generative Null Simulator (Ascertainment Replay!)
# ---------------------------------------------------------------------------
def simulate_null_cohort(
    panel: Mapping[str, Any],
    rng: np.random.Generator,
    *,
    gamma_motif: float = 1.0,
    gamma_shoulder: float = 1.0,
    gamma_nonlin: float = 0.0,
    gamma_recov: float = 1.0,
    sigma_site_hotspot: float = 1.6,
    expected_total_events: float = 2800.0,
    ascertainment: str = "bound_B_primary",
) -> dict[str, Any]:
    """Generate a synthetic null cohort strictly on real DEV candidate supports (ZERO 10.3 bp signal).

    Simulates across all 17 active plants / 43 bio-samples with:
      - Empirical tile hotspot burden distribution (heavy-tailed overdispersion),
      - Empirical 17-plant / 43-bio-sample depth heterogeneity (`N_eff_plant = 15.83`),
      - Shared cross-plant site-level hotspot heterogeneity `xi_{t,j} ~ N(0, sigma_site_hotspot^2)`,
      - Realistic two-border detection `P(L>0) * P(R>0)` driven by `recov_2border`,
      - Lineage-collapsed (`bound_B_primary`) OR strict singleton (`singleton_1p1t`) ascertainment replay.
    """
    _require(
        ascertainment in ("bound_B_primary", "singleton_1p1t"),
        f"Unsupported ascertainment mode: {ascertainment!r}",
    )
    tile_records = panel["tile_records"]
    tile_w = panel["tile_burden_weights"]
    bio_w = panel["bio_weights_emp"]
    bio_plant_idx = panel["bio_plant_idx"]
    bio_tissue_idx = panel["bio_tissue_idx"]
    n_bio = int(bio_w.size)
    n_tiles = len(tile_records)

    m15 = panel["m15"]
    m_sh = panel["m_sh"]
    m_nonlin = panel["m_nonlin"]
    recov = panel["recov_2border"]

    # Two-border detection probability per candidate (base rate ~0.78, modulated smoothly by recov_2border)
    # In real MuSeq2, single-border hits occur when one border fails -> critical for authentic singleton replay!
    recov_centered = recov - float(np.mean(recov))
    p_border_all = expit(1.25 + 0.65 * gamma_recov * recov_centered)  # ~0.78 mean per border -> ~0.61 both borders
    # Scale expected raw de novo insertions so concordant yield matches expected_total_events
    mean_conc_prob = float(np.mean(p_border_all * p_border_all))
    raw_expected_total = expected_total_events / max(mean_conc_prob, 0.15)
    if ascertainment == "singleton_1p1t":
        # Singleton replay censors ~45-50% of concordant events, matching GSE279993; keep same underlying burden!
        pass

    # Tile-level overdispersed gamma-Poisson burden multiplier (realistic hotspot variability)
    tile_lam = raw_expected_total * tile_w * rng.gamma(shape=2.5, scale=0.4, size=n_tiles)

    # Risk-set accumulators: each informative (bio_sample, tile) risk set references its tile's candidate slice
    risk_tile_idx: list[int] = []
    risk_bio_idx: list[int] = []
    risk_plant_idx: list[int] = []
    risk_y_list: list[np.ndarray] = []

    # Tracking exact ascertainment metrics
    n_concordant_total = 0
    n_singleton_kept = 0
    n_recurrent_coords = 0
    n_unique_conc_coords = 0
    event_global_cand_idx: list[int] = []

    for t_i, tr in enumerate(tile_records):
        s_lo, s_hi = int(tr["cand_start"]), int(tr["cand_end"])
        m_t = s_hi - s_lo
        if m_t < 2:
            continue

        # Site-level propensity inside tile t (100% independent of 10.3-bp flanking phase!)
        eta_t = (
            gamma_motif * m15[s_lo:s_hi]
            + gamma_shoulder * m_sh[s_lo:s_hi]
            + gamma_nonlin * m_nonlin[s_lo:s_hi]
        )
        if sigma_site_hotspot > 0.0:
            # Shared across all 17 plants in tile t -> drives realistic cross-plant coordinate recurrence!
            eta_t = eta_t + rng.normal(0.0, sigma_site_hotspot, size=m_t)

        # Within-tile insertion probability distribution across the m_t eligible candidates
        probs_t = np.exp(eta_t - float(logsumexp(eta_t)))
        # Draw total raw insertions per bio-sample in tile t (Poisson with empirical bio-sample depth weights)
        lam_bio = tile_lam[t_i] * bio_w
        k_raw_bio = rng.poisson(lam_bio)
        active_bios = np.flatnonzero(k_raw_bio > 0)
        if active_bios.size == 0:
            continue

        p_b_t = p_border_all[s_lo:s_hi]
        # Per-site tracking across plants & tissues inside tile t for exact ascertainment replay
        site_plants_any: dict[int, set[int]] = defaultdict(set)
        site_tissues_any: dict[int, set[int]] = defaultdict(set)
        site_plant_tissues_conc: dict[tuple[int, int], list[int]] = defaultdict(list)  # (site, plant) -> [bio_idx]

        for b_i in active_bios.tolist():
            k_r = int(k_raw_bio[b_i])
            p_i = int(bio_plant_idx[b_i])
            tis_i = int(bio_tissue_idx[b_i])
            drawn_sites = rng.choice(m_t, size=k_r, replace=True, p=probs_t)
            # For each drawn insertion, independently simulate Left and Right border detection
            u_l = rng.random(k_r)
            u_r = rng.random(k_r)
            pb_d = p_b_t[drawn_sites]
            det_l = u_l < pb_d
            det_r = u_r < pb_d
            # Aggregate per unique site within this biological sample
            site_lr: dict[int, list[bool]] = {}
            for loc_j, dl, dr in zip(drawn_sites.tolist(), det_l.tolist(), det_r.tolist()):
                if not (dl or dr):
                    continue
                if loc_j not in site_lr:
                    site_lr[loc_j] = [dl, dr]
                else:
                    site_lr[loc_j][0] = site_lr[loc_j][0] or dl
                    site_lr[loc_j][1] = site_lr[loc_j][1] or dr

            for loc_j, (has_l, has_r) in site_lr.items():
                site_plants_any[loc_j].add(p_i)
                site_tissues_any[loc_j].add(tis_i)
                if has_l and has_r:
                    site_plant_tissues_conc[(loc_j, p_i)].append(b_i)

        if not site_plant_tissues_conc:
            continue

        # Apply exact ascertainment rule to produce (bio_sample, tile) binary subsets
        by_bio_sites: dict[int, set[int]] = defaultdict(set)
        conc_sites_in_tile: dict[int, int] = defaultdict(int)

        for (loc_j, p_i), b_list in site_plant_tissues_conc.items():
            # Lineage collapse: exclude within-plant multi-tissue shared from tissue-specific risk sets
            # (matching bound_B_primary_ts & singleton_1p1t!)
            n_pl_any = len(site_plants_any[loc_j])
            n_tis_any = len(site_tissues_any[loc_j])
            if len(b_list) > 1:
                continue  # multi-tissue within same plant -> excluded from tissue-specific risk set
            b_only = b_list[0]
            n_concordant_total += 1
            conc_sites_in_tile[loc_j] += 1

            if ascertainment == "singleton_1p1t":
                # Strict 1p/1t singleton rule: detected (any border!) in strictly 1 plant and 1 tissue
                if n_pl_any == 1 and n_tis_any == 1:
                    by_bio_sites[b_only].add(loc_j)
                    n_singleton_kept += 1
            else:
                # bound_B_primary: retain independent cross-plant recurrences at concordant sites
                by_bio_sites[b_only].add(loc_j)

        n_unique_conc_coords += len(conc_sites_in_tile)
        n_recurrent_coords += sum(1 for cnt in conc_sites_in_tile.values() if cnt >= 2)

        for b_i, s_set in sorted(by_bio_sites.items()):
            k_s = len(s_set)
            if k_s == 0 or k_s >= m_t:
                continue
            y_s = np.zeros(m_t, dtype=np.int64)
            for loc_j in s_set:
                y_s[loc_j] = 1
                event_global_cand_idx.append(s_lo + loc_j)
            risk_tile_idx.append(t_i)
            risk_bio_idx.append(b_i)
            risk_plant_idx.append(int(bio_plant_idx[b_i]))
            risk_y_list.append(y_s)

    n_sets = len(risk_y_list)
    _require(n_sets >= 20, f"Simulated cohort produced too few informative risk sets: {n_sets}")

    set_sizes = np.array([y.size for y in risk_y_list], dtype=np.int64)
    y_stacked = np.concatenate(risk_y_list)
    row_to_cand = np.concatenate([
        np.arange(tile_records[t_i]["cand_start"], tile_records[t_i]["cand_end"], dtype=np.int64)
        for t_i in risk_tile_idx
    ])

    plant_ids = [panel["plant_names"][p_i] for p_i in risk_plant_idx]
    blk25_ids = [tile_records[t_i]["blk25k"] for t_i in risk_tile_idx]
    blk100_ids = [tile_records[t_i]["blk100k"] for t_i in risk_tile_idx]
    contigs = [tile_records[t_i]["chrom"] for t_i in risk_tile_idx]
    coords = np.array([tile_records[t_i]["coord_bp"] for t_i in risk_tile_idx], dtype=np.float64)

    dataset = build_choice_dataset(
        y_stacked,
        set_sizes,
        plant_ids=plant_ids,
        block_ids=blk100_ids,
    )

    return {
        "dataset": dataset,
        "row_to_cand": row_to_cand,
        "risk_tile_idx": np.asarray(risk_tile_idx, dtype=np.int64),
        "plant_ids": plant_ids,
        "blk25_ids": blk25_ids,
        "blk100_ids": blk100_ids,
        "contigs": contigs,
        "coords": coords,
        "event_global_cand_idx": np.asarray(event_global_cand_idx, dtype=np.int64),
        "n_events": int(len(event_global_cand_idx)),
        "n_sets": n_sets,
        "n_concordant_before_filter": int(n_concordant_total),
        "n_singleton_kept": int(n_singleton_kept),
        "recurrent_coord_frac": float(n_recurrent_coords) / float(max(n_unique_conc_coords, 1)),
        "n_plants_present": len(set(plant_ids)),
        "n_blk25_present": len(set(blk25_ids)),
        "n_blk100_present": len(set(blk100_ids)),
    }


# ---------------------------------------------------------------------------
# 4. Shared Block Resampling, Sandwich & Oracle Evaluation Per Draw
# ---------------------------------------------------------------------------
def _aggregate_matrix_by_cluster(mat: np.ndarray, cluster_ids: Sequence[str]) -> np.ndarray:
    """Aggregate (n_sets, M) per-set score matrix into (n_clusters, M) cluster sums."""
    idx_map: dict[str, int] = {}
    c_idx = np.empty(len(cluster_ids), dtype=np.int64)
    for i, cid in enumerate(cluster_ids):
        j = idx_map.get(cid)
        if j is None:
            j = len(idx_map)
            idx_map[cid] = j
        c_idx[i] = j
    n_cl = len(idx_map)
    out = np.zeros((n_cl, mat.shape[1]), dtype=np.float64)
    np.add.at(out, c_idx, mat)
    return out


def _cluster_studentized_stats_and_shared_resampling(
    per_set_mat: np.ndarray,
    block_ids: Sequence[str],
    n_resamples: int,
    rng: np.random.Generator,
) -> dict[str, Any]:
    """Compute exact cluster-studentized stats & shared Rademacher sign-flip max-T p-values.

    Uses ONE shared sign matrix S (R, B) simultaneously across all M columns in `per_set_mat`
    (e.g. 91 freqs on ±7 and 91 freqs on ±10 = 182 searched tests).
    """
    b_mat = _aggregate_matrix_by_cluster(per_set_mat, block_ids)  # (B, M)
    n_b, n_m = b_mat.shape
    _require(n_b >= 2, f"Need >= 2 blocks for clustered inference, got {n_b}")

    tot = np.sum(b_mat, axis=0)  # (M,)
    mean_b = tot / float(n_b)
    centered = b_mat - mean_b[None, :]
    var_b = (float(n_b) / float(n_b - 1)) * np.sum(centered * centered, axis=0)
    se_b = np.sqrt(np.maximum(var_b, 1e-30))
    t_obs = np.abs(tot) / se_b  # (M,)
    # Asymptotic normal two-sided p-values per column (for comparison)
    p_asymp = 2.0 * norm.sf(t_obs)

    # Shared Rademacher block sign-flips across ALL M columns simultaneously!
    # Studentized variance under sign-flip s_b in {-1,+1}:
    # sum_b (s_b b_b)^2 = sum_b b_b^2 (invariant!), so Var(s*b) = (B/(B-1)) * (sum(b^2) - (S@b)^2 / B)
    sum_sq_b = np.sum(b_mat * b_mat, axis=0)  # (M,)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_resamples, n_b))  # (R, B)
    tot_r = signs @ b_mat  # (R, M)
    var_r = (float(n_b) / float(n_b - 1)) * np.maximum(
        sum_sq_b[None, :] - (tot_r * tot_r) / float(n_b), 1e-30
    )
    t_r = np.abs(tot_r) / np.sqrt(var_r)  # (R, M)

    return {
        "n_blocks": int(n_b),
        "var_block": var_b,
        "t_obs": t_obs,
        "p_asymp": p_asymp,
        "t_resamples": t_r,
    }


def _scan_all_freqs_via_scanner(
    scanner: FitNullOnceScanner,
    Z_mat: np.ndarray,
    chunk_size: int = 46,
) -> tuple[np.ndarray, np.ndarray]:
    """Call `FitNullOnceScanner.orthogonalize_in_w_metric` in memory-bounded chunks.

    Returns `(per_set_scores (n_sets, F), diag_i_res (F,))` with exact `< 1e-13` parity
    to calling `scanner.scan_frequency` individually on every column.
    """
    n_cand, n_f = Z_mat.shape
    ds = scanner.dataset
    n_sets = ds.n_sets
    states = scanner.null_fit.set_states
    per_set = np.zeros((n_sets, n_f), dtype=np.float64)
    diag_ires = np.zeros(n_f, dtype=np.float64)

    for c0 in range(0, n_f, chunk_size):
        c1 = min(n_f, c0 + chunk_size)
        z_chunk = np.asarray(Z_mat[:, c0:c1], dtype=np.float64)
        z_perp, _, i_res, _ = scanner.orthogonalize_in_w_metric(z_chunk)
        diag_ires[c0:c1] = np.diag(i_res)
        for s, st in enumerate(states):
            if not st.informative:
                continue
            sl = ds.set_slice(s)
            per_set[s, c0:c1] = float(ds.weights[s]) * (st.residual @ z_perp[sl])
        del z_chunk, z_perp

    return per_set, diag_ires


def _batch_bernoulli_loglik_rivals(eta_mat: np.ndarray, y_s: np.ndarray) -> np.ndarray:
    """Exact shift-invariant conditional Bernoulli log P(S | k, eta) across all R columns at once.

    Vectorizes the exact elementary symmetric polynomial forward recursion over all R rival
    frequencies simultaneously (zero approximation; verified < 1e-12 against
    `choice_lab.likelihood.evaluate_dataset_likelihood`).
    """
    m_s, n_r = eta_mat.shape
    k_s = int(np.sum(y_s))
    if k_s == 0 or k_s == m_s:
        return np.zeros(n_r, dtype=np.float64)
    if k_s == 1:
        j_obs = int(np.flatnonzero(y_s)[0])
        return eta_mat[j_obs, :] - logsumexp(eta_mat, axis=0)

    complement = k_s > (m_s - k_s)
    k_eff = (m_s - k_s) if complement else k_s
    eta_eff = (-eta_mat) if complement else eta_mat
    c = np.max(eta_eff, axis=0)  # (R,)
    u = eta_eff - c[None, :]     # (m_s, R) <= 0
    log_e = np.full((k_eff + 1, n_r), -np.inf, dtype=np.float64)
    log_e[0, :] = 0.0
    for j in range(m_s):
        u_j = u[j, :]
        r_hi = min(j + 1, k_eff)
        # Update backwards r = r_hi .. 1 in-place without aliasing
        log_e[1 : r_hi + 1, :] = np.logaddexp(
            log_e[1 : r_hi + 1, :], log_e[0:r_hi, :] + u_j[None, :]
        )
    log_norm_eff = log_e[k_eff, :] + float(k_eff) * c
    if complement:
        obs_sum = np.sum(eta_eff[y_s == 0, :], axis=0)
    else:
        obs_sum = np.sum(eta_eff[y_s == 1, :], axis=0)
    return obs_sum - log_norm_eff


def _evaluate_one_null_draw_worker(args: tuple[Any, ...]) -> dict[str, Any]:
    """Worker evaluating a single Monte Carlo null draw across all tests & oracles."""
    (
        scenario_name,
        draw_idx,
        seed,
        sim_cfg,
        n_resamples,
        run_oracle1,
        run_oracle2,
        run_refit_forced,
        run_cv_spec,
        n_boot_spec,
        init_coef_warm,
    ) = args

    panel = _WORKER_CTX["panel"]
    grid: CompetitorGrid = _WORKER_CTX["grid"]
    f0_idx = int(grid.f0_index)
    n_f = int(grid.n_freqs)
    offband_idx = grid.offband_indices
    rng = np.random.default_rng(seed)

    # 1. Simulate null cohort on real DEV supports (zero 10.3-bp signal!)
    sim = simulate_null_cohort(panel, rng, **sim_cfg)
    ds: ChoiceDataset = sim["dataset"]
    row_idx = sim["row_to_cand"]
    X0 = panel["X_nuis"][row_idx]

    # Standardize X0 within-dataset for crisp Newton conditioning (identical column span!)
    x0_mean = np.mean(X0, axis=0)
    x0_sd = np.std(X0, axis=0)
    x0_sd = np.where(x0_sd > 1e-12, x0_sd, 1.0)
    X0_std = (X0 - x0_mean[None, :]) / x0_sd[None, :]

    # 2. Fit exact conditional Bernoulli null & build FitNullOnceScanner (choice_lab)
    null_fit = fit_conditional_choice(
        ds, X0_std, family="bernoulli", l2_penalty=0.0, tol=1e-6, init_coef=init_coef_warm
    )
    _require(null_fit.converged, f"Null fit failed to converge in {scenario_name} draw {draw_idx}")
    scanner = FitNullOnceScanner(null_fit)

    # 3. Scan ALL 91 frequencies on ±7 (primary) and ±10 (sensitivity) via FitNullOnceScanner
    Z7_stacked = panel["z7_cos"][row_idx]   # float32 view -> chunk-cast to float64 inside helper
    Z10_stacked = panel["z10_cos"][row_idx]
    u_pm7, ires_pm7 = _scan_all_freqs_via_scanner(scanner, Z7_stacked)
    u_pm10, ires_pm10 = _scan_all_freqs_via_scanner(scanner, Z10_stacked)

    # Also compute exact 1-df & 2-df scan at F0 via scanner.scan_frequency for direct parity & V_2way!
    z7_f0_1d = Z7_stacked[:, f0_idx].astype(np.float64)
    z7_f0_2d = np.column_stack([z7_f0_1d, panel["z7_sin_f0"][row_idx].astype(np.float64)])
    sc_f0_1df = scanner.scan_frequency(F0_TARGET, z7_f0_1d, term_type="main")
    sc_f0_2df = scanner.scan_frequency(F0_TARGET, z7_f0_2d, term_type="main")

    # Verify numerical parity between batched helper and scan_frequency on draw 0
    batch_parity_err = float(
        max(
            np.max(np.abs(u_pm7[:, f0_idx] - sc_f0_1df.per_set_scores[:, 0])),
            abs(float(ires_pm7[f0_idx]) - float(sc_f0_1df.residual_info[0, 0])),
        )
    )
    _require(batch_parity_err < 1e-11, f"Batched scanner parity error {batch_parity_err}")

    # 4. Shared block resampling across 182 tests (91 freqs x 2 masks) at 100-kb & 25-kb scales
    u_182 = np.hstack([u_pm7, u_pm10])  # (n_sets, 182): [0:91]=pm7, [91:182]=pm10
    blk100_res = _cluster_studentized_stats_and_shared_resampling(
        u_182, sim["blk100_ids"], n_resamples=n_resamples, rng=rng
    )
    blk25_res = _cluster_studentized_stats_and_shared_resampling(
        u_182, sim["blk25_ids"], n_resamples=n_resamples, rng=rng
    )

    def _extract_mult_pvals(bres: dict[str, Any]) -> dict[str, float]:
        t_obs = bres["t_obs"]
        t_r = bres["t_resamples"]
        r_cnt = float(t_r.shape[0] + 1)
        # Single-frequency F0 (±7 and ±10)
        p_f0_pm7_sf = float(1 + np.sum(t_r[:, f0_idx] >= t_obs[f0_idx] - 1e-13)) / r_cnt
        p_f0_pm10_sf = float(1 + np.sum(t_r[:, n_f + f0_idx] >= t_obs[n_f + f0_idx] - 1e-13)) / r_cnt
        # 91-freq family (±7 only)
        max_obs_91 = float(np.max(t_obs[:n_f]))
        max_r_91 = np.max(t_r[:, :n_f], axis=1)
        p_fwer_91 = float(1 + np.sum(max_r_91 >= max_obs_91 - 1e-13)) / r_cnt
        # 182-test family (91 freqs x {±7, ±10})
        max_obs_182 = float(np.max(t_obs))
        max_r_182 = np.max(t_r, axis=1)
        p_fwer_182 = float(1 + np.sum(max_r_182 >= max_obs_182 - 1e-13)) / r_cnt
        return {
            "p_f0_pm7_asymp": float(bres["p_asymp"][f0_idx]),
            "p_f0_pm10_asymp": float(bres["p_asymp"][n_f + f0_idx]),
            "p_f0_pm7_signflip": p_f0_pm7_sf,
            "p_f0_pm10_signflip": p_f0_pm10_sf,
            "p_fwer_91_shared": p_fwer_91,
            "p_fwer_182_shared": p_fwer_182,
            "p_min_unadj_91": float(np.min(bres["p_asymp"][:n_f])),
            "p_min_unadj_182": float(np.min(bres["p_asymp"])),
            "deff_f0_pm7": float(bres["var_block"][f0_idx] / max(float(ires_pm7[f0_idx]), 1e-18)),
        }

    p_100k = _extract_mult_pvals(blk100_res)
    p_25k = _extract_mult_pvals(blk25_res)

    # 5. Panel-restricted plant sign-flip (choice_lab.clustered_cv) & V_2way raw eigenvalue diagnostics
    plant_sf_f0 = independent_cluster_sign_flip_test(
        sc_f0_1df.per_set_scores[:, 0],
        sim["plant_ids"],
        axis_name="plant",
        n_flips=n_resamples,
        seed=int(rng.integers(1, 2**30)),
        studentized=True,
    )
    sw_1df_100k = two_way_sandwich_covariance(
        sc_f0_1df.per_set_scores,
        sim["plant_ids"],
        sim["blk100_ids"],
        mode="panel_restricted",
        min_groups=20,
        center=True,
    )
    sw_2df_100k = two_way_sandwich_covariance(
        sc_f0_2df.per_set_scores,
        sim["plant_ids"],
        sim["blk100_ids"],
        mode="panel_restricted",
        min_groups=20,
        center=True,
    )
    sw_2df_25k = two_way_sandwich_covariance(
        sc_f0_2df.per_set_scores,
        sim["plant_ids"],
        sim["blk25_ids"],
        mode="panel_restricted",
        min_groups=20,
        center=True,
    )

    # 1-df additive upper bound (V_plant + V_block) p-value
    u_tot_f0 = float(sc_f0_1df.total_score[0])
    v_add_1df = float(sw_1df_100k.V_additive_upper_bound[0, 0])
    p_add_upper_1df = float(2.0 * norm.sf(abs(u_tot_f0) / math.sqrt(max(v_add_1df, 1e-30))))
    v_raw_1df = float(sw_1df_100k.V_2way_raw[0, 0])
    p_2way_raw_1df = (
        float(2.0 * norm.sf(abs(u_tot_f0) / math.sqrt(v_raw_1df))) if v_raw_1df > 0.0 else float("nan")
    )

    # 6. Broken Oracle #3: Naive unclustered site/set-level model-based SEs (ignoring shared multi-plant hotspots!)
    u_tot_pm7 = np.sum(u_pm7, axis=0)
    chi2_uncl_pm7 = (u_tot_pm7 * u_tot_pm7) / np.maximum(ires_pm7, 1e-30)
    p_uncl_f0 = float(chi2.sf(float(chi2_uncl_pm7[f0_idx]), df=1))
    p_uncl_min91 = float(np.min(chi2.sf(chi2_uncl_pm7, df=1)))
    p_uncl_bonf91 = min(1.0, float(n_f) * p_uncl_min91)

    out: dict[str, Any] = {
        "scenario": scenario_name,
        "draw_idx": int(draw_idx),
        "null_coef": null_fit.coef.tolist() if draw_idx == 0 else None,
        "n_events": sim["n_events"],
        "n_sets": sim["n_sets"],
        "n_concordant_before_filter": sim["n_concordant_before_filter"],
        "n_singleton_kept": sim["n_singleton_kept"],
        "recurrent_coord_frac": sim["recurrent_coord_frac"],
        "n_plants_present": sim["n_plants_present"],
        "n_blk25_present": sim["n_blk25_present"],
        "n_blk100_present": sim["n_blk100_present"],
        "batch_parity_err": batch_parity_err,
        "least_retained_info_f0_pm7": float(sc_f0_1df.least_retained_info_fraction),
        "blk100k": p_100k,
        "blk25k": p_25k,
        "p_plant_signflip_f0": float(plant_sf_f0.p_value),
        "p_additive_upper_1df": p_add_upper_1df,
        "p_2way_raw_1df": p_2way_raw_1df,
        "v2way_diag": {
            "min_eig_1df_100k": float(sw_1df_100k.min_raw_eigenvalue),
            "neg_eig_1df_100k": bool(sw_1df_100k.has_negative_eigenvalues),
            "min_eig_2df_100k": float(sw_2df_100k.min_raw_eigenvalue),
            "neg_eig_2df_100k": bool(sw_2df_100k.has_negative_eigenvalues),
            "unstable_2df_100k": bool(sw_2df_100k.has_unstable_eigenvalues),
            "min_eig_2df_25k": float(sw_2df_25k.min_raw_eigenvalue),
            "neg_eig_2df_25k": bool(sw_2df_25k.has_negative_eigenvalues),
        },
        "oracle3_unclustered": {
            "p_f0": p_uncl_f0,
            "p_min91_unadj": p_uncl_min91,
            "p_bonf91": p_uncl_bonf91,
            "score_stat_f0": float(chi2_uncl_pm7[f0_idx]),
        },
    }

    # 7. Broken Oracle #1: Unrestricted genomic controls under motif/hotspot bias (NO tile/motif conditioning!)
    if run_oracle1:
        ev_idx = sim["event_global_cand_idx"]
        n_ev = float(ev_idx.size)
        bg = panel["unres_bg"]
        n_bg = float(bg["n_controls"])
        # Oracle #1a: Signed beta_cos(1/10.3) vs unrestricted genomic controls (single freq & 91-freq Bonferroni)
        ev_cos = panel["z7_cos"][ev_idx, f0_idx].astype(np.float64)
        diff_cos = float(np.mean(ev_cos)) - bg["cos_f0_mean"]
        se_cos = math.sqrt(float(np.var(ev_cos, ddof=1)) / n_ev + bg["cos_f0_var"] / n_bg)
        z_o1_cos = diff_cos / max(se_cos, 1e-18)
        p_o1_cos = float(2.0 * norm.sf(abs(z_o1_cos)))
        # Across all 91 frequencies (Bonferroni-corrected vs unrestricted genomic controls!)
        ev_grid = panel["z7_cos"][ev_idx, :].astype(np.float64)
        diff_g = np.mean(ev_grid, axis=0) - bg["cos_grid_mean"]
        se_g = np.sqrt(np.var(ev_grid, axis=0, ddof=1) / n_ev + bg["cos_grid_var"] / n_bg)
        p_o1_grid_bonf = min(1.0, float(n_f) * float(np.min(2.0 * norm.sf(np.abs(diff_g) / np.maximum(se_g, 1e-18)))))
        # Oracle #1b: Spectral power |z(1/10.3)|^2 (S1) vs unrestricted genomic controls
        ev_pow = panel["z7_pow_f0"][ev_idx]
        diff_pow = float(np.mean(ev_pow)) - bg["pow_f0_mean"]
        se_pow = math.sqrt(float(np.var(ev_pow, ddof=1)) / n_ev + bg["pow_f0_var"] / n_bg)
        z_o1_pow = diff_pow / max(se_pow, 1e-18)
        p_o1_pow = float(2.0 * norm.sf(abs(z_o1_pow)))
        out["oracle1_unrestricted_bg"] = {
            "z_cos_f0": float(z_o1_cos),
            "p_cos_f0": p_o1_cos,
            "p_cos_91_bonf": p_o1_grid_bonf,
            "z_power_f0": float(z_o1_pow),
            "p_power_f0": p_o1_pow,
        }

    # 8. Broken Oracle #2: 9-bp-only TSD mask (±4) + 9-bp motif adjustment challenged by 15-bp motif alone
    if run_oracle2:
        X_pm4 = panel["X_nuis_pm4"][row_idx]
        xm4 = np.mean(X_pm4, axis=0)
        xs4 = np.where(np.std(X_pm4, axis=0) > 1e-12, np.std(X_pm4, axis=0), 1.0)
        X_pm4_std = (X_pm4 - xm4[None, :]) / xs4[None, :]
        fit_pm4 = fit_conditional_choice(ds, X_pm4_std, family="bernoulli", l2_penalty=0.0, tol=1e-6)
        _require(fit_pm4.converged, f"Oracle #2 null fit did not converge on draw {draw_idx}")
        sc_pm4 = FitNullOnceScanner(fit_pm4)
        z4_f0 = panel["z4_cos_f0"][row_idx].astype(np.float64)
        res_pm4 = sc_pm4.scan_frequency(F0_TARGET, z4_f0, term_type="main")
        # Evaluate Oracle #2 EVEN with valid 100-kb block-clustered SEs (proving failure is purely mask leakage!)
        b_pm4 = _aggregate_matrix_by_cluster(res_pm4.per_set_scores, sim["blk100_ids"])[:, 0]
        n_b4 = b_pm4.size
        tot_4 = float(np.sum(b_pm4))
        se_4 = math.sqrt(max(float(n_b4) / float(n_b4 - 1) * float(np.sum((b_pm4 - tot_4 / n_b4) ** 2)), 1e-30))
        z_o2_blk = tot_4 / se_4
        p_o2_blk = float(2.0 * norm.sf(abs(z_o2_blk)))
        out["oracle2_pm4_mask"] = {
            "z_block100k": float(z_o2_blk),
            "p_block100k": p_o2_blk,
            "p_model_uncl": float(res_pm4.p_value_model),
            "score_stat_model": float(res_pm4.score_stat_model),
        }

    # 9. Boundary Score-vs-Refit Parity (call benchmark_score_vs_refit on forced sample OR any boundary draw!)
    near_boundary_now = 0.005 <= float(sc_f0_1df.p_value_model) <= 0.10
    if run_refit_forced or near_boundary_now:
        bm = benchmark_score_vs_refit(
            scanner,
            F0_TARGET,
            z7_f0_1d,
            decision_boundary=ALPHA_PRIMARY,
            boundary_window=(0.005, 0.10),
        )
        out["score_vs_refit"] = {
            "score_stat": float(bm.score_stat),
            "lrt_stat": float(bm.lrt_stat),
            "wald_stat": float(bm.wald_stat),
            "p_score": float(bm.p_score),
            "p_lrt": float(bm.p_lrt),
            "p_wald": float(bm.p_wald),
            "abs_p_diff_score_lrt": float(bm.abs_p_diff_score_lrt),
            "rel_stat_diff_score_lrt": float(bm.rel_stat_diff_score_lrt),
            "near_boundary": bool(bm.near_boundary),
            "decision_agrees_0p025": bool(bm.decision_agrees),
            "or_per_within_set_sd": float(bm.refit_summary.conditional_or_per_within_set_sd),
        }

    # 10. Full Buffered-Block CV Model 1 vs Model 2 OOF Delta_LL + Simultaneous Off-Band Specificity (77 rivals!)
    if run_cv_spec:
        folds = assign_buffered_block_folds(
            sim["contigs"],
            sim["coords"],
            sim["blk100_ids"],
            n_folds=5,
            buffer_bp=100_000.0,
            set_weights=ds.set_k(),
        )
        n_cand_ds = ds.n_candidates
        oof_eta_m1 = np.zeros(n_cand_ds, dtype=np.float64)
        oof_eta_m2_f0 = np.zeros(n_cand_ds, dtype=np.float64)
        oof_ll_rivals = np.zeros((ds.n_sets, offband_idx.size), dtype=np.float64)

        for fld in folds:
            tr_ds, tr_rows = ds.subset_sets(fld.train_idx)
            va_ds, va_rows = ds.subset_sets(fld.val_idx)

            std_n = InFoldStandardizer().fit(tr_ds, X0[tr_rows], family="bernoulli")
            Xn_tr = std_n.transform(X0[tr_rows])
            Xn_va = std_n.transform(X0[va_rows])

            fit1 = fit_conditional_choice(
                tr_ds, Xn_tr, family="bernoulli", l2_penalty=0.1, tol=1e-6,
                init_coef=null_fit.coef if Xn_tr.shape[1] == null_fit.coef.size else None,
            )
            eta1_tr = tr_ds.offsets + Xn_tr @ fit1.coef
            eta1_va = va_ds.offsets + Xn_va @ fit1.coef
            oof_eta_m1[va_rows] = eta1_va

            # Exact full joint Model 2 refit for target F0 = 1/10.3
            z_f0_tr = Z7_stacked[tr_rows, f0_idx].astype(np.float64)
            z_f0_va = Z7_stacked[va_rows, f0_idx].astype(np.float64)
            std_z0 = InFoldStandardizer().fit(tr_ds, z_f0_tr, family="bernoulli")
            Z0_tr = std_z0.transform(z_f0_tr)
            Z0_va = std_z0.transform(z_f0_va)
            X2_tr = np.hstack([Xn_tr, Z0_tr])
            X2_va = np.hstack([Xn_va, Z0_va])
            pen2 = np.concatenate([np.full(Xn_tr.shape[1], 0.1), np.array([0.0])])
            fit2 = fit_conditional_choice(
                tr_ds, X2_tr, family="bernoulli", l2_penalty=pen2, tol=1e-6,
                init_coef=np.concatenate([fit1.coef, np.array([0.0])]),
            )
            oof_eta_m2_f0[va_rows] = va_ds.offsets + X2_va @ fit2.coef

            # Off-band 77 rivals on identical buffered folds:
            # Exact W-orthogonalized 1-step/Newton score projection from fit1 (fast & exact to O(beta^3) under null!)
            sc_tr = FitNullOnceScanner(fit1, use_penalized_info=True)
            Z_riv_tr = Z7_stacked[tr_rows][:, offband_idx].astype(np.float64)
            Z_riv_va = Z7_stacked[va_rows][:, offband_idx].astype(np.float64)
            # Orthogonalize all 77 rivals in training W-metric via FitNullOnceScanner
            # Obtain exact training beta_hat_f = U_f / I_res_f and evaluate exact OOF conditional Bernoulli loglik!
            z_perp_tr_r, _, i_res_r, _ = sc_tr.orthogonalize_in_w_metric(Z_riv_tr)
            # Recover exact linear projection coefficients (I_zx I_xx^+) so validation features use training-only transform!
            # Since Z_perp_tr = Z_riv_tr - Xn_tr @ P^T, solve P^T via QR/lstsq on training fold (exact to 1e-13!)
            proj_mat, _, _, _ = np.linalg.lstsq(Xn_tr, Z_riv_tr - z_perp_tr_r, rcond=None)
            z_perp_va_r = Z_riv_va - Xn_va @ proj_mat
            u_tr_r = np.zeros(offband_idx.size, dtype=np.float64)
            for s_tr, st_tr in enumerate(fit1.set_states):
                if not st_tr.informative:
                    continue
                sl_tr = tr_ds.set_slice(s_tr)
                u_tr_r += float(tr_ds.weights[s_tr]) * (st_tr.residual @ z_perp_tr_r[sl_tr])
            beta_riv = u_tr_r / np.maximum(np.diag(i_res_r), 1e-12)
            # Exact conditional Bernoulli OOF log-likelihood across all 77 rivals simultaneously
            for s_va in range(va_ds.n_sets):
                sl_va = va_ds.set_slice(s_va)
                y_s = va_ds.y[sl_va]
                k_s = int(np.sum(y_s))
                m_s = int(y_s.size)
                if k_s == 0 or k_s == m_s:
                    continue
                eta_mat = eta1_va[sl_va, None] + z_perp_va_r[sl_va, :] * beta_riv[None, :]  # (m_s, 77)
                oof_ll_rivals[int(fld.val_idx[s_va]), :] = _batch_bernoulli_loglik_rivals(eta_mat, y_s)
            # Explicit parity guard on fold 0, draw 0 verifying <1e-12 match with evaluate_dataset_likelihood
            if draw_idx == 0 and fld.fold_id == 0:
                eta_chk = eta1_va + float(beta_riv[0]) * z_perp_va_r[:, 0]
                _, ll_chk, _, _ = evaluate_dataset_likelihood(va_ds, eta_chk, family="bernoulli")
                riv_parity = float(np.max(np.abs(oof_ll_rivals[fld.val_idx, 0] - ll_chk)))
                _require(riv_parity < 1e-12, f"77-rival OOF likelihood parity error: {riv_parity}")

        _, ll_m1, inf_m1, _ = evaluate_dataset_likelihood(ds, oof_eta_m1, family="bernoulli")
        _, ll_m2, _, _ = evaluate_dataset_likelihood(ds, oof_eta_m2_f0, family="bernoulli")
        d_m2_m1 = np.where(inf_m1, ll_m2 - ll_m1, 0.0)
        k_inf = np.where(inf_m1, ds.set_k(), 0)

        oof_inf = paired_oof_two_way_inference(
            d_m2_m1,
            k_inf,
            sim["plant_ids"],
            sim["blk100_ids"],
            informative_mask=inf_m1,
            mode="panel_restricted",
            min_groups=20,
            alpha=ALPHA_PRIMARY,
            n_resamples=n_boot_spec,
            seed=int(rng.integers(1, 2**30)),
        )
        rival_gains = {
            f"f_{int(fi)}": np.where(inf_m1, oof_ll_rivals[:, r_j] - ll_m1, 0.0)
            for r_j, fi in enumerate(offband_idx.tolist())
        }
        spec_res = simultaneous_specificity_test(
            d_m2_m1,
            rival_gains,
            k_inf,
            sim["blk100_ids"],
            informative_mask=inf_m1,
            plant_ids=sim["plant_ids"],
            mode="panel_restricted",
            min_groups=20,
            alpha=ALPHA_PRIMARY,
            n_boot=n_boot_spec,
            seed=int(rng.integers(1, 2**30)),
        )
        # Also run full 3-model CV (`run_three_model_cv`) on draw 0 to verify end-to-end Model 1/2/3 wiring!
        m3_check = None
        if draw_idx == 0:
            cv3 = run_three_model_cv(
                ds,
                X0,
                Z7_stacked[:, f0_idx].astype(np.float64),
                panel["X_pos_flank"][row_idx],
                folds,
                contigs=sim["contigs"],
                coords=sim["coords"],
                block_ids=sim["blk100_ids"],
                buffer_bp=100_000.0,
                family="bernoulli",
                l2_nuisance_grid=(0.1,),
                l2_target=0.0,
                l2_pos_grid=(10.0,),
                inner_n_folds=3,
            )
            m3_check = {
                "delta_ll_per_event_m2_vs_m1": float(cv3.delta_ll_per_event_m2_vs_m1),
                "delta_ll_per_event_m3_vs_m1": float(cv3.delta_ll_per_event_m3_vs_m1),
                "delta_ll_per_event_m2_vs_m3": float(cv3.delta_ll_per_event_m2_vs_m3),
                "extra_expected_hits_per_1000_m2_vs_m1": float(cv3.extra_expected_hits_per_1000_m2_vs_m1),
                "full_fit_or_per_within_set_sd_m2": float(cv3.full_fit_or_per_within_set_sd_m2),
            }

        out["oof_cv_and_specificity"] = {
            "delta_ll_per_event_m2_vs_m1": float(oof_inf.delta_ll_per_event),
            "block_boot_ci_lo": float(oof_inf.block_bootstrap.ci_two_sided[0]),
            "block_boot_ci_hi": float(oof_inf.block_bootstrap.ci_two_sided[1]),
            "block_sign_flip_p": float(oof_inf.block_sign_flip.p_value),
            "plant_sign_flip_p": float(oof_inf.plant_sign_flip.p_value),
            "v2way_oof_neg_eig": bool(oof_inf.sandwich.has_negative_eigenvalues),
            "gate1_positive_oof_ci_pass": bool(oof_inf.block_bootstrap.ci_two_sided[0] > 0.0),
            "spec_observed_margin": float(spec_res.observed_margin),
            "spec_lb_percentile": float(spec_res.lower_bound_percentile),
            "spec_lb_studentized": float(spec_res.lower_bound_studentized),
            "spec_verdict": str(spec_res.verdict),
            "gate2_specificity_pass": bool(spec_res.passes_specificity),
            "joint_gate_pass": bool((oof_inf.block_bootstrap.ci_two_sided[0] > 0.0) and spec_res.passes_specificity),
            "three_model_cv_draw0_check": m3_check,
        }

    return out


# ---------------------------------------------------------------------------
# 5. Aggregation Helpers
# ---------------------------------------------------------------------------
def _summarize_scenario_draws(draws: Sequence[Mapping[str, Any]], alpha: float = ALPHA_PRIMARY) -> dict[str, Any]:
    n = len(draws)
    _require(n > 0, "No draws to summarize")

    def _rate(vals: Sequence[bool]) -> dict[str, Any]:
        return _wilson_ci(int(sum(1 for v in vals if v)), len(vals))

    p_100_f0_sf = [d["blk100k"]["p_f0_pm7_signflip"] for d in draws]
    p_100_f0_as = [d["blk100k"]["p_f0_pm7_asymp"] for d in draws]
    p_100_f0_pm10_sf = [d["blk100k"]["p_f0_pm10_signflip"] for d in draws]
    p_100_91 = [d["blk100k"]["p_fwer_91_shared"] for d in draws]
    p_100_182 = [d["blk100k"]["p_fwer_182_shared"] for d in draws]
    p_100_unadj182 = [d["blk100k"]["p_min_unadj_182"] for d in draws]

    p_25_f0_sf = [d["blk25k"]["p_f0_pm7_signflip"] for d in draws]
    p_25_182 = [d["blk25k"]["p_fwer_182_shared"] for d in draws]

    p_pl_sf = [d["p_plant_signflip_f0"] for d in draws]
    p_add_u = [d["p_additive_upper_1df"] for d in draws]

    p_o3_f0 = [d["oracle3_unclustered"]["p_f0"] for d in draws]
    p_o3_bonf = [d["oracle3_unclustered"]["p_bonf91"] for d in draws]

    deffs_100k = [d["blk100k"]["deff_f0_pm7"] for d in draws]
    deffs_25k = [d["blk25k"]["deff_f0_pm7"] for d in draws]

    neg_1df_100 = [d["v2way_diag"]["neg_eig_1df_100k"] for d in draws]
    neg_2df_100 = [d["v2way_diag"]["neg_eig_2df_100k"] for d in draws]
    unst_2df_100 = [d["v2way_diag"]["unstable_2df_100k"] for d in draws]
    neg_2df_25 = [d["v2way_diag"]["neg_eig_2df_25k"] for d in draws]
    min_eigs_1df = [d["v2way_diag"]["min_eig_1df_100k"] for d in draws]
    min_eigs_2df = [d["v2way_diag"]["min_eig_2df_100k"] for d in draws]

    summary: dict[str, Any] = {
        "n_draws": n,
        "alpha": alpha,
        "cohort_stats": {
            "mean_events": round(float(np.mean([d["n_events"] for d in draws])), 1),
            "mean_sets": round(float(np.mean([d["n_sets"] for d in draws])), 1),
            "mean_concordant_before_filter": round(
                float(np.mean([d["n_concordant_before_filter"] for d in draws])), 1
            ),
            "mean_singleton_retention_frac": round(
                float(
                    np.mean([
                        d["n_singleton_kept"] / max(d["n_concordant_before_filter"], 1)
                        for d in draws
                    ])
                ),
                4,
            ),
            "mean_recurrent_coord_frac": round(
                float(np.mean([d["recurrent_coord_frac"] for d in draws])), 4
            ),
            "mean_plants_present": round(float(np.mean([d["n_plants_present"] for d in draws])), 2),
            "mean_blk100k_present": round(float(np.mean([d["n_blk100_present"] for d in draws])), 2),
            "mean_blk25k_present": round(float(np.mean([d["n_blk25_present"] for d in draws])), 2),
            "mean_least_retained_info_f0_pm7": round(
                float(np.mean([d["least_retained_info_f0_pm7"] for d in draws])), 5
            ),
            "max_batch_scanner_parity_err": float(np.max([d["batch_parity_err"] for d in draws])),
        },
        "deff_diagnostics": {
            "deff_100kb_mean": round(float(np.mean(deffs_100k)), 4),
            "deff_100kb_median": round(float(np.median(deffs_100k)), 4),
            "deff_100kb_p10_p90": [
                round(float(np.percentile(deffs_100k, 10)), 4),
                round(float(np.percentile(deffs_100k, 90)), 4),
            ],
            "deff_25kb_mean": round(float(np.mean(deffs_25k)), 4),
            "deff_25kb_median": round(float(np.median(deffs_25k)), 4),
        },
        "corrected_procedure_rates_at_0p025": {
            "blk100k_f0_pm7_signflip": _rate([p <= alpha for p in p_100_f0_sf]),
            "blk100k_f0_pm7_asymp": _rate([p <= alpha for p in p_100_f0_as]),
            "blk100k_f0_pm10_signflip": _rate([p <= alpha for p in p_100_f0_pm10_sf]),
            "blk100k_fwer_91freq_pm7_shared": _rate([p <= alpha for p in p_100_91]),
            "blk100k_fwer_182tests_dualmask_shared": _rate([p <= alpha for p in p_100_182]),
            "blk100k_unadjusted_min182_naive": _rate([p <= alpha for p in p_100_unadj182]),
            "blk25k_f0_pm7_signflip": _rate([p <= alpha for p in p_25_f0_sf]),
            "blk25k_fwer_182tests_dualmask_shared": _rate([p <= alpha for p in p_25_182]),
            "plant17_f0_pm7_signflip": _rate([p <= alpha for p in p_pl_sf]),
            "additive_upper_1df_f0_pm7": _rate([p <= alpha for p in p_add_u]),
        },
        "v2way_eigenvalue_diagnostics": {
            "frac_neg_eig_1df_100k": _rate(neg_1df_100),
            "frac_neg_eig_2df_100k": _rate(neg_2df_100),
            "frac_unstable_2df_100k": _rate(unst_2df_100),
            "frac_neg_eig_2df_25k": _rate(neg_2df_25),
            "min_eig_1df_100k_quantiles_p05_p50_p95": [
                round(float(np.percentile(min_eigs_1df, 5)), 4),
                round(float(np.percentile(min_eigs_1df, 50)), 4),
                round(float(np.percentile(min_eigs_1df, 95)), 4),
            ],
            "min_eig_2df_100k_quantiles_p05_p50_p95": [
                round(float(np.percentile(min_eigs_2df, 5)), 4),
                round(float(np.percentile(min_eigs_2df, 50)), 4),
                round(float(np.percentile(min_eigs_2df, 95)), 4),
            ],
            "min_eig_2df_100k_values": [round(float(x), 5) for x in min_eigs_2df],
        },
        "oracle3_unclustered_site_se": {
            "f0_pm7_rate_at_0p025": _rate([p <= alpha for p in p_o3_f0]),
            "bonf91_pm7_rate_at_0p025": _rate([p <= alpha for p in p_o3_bonf]),
            "mean_score_stat_f0": round(float(np.mean([d["oracle3_unclustered"]["score_stat_f0"] for d in draws])), 3),
        },
        "p_values_for_qq": {
            "blk100k_f0_pm7_signflip": [round(float(x), 6) for x in p_100_f0_sf],
            "blk100k_fwer_182_shared": [round(float(x), 6) for x in p_100_182],
            "oracle3_uncl_f0": [round(float(x), 6) for x in p_o3_f0],
        },
    }

    if "oracle1_unrestricted_bg" in draws[0]:
        p_o1_cos = [d["oracle1_unrestricted_bg"]["p_cos_f0"] for d in draws]
        p_o1_g91 = [d["oracle1_unrestricted_bg"]["p_cos_91_bonf"] for d in draws]
        p_o1_pow = [d["oracle1_unrestricted_bg"]["p_power_f0"] for d in draws]
        summary["oracle1_unrestricted_bg"] = {
            "signed_cos_f0_rate_at_0p025": _rate([p <= alpha for p in p_o1_cos]),
            "signed_cos_91freq_bonf_rate_at_0p025": _rate([p <= alpha for p in p_o1_g91]),
            "spectral_power_s1_f0_rate_at_0p025": _rate([p <= alpha for p in p_o1_pow]),
            "mean_z_cos_f0": round(float(np.mean([d["oracle1_unrestricted_bg"]["z_cos_f0"] for d in draws])), 3),
            "mean_z_power_f0": round(float(np.mean([d["oracle1_unrestricted_bg"]["z_power_f0"] for d in draws])), 3),
        }

    if "oracle2_pm4_mask" in draws[0]:
        p_o2_blk = [d["oracle2_pm4_mask"]["p_block100k"] for d in draws]
        p_o2_uncl = [d["oracle2_pm4_mask"]["p_model_uncl"] for d in draws]
        summary["oracle2_pm4_mask"] = {
            "pm4_blk100k_rate_at_0p025": _rate([p <= alpha for p in p_o2_blk]),
            "pm4_uncl_rate_at_0p025": _rate([p <= alpha for p in p_o2_uncl]),
            "mean_z_block100k": round(float(np.mean([d["oracle2_pm4_mask"]["z_block100k"] for d in draws])), 3),
            "p_values_blk100k": [round(float(x), 6) for x in p_o2_blk],
        }

    cv_draws = [d["oof_cv_and_specificity"] for d in draws if "oof_cv_and_specificity" in d]
    if cv_draws:
        g1 = [c["gate1_positive_oof_ci_pass"] for c in cv_draws]
        g2 = [c["gate2_specificity_pass"] for c in cv_draws]
        gj = [c["joint_gate_pass"] for c in cv_draws]
        m3_checks = [c["three_model_cv_draw0_check"] for c in cv_draws if c["three_model_cv_draw0_check"] is not None]
        summary["oof_cv_and_specificity"] = {
            "n_cv_draws": len(cv_draws),
            "gate1_positive_oof_delta_ll_rate": _rate(g1),
            "gate2_simultaneous_specificity_rate": _rate(g2),
            "joint_gate_fwer_rate": _rate(gj),
            "mean_oof_delta_ll_per_event": round(
                float(np.mean([c["delta_ll_per_event_m2_vs_m1"] for c in cv_draws])), 6
            ),
            "mean_spec_lb_percentile": round(
                float(np.mean([c["spec_lb_percentile"] for c in cv_draws])), 6
            ),
            "mean_spec_lb_studentized": round(
                float(np.mean([c["spec_lb_studentized"] for c in cv_draws])), 6
            ),
            "frac_v2way_oof_neg_eig": _rate([c["v2way_oof_neg_eig"] for c in cv_draws]),
            "three_model_cv_draw0_check": m3_checks[0] if m3_checks else None,
        }

    return summary


# ---------------------------------------------------------------------------
# 6. Programmatic Stipulation-S1 Diagnostic Figure (Strictly From JSON!)
# ---------------------------------------------------------------------------
def render_calibration_figure(json_path: Path, out_png: Path) -> None:
    """Generate multi-panel Stipulation-S1 null calibration figure strictly from JSON."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import beta as beta_dist

    data = json.loads(json_path.read_text(encoding="utf-8"))
    alpha = float(data["metadata"]["alpha_primary"])
    sc = data["scenarios"]
    s1 = sc["Null_S1_Primary_Lineage"]
    s2 = sc["Null_S2_Misspecified_MotifStress_Lineage"]
    s3 = sc["Null_S3_Singleton_1p1t_Ascertainment"]
    s4 = sc["Null_S4_Motif15bpOnly_Oracle2_Challenge"]
    refit = data["boundary_score_vs_refit_parity"]

    # CVD-safe Okabe-Ito palette
    C_BLUE = "#0072B2"
    C_TEAL = "#009E73"
    C_ORANGE = "#E69F00"
    C_VERM = "#D55E00"
    C_PURPLE = "#CC79A7"
    C_GREY = "#555555"

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2), dpi=300)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # --- Panel A: Empirical FWER / Rejection Rates (Corrected vs 3 Broken Oracles) ---
    rows_a = [
        ("Corrected: ±7 F0 (100-kb block SF)", s1["corrected_procedure_rates_at_0p025"]["blk100k_f0_pm7_signflip"], C_BLUE),
        ("Corrected: ±10 F0 (100-kb block SF)", s1["corrected_procedure_rates_at_0p025"]["blk100k_f0_pm10_signflip"], C_BLUE),
        ("Corrected: 91-freq FWER (shared SF)", s1["corrected_procedure_rates_at_0p025"]["blk100k_fwer_91freq_pm7_shared"], C_BLUE),
        ("Corrected: 182-test FWER (±7 & ±10)", s1["corrected_procedure_rates_at_0p025"]["blk100k_fwer_182tests_dualmask_shared"], C_BLUE),
        ("Corrected: 25-kb block 182-test FWER", s1["corrected_procedure_rates_at_0p025"]["blk25k_fwer_182tests_dualmask_shared"], C_TEAL),
        ("Corrected: Misspecified Motif Stress (182)", s2["corrected_procedure_rates_at_0p025"]["blk100k_fwer_182tests_dualmask_shared"], C_TEAL),
        ("Corrected: Singleton 1p/1t Replay (182)", s3["corrected_procedure_rates_at_0p025"]["blk100k_fwer_182tests_dualmask_shared"], C_TEAL),
        ("Corrected: OOF ΔLL + Specificity Joint", s1["oof_cv_and_specificity"]["joint_gate_fwer_rate"], C_TEAL),
        ("Broken Oracle #3: Unclustered SE (F0)", s1["oracle3_unclustered_site_se"]["f0_pm7_rate_at_0p025"], C_VERM),
        ("Broken Oracle #2: ±4 Mask (15-bp Motif)", s4["oracle2_pm4_mask"]["pm4_blk100k_rate_at_0p025"], C_VERM),
        ("Broken Oracle #1a: Unres. BG (cos, 91f)", s1["oracle1_unrestricted_bg"]["signed_cos_91freq_bonf_rate_at_0p025"], C_ORANGE),
        ("Broken Oracle #1b: Unres. BG (|z|², F0)", s1["oracle1_unrestricted_bg"]["spectral_power_s1_f0_rate_at_0p025"], C_VERM),
    ]
    y_pos = np.arange(len(rows_a))[::-1]
    ax_a.axvline(alpha, color="#222222", linestyle="--", linewidth=1.2, label=f"Target α = {alpha:.3f}")
    ax_a.axvspan(0.0, alpha, color="#009E73", alpha=0.07)
    for yi, (lbl, rec, col) in zip(y_pos, rows_a):
        r = float(rec["rate"])
        lo = float(rec["ci_lo"])
        hi = float(rec["ci_hi"])
        ax_a.errorbar(
            r, yi, xerr=[[r - lo], [hi - r]],
            fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3, markersize=5.5,
        )
        txt_x = min(hi + 0.025, 0.80) if hi < 0.78 else max(lo - 0.20, 0.40)
        ax_a.text(
            hi + 0.015 if hi < 0.82 else lo - 0.015,
            yi,
            f"{r:.3f} ({rec['k']}/{rec['n']})",
            va="center",
            ha="left" if hi < 0.82 else "right",
            fontsize=7.6,
            color=col,
            fontweight="bold" if col == C_VERM else "normal",
        )
    ax_a.axhline(3.5, color="#999999", linestyle=":", linewidth=0.9)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=8.0)
    ax_a.set_xlim(-0.02, 1.06)
    ax_a.set_xlabel("Empirical Rejection Rate / FWER (95% Wilson CI)")
    ax_a.set_title("A. Calibrated Procedure vs. 3 Failing Broken Oracles (Real DEV)")
    ax_a.legend(loc="center right", frameon=True, framealpha=0.9)

    # --- Panel B: Uniform QQ Plot of Null p-Values ---
    qq_series = [
        ("Corrected: Primary (±7 F0, 100-kb)", np.sort(np.asarray(s1["p_values_for_qq"]["blk100k_f0_pm7_signflip"])), C_BLUE, "-"),
        ("Corrected: Stress Null (182-test FWER)", np.sort(np.asarray(s2["p_values_for_qq"]["blk100k_fwer_182_shared"])), C_TEAL, "--"),
        ("Corrected: Singleton 1p/1t (±7 F0)", np.sort(np.asarray(s3["p_values_for_qq"]["blk100k_f0_pm7_signflip"])), C_PURPLE, "-."),
        ("Broken Oracle #3: Unclustered SE (F0)", np.sort(np.asarray(s1["p_values_for_qq"]["oracle3_uncl_f0"])), C_ORANGE, "-"),
        ("Broken Oracle #2: ±4 Mask (15-bp)", np.sort(np.asarray(s4["oracle2_pm4_mask"]["p_values_blk100k"])), C_VERM, "-"),
    ]
    n_ref = len(qq_series[0][1])
    grid_u = (np.arange(1, n_ref + 1) - 0.5) / float(n_ref)
    exp_x = -np.log10(grid_u)
    ci_lo_y = -np.log10(beta_dist.ppf(0.975, np.arange(1, n_ref + 1), n_ref - np.arange(1, n_ref + 1) + 1))
    ci_hi_y = -np.log10(beta_dist.ppf(0.025, np.arange(1, n_ref + 1), n_ref - np.arange(1, n_ref + 1) + 1))
    ax_b.fill_between(exp_x, ci_lo_y, ci_hi_y, color="#CCCCCC", alpha=0.45, label="95% Uniform QQ Band")
    ax_b.plot([0, exp_x.max()], [0, exp_x.max()], color="#222222", linestyle="--", linewidth=1.1, label="Ideal Uniform (y = x)")
    ax_b.axhline(-np.log10(alpha), color="#555555", linestyle=":", linewidth=1.0)
    ax_b.text(0.05, -np.log10(alpha) + 0.08, f"α = {alpha:.3f}", fontsize=7.8, color="#555555")
    for lbl, p_sorted, col, ls in qq_series:
        m = p_sorted.size
        u_m = (np.arange(1, m + 1) - 0.5) / float(m)
        x_m = -np.log10(u_m)
        y_m = -np.log10(np.clip(p_sorted, 1e-6, 1.0))
        ax_b.plot(x_m, y_m, color=col, linestyle=ls, linewidth=1.7, label=lbl)
    ax_b.set_xlim(0.0, max(2.6, float(exp_x.max()) + 0.1))
    ax_b.set_ylim(0.0, 6.2)
    ax_b.set_xlabel("Expected −log10(p) under Uniform(0, 1)")
    ax_b.set_ylabel("Observed −log10(p) [capped at 6]")
    ax_b.set_title("B. Null p-Value Calibration QQ (Corrected vs. Broken Oracles)")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=7.5)

    # --- Panel C: Fast FitNullOnceScanner Score vs Exact Full Refit Parity ---
    pts = refit["all_points"]
    p_sc = np.array([pt["p_score"] for pt in pts], dtype=np.float64)
    p_lr = np.array([pt["p_lrt"] for pt in pts], dtype=np.float64)
    near_b = np.array([pt["near_boundary"] for pt in pts], dtype=bool)
    ax_c.plot([0, 1], [0, 1], color="#222222", linestyle="--", linewidth=1.0, zorder=1)
    ax_c.scatter(p_lr[~near_b], p_sc[~near_b], s=18, alpha=0.55, color=C_GREY, label=f"Interior draws (n={int(np.sum(~near_b))})", zorder=2)
    ax_c.scatter(p_lr[near_b], p_sc[near_b], s=28, alpha=0.85, color=C_BLUE, edgecolor="white", linewidth=0.4, label=f"Near-boundary [0.005, 0.10] (n={int(np.sum(near_b))})", zorder=3)
    ax_c.axvline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    ax_c.axhline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    ax_c.set_xlim(-0.02, 1.02)
    ax_c.set_ylim(-0.02, 1.02)
    ax_c.set_xlabel("Exact Full Conditional-Bernoulli Refit p_LRT")
    ax_c.set_ylabel("Fast FitNullOnceScanner W-Metric p_score")
    ax_c.set_title("C. Fast Score vs. Exact Refit Parity (Boundary Zoom)")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    # Zoomed inset near p = 0.025 decision boundary (positioned cleanly clear of diagonal dots)
    ins = ax_c.inset_axes([0.09, 0.57, 0.36, 0.36])
    ins.plot([0, 0.10], [0, 0.10], color="#222222", linestyle="--", linewidth=0.9)
    ins.axvline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    ins.axhline(alpha, color=C_VERM, linestyle=":", linewidth=1.0)
    ins.scatter(p_lr[near_b], p_sc[near_b], s=22, alpha=0.85, color=C_BLUE, edgecolor="white", linewidth=0.3)
    ins.set_xlim(0.0, 0.10)
    ins.set_ylim(0.0, 0.10)
    ins.set_title(
        f"Max |Δp|={refit['boundary_summary']['max_abs_p_diff']:.4f}, Agree={100.0*refit['boundary_summary']['decision_agreement_rate_0p025']:.1f}%",
        fontsize=7.3,
        pad=3,
    )
    ins.tick_params(labelsize=7.0)

    # --- Panel D: Two-Way Sandwich V_2way Raw Eigenvalue Diagnostics (17 Plants x Blocks) ---
    eigs_s1 = np.asarray(s1["v2way_eigenvalue_diagnostics"]["min_eig_2df_100k_values"], dtype=np.float64)
    eigs_s3 = np.asarray(s3["v2way_eigenvalue_diagnostics"]["min_eig_2df_100k_values"], dtype=np.float64)
    neg_pct_s1 = 100.0 * s1["v2way_eigenvalue_diagnostics"]["frac_neg_eig_2df_100k"]["rate"]
    neg_pct_s3 = 100.0 * s3["v2way_eigenvalue_diagnostics"]["frac_neg_eig_2df_100k"]["rate"]
    deff_s1 = s1["deff_diagnostics"]["deff_100kb_mean"]
    deff_s3 = s3["deff_diagnostics"]["deff_100kb_mean"]

    bins = np.linspace(min(float(eigs_s1.min()), float(eigs_s3.min()), -1.0), max(float(eigs_s1.max()), float(eigs_s3.max()), 1.0), 30)
    ax_d.hist(eigs_s1, bins=bins, alpha=0.60, color=C_BLUE, label=f"Lineage Primary (neg λ: {neg_pct_s1:.1f}%, DEFF={deff_s1:.2f})")
    ax_d.hist(eigs_s3, bins=bins, alpha=0.55, color=C_ORANGE, label=f"Singleton 1p/1t (neg λ: {neg_pct_s3:.1f}%, DEFF={deff_s3:.2f})")
    ax_d.axvline(0.0, color=C_VERM, linestyle="--", linewidth=1.4, label="Non-PD boundary (min λ = 0)")
    ax_d.set_xlabel("Raw min_eig(V_2way_raw) [2-df F0, 17 plants × 100-kb blocks]")
    ax_d.set_ylabel("Null Draws")
    ax_d.set_title("D. Two-Way V_2way Raw Eigenvalues (G = 17 < 20)")
    ax_d.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.suptitle(
        "Experiment A (Maize Mu, W22 v2 DEV) — Order 2 Blind Real-DEV-Support Null Calibration & Oracle-Fail Suite",
        fontsize=12.0,
        fontweight="bold",
        y=0.992,
    )
    fig.text(
        0.5,
        0.006,
        (
            f"100% blind to real 10.3 bp event outcomes (j_obs never read). Panel: {data['panel_summary']['n_100kb_blocks']} real DEV 100-kb blocks "
            f"({data['panel_summary']['n_500bp_tiles']} 500-bp tiles, {data['panel_summary']['n_unique_e4_candidates']:,} E4 candidates, "
            f"chr1/4/7/10, 17 active plants). Two-sided α = {alpha:.3f} (Exp A / Exp B family preserved)."
        ),
        ha="center",
        fontsize=8.2,
        color="#333333",
    )
    fig.tight_layout(rect=[0.0, 0.025, 1.0, 0.968])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 7. Main Execution Harness
# ---------------------------------------------------------------------------
def main() -> None:
    # FIRST-LINE LOCK & SPLIT GUARDS (active under python3 -O; ZERO assert statements)
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha256 = tg.check_frozen_corduroy_so()

    parser = argparse.ArgumentParser(description="Exp A Order-2 Blind Real-DEV-Support Null Calibration")
    parser.add_argument("--benchmark-only", action="store_true", help="Run fast 10-draw timing/RSS benchmark only")
    parser.add_argument("--plot-only", action="store_true", help="Regenerate figure strictly from existing JSON")
    parser.add_argument("--chroms", nargs="+", default=list(DEV_CHROMS_ORDER), help="DEV chromosomes to include")
    parser.add_argument("--n-blocks-100k", type=int, default=80, help="Stratified real occupied 100-kb DEV blocks")
    parser.add_argument("--max-tiles-per-block", type=int, default=3, help="Max occupied 500-bp tiles per 100-kb block")
    parser.add_argument("--expected-events", type=float, default=950.0, help="Expected concordant events per draw")
    parser.add_argument("--n-sim-primary", type=int, default=120, help="Null draws for S1 Primary")
    parser.add_argument("--n-sim-stress", type=int, default=100, help="Null draws for S2 Motif-Stress")
    parser.add_argument("--n-sim-singleton", type=int, default=100, help="Null draws for S3 Singleton replay")
    parser.add_argument("--n-sim-oracle2", type=int, default=100, help="Null draws for S4 Motif-only Oracle #2")
    parser.add_argument("--n-cv-draws", type=int, default=24, help="Draws with full 5-fold buffered CV + 77-rival specificity")
    parser.add_argument("--n-resamples", type=int, default=1000, help="Shared block sign-flip resamples per draw")
    parser.add_argument("--n-boot-spec", type=int, default=600, help="Shared block bootstrap resamples for specificity")
    parser.add_argument("--workers", type=int, default=4, help="Max parallel single-threaded workers (<= 4)")
    parser.add_argument("--seed", type=int, default=20260401, help="Master deterministic RNG seed")
    args = parser.parse_args()

    if args.plot_only:
        _require(OUT_JSON.is_file(), f"Missing JSON for --plot-only: {OUT_JSON}")
        render_calibration_figure(OUT_JSON, OUT_FIG)
        print(f"Regenerated {OUT_FIG} strictly from {OUT_JSON}", flush=True)
        return

    _require(1 <= args.workers <= 4, f"Compute cap violated: workers must be in [1, 4], got {args.workers}")
    for c in args.chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    t_start = time.perf_counter()
    verified_hashes, pwm_pm15, tile_bg = verify_opportunity_cache_and_load_motif()
    grid = build_competitor_grid()
    _require(grid.n_freqs == 91, f"Expected 91 competitor frequencies, got {grid.n_freqs}")

    panel = build_real_dev_support_panel(
        target_chroms=args.chroms,
        n_blocks_100k_target=args.n_blocks_100k,
        max_tiles_per_100k_block=args.max_tiles_per_block,
        n_unres_bg_total=40_000,
        pwm_pm15=pwm_pm15,
        grid=grid,
        seed=args.seed,
    )
    print(
        f"[panel] {panel['panel_summary']['n_100kb_blocks']} blocks_100k | "
        f"{panel['panel_summary']['n_500bp_tiles']} tiles | "
        f"{panel['panel_summary']['n_unique_e4_candidates']:,} E4 cands | "
        f"load={panel['panel_summary']['load_and_project_sec']}s | "
        f"RSS={panel['panel_summary']['rss_gb_after_panel']} GB",
        flush=True,
    )

    # Populate read-only global context before fork (Linux copy-on-write shares panel arrays across workers!)
    _WORKER_CTX["panel"] = panel
    _WORKER_CTX["grid"] = grid

    # Configure strict 1-thread BLAS inside forked workers so total CPU threads <= args.workers <= 4
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    def _run_batch(tasks: list[tuple[Any, ...]], label: str) -> list[dict[str, Any]]:
        tb0 = time.perf_counter()
        if args.workers == 1 or len(tasks) <= 1:
            results = [_evaluate_one_null_draw_worker(t) for t in tasks]
        else:
            ctx = mp.get_context("fork")
            results = []
            with ctx.Pool(processes=args.workers) as pool:
                for done_i, res in enumerate(pool.imap_unordered(_evaluate_one_null_draw_worker, tasks, chunksize=1), start=1):
                    results.append(res)
                    if done_i % 25 == 0 or done_i == len(tasks):
                        dt_now = time.perf_counter() - tb0
                        print(f"  [{label}] {done_i}/{len(tasks)} done in {dt_now:.1f}s ({dt_now/done_i:.2f}s/draw)", flush=True)
            results.sort(key=lambda r: int(r["draw_idx"]))
        dt = time.perf_counter() - tb0
        print(f"[{label}] n={len(tasks)} draws finished in {dt:.2f}s ({dt/max(len(tasks),1):.2f}s/draw) | RSS={_rss_gb_decimal()} GB", flush=True)
        return results

    def _estimate_warm_coef(sim_cfg: dict[str, Any], seed_val: int) -> np.ndarray:
        """Fast single null-fit warm-start estimate (converges Newton to identical global concave MLE)."""
        sim0 = simulate_null_cohort(panel, np.random.default_rng(seed_val), **sim_cfg)
        X0 = panel["X_nuis"][sim0["row_to_cand"]]
        x0_sd = np.where(np.std(X0, axis=0) > 1e-12, np.std(X0, axis=0), 1.0)
        X0_std = (X0 - np.mean(X0, axis=0)[None, :]) / x0_sd[None, :]
        fit0 = fit_conditional_choice(sim0["dataset"], X0_std, family="bernoulli", l2_penalty=0.0, tol=1e-6)
        return fit0.coef.copy()

    if args.benchmark_only:
        sim_cfg_bm = {
            "gamma_motif": 1.0,
            "gamma_shoulder": 1.0,
            "gamma_nonlin": 0.0,
            "gamma_recov": 1.0,
            "sigma_site_hotspot": 2.0,
            "expected_total_events": args.expected_events,
            "ascertainment": "bound_B_primary",
        }
        tw0 = time.perf_counter()
        warm_c = _estimate_warm_coef(sim_cfg_bm, args.seed + 999)
        print(f"[warm_init] done in {time.perf_counter()-tw0:.2f}s", flush=True)
        # Benchmark 8 fast-scanner draws + 2 CV/specificity draws across 4 workers
        bm_fast = [
            ("Benchmark_10", i, args.seed + 10_000 + i, sim_cfg_bm, args.n_resamples, True, True, (i < 2), False, args.n_boot_spec, warm_c)
            for i in range(2, 10)
        ]
        bm_cv = [
            ("Benchmark_10", i, args.seed + 10_000 + i, sim_cfg_bm, args.n_resamples, True, True, True, True, args.n_boot_spec, warm_c)
            for i in range(0, 2)
        ]
        res_fast = _run_batch(bm_fast, "benchmark_8_non_cv_draws")
        res_cv = _run_batch(bm_cv, "benchmark_2_cv_draws")
        bm_res = res_cv + res_fast
        bm_sum = _summarize_scenario_draws(bm_res)
        print(json.dumps({
            "panel_summary": panel["panel_summary"],
            "cohort_stats": bm_sum["cohort_stats"],
            "deff": bm_sum["deff_diagnostics"],
            "corrected_f0_100k": bm_sum["corrected_procedure_rates_at_0p025"]["blk100k_f0_pm7_signflip"],
            "corrected_182_100k": bm_sum["corrected_procedure_rates_at_0p025"]["blk100k_fwer_182tests_dualmask_shared"],
            "oracle1_cos_f0": bm_sum["oracle1_unrestricted_bg"]["signed_cos_f0_rate_at_0p025"],
            "oracle1_pow_f0": bm_sum["oracle1_unrestricted_bg"]["spectral_power_s1_f0_rate_at_0p025"],
            "oracle2_pm4": bm_sum["oracle2_pm4_mask"]["pm4_blk100k_rate_at_0p025"],
            "oracle3_uncl": bm_sum["oracle3_unclustered_site_se"]["f0_pm7_rate_at_0p025"],
            "v2way_neg_2df": bm_sum["v2way_eigenvalue_diagnostics"]["frac_neg_eig_2df_100k"],
            "oof_cv": bm_sum.get("oof_cv_and_specificity"),
            "peak_rss_gb": _rss_gb_decimal(),
            "total_elapsed_sec": round(time.perf_counter() - t_start, 2),
        }, indent=2), flush=True)
        return

    # --- Full Calibrated Order-2 Run (4 Scenarios) ---
    scenarios_cfg: list[tuple[str, int, dict[str, Any], bool, bool, int, int]] = [
        (
            "Null_S1_Primary_Lineage",
            args.n_sim_primary,
            {
                "gamma_motif": 1.0,
                "gamma_shoulder": 1.0,
                "gamma_nonlin": 0.0,
                "gamma_recov": 1.0,
                "sigma_site_hotspot": 2.6,
                "expected_total_events": args.expected_events,
                "ascertainment": "bound_B_primary",
            },
            True,   # run_oracle1
            False,  # run_oracle2 (dedicated clean motif-only challenge in S4)
            28,     # forced refit draws (+ all automatic boundary draws!)
            args.n_cv_draws,  # full buffered CV + 77-rival simultaneous specificity
        ),
        (
            "Null_S2_Misspecified_MotifStress_Lineage",
            args.n_sim_stress,
            {
                "gamma_motif": 1.0,
                "gamma_shoulder": 1.0,
                "gamma_nonlin": 0.8,
                "gamma_recov": 1.25,
                "sigma_site_hotspot": 2.6,
                "expected_total_events": args.expected_events,
                "ascertainment": "bound_B_primary",
            },
            False,
            False,
            20,
            max(16, args.n_cv_draws // 2),
        ),
        (
            "Null_S3_Singleton_1p1t_Ascertainment",
            args.n_sim_singleton,
            {
                "gamma_motif": 1.0,
                "gamma_shoulder": 1.0,
                "gamma_nonlin": 0.5,
                "gamma_recov": 1.0,
                "sigma_site_hotspot": 2.6,
                "expected_total_events": args.expected_events * 1.9,
                "ascertainment": "singleton_1p1t",
            },
            False,
            False,
            16,
            0,
        ),
        (
            "Null_S4_Motif15bpOnly_Oracle2_Challenge",
            args.n_sim_oracle2,
            {
                "gamma_motif": 1.0,
                "gamma_shoulder": 0.0,
                "gamma_nonlin": 0.0,
                "gamma_recov": 0.0,
                "sigma_site_hotspot": 0.0,
                "expected_total_events": 1600.0,
                "ascertainment": "bound_B_primary",
            },
            False,
            True,   # Broken Oracle #2: 9-bp ±4 mask vs 15-bp target motif ALONE!
            10,
            0,
        ),
    ]

    all_scenario_summaries: dict[str, Any] = {}
    all_refit_points: list[dict[str, Any]] = []
    seed_cursor = args.seed + 100_000

    for sc_name, n_draws, sc_cfg, do_o1, do_o2, n_refit_force, n_cv in scenarios_cfg:
        warm_c = _estimate_warm_coef(sc_cfg, seed_cursor - 1)
        tasks = [
            (
                sc_name,
                i,
                seed_cursor + i,
                sc_cfg,
                args.n_resamples,
                do_o1,
                do_o2,
                (i < n_refit_force),
                (i < n_cv),
                args.n_boot_spec,
                warm_c,
            )
            for i in range(n_draws)
        ]
        seed_cursor += n_draws + 10_000
        draws = _run_batch(tasks, sc_name)
        all_scenario_summaries[sc_name] = {
            "generative_config": sc_cfg,
            **_summarize_scenario_draws(draws, alpha=ALPHA_PRIMARY),
        }
        for d in draws:
            if "score_vs_refit" in d:
                pt = dict(d["score_vs_refit"])
                pt["scenario"] = sc_name
                pt["draw_idx"] = int(d["draw_idx"])
                all_refit_points.append(pt)

    # Summarize Score-vs-Refit Parity (overall + boundary window [0.005, 0.10] around p = 0.025)
    def _refit_block(pts: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
        if not pts:
            return {"n": 0}
        diffs = [float(p["abs_p_diff_score_lrt"]) for p in pts]
        rels = [float(p["rel_stat_diff_score_lrt"]) for p in pts]
        agrees = [bool(p["decision_agrees_0p025"]) for p in pts]
        ors = [float(p["or_per_within_set_sd"]) for p in pts]
        return {
            "n": len(pts),
            "median_abs_p_diff": round(float(np.median(diffs)), 6),
            "p95_abs_p_diff": round(float(np.percentile(diffs, 95)), 6),
            "max_abs_p_diff": round(float(np.max(diffs)), 6),
            "median_rel_stat_diff": round(float(np.median(rels)), 6),
            "p95_rel_stat_diff": round(float(np.percentile(rels, 95)), 6),
            "max_rel_stat_diff": round(float(np.max(rels)), 6),
            "decision_agreement_count": int(sum(1 for a in agrees if a)),
            "decision_agreement_rate_0p025": round(float(np.mean(agrees)), 5),
            "median_actual_fit_or_per_sd": round(float(np.median(ors)), 5),
        }

    boundary_pts = [p for p in all_refit_points if p["near_boundary"]]
    refit_summary = {
        "decision_boundary": ALPHA_PRIMARY,
        "boundary_window": [0.005, 0.10],
        "overall_summary": _refit_block(all_refit_points),
        "boundary_summary": _refit_block(boundary_pts),
        "all_points": [
            {
                "scenario": p["scenario"],
                "draw_idx": p["draw_idx"],
                "p_score": round(p["p_score"], 6),
                "p_lrt": round(p["p_lrt"], 6),
                "abs_p_diff": round(p["abs_p_diff_score_lrt"], 6),
                "near_boundary": p["near_boundary"],
                "decision_agrees": p["decision_agrees_0p025"],
            }
            for p in all_refit_points
        ],
    }

    # Explicit Pass/Fail Calibration Verdict Table
    s1_rates = all_scenario_summaries["Null_S1_Primary_Lineage"]["corrected_procedure_rates_at_0p025"]
    s2_rates = all_scenario_summaries["Null_S2_Misspecified_MotifStress_Lineage"]["corrected_procedure_rates_at_0p025"]
    s3_rates = all_scenario_summaries["Null_S3_Singleton_1p1t_Ascertainment"]["corrected_procedure_rates_at_0p025"]
    s4_rates = all_scenario_summaries["Null_S4_Motif15bpOnly_Oracle2_Challenge"]["corrected_procedure_rates_at_0p025"]

    o1_pow_rate = all_scenario_summaries["Null_S1_Primary_Lineage"]["oracle1_unrestricted_bg"]["spectral_power_s1_f0_rate_at_0p025"]["rate"]
    o1_cos91_rate = all_scenario_summaries["Null_S1_Primary_Lineage"]["oracle1_unrestricted_bg"]["signed_cos_91freq_bonf_rate_at_0p025"]["rate"]
    o2_rate = all_scenario_summaries["Null_S4_Motif15bpOnly_Oracle2_Challenge"]["oracle2_pm4_mask"]["pm4_blk100k_rate_at_0p025"]["rate"]
    o3_rate = all_scenario_summaries["Null_S1_Primary_Lineage"]["oracle3_unclustered_site_se"]["f0_pm7_rate_at_0p025"]["rate"]

    def _ci_covers_or_below(rec: Mapping[str, Any]) -> bool:
        return float(rec["ci_lo"]) <= ALPHA_PRIMARY

    verdicts = {
        "corrected_s1_f0_calibrated": _ci_covers_or_below(s1_rates["blk100k_f0_pm7_signflip"]),
        "corrected_s1_182_fwer_calibrated": _ci_covers_or_below(s1_rates["blk100k_fwer_182tests_dualmask_shared"]),
        "corrected_s2_stress_182_fwer_calibrated": _ci_covers_or_below(s2_rates["blk100k_fwer_182tests_dualmask_shared"]),
        "corrected_s3_singleton_182_fwer_calibrated": _ci_covers_or_below(s3_rates["blk100k_fwer_182tests_dualmask_shared"]),
        "corrected_s4_pm7_f0_calibrated": _ci_covers_or_below(s4_rates["blk100k_f0_pm7_signflip"]),
        "corrected_oof_specificity_joint_calibrated": _ci_covers_or_below(
            all_scenario_summaries["Null_S1_Primary_Lineage"]["oof_cv_and_specificity"]["joint_gate_fwer_rate"]
        ),
        "oracle1_unrestricted_bg_visibly_fails_gt_0p15": bool(max(o1_pow_rate, o1_cos91_rate) > 0.15),
        "oracle2_pm4_mask_visibly_fails_gt_0p025": bool(o2_rate > 0.15),
        "oracle3_unclustered_se_visibly_fails_gt_0p025": bool(o3_rate > 0.08),
        "all_order2_calibration_gates_pass": False,
    }
    verdicts["all_order2_calibration_gates_pass"] = all(
        v for k, v in verdicts.items() if k != "all_order2_calibration_gates_pass"
    )

    elapsed_total = round(time.perf_counter() - t_start, 2)
    payload = {
        "metadata": {
            "audit_version": "TOL_EXP_A_ORDER2_BLIND_NULL_CALIBRATION_v1",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "script": "investigations/tree_of_life/exp_a_blind_null_calibration.py",
            "frozen_corduroy_so_sha256": so_sha256,
            "real_observed_coordinates_read": False,
            "real_10_3bp_phase_outcomes_computed": False,
            "split_lock": {
                "dev_chroms_processed": list(args.chroms),
                "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
                "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
            },
            "alpha_primary": ALPHA_PRIMARY,
            "competitor_grid": {
                "n_freqs": int(grid.n_freqs),
                "f0_target_bp": round(1.0 / F0_TARGET, 6),
                "f0_index": int(grid.f0_index),
                "n_target_band": int(np.sum(grid.target_band_mask)),
                "n_offband_rivals": int(np.sum(grid.offband_rival_mask)),
                "n_gap_9_10": int(np.sum(grid.gap_9_10_mask)),
                "n_gap_10p6_11p5": int(np.sum(grid.gap_10p6_11p5_mask)),
                "n_coding_harmonics": int(np.sum(grid.coding_harmonic_mask)),
                "n_comb_harmonics": int(np.sum(grid.comb_harmonic_mask)),
            },
            "compute_profile": {
                "workers": int(args.workers),
                "n_resamples_signflip": int(args.n_resamples),
                "n_boot_specificity": int(args.n_boot_spec),
                "elapsed_sec": elapsed_total,
                "peak_rss_gb_decimal": _rss_gb_decimal(),
            },
            "seed": int(args.seed),
        },
        "verified_dev_opportunity_v2_cache": verified_hashes,
        "panel_summary": panel["panel_summary"],
        "chrom_summary": panel["chrom_summary"],
        "projector_invariance_checks": panel["mutation_invariance_max_err"],
        "scenarios": all_scenario_summaries,
        "boundary_score_vs_refit_parity": refit_summary,
        "calibration_verdicts": verdicts,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    render_calibration_figure(OUT_JSON, OUT_FIG)
    print(
        f"[DONE] Wrote {OUT_JSON} & {OUT_FIG} | elapsed={elapsed_total}s | "
        f"peak_RSS={_rss_gb_decimal()} GB | all_gates_pass={verdicts['all_order2_calibration_gates_pass']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
