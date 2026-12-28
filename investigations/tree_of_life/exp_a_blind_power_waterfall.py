"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 3 Blind "Where Power Is Lost"
4-Column Waterfall & Paired 3-Stage Ascertainment Censoring Diagnostic.

STRICT COMPLIANCE & STRUCTURAL BLINDNESS:
1. First-line split & frozen-binary guards (`tol_guard`) active under `python3 -O`
   (ZERO `assert` statements in AST). `DEV` = W22 v2 `chr1, chr4, chr7, chr10` ONLY.
   `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) are hard-refused
   at startup, at every FASTA header, and at every cache load.
2. Verifies SHA256 hashes of all 5 files in `dev_opportunity_v2/` against
   `results/tol_exp_a_blind_opportunity.json`.
3. 100% BLIND TO REAL `10.3 bp` (AND RIVAL-GRID) EVENT OUTCOMES:
   - Column 1 (`center_0based`) of `dev_events_common_contract.npz` is dropped immediately
     on load and NEVER read, stored, indexed, or correlated with any flanking projection.
   - Every outcome `Y_sim` is simulated strictly on real W22 v2 `DEV` `E4`-eligible
     candidate supports.
4. Directly imports and reuses `investigations/tree_of_life/choice_lab/`
   (`projector.py`, `likelihood.py`, `clustered_cv.py`).
5. Compute cap: `OMP_NUM_THREADS=4`, peak RAM `< 3.5 GB`, single-chromosome streaming
   for FASTA extraction into a compact (~51 MB) active-tile sequence cache.
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import math
import os
import resource
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Respect thread ceiling before NumPy/SciPy BLAS initialization when invoked directly
for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    if _env_k not in os.environ:
        os.environ[_env_k] = "4"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import tol_guard as tg
from choice_lab import clustered_cv as ccv
from choice_lab import likelihood as clik
from choice_lab import projector as cproj

# ---------------------------------------------------------------------------
# Constants & Paths (DEV ONLY)
# ---------------------------------------------------------------------------
MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
CACHE_DIR = MAIZE_DIR / "dev_opportunity_v2"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"

OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_power_waterfall.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_exp_a_power_waterfall.png"

DEV_CHROMS_ORDER = ("chr10", "chr7", "chr4", "chr1")
DEV_CHROMS = frozenset(DEV_CHROMS_ORDER)
VAL_DEV_CHROMS = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

TILE_BP = 500
BLOCK_BP = 100_000
TILES_PER_BLOCK = BLOCK_BP // TILE_BP  # 200
WIN_L = 147
HALF_L = 73
SEG_LEN = TILE_BP + WIN_L - 1  # 646 bp
N_STEPS = WIN_L - 1  # 146 steps

ALPHA_TWO_SIDED = 0.025  # Preserving Exp A / Exp B family allocation (no recycling)
Z_CRIT_TWO_SIDED = float(norm.ppf(1.0 - ALPHA_TWO_SIDED / 2.0))  # 2.2414027276...
N_CV_FOLDS = 5
BUFFER_BP = 100_000.0
MIN_PLANTS_CONSISTENT = 14  # Exact binomial two-sided p=0.0127 <= 0.025 for G=17 plants

N_NUIS = 11
MASK_RADII = (7, 10)  # Primary ±7 (15-bp core) and Sensitivity ±10 (21-bp core)

# Packed base + softmask LUT: bits 0..2 = {0:A,1:C,2:G,3:T,4:N}, bit 3 = softmask
_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0 | 8), (ord("c"), 1 | 8), (ord("g"), 2 | 8), (ord("t"), 3 | 8),
    (ord("n"), 4 | 8),
):
    _PACKED_LUT[_ch] = _v

# Exact baseline nuisance coefficients used for realistic generative choice on DEV supports
# [s_motif, s_motif^2, gc_c, gc_c^2, gc_c^3, g_c, ww_c, ss_c, soft_147, d3_flank_c, recov_asym]
TRUE_NUIS_BETA = np.array(
    [1.00, 0.05, 0.35, -0.40, 0.0, 0.0, 0.10, 0.10, -0.80, 0.20, 0.12],
    dtype=np.float64,
)

# Model 3 inner-CV ridge grid (strictly positive per choice_lab.clustered_cv.validate_model3_design)
L2_POS_GRID = (10.0, 50.0, 250.0, 1000.0, 5000.0, 25000.0)


def _check(cond: bool, msg: str) -> None:
    """Explicit runtime guard active under `python3 -O` (zero `assert` statements)."""
    if not cond:
        raise RuntimeError(msg)


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def wilson_ci_95(k: int, n: int) -> tuple[float, float]:
    """Exact 95% Wilson score interval for binomial proportion k / n."""
    if n <= 0:
        return (0.0, 1.0)
    z = 1.959963984540054
    p = float(k) / float(n)
    denom = 1.0 + (z * z) / float(n)
    center = (p + (z * z) / (2.0 * float(n))) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p)) / float(n) + (z * z) / (4.0 * float(n) * float(n)))
    return (round(max(0.0, center - half), 5), round(min(1.0, center + half), 5))


# ---------------------------------------------------------------------------
# 1. Cache SHA256 Verification & Blind Opportunity Loader
# ---------------------------------------------------------------------------
def verify_opportunity_cache_and_load_motif() -> tuple[dict[str, str], np.ndarray, list[float]]:
    """Verify SHA256 hashes of all 5 dev_opportunity_v2/ files against tol_exp_a_blind_opportunity.json
    and extract the empirical [-7, +7] 15-bp palindrome-symmetrized PWM (strictly inside core).
    """
    _check(OPP_JSON.is_file(), f"Missing Order-1 opportunity JSON: {OPP_JSON}")
    opp = json.loads(OPP_JSON.read_text(encoding="utf-8"))
    _check(
        opp.get("real_10_3bp_phase_outcomes_computed") is False,
        "Order-1 opportunity JSON must have real_10_3bp_phase_outcomes_computed == False",
    )

    cache_meta = opp["common_contract_opportunity_and_motif"]["dev_opportunity_v2_cache"]
    _check(
        cache_meta.get("real_10_3bp_phase_stored") is False,
        "Opportunity cache must have real_10_3bp_phase_stored == False",
    )
    files_meta = cache_meta["files"]
    expected_names = {
        "dev_eligibility_chr10.npz",
        "dev_eligibility_chr7.npz",
        "dev_eligibility_chr4.npz",
        "dev_eligibility_chr1.npz",
        "dev_events_common_contract.npz",
    }
    _check(set(files_meta.keys()) == expected_names, f"Unexpected cache manifest keys: {sorted(files_meta.keys())}")

    verified_hashes: dict[str, str] = {}
    for fname in sorted(expected_names):
        if fname.startswith("dev_eligibility_"):
            ch = fname.replace("dev_eligibility_", "").replace(".npz", "")
            tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)
        fpath = CACHE_DIR / fname
        actual_sha = tg.sha256_file(fpath)
        exp_sha = str(files_meta[fname]["sha256"])
        _check(
            actual_sha == exp_sha,
            f"SHA256 mismatch for {fpath}: expected {exp_sha}, got {actual_sha}",
        )
        verified_hashes[fname] = actual_sha

    # Build empirical 15-bp ([-7, +7]) PWM strictly inside core from bound_B unique coords
    motif_block = opp["common_contract_opportunity_and_motif"]["extended_motif_footprint_pm15"][
        "bound_B_primary_unique_coords_E4"
    ]
    tile_bg = np.asarray(motif_block["tile_bg_acgt"], dtype=np.float64)
    tile_bg = tile_bg / float(np.sum(tile_bg))
    per_off = {int(rec["offset_bp"]): rec for rec in motif_block["per_offset_pm15"]}
    pwm_15 = np.zeros((15, 5), dtype=np.float64)  # col 4 = N -> 0.0
    for idx, off in enumerate(range(-7, 8)):
        rec = per_off[off]
        probs = np.array([rec["A"], rec["C"], rec["G"], rec["T"]], dtype=np.float64)
        probs = np.clip(probs, 1e-6, 1.0)
        probs = probs / float(np.sum(probs))
        # Log-odds relative to local 500-bp tile ACGT background
        pwm_15[idx, :4] = np.log(probs / np.clip(tile_bg, 1e-6, 1.0))
    # Symmetrize palindrome exactly: PWM[-off, comp(b)] = PWM[+off, b]
    pwm_rc = pwm_15[::-1, [3, 2, 1, 0, 4]]
    pwm_15 = 0.5 * (pwm_15 + pwm_rc)

    return verified_hashes, pwm_15, [float(x) for x in tile_bg]


def load_blind_risk_set_structures() -> dict[str, Any]:
    """Load ONLY non-coordinate risk-set counts & metadata from dev_events_common_contract.npz.

    STRUCTURAL BLINDNESS GUARANTEE:
    Column 1 (`center_0based`) is explicitly dropped on load and NEVER referenced anywhere.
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

        # Immediately extract ONLY non-coordinate columns; NEVER keep center_0based!
        raw_ev = d["events"]
        c_idx = raw_ev[:, 0].astype(np.int16).copy()
        tid = raw_ev[:, 2].astype(np.int32).copy()
        p_idx = raw_ev[:, 3].astype(np.int16).copy()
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

    # Build unified sorted list of unique active tiles across bound_B U singleton_1p1t
    active_union = mask_bb | mask_sg
    # Verify bio_idx >= 0 on all tissue-specific events
    _check(bool(np.all(bio_idx[active_union] >= 0)), "Found negative bio_idx in tissue-specific active events")

    # Pack (c_idx, tid) into unique int64 tile keys
    tile_key_all = c_idx[active_union].astype(np.int64) * 10_000_000 + tid[active_union].astype(np.int64)
    uniq_tile_keys = np.unique(tile_key_all)
    n_tiles = int(uniq_tile_keys.size)
    tile_chrom_idx = (uniq_tile_keys // 10_000_000).astype(np.int16)
    tile_tid = (uniq_tile_keys % 10_000_000).astype(np.int32)
    tile_block_key = tile_chrom_idx.astype(np.int64) * 100_000 + (tile_tid // TILES_PER_BLOCK).astype(np.int64)
    uniq_blocks, tile_block_idx = np.unique(tile_block_key, return_inverse=True)
    tile_block_idx = tile_block_idx.astype(np.int32)
    n_blocks = int(uniq_blocks.size)

    def _build_regime(mask: np.ndarray) -> dict[str, Any]:
        rc = c_idx[mask]
        rt = tid[mask]
        rb = bio_idx[mask]
        rp = p_idx[mask]
        tkey = rc.astype(np.int64) * 10_000_000 + rt.astype(np.int64)
        u_idx = np.searchsorted(uniq_tile_keys, tkey).astype(np.int32)
        # Risk set = (u_idx, bio_idx)
        rs_key = u_idx.astype(np.int64) * 64 + rb.astype(np.int64)
        uniq_rs, counts = np.unique(rs_key, return_counts=True)
        rs_tile_idx = (uniq_rs // 64).astype(np.int32)
        rs_bio_idx = (uniq_rs % 64).astype(np.int16)
        rs_plant_idx = bio_plant_idx[rs_bio_idx].astype(np.int16)
        rs_k = counts.astype(np.int16)
        # Tile total k
        tile_k = np.bincount(u_idx, minlength=n_tiles).astype(np.int32)
        block_k = np.bincount(tile_block_idx[u_idx], minlength=n_blocks).astype(np.int32)
        plant_k = np.bincount(rp, minlength=len(plant_names)).astype(np.int32)
        bio_k = np.bincount(rb, minlength=len(bio_names)).astype(np.int32)
        # CSR-like index from tile -> risk sets (since rs_key is sorted by u_idx!)
        rs_counts_per_tile = np.bincount(rs_tile_idx, minlength=n_tiles)
        tile_rs_offsets = np.zeros(n_tiles + 1, dtype=np.int32)
        np.cumsum(rs_counts_per_tile, out=tile_rs_offsets[1:])
        return {
            "n_events": int(np.sum(rs_k)),
            "n_sets": int(rs_k.size),
            "n_active_tiles": int(np.sum(tile_k > 0)),
            "n_active_blocks": int(np.sum(block_k > 0)),
            "rs_tile_idx": rs_tile_idx,
            "rs_bio_idx": rs_bio_idx,
            "rs_plant_idx": rs_plant_idx,
            "rs_k": rs_k,
            "tile_rs_offsets": tile_rs_offsets,
            "tile_k": tile_k,
            "block_k": block_k,
            "plant_k": plant_k,
            "bio_k": bio_k,
        }

    reg_bb = _build_regime(mask_bb)
    reg_sg = _build_regime(mask_sg)

    # Empirical biological sample depth weights (for 3-stage ascertainment simulation)
    bio_weights = reg_bb["bio_k"].astype(np.float64)
    bio_weights = bio_weights / float(np.sum(bio_weights))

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
        "regimes": {
            "bound_B_primary": reg_bb,
            "singleton_1p1t": reg_sg,
        },
    }


# ---------------------------------------------------------------------------
# 2. Streaming Single-Chromosome W22 v2 Active-Tile Sequence Extractor (~51 MB)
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


def extract_active_dev_tile_cache(meta: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stream W22 v2 DEV FASTA one chromosome at a time (hard-refusing sealed chroms)
    and extract compact 646-bp packed sequence + 500-bp E4 eligibility masks for ONLY
    the `n_tiles` active DEV 500-bp tiles (~51 MB total RAM).
    """
    acc_to_chr = _load_chr_accession_map()
    chrom_names: list[str] = meta["chrom_names"]
    n_tiles: int = meta["n_tiles"]
    tile_chrom_idx: np.ndarray = meta["tile_chrom_idx"]
    tile_tid: np.ndarray = meta["tile_tid"]

    tile_seq_packed = np.full((n_tiles, SEG_LEN), 4, dtype=np.uint8)
    tile_e4_mask = np.zeros((n_tiles, TILE_BP), dtype=bool)
    tile_m_e4 = np.zeros(n_tiles, dtype=np.int16)

    # Pre-index active tile indices by chrom name
    by_chrom: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c_i, cname in enumerate(chrom_names):
        tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
        sel = np.flatnonzero(tile_chrom_idx == c_i)
        by_chrom[cname] = (sel, tile_tid[sel])

    chroms_seen: set[str] = set()
    cur_chr: str | None = None
    packed_parts: list[np.ndarray] = []
    buf = bytearray()
    FLUSH_BYTES = 8 * 1024 * 1024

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

        # Load E4 eligibility bitmask for this DEV chromosome
        elig_path = CACHE_DIR / f"dev_eligibility_{cur_chr}.npz"
        with np.load(elig_path, allow_pickle=False) as ef:
            ef_chr = str(ef["chrom"].item())
            tg.guard_split_assignment(ef_chr, DEV_CHROMS, SEALED_CHROMS)
            _check(ef_chr == cur_chr, f"Eligibility cache chrom mismatch: {ef_chr} != {cur_chr}")
            chr_len = int(ef["chr_len"].item())
            _check(chr_len == tot_len, f"FASTA length {tot_len} != cache chr_len {chr_len} on {cur_chr}")
            e4_bits = np.unpackbits(ef["elig_e4_packed"])[:chr_len].astype(bool)

        sel_idx, tids = by_chrom[cur_chr]
        for local_i in range(sel_idx.size):
            u_i = int(sel_idx[local_i])
            t_id = int(tids[local_i])
            t_lo = t_id * TILE_BP
            t_hi = min(chr_len, t_lo + TILE_BP)
            t_w = t_hi - t_lo
            e4_t = e4_bits[t_lo:t_hi]
            tile_e4_mask[u_i, :t_w] = e4_t
            m_t = int(np.sum(e4_t))
            tile_m_e4[u_i] = m_t

            # Extract 646-bp slice [t_lo - 73, t_lo + 500 + 73) with code-4 padding at edges
            s_lo = t_lo - HALF_L
            s_hi = t_lo + TILE_BP + HALF_L
            src_lo = max(0, s_lo)
            src_hi = min(chr_len, s_hi)
            dst_lo = src_lo - s_lo
            dst_hi = dst_lo + (src_hi - src_lo)
            tile_seq_packed[u_i, dst_lo:dst_hi] = packed[src_lo:src_hi]

        chroms_seen.add(cur_chr)
        print(
            f"  [FASTA->Cache] {cur_chr}: len={tot_len:,}, active_tiles={sel_idx.size:,}, "
            f"E4_cands={int(tile_m_e4[sel_idx].sum()):,} | RSS={_rss_gb_decimal()} GB",
            flush=True,
        )
        del packed, e4_bits
        gc.collect()
        cur_chr = None

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                _finish_chrom()
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in SEALED_CHROMS:
                    # Hard skip sealed VAL_DEV / VAULT_FINAL chromosomes without reading a single base
                    cur_chr = None
                    continue
                if cname in by_chrom:
                    tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                    cur_chr = cname
                else:
                    cur_chr = None
            elif cur_chr is not None:
                buf.extend(line.rstrip(b"\r\n"))
                if len(buf) >= FLUSH_BYTES:
                    _flush_buf()
        _finish_chrom()

    _check(chroms_seen == set(by_chrom.keys()), f"Missing DEV chroms: {set(by_chrom.keys()) - chroms_seen}")
    _check(bool(np.all(tile_m_e4 >= 2)), f"Found active tile with m_E4 < 2 (min={int(tile_m_e4.min())})")
    return tile_seq_packed, tile_e4_mask, tile_m_e4


# ---------------------------------------------------------------------------
# 3. Choice-Lab Projector Operators, Nuisance Features & Parity Check
# ---------------------------------------------------------------------------
def build_choice_lab_projectors() -> tuple[cproj.CompetitorGrid, dict[int, dict[str, Any]]]:
    """Instantiate `choice_lab.projector.BatchProjector` on the frozen 91-freq gap-free grid
    for both primary `±7` (`15-bp`) and sensitivity `±10` (`21-bp`) masks.
    """
    grid = cproj.build_competitor_grid()
    _check(grid.n_freqs == 91, f"Expected 91-freq competitor grid, got {grid.n_freqs}")
    _check(abs(float(grid.freqs[grid.f0_index]) - cproj.F0_TARGET) < 1e-12, "f0_index mismatch")

    proj_info: dict[int, dict[str, Any]] = {}
    for mr, span in ((7, cproj.MU_MOTIF_SPAN_15BP), (10, cproj.MU_MOTIF_SPAN_21BP)):
        bp = cproj.BatchProjector(
            grid.freqs,
            channel="WW-SS",
            is_half=False,
            win_bases=WIN_L,
            protected_base_span=span,
            taper="dpss",
            nw=1.0,
        )
        op = bp.canonical_operator
        _check(bool(np.all(op.valid)), f"Invalid frequency in canonical operator for mask ±{mr}")

        # Build effective 1-df weights across all 91 freqs:
        # Reflection-even beta_cos for all non-Nyquist freqs, and the unique identifiable
        # alternating column (beta_sin on half-integer step axis) at Nyquist P=2.0 bp!
        w_eff = op.weights_cos.copy()
        nyq_idx = np.flatnonzero(op.is_nyquist)
        _check(nyq_idx.size == 1, f"Expected 1 Nyquist frequency, got {nyq_idx.size}")
        ni = int(nyq_idx[0])
        if op.nyquist_parity[ni] == "odd":
            w_eff[:, ni] = op.weights_sin[:, ni]

        # Precompute unmasked flank base indices for Model 3 (W-S bases outside [-mr, +mr])
        flank_base_idx = np.flatnonzero(~bp.protected_base_mask)
        proj_info[mr] = {
            "mask_radius": mr,
            "span": span,
            "batch_projector": bp,
            "op": op,
            "w_eff": np.ascontiguousarray(w_eff, dtype=np.float64),  # (146, 91)
            "w_cos_only": np.ascontiguousarray(op.weights_cos, dtype=np.float64),
            "nyq_idx": ni,
            "n_valid_steps": int(op.n_valid_steps),
            "cond_f0": float(op.cond[grid.f0_index]),
            "cond_max": float(np.max(op.cond)),
            "flank_base_idx": flank_base_idx,  # (132,) for ±7, (126,) for ±10
        }
    return grid, proj_info


# 16-bit popcount lookup table for exact fast distinct-3mer counting in 31-bp flanks
_POP16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)


def _distinct_3mers_in_31bp_fast(code_seg: np.ndarray) -> np.ndarray:
    """Exact distinct valid 3-mers in every 31-bp window of a 646-bp slice via 64-bit bitmask OR."""
    n = code_seg.size
    m_k3 = n - 2  # 644
    b0 = code_seg[:-2]
    b1 = code_seg[1:-1]
    b2 = code_seg[2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    k3 = (b0.astype(np.uint64) << np.uint64(4)) | (b1.astype(np.uint64) << np.uint64(2)) | b2.astype(np.uint64)
    bits = np.where(valid, np.uint64(1) << np.where(valid, k3, np.uint64(0)), np.uint64(0))
    # 31-bp window spans 29 consecutive 3-mers: fold via power-of-2 bit-OR (only 5 vectorized ops!)
    # 29 = 16 + 8 + 4 + 1
    or2 = bits[:-1] | bits[1:]
    or4 = or2[:-2] | or2[2:]
    or8 = or4[:-4] | or4[4:]
    or16 = or8[:-8] | or8[8:]
    # Window [i .. i+28] = or16[i] | or8[i+16] | or4[i+24] | bits[i+28]
    n_out = m_k3 - 28  # 616
    w_mask = or16[:n_out] | or8[16 : 16 + n_out] | or4[24 : 24 + n_out] | bits[28 : 28 + n_out]
    cnt = (
        _POP16[(w_mask & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(16)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(32)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(48)) & np.uint64(0xFFFF)).astype(np.uint32)]
    )
    return cnt.astype(np.uint8)


def precompute_tile_d3_cache(
    tile_seq_packed: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Precompute left & right immediate 31-bp flank distinct-3mer counts once (~44.8 MB uint8)."""
    n_tiles = tile_seq_packed.shape[0]
    d3_L_all = np.zeros((n_tiles, TILE_BP), dtype=np.uint8)
    d3_R_all = np.zeros((n_tiles, TILE_BP), dtype=np.uint8)
    for u_i in range(n_tiles):
        code = tile_seq_packed[u_i] & np.uint8(7)
        d3 = _distinct_3mers_in_31bp_fast(code)
        d3_L_all[u_i] = d3[38 : 38 + TILE_BP]
        d3_R_all[u_i] = d3[78 : 78 + TILE_BP]
    return d3_L_all, d3_R_all


def compute_tile_features(
    packed_seg: np.ndarray,
    e4_mask: np.ndarray,
    pwm_15: np.ndarray,
    w_eff_by_mask: dict[int, np.ndarray],
    flank_base_idx_7: np.ndarray | None = None,
    d3_L_tile: np.ndarray | None = None,
    d3_R_tile: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute exact nuisance design X_nuis (m, 11), true baseline logits eta0 (m,),
    border-recovery flank features, and 91-freq step-axis projections Z (m, 91) for
    all E4-eligible candidates in one 500-bp tile.
    """
    idx_cand = np.flatnonzero(e4_mask)
    m = int(idx_cand.size)
    code = packed_seg & np.uint8(7)
    soft = ((packed_seg >> np.uint8(3)) & np.uint8(1)).astype(np.float64)

    # Exact step-axis WW-SS signal on the 645 steps of the 646-bp slice
    is_w = (code == 0) | (code == 3)
    is_s = (code == 1) | (code == 2)
    step_ww = (is_w[:-1] & is_w[1:]).astype(np.float64)
    step_ss = (is_s[:-1] & is_s[1:]).astype(np.float64)
    step_ww_ss = step_ww - step_ss  # len 645

    # Exact strided sliding windows of 146 steps for the m eligible candidates
    # Center j in [0..499] has window bases [j .. j+147), hence steps [j .. j+146)!
    sw = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS)[idx_cand]  # (m, 146)
    Z_by_mask: dict[int, np.ndarray] = {}
    for mr, w_eff in w_eff_by_mask.items():
        Z_by_mask[mr] = sw @ w_eff  # (m, 91)

    # 15-bp central motif PWM score (strictly inside [-7, +7])
    pos_seg = HALF_L + idx_cand
    s_motif = np.zeros(m, dtype=np.float64)
    for pi, off in enumerate(range(-7, 8)):
        s_motif += pwm_15[pi, code[pos_seg + off]]

    # 147-bp window composition & softmask
    cs_s = np.empty(SEG_LEN + 1, dtype=np.float64)
    cs_s[0] = 0.0
    np.cumsum(is_s, out=cs_s[1:])
    gc_147 = (cs_s[WIN_L:] - cs_s[:-WIN_L])[idx_cand] / float(WIN_L)
    gc_c = gc_147 - 0.5

    cs_g = np.empty(SEG_LEN + 1, dtype=np.float64)
    cs_g[0] = 0.0
    np.cumsum((code == 2).astype(np.float64), out=cs_g[1:])
    g_c = (cs_g[WIN_L:] - cs_g[:-WIN_L])[idx_cand] / float(WIN_L) - 0.25

    cs_ww = np.empty(N_STEPS + TILE_BP, dtype=np.float64)
    cs_ww[0] = 0.0
    np.cumsum(step_ww, out=cs_ww[1:])
    ww_c = (cs_ww[N_STEPS:] - cs_ww[:-N_STEPS])[idx_cand] / float(N_STEPS) - 0.25

    cs_ss = np.empty(N_STEPS + TILE_BP, dtype=np.float64)
    cs_ss[0] = 0.0
    np.cumsum(step_ss, out=cs_ss[1:])
    ss_c = (cs_ss[N_STEPS:] - cs_ss[:-N_STEPS])[idx_cand] / float(N_STEPS) - 0.25

    cs_soft = np.empty(SEG_LEN + 1, dtype=np.float64)
    cs_soft[0] = 0.0
    np.cumsum(soft, out=cs_soft[1:])
    soft_147 = (cs_soft[WIN_L:] - cs_soft[:-WIN_L])[idx_cand] / float(WIN_L)

    # Immediate 31-bp left [c-35, c-4) & right [c+5, c+36) junction flank complexity & GC
    # In seg coords (center j at 73+j): left31 starts at 38+j, right31 starts at 78+j
    if d3_L_tile is not None and d3_R_tile is not None:
        d3_L = d3_L_tile[idx_cand].astype(np.float64)
        d3_R = d3_R_tile[idx_cand].astype(np.float64)
    else:
        d3_31 = _distinct_3mers_in_31bp_fast(code).astype(np.float64)
        d3_L = d3_31[38 + idx_cand]
        d3_R = d3_31[78 + idx_cand]
    d3_mean_c = 0.5 * (d3_L + d3_R) / 29.0 - 0.70
    d3_asym = (d3_L - d3_R) / 29.0

    # Left & right 50-bp junction flank GC & softmask for border recovery model
    # Left50 [c-54, c-4) starts at 19+j; Right50 [c+5, c+55) starts at 78+j
    gc_L50 = (cs_s[19 + 50 + idx_cand] - cs_s[19 + idx_cand]) / 50.0
    gc_R50 = (cs_s[78 + 50 + idx_cand] - cs_s[78 + idx_cand]) / 50.0
    soft_L50 = (cs_soft[19 + 50 + idx_cand] - cs_soft[19 + idx_cand]) / 50.0
    soft_R50 = (cs_soft[78 + 50 + idx_cand] - cs_soft[78 + idx_cand]) / 50.0
    recov_asym = (gc_L50 - gc_R50) + 0.5 * d3_asym

    X_nuis = np.column_stack(
        [
            s_motif,
            s_motif * s_motif,
            gc_c,
            gc_c * gc_c,
            gc_c * gc_c * gc_c,
            g_c,
            ww_c,
            ss_c,
            soft_147,
            d3_mean_c,
            recov_asym,
        ]
    )
    eta0 = X_nuis @ TRUE_NUIS_BETA
    lse0 = float(logsumexp(eta0))
    p0 = np.exp(eta0 - lse0)

    out: dict[str, Any] = {
        "idx_cand": idx_cand,
        "m": m,
        "X_nuis": X_nuis,
        "eta0": eta0,
        "p0": p0,
        "Z_by_mask": Z_by_mask,
        "gc_L50": gc_L50,
        "gc_R50": gc_R50,
        "soft_L50": soft_L50,
        "soft_R50": soft_R50,
        "d3_L": d3_L / 29.0,
        "d3_R": d3_R / 29.0,
    }
    if flank_base_idx_7 is not None:
        ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
        bw = np.lib.stride_tricks.sliding_window_view(ws_base, WIN_L)[idx_cand]  # (m, 147)
        out["X_pos_7"] = bw[:, flank_base_idx_7]  # (m, 132)
    return out


def verify_projector_parity_and_invariance(
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    proj_info: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    """Verify exact numerical parity (<1e-13) between strided GEMM and BatchProjector.project_contig_centers
    plus exact 0.0 protected-base mutation invariance on real DEV tiles.
    """
    n_check = min(20, tile_seq_packed.shape[0])
    check_indices = np.linspace(0, tile_seq_packed.shape[0] - 1, n_check, dtype=np.int64)
    rng = np.random.default_rng(20260301)
    summary: dict[str, Any] = {}

    for mr in MASK_RADII:
        pinfo = proj_info[mr]
        bp: cproj.BatchProjector = pinfo["batch_projector"]
        w_eff: np.ndarray = pinfo["w_eff"]
        ni: int = pinfo["nyq_idx"]
        max_parity_err = 0.0
        max_mut_err = 0.0
        total_cands = 0

        for u_i in check_indices.tolist():
            seg = tile_seq_packed[u_i]
            code = (seg & np.uint8(7)).copy()
            idx_cand = np.flatnonzero(tile_e4_mask[u_i])
            if idx_cand.size == 0:
                continue
            centers = HALF_L + idx_cand
            res = bp.project_contig_centers(code, centers)
            _check(res.n_fallback_masks == 0, f"Unexpected fallback mask on E4-eligible candidates (tile {u_i})")
            ref = res.beta_cos.copy()
            if bp.canonical_operator.nyquist_parity[ni] == "odd":
                ref[:, ni] = res.beta_sin[:, ni]

            # Strided GEMM path
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step_ww_ss = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
            sw = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS)[idx_cand]
            fast = sw @ w_eff
            err = float(np.max(np.abs(fast - ref)))
            if err > max_parity_err:
                max_parity_err = err
            total_cands += int(idx_cand.size)

            # Protected-base mutation invariance on first 10 candidates
            sample_c = centers[: min(10, centers.size)]
            win_orig = np.stack([code[c - HALF_L : c + HALF_L + 1] for c in sample_c], axis=0)
            win_mut = win_orig.copy()
            win_mut[:, HALF_L - mr : HALF_L + mr + 1] = rng.integers(0, 5, size=(win_mut.shape[0], 2 * mr + 1), dtype=np.uint8)
            r_o = bp.project_windows(win_orig)
            r_m = bp.project_windows(win_mut)
            m_err = float(max(np.max(np.abs(r_o.beta_cos - r_m.beta_cos)), np.max(np.abs(r_o.beta_sin - r_m.beta_sin))))
            if m_err > max_mut_err:
                max_mut_err = m_err

        _check(max_parity_err < 1e-12, f"Projector GEMM parity failed for ±{mr}: {max_parity_err}")
        _check(max_mut_err < 1e-14, f"Protected-base mutation invariance failed for ±{mr}: {max_mut_err}")
        summary[f"pm{mr}"] = {
            "tiles_checked": int(n_check),
            "candidates_checked": int(total_cands),
            "max_gemm_vs_batch_projector_err": max_parity_err,
            "max_protected_base_mutation_err": max_mut_err,
            "n_valid_steps": int(pinfo["n_valid_steps"]),
            "cond_f0": round(float(pinfo["cond_f0"]), 4),
            "cond_max_grid": round(float(pinfo["cond_max"]), 4),
        }
    return summary


# ---------------------------------------------------------------------------
# 4. Pass 1: Exact Per-Fold W-Metric Orthogonalization & Block Cumulants
# ---------------------------------------------------------------------------
def build_buffered_block_folds(meta: dict[str, Any]) -> dict[str, Any]:
    """Use `choice_lab.clustered_cv.assign_buffered_block_folds` directly on all 100-kb DEV blocks."""
    n_blocks = meta["n_blocks"]
    uniq_blocks = meta["uniq_blocks"]
    chrom_names = meta["chrom_names"]
    blk_chrom_idx = (uniq_blocks // 100_000).astype(np.int16)
    blk_id_in_chr = (uniq_blocks % 100_000).astype(np.int64)
    blk_contigs = [chrom_names[int(ci)] for ci in blk_chrom_idx]
    blk_coords = blk_id_in_chr.astype(np.float64) * float(BLOCK_BP) + 0.5 * float(BLOCK_BP)
    blk_ids = [f"{chrom_names[int(ci)]}_b{int(bi)}" for ci, bi in zip(blk_chrom_idx, blk_id_in_chr)]
    blk_weights = np.maximum(meta["regimes"]["bound_B_primary"]["block_k"].astype(np.float64), 1.0)

    folds = ccv.assign_buffered_block_folds(
        contigs=blk_contigs,
        coords=blk_coords,
        block_ids=blk_ids,
        n_folds=N_CV_FOLDS,
        buffer_bp=BUFFER_BP,
        set_weights=blk_weights,
    )
    fold_of_block = np.full(n_blocks, -1, dtype=np.int16)
    train_mask_by_fold = np.zeros((N_CV_FOLDS, n_blocks), dtype=bool)
    val_mask_by_fold = np.zeros((N_CV_FOLDS, n_blocks), dtype=bool)
    for f_i, fld in enumerate(folds):
        fold_of_block[fld.val_idx] = f_i
        val_mask_by_fold[f_i, fld.val_idx] = True
        train_mask_by_fold[f_i, fld.train_idx] = True
    _check(bool(np.all(fold_of_block >= 0)), "Some DEV blocks unassigned to CV folds")
    return {
        "folds": folds,
        "blk_ids": blk_ids,
        "blk_contigs": blk_contigs,
        "blk_coords": blk_coords,
        "fold_of_block": fold_of_block,
        "train_mask_by_fold": train_mask_by_fold,
        "val_mask_by_fold": val_mask_by_fold,
        "n_embargoed_per_fold": [int(f.n_embargoed) for f in folds],
    }


def _pinv_sym(mat: np.ndarray, rcond: float = 1e-10) -> np.ndarray:
    sym = 0.5 * (mat + mat.T)
    ev, vec = np.linalg.eigh(sym)
    max_ev = float(np.max(ev)) if ev.size else 0.0
    if max_ev <= 0.0:
        return np.zeros_like(sym)
    keep = ev > (rcond * max_ev)
    inv = np.where(keep, 1.0 / np.where(keep, ev, 1.0), 0.0)
    out = (vec * inv[None, :]) @ vec.T
    return 0.5 * (out + out.T)


def precompute_dev_fisher_and_cumulants(
    meta: dict[str, Any],
    cv_info: dict[str, Any],
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    tile_d3_L: np.ndarray,
    tile_d3_R: np.ndarray,
    pwm_15: np.ndarray,
    proj_info: dict[int, dict[str, Any]],
    grid: cproj.CompetitorGrid,
) -> dict[str, Any]:
    """Two quick deterministic sweeps over the 44,821 active DEV tiles:
    - Sweep 1a: Exact per-fold Fisher info I_xx (11x11), I_zx (91x11), pooled within-set SDs,
      and Model 3 (132-col flank W-S) per-fold cross-information I_pos_nuis & I_pos_pos.
    - Sweep 1b: Exact fold-specific W-orthogonalized block cumulants (V, K3, K4) per 100-kb block,
      plant Fisher info, least retained info fraction lambda_min, and Model 3 residual info I_pos_res.
    """
    n_tiles = meta["n_tiles"]
    n_blocks = meta["n_blocks"]
    n_plants = len(meta["plant_names"])
    n_freqs = grid.n_freqs
    tile_block_idx = meta["tile_block_idx"]
    fold_of_block = cv_info["fold_of_block"]
    train_mask_by_fold = cv_info["train_mask_by_fold"]

    w_eff_by_mask = {mr: proj_info[mr]["w_eff"] for mr in MASK_RADII}
    flank_idx_7 = proj_info[7]["flank_base_idx"]
    p_pos = int(flank_idx_7.size)  # 132

    reg_names = ("bound_B_primary", "singleton_1p1t")
    tile_k_reg = {rn: meta["regimes"][rn]["tile_k"].astype(np.float64) for rn in reg_names}
    # Effective finite-population without-replacement variance scale per tile:
    # sum_{s in tile} k_s * (m_eff - k_s) / (m_eff - 1) approximated accurately by exact k_s on each set!
    # Wait: we compute the EXACT per-tile sum of (k_s) and (k_s * (k_s - 1)) across risk sets in tile!
    tile_k_sum2_reg: dict[str, np.ndarray] = {}
    for rn in reg_names:
        r = meta["regimes"][rn]
        k_arr = r["rs_k"].astype(np.float64)
        ks2 = np.bincount(r["rs_tile_idx"], weights=k_arr * (k_arr - 1.0), minlength=n_tiles)
        tile_k_sum2_reg[rn] = ks2

    # Sweep 1a accumulators (per fold, so every fold's W-orthogonalization is leak-free!)
    I_xx_fold = {rn: np.zeros((N_CV_FOLDS, N_NUIS, N_NUIS), dtype=np.float64) for rn in reg_names}
    I_zx_fold = {
        (rn, mr): np.zeros((N_CV_FOLDS, n_freqs, N_NUIS), dtype=np.float64)
        for rn in reg_names
        for mr in MASK_RADII
    }
    I_zz_raw = {(rn, mr): np.zeros(n_freqs, dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    # Pooled within-set SS (matching choice_lab.likelihood.within_set_sd exact formula!)
    ss_within = {(rn, mr): np.zeros(n_freqs, dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    dof_within = {rn: 0.0 for rn in reg_names}
    tile_n_sets = {rn: np.diff(meta["regimes"][rn]["tile_rs_offsets"]).astype(np.float64) for rn in reg_names}

    # Model 3 (132-col W-S flank, ±7 mask) per-fold Fisher accumulators
    I_px_fold = {rn: np.zeros((N_CV_FOLDS, p_pos, N_NUIS), dtype=np.float64) for rn in reg_names}
    I_pp_fold = {rn: np.zeros((N_CV_FOLDS, p_pos, p_pos), dtype=np.float64) for rn in reg_names}

    # Cache per-tile baseline mean mu_p (44,821 x 132 float32 = 23.6 MB) so scenarios never build full (m, 132) X_pos!
    tile_mu_pos7 = np.zeros((n_tiles, p_pos), dtype=np.float32)

    t0 = time.monotonic()
    for u_i in range(n_tiles):
        kb = tile_k_reg["bound_B_primary"][u_i]
        ks = tile_k_reg["singleton_1p1t"][u_i]
        if kb <= 0.0 and ks <= 0.0:
            continue
        feats = compute_tile_features(
            tile_seq_packed[u_i],
            tile_e4_mask[u_i],
            pwm_15,
            w_eff_by_mask,
            flank_base_idx_7=flank_idx_7,
            d3_L_tile=tile_d3_L[u_i],
            d3_R_tile=tile_d3_R[u_i],
        )
        m = feats["m"]
        p0 = feats["p0"]
        X0 = feats["X_nuis"]
        Xp = feats["X_pos_7"]
        # Effective candidate size m_eff = 1 / sum(p0^2) for without-replacement correction
        m_eff = max(2.0, 1.0 / float(np.dot(p0, p0)))
        blk = int(tile_block_idx[u_i])
        f_id = int(fold_of_block[blk])

        mu_x = p0 @ X0
        Xc = X0 - mu_x[None, :]
        wX = p0[:, None] * Xc
        cov_xx = Xc.T @ wX  # (11, 11)

        mu_p = p0 @ Xp
        tile_mu_pos7[u_i] = mu_p.astype(np.float32)
        Xpc = Xp - mu_p[None, :]
        wXp = p0[:, None] * Xpc
        cov_px = Xpc.T @ wX  # (132, 11)
        cov_pp = Xpc.T @ wXp  # (132, 132)

        cov_zx_m = {}
        var_z_m = {}
        ss_z_m = {}
        for mr in MASK_RADII:
            Z = feats["Z_by_mask"][mr]
            mu_z = p0 @ Z
            Zc = Z - mu_z[None, :]
            cov_zx_m[mr] = Zc.T @ wX  # (91, 11)
            var_z_m[mr] = p0 @ (Zc * Zc)  # (91,)
            # Unweighted within-set SS matching within_set_sd
            z_mean_unw = np.mean(Z, axis=0)
            Zd = Z - z_mean_unw[None, :]
            ss_z_m[mr] = np.sum(Zd * Zd, axis=0)

        for rn in reg_names:
            k_tot = tile_k_reg[rn][u_i]
            if k_tot <= 0.0:
                continue
            # Exact first-order finite-pop without-replacement weight sum_s k_s*(1 - (k_s-1)/(m_eff-1))
            w_eff_tile = max(0.5 * k_tot, k_tot - tile_k_sum2_reg[rn][u_i] / (m_eff - 1.0))
            I_xx_fold[rn][f_id] += w_eff_tile * cov_xx
            I_px_fold[rn][f_id] += w_eff_tile * cov_px
            I_pp_fold[rn][f_id] += w_eff_tile * cov_pp
            n_s = tile_n_sets[rn][u_i]
            dof_within[rn] += n_s * float(m - 1)
            for mr in MASK_RADII:
                I_zx_fold[(rn, mr)][f_id] += w_eff_tile * cov_zx_m[mr]
                I_zz_raw[(rn, mr)] += w_eff_tile * var_z_m[mr]
                ss_within[(rn, mr)] += n_s * ss_z_m[mr]

    print(f"  [Pass 1a] Fisher & Model-3 cross-info done in {time.monotonic() - t0:.1f}s | RSS={_rss_gb_decimal()} GB", flush=True)

    # Build global AND leak-free per-training-fold W-orthogonalization matrices P = I_zx @ I_xx^+
    # Note: for buffered CV fold c, training blocks are those NOT in val(c) and NOT embargoed;
    # here we compute global P_global AND fold-specific P_train[c] using all folds != c
    # (note: fold-level embargo excludes <= 1% boundary blocks, so we also compute exact embargoed train info in Pass 1b!).
    P_global: dict[tuple[str, int], np.ndarray] = {}
    P_fold_train: dict[tuple[str, int], np.ndarray] = {}
    sd_within: dict[tuple[str, int], np.ndarray] = {}
    P_pos_fold_train: dict[str, np.ndarray] = {}
    I_pos_res_fold: dict[str, np.ndarray] = {}
    I_pos_res_global: dict[str, np.ndarray] = {}

    for rn in reg_names:
        I_xx_tot = np.sum(I_xx_fold[rn], axis=0)
        I_xx_tot_inv = _pinv_sym(I_xx_tot)
        # Global Model 3 residual info
        I_px_tot = np.sum(I_px_fold[rn], axis=0)
        I_pp_tot = np.sum(I_pp_fold[rn], axis=0)
        I_pos_res_global[rn] = 0.5 * (
            (I_pp_tot - I_px_tot @ I_xx_tot_inv @ I_px_tot.T)
            + (I_pp_tot - I_px_tot @ I_xx_tot_inv @ I_px_tot.T).T
        )

        p_pos_tr = np.zeros((N_CV_FOLDS, p_pos, N_NUIS), dtype=np.float64)
        i_pos_res_f = np.zeros((N_CV_FOLDS, p_pos, p_pos), dtype=np.float64)
        for c in range(N_CV_FOLDS):
            # Training folds != c
            I_xx_tr = I_xx_tot - I_xx_fold[rn][c]
            I_xx_tr_inv = _pinv_sym(I_xx_tr)
            I_px_tr = I_px_tot - I_px_fold[rn][c]
            P_tr = I_px_tr @ I_xx_tr_inv  # (132, 11)
            p_pos_tr[c] = P_tr
            # Validation fold c residual info using training-fold projection P_tr:
            # (X_p - X_0 P_tr^T)^T W_val (X_p - X_0 P_tr^T)
            I_pp_v = I_pp_fold[rn][c]
            I_px_v = I_px_fold[rn][c]
            I_xx_v = I_xx_fold[rn][c]
            res_v = I_pp_v - I_px_v @ P_tr.T - P_tr @ I_px_v.T + P_tr @ I_xx_v @ P_tr.T
            i_pos_res_f[c] = 0.5 * (res_v + res_v.T)
        P_pos_fold_train[rn] = p_pos_tr
        I_pos_res_fold[rn] = i_pos_res_f

        for mr in MASK_RADII:
            sd_w = np.sqrt(np.maximum(ss_within[(rn, mr)] / max(1.0, dof_within[rn]), 1e-18))
            sd_within[(rn, mr)] = sd_w
            I_zx_tot = np.sum(I_zx_fold[(rn, mr)], axis=0)
            P_global[(rn, mr)] = I_zx_tot @ I_xx_tot_inv  # (91, 11)

            pf = np.zeros((N_CV_FOLDS, n_freqs, N_NUIS), dtype=np.float64)
            for c in range(N_CV_FOLDS):
                I_xx_tr = I_xx_tot - I_xx_fold[rn][c]
                I_xx_tr_inv = _pinv_sym(I_xx_tr)
                I_zx_tr = I_zx_tot - I_zx_fold[(rn, mr)][c]
                pf[c] = I_zx_tr @ I_xx_tr_inv
            P_fold_train[(rn, mr)] = pf

    # Sweep 1b: Exact per-block cumulants (V, K3, K4) & per-plant Fisher info for W-orthogonalized Z_perp
    V_blk = {(rn, mr): np.zeros((n_blocks, n_freqs), dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    K3_blk = {(rn, mr): np.zeros((n_blocks, n_freqs), dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    K4_blk = {(rn, mr): np.zeros((n_blocks, n_freqs), dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    V_plant = {(rn, mr): np.zeros((n_plants, n_freqs), dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
    # Expected baseline hit curvature on f0 for exact extra expected hits / 1000 events
    H_curv_f0 = {(rn, mr): 0.0 for rn in reg_names for mr in MASK_RADII}

    # Precompute per-tile plant weights for fast accumulation
    tile_plant_k = {}
    for rn in reg_names:
        r = meta["regimes"][rn]
        # Only iterate sets in tile via tile_rs_offsets
        tile_plant_k[rn] = (r["tile_rs_offsets"], r["rs_plant_idx"], r["rs_k"])

    f0_i = grid.f0_index
    t1 = time.monotonic()
    for u_i in range(n_tiles):
        kb = tile_k_reg["bound_B_primary"][u_i]
        ks = tile_k_reg["singleton_1p1t"][u_i]
        if kb <= 0.0 and ks <= 0.0:
            continue
        feats = compute_tile_features(
            tile_seq_packed[u_i],
            tile_e4_mask[u_i],
            pwm_15,
            w_eff_by_mask,
            flank_base_idx_7=None,
            d3_L_tile=tile_d3_L[u_i],
            d3_R_tile=tile_d3_R[u_i],
        )
        p0 = feats["p0"]
        X0 = feats["X_nuis"]
        m_eff = max(2.0, 1.0 / float(np.dot(p0, p0)))
        blk = int(tile_block_idx[u_i])
        f_id = int(fold_of_block[blk])

        for rn in reg_names:
            k_tot = tile_k_reg[rn][u_i]
            if k_tot <= 0.0:
                continue
            w_eff_tile = max(0.5 * k_tot, k_tot - tile_k_sum2_reg[rn][u_i] / (m_eff - 1.0))
            offs, rs_pl, rs_k = tile_plant_k[rn]
            s_lo, s_hi = int(offs[u_i]), int(offs[u_i + 1])

            for mr in MASK_RADII:
                Z = feats["Z_by_mask"][mr]
                # Use leak-free training-fold projection P_fold_train[f_id] for this validation block!
                Zp = Z - X0 @ P_fold_train[(rn, mr)][f_id].T
                mu = p0 @ Zp
                Zc = Zp - mu[None, :]
                Zc2 = Zc * Zc
                v = p0 @ Zc2
                k3 = p0 @ (Zc2 * Zc)
                m4 = p0 @ (Zc2 * Zc2)
                k4 = m4 - 3.0 * (v * v)

                V_blk[(rn, mr)][blk] += w_eff_tile * v
                K3_blk[(rn, mr)][blk] += w_eff_tile * k3
                K4_blk[(rn, mr)][blk] += w_eff_tile * k4

                # Expected hit slope E_{p0}[p0 * Zc_f0^2] for smooth expected hits / 1000
                zc0 = Zc[:, f0_i]
                H_curv_f0[(rn, mr)] += w_eff_tile * float(np.dot(p0 * p0, zc0 * zc0))

                for s_i in range(s_lo, s_hi):
                    pl = int(rs_pl[s_i])
                    ks_i = float(rs_k[s_i])
                    w_s = max(0.5 * ks_i, ks_i * (1.0 - (ks_i - 1.0) / (m_eff - 1.0)))
                    V_plant[(rn, mr)][pl] += w_s * v

    print(f"  [Pass 1b] Block cumulants & plant info done in {time.monotonic() - t1:.1f}s | RSS={_rss_gb_decimal()} GB", flush=True)

    # Compute exact least retained info fraction lambda_min for f0 and summary
    retained_summary: dict[str, Any] = {}
    for rn in reg_names:
        for mr in MASK_RADII:
            i_raw_f0 = float(I_zz_raw[(rn, mr)][f0_i])
            i_res_f0 = float(np.sum(V_blk[(rn, mr)][:, f0_i]))
            lam_min = min(1.0, max(0.0, i_res_f0 / max(1e-12, i_raw_f0)))
            retained_summary[f"{rn}_pm{mr}"] = {
                "I_raw_f0": round(i_raw_f0, 4),
                "I_res_f0": round(i_res_f0, 4),
                "least_retained_info_fraction_f0": round(lam_min, 6),
                "within_set_sd_f0": round(float(sd_within[(rn, mr)][f0_i]), 6),
                "expected_hit_slope_f0_per_1000_per_unit_beta": round(
                    1000.0 * H_curv_f0[(rn, mr)] / float(meta["regimes"][rn]["n_events"]), 5
                ),
            }

    return {
        "P_global": P_global,
        "P_fold_train": P_fold_train,
        "sd_within": sd_within,
        "V_blk": V_blk,
        "K3_blk": K3_blk,
        "K4_blk": K4_blk,
        "V_plant": V_plant,
        "H_curv_f0": H_curv_f0,
        "P_pos_fold_train": P_pos_fold_train,
        "I_pos_res_fold": I_pos_res_fold,
        "I_pos_res_global": I_pos_res_global,
        "tile_mu_pos7": tile_mu_pos7,
        "retained_summary": retained_summary,
    }


# ---------------------------------------------------------------------------
# 5. Scenario Definitions & Exact 4-Column Waterfall Evaluator
# ---------------------------------------------------------------------------
def build_scenario_specs(grid: cproj.CompetitorGrid) -> list[dict[str, Any]]:
    """Define Scenarios A (Null), B (Target 10.3 bp Grid + Neg Sign), and C (Wrong Periods, Jitter, Mixture)."""
    def _nearest_freq_idx(period_bp: float) -> int:
        return int(np.argmin(np.abs(grid.periods_bp - period_bp)))

    idx_10p3 = grid.f0_index
    idx_9p5 = _nearest_freq_idx(9.5)
    idx_11p0 = _nearest_freq_idx(11.0)
    idx_12p0 = _nearest_freq_idx(12.0)

    return [
        # Scenario A: Null
        {
            "id": "A_null_OR1p00",
            "group": "A_null",
            "label": "Null (motif+recovery+hotspots)",
            "kind": "null",
            "or_injected": 1.00,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": 0,
        },
        # Scenario B: Target 10.3 bp effect grid + negative sign check
        {
            "id": "B_target_10p3_OR1p02",
            "group": "B_target",
            "label": "10.3 bp OR=1.02",
            "kind": "pure",
            "or_injected": 1.02,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "B_target_10p3_OR1p03",
            "group": "B_target",
            "label": "10.3 bp OR=1.03",
            "kind": "pure",
            "or_injected": 1.03,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "B_target_10p3_OR1p05",
            "group": "B_target",
            "label": "10.3 bp OR=1.05",
            "kind": "pure",
            "or_injected": 1.05,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "B_target_10p3_OR1p08",
            "group": "B_target",
            "label": "10.3 bp OR=1.08",
            "kind": "pure",
            "or_injected": 1.08,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "B_target_10p3_neg_OR0p952",
            "group": "B_target_neg",
            "label": "10.3 bp OR=1/1.05 (neg sign)",
            "kind": "pure",
            "or_injected": 1.0 / 1.05,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": -1,
        },
        # Scenario C: Wrong periods (including old gaps [9,10] and [10.6,11.5]), jitter, and mixture
        {
            "id": "C_wrong_9p5_OR1p05",
            "group": "C_misclass",
            "label": "Wrong 9.5 bp (gap) OR=1.05",
            "kind": "pure",
            "or_injected": 1.05,
            "period_bp": float(grid.periods_bp[idx_9p5]),
            "freq_idx": idx_9p5,
            "expected_sign": +1,
        },
        {
            "id": "C_wrong_11p0_OR1p05",
            "group": "C_misclass",
            "label": "Wrong 11.0 bp (gap) OR=1.05",
            "kind": "pure",
            "or_injected": 1.05,
            "period_bp": float(grid.periods_bp[idx_11p0]),
            "freq_idx": idx_11p0,
            "expected_sign": +1,
        },
        {
            "id": "C_wrong_12p0_OR1p05",
            "group": "C_misclass",
            "label": "Wrong 12.0 bp (sideband) OR=1.05",
            "kind": "pure",
            "or_injected": 1.05,
            "period_bp": float(grid.periods_bp[idx_12p0]),
            "freq_idx": idx_12p0,
            "expected_sign": +1,
        },
        {
            "id": "C_jitter_pm2_10p3_OR1p05",
            "group": "C_misclass",
            "label": "10.3 bp + ±2 bp jitter OR=1.05",
            "kind": "jitter_pm2",
            "or_injected": 1.05,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "C_jitter_pm2_10p3_OR1p08",
            "group": "C_misclass",
            "label": "10.3 bp + ±2 bp jitter OR=1.08",
            "kind": "jitter_pm2",
            "or_injected": 1.08,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "expected_sign": +1,
        },
        {
            "id": "C_mix50_10p3_9p5_OR1p05",
            "group": "C_misclass",
            "label": "50/50 mix (10.3+9.5 bp) OR=1.05",
            "kind": "mixture_50_50",
            "or_injected": 1.05,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "freq_idx_alt": idx_9p5,
            "period_bp_alt": float(grid.periods_bp[idx_9p5]),
            "expected_sign": +1,
        },
        {
            "id": "C_mix50_10p3_9p5_OR1p08",
            "group": "C_misclass",
            "label": "50/50 mix (10.3+9.5 bp) OR=1.08",
            "kind": "mixture_50_50",
            "or_injected": 1.08,
            "period_bp": 10.3,
            "freq_idx": idx_10p3,
            "freq_idx_alt": idx_9p5,
            "period_bp_alt": float(grid.periods_bp[idx_9p5]),
            "expected_sign": +1,
        },
    ]


def _solve_1d_cumulant_mle(
    U: np.ndarray,
    V: np.ndarray,
    K3: np.ndarray,
    K4: np.ndarray,
    n_iter: int = 4,
) -> np.ndarray:
    """Vectorized 4-step damped Newton solve of U - V*b - 0.5*K3*b^2 - (1/6)*K4*b^3 = 0."""
    safe_V = np.maximum(V, 1e-12)
    b = U / safe_V
    # Cap initial guess to prevent divergence on tiny-variance frequencies
    b = np.clip(b, -5.0, 5.0)
    for _ in range(n_iter):
        g = U - safe_V * b - 0.5 * K3 * (b * b) - (1.0 / 6.0) * K4 * (b * b * b)
        h = safe_V + K3 * b + 0.5 * K4 * (b * b)
        h_safe = np.maximum(h, 0.25 * safe_V)
        step = np.clip(g / h_safe, -1.0, 1.0)
        b = np.clip(b + step, -5.0, 5.0)
    return b


def evaluate_waterfall_from_scores(
    U_blk: np.ndarray,  # (R, B, 91)
    U_plant: np.ndarray,  # (R, 17) for f0
    H_lin_f0: np.ndarray,  # (R,) linear expected-hit accumulator sum_s (p0[j*] * zc0[j*])
    H_quad_f0: np.ndarray,  # (R,) quad expected-hit accumulator sum_s (p0[j*] * (zc0[j*]^2 - v_t))
    U_pos_fold: np.ndarray | None,  # (R, 5, 132) for Model 3 (±7 primary only)
    rn: str,
    mr: int,
    scen: dict[str, Any],
    meta: dict[str, Any],
    cv_info: dict[str, Any],
    pre: dict[str, Any],
    grid: cproj.CompetitorGrid,
    n_boot_spec: int,
    seed: int,
) -> dict[str, Any]:
    """Evaluate Astra's exact 4 cumulative waterfall columns on the EXACT SAME R cohorts,
    calling `choice_lab.clustered_cv.simultaneous_specificity_test` directly for Col 2 & Col 3!
    """
    n_reps, n_blocks, n_freqs = U_blk.shape
    f0_i = grid.f0_index
    offband_idx = grid.offband_indices
    coding_idx = np.flatnonzero(grid.coding_harmonic_mask)
    comb_idx = np.flatnonzero(grid.comb_harmonic_mask & grid.offband_rival_mask)  # 15 & 30 bp

    reg = meta["regimes"][rn]
    n_events = int(reg["n_events"])
    block_k = reg["block_k"].astype(np.float64)
    active_blk = block_k > 0.0
    act_idx = np.flatnonzero(active_blk)
    b_k_act = block_k[act_idx]
    blk_ids_act = [cv_info["blk_ids"][int(i)] for i in act_idx]

    V_blk = pre["V_blk"][(rn, mr)]
    K3_blk = pre["K3_blk"][(rn, mr)]
    K4_blk = pre["K4_blk"][(rn, mr)]
    V_plant = pre["V_plant"][(rn, mr)][:, f0_i]  # (17,)
    sd_f0 = float(pre["sd_within"][(rn, mr)][f0_i])

    train_masks = cv_info["train_mask_by_fold"]  # (5, B)
    val_masks = cv_info["val_mask_by_fold"]  # (5, B)
    fold_of_block = cv_info["fold_of_block"]

    # --- Col 1: Fixed-score test (1-df reflection-even 1/10.3, 100-kb block-clustered two-sided p <= 0.025) ---
    U_blk_f0 = U_blk[:, :, f0_i].astype(np.float64)  # (R, B)
    U_tot_f0 = np.sum(U_blk_f0, axis=1)  # (R,)
    V_tot_f0 = float(np.sum(V_blk[:, f0_i]))
    K3_tot_f0 = float(np.sum(K3_blk[:, f0_i]))
    K4_tot_f0 = float(np.sum(K4_blk[:, f0_i]))

    # Exact full-sample beta_hat and conditional OR per within-set SD
    beta_hat_full = _solve_1d_cumulant_mle(
        U_tot_f0,
        np.full(n_reps, V_tot_f0),
        np.full(n_reps, K3_tot_f0),
        np.full(n_reps, K4_tot_f0),
    )
    or_hat_full = np.exp(beta_hat_full * sd_f0)

    # 100-kb genomic block-clustered score variance (centered at ratio-linearized residual per block)
    # e_b = U_b - (V_b / V_tot) * U_tot
    w_v_blk = V_blk[act_idx, f0_i] / max(1e-12, V_tot_f0)  # (B_act,)
    B_act = int(act_idx.size)
    e_blk = U_blk_f0[:, act_idx] - U_tot_f0[:, None] * w_v_blk[None, :]
    var_blk_score = (float(B_act) / float(B_act - 1)) * np.sum(e_blk * e_blk, axis=1)
    se_blk_score = np.sqrt(np.maximum(var_blk_score, 1e-18))
    z_col1 = U_tot_f0 / se_blk_score
    col1_pass = np.abs(z_col1) >= Z_CRIT_TWO_SIDED

    # Sign recovery check
    exp_sign = int(scen["expected_sign"])
    if exp_sign != 0:
        sign_match = (np.sign(beta_hat_full) == exp_sign)
    else:
        sign_match = np.ones(n_reps, dtype=bool)

    # --- Buffered 5-fold Genomic-Region Blocked-CV OOF Delta_LL for ALL 91 frequencies ---
    # Compute training-fold cumulant sums (5, 91) once
    V_tr = train_masks.astype(np.float64) @ V_blk  # (5, 91)
    K3_tr = train_masks.astype(np.float64) @ K3_blk  # (5, 91)
    K4_tr = train_masks.astype(np.float64) @ K4_blk  # (5, 91)

    # Compute U_train (R, 5, 91) and solve exact fold-level 1-D Newton MLE beta_fold (R, 5, 91)
    # Use float64 einsum via matrix multiply per fold to stay fast and low-RAM
    beta_fold = np.empty((n_reps, N_CV_FOLDS, n_freqs), dtype=np.float64)
    for c in range(N_CV_FOLDS):
        tm = train_masks[c]
        U_tr_c = np.sum(U_blk[:, tm, :], axis=1, dtype=np.float64)  # (R, 91)
        beta_fold[:, c, :] = _solve_1d_cumulant_mle(
            U_tr_c,
            V_tr[c][None, :],
            K3_tr[c][None, :],
            K4_tr[c][None, :],
        )

    # Evaluate exact OOF Delta_LL per active 100-kb block for all 91 frequencies:
    # dll_blk[r, b, f] = b_fold * U_b - 0.5*b^2*V_b - (1/6)*b^3*K3_b - (1/24)*b^4*K4_b
    oof_dll_act = np.empty((n_reps, B_act, n_freqs), dtype=np.float64)
    for c in range(N_CV_FOLDS):
        loc_val = np.flatnonzero(fold_of_block[act_idx] == c)
        if loc_val.size == 0:
            continue
        orig_b = act_idx[loc_val]
        bf = beta_fold[:, c, :][:, None, :]  # (R, 1, 91)
        bf2 = bf * bf
        bf3 = bf2 * bf
        bf4 = bf2 * bf2
        oof_dll_act[:, loc_val, :] = (
            bf * U_blk[:, orig_b, :].astype(np.float64)
            - 0.5 * bf2 * V_blk[None, orig_b, :]
            - (1.0 / 6.0) * bf3 * K3_blk[None, orig_b, :]
            - (1.0 / 24.0) * bf4 * K4_blk[None, orig_b, :]
        )

    # Per-event OOF Delta_LL for target f0
    oof_dll_f0_per_ev = np.sum(oof_dll_act[:, :, f0_i], axis=1) / float(n_events)

    # Smooth expected extra correct site choices per 1,000 events (exact 2nd-order Taylor of pi_2 - pi_1!)
    beta_oof_mean = np.mean(beta_fold[:, :, f0_i], axis=1)
    extra_hits_per_1000 = (
        1000.0
        * (beta_oof_mean * H_lin_f0 + 0.5 * (beta_oof_mean * beta_oof_mean) * H_quad_f0)
        / float(n_events)
    )

    # --- Col 2 & Col 3: Direct call to `choice_lab.clustered_cv.simultaneous_specificity_test` ---
    col2_raw = np.zeros(n_reps, dtype=bool)
    col3_raw = np.zeros(n_reps, dtype=bool)
    col4_coding_comb_ok = np.zeros(n_reps, dtype=bool)
    spec_margins = np.zeros(n_reps, dtype=np.float64)
    spec_lb_pct = np.zeros(n_reps, dtype=np.float64)
    spec_lb_stud = np.zeros(n_reps, dtype=np.float64)
    strongest_rival_periods = np.zeros(n_reps, dtype=np.float64)
    verdict_counts: dict[str, int] = defaultdict(int)

    rival_keys = [int(fi) for fi in offband_idx.tolist()]
    coding_key_set = set(int(fi) for fi in coding_idx.tolist())
    comb_key_set = set(int(fi) for fi in comb_idx.tolist())

    for r in range(n_reps):
        tgt_b = oof_dll_act[r, :, f0_i]
        riv_dict = {fi: oof_dll_act[r, :, fi] for fi in rival_keys}
        spec = ccv.simultaneous_specificity_test(
            target_gain_per_set=tgt_b,
            rival_gains_per_set=riv_dict,
            k_per_set=b_k_act,
            block_ids=blk_ids_act,
            alpha=ALPHA_TWO_SIDED,  # 0.025 -> 97.5% two-sided CI for Col 2 & 0.025 simultaneous LB for Col 3!
            n_boot=n_boot_spec,
            seed=seed + r * 31,
        )
        col2_raw[r] = bool(spec.target_gain_ci_two_sided[0] > 0.0)
        col3_raw[r] = bool(spec.passes_specificity)
        spec_margins[r] = float(spec.observed_margin)
        spec_lb_pct[r] = float(spec.lower_bound_percentile)
        spec_lb_stud[r] = float(spec.lower_bound_studentized)
        strongest_rival_periods[r] = float(grid.periods_bp[int(spec.strongest_rival_obs)])
        verdict_counts[spec.verdict] += 1

        # Coding {2,3,6,9} & Comb {15,30} nuisance dominance check:
        # Target gain must be strictly > 0 and exceed 2x max(coding, comb) gain (or coding/comb <= 0)
        max_cod = max(spec.per_rival_gain_obs[k] for k in coding_key_set)
        max_cmb = max(spec.per_rival_gain_obs[k] for k in comb_key_set)
        max_nuis_harm = max(max_cod, max_cmb)
        col4_coding_comb_ok[r] = bool(
            (spec.target_gain_obs > 0.0)
            and (max_nuis_harm < 0.5 * spec.target_gain_obs)
        )

    # --- Col 4b: 17-Plant Leave-One-Plant-Out (LOPO) Sign Consistency ---
    # Exact LOPO using `assign_leave_one_plant_out_folds` over the 17 active plants!
    lopo_folds = ccv.assign_leave_one_plant_out_folds(meta["plant_names"])
    n_plants = len(lopo_folds)
    _check(n_plants == 17, f"Expected 17 active plants, got {n_plants}")
    V_pl_tot = float(np.sum(V_plant))

    lopo_train_sign_all_ok = np.ones(n_reps, dtype=bool)
    lopo_heldout_pos_count = np.zeros(n_reps, dtype=np.int32)
    pooled_sign = np.sign(beta_hat_full)

    for fld in lopo_folds:
        tr_p = fld.train_idx
        va_p = int(fld.val_idx[0])
        U_tr_p = np.sum(U_plant[:, tr_p], axis=1)
        V_tr_p = float(np.sum(V_plant[tr_p]))
        beta_lopo_tr = U_tr_p / max(1e-12, V_tr_p)
        lopo_train_sign_all_ok &= (np.sign(beta_lopo_tr) == pooled_sign) & (pooled_sign != 0)
        # Held-out plant OOF Delta_LL > 0 and matching score direction
        dll_va_p = beta_lopo_tr * U_plant[:, va_p] - 0.5 * (beta_lopo_tr * beta_lopo_tr) * float(V_plant[va_p])
        lopo_heldout_pos_count += (dll_va_p > 0.0).astype(np.int32)

    # Require 17/17 LOPO training fits match pooled sign AND >= 14/17 held-out plants positive OOF Delta_LL
    # (exact binomial two-sided p = 0.0127 <= 0.025 for G = 17 plants!)
    col4_lopo_ok = lopo_train_sign_all_ok & (lopo_heldout_pos_count >= MIN_PLANTS_CONSISTENT)

    # --- Cumulative 4-Column Waterfall on the EXACT SAME R cohorts ---
    pass_col1 = col1_pass
    pass_col2 = pass_col1 & col2_raw
    pass_col3 = pass_col2 & col3_raw
    pass_col4 = pass_col3 & col4_coding_comb_ok & col4_lopo_ok

    def _rate_block(mask_b: np.ndarray) -> dict[str, Any]:
        k = int(np.sum(mask_b))
        lo, hi = wilson_ci_95(k, n_reps)
        return {
            "pass_count": k,
            "n_reps": int(n_reps),
            "rate": round(float(k) / float(n_reps), 5),
            "wilson_ci95": [lo, hi],
        }

    # --- Model 2 vs Model 3 (132-col regularized free-position flank W-S, ±7 primary) ---
    m3_summary: dict[str, Any] | None = None
    if U_pos_fold is not None and mr == 7:
        I_pp_f = pre["I_pos_res_fold"][rn]  # (5, 132, 132)
        I_pp_tot = np.sum(I_pp_f, axis=0)
        p_pos = I_pp_f.shape[1]
        eye_p = np.eye(p_pos, dtype=np.float64)
        # Precompute ridge inverse operators (I_tr + l2*I)^{-1} for each fold and l2 in L2_POS_GRID
        inv_ops = {}
        for l2 in L2_POS_GRID:
            inv_ops[l2] = [np.linalg.inv(I_pp_tot - I_pp_f[c] + l2 * eye_p) for c in range(N_CV_FOLDS)]

        # In-fold inner-CV ridge selection on each outer training fold (4-fold inner CV over remaining 4 folds!)
        oof_dll_m3 = np.zeros(n_reps, dtype=np.float64)
        sel_l2_counts: dict[str, int] = defaultdict(int)
        for c in range(N_CV_FOLDS):
            U_val_c = U_pos_fold[:, c, :]  # (R, 132)
            U_tr_c = np.sum(U_pos_fold, axis=1) - U_val_c  # (R, 132)
            # Inner CV across the 4 other folds to pick l2 strictly inside training split!
            inner_folds = [j for j in range(N_CV_FOLDS) if j != c]
            best_inner_ll = np.full(n_reps, -np.inf, dtype=np.float64)
            best_l2_idx = np.zeros(n_reps, dtype=np.int32)
            I_tr_c = I_pp_tot - I_pp_f[c]
            for li, l2 in enumerate(L2_POS_GRID):
                in_ll = np.zeros(n_reps, dtype=np.float64)
                for j in inner_folds:
                    inv_in = np.linalg.inv(I_tr_c - I_pp_f[j] + l2 * eye_p)
                    U_in_tr = U_tr_c - U_pos_fold[:, j, :]
                    U_in_va = U_pos_fold[:, j, :]
                    b_in = U_in_tr @ inv_in  # (R, 132)
                    in_ll += np.sum(b_in * U_in_va, axis=1) - 0.5 * np.sum((b_in @ I_pp_f[j]) * b_in, axis=1)
                better = in_ll > best_inner_ll
                best_inner_ll = np.where(better, in_ll, best_inner_ll)
                best_l2_idx = np.where(better, li, best_l2_idx)

            for li, l2 in enumerate(L2_POS_GRID):
                sel_r = np.flatnonzero(best_l2_idx == li)
                if sel_r.size == 0:
                    continue
                sel_l2_counts[str(l2)] += int(sel_r.size)
                b_out = U_tr_c[sel_r] @ inv_ops[l2][c]
                oof_dll_m3[sel_r] += (
                    np.sum(b_out * U_val_c[sel_r], axis=1)
                    - 0.5 * np.sum((b_out @ I_pp_f[c]) * b_out, axis=1)
                )
        oof_dll_m3_per_ev = oof_dll_m3 / float(n_events)
        diff_m2_m3 = oof_dll_f0_per_ev - oof_dll_m3_per_ev
        m3_summary = {
            "n_pos_cols": int(p_pos),
            "l2_pos_grid": list(L2_POS_GRID),
            "oof_delta_ll_m3_vs_m1_per_event_mean": round(float(np.mean(oof_dll_m3_per_ev)), 7),
            "oof_delta_ll_m3_vs_m1_per_event_sd": round(float(np.std(oof_dll_m3_per_ev, ddof=1)), 7),
            "oof_delta_ll_m2_vs_m3_per_event_mean": round(float(np.mean(diff_m2_m3)), 7),
            "oof_delta_ll_m2_vs_m3_per_event_sd": round(float(np.std(diff_m2_m3, ddof=1)), 7),
            "frac_reps_m2_beats_m3": round(float(np.mean(diff_m2_m3 > 0.0)), 5),
            "selected_l2_counts_across_folds": dict(sorted(sel_l2_counts.items())),
        }

    return {
        "scenario_id": scen["id"],
        "group": scen["group"],
        "label": scen["label"],
        "regime": rn,
        "mask_radius_bp": mr,
        "or_injected": round(float(scen["or_injected"]), 5),
        "period_bp": round(float(scen["period_bp"]), 4),
        "n_events": n_events,
        "n_blocks_active": B_act,
        "waterfall": {
            "col1_fixed_score": _rate_block(pass_col1),
            "col2_pos_oof_gain": _rate_block(pass_col2),
            "col3_beats_rivals": _rate_block(pass_col3),
            "col4_all_gates": _rate_block(pass_col4),
        },
        "step_diagnostics": {
            "col1_median_abs_z_block": round(float(np.median(np.abs(z_col1))), 4),
            "col1_mean_beta_hat": round(float(np.mean(beta_hat_full)), 6),
            "col1_sd_beta_hat": round(float(np.std(beta_hat_full, ddof=1)), 6),
            "col1_mean_or_hat": round(float(np.mean(or_hat_full)), 5),
            "col1_sd_or_hat": round(float(np.std(or_hat_full, ddof=1)), 5),
            "col1_sign_recovery_rate_given_pass": round(
                float(np.mean(sign_match[pass_col1])) if np.any(pass_col1) else 0.0, 5
            ),
            "col2_oof_delta_ll_per_event_mean": round(float(np.mean(oof_dll_f0_per_ev)), 7),
            "col2_oof_delta_ll_per_event_sd": round(float(np.std(oof_dll_f0_per_ev, ddof=1)), 7),
            "col2_extra_expected_hits_per_1000_mean": round(float(np.mean(extra_hits_per_1000)), 5),
            "col2_extra_expected_hits_per_1000_sd": round(float(np.std(extra_hits_per_1000, ddof=1)), 5),
            "col3_observed_margin_mean": round(float(np.mean(spec_margins)), 7),
            "col3_lb_percentile_mean": round(float(np.mean(spec_lb_pct)), 7),
            "col3_lb_studentized_mean": round(float(np.mean(spec_lb_stud)), 7),
            "col3_strongest_rival_period_median_bp": round(float(np.median(strongest_rival_periods)), 3),
            "col3_verdict_counts": dict(sorted(verdict_counts.items())),
            "col4_coding_comb_pass_given_col3": round(
                float(np.mean(col4_coding_comb_ok[pass_col3])) if np.any(pass_col3) else 0.0, 5
            ),
            "col4_lopo_pass_given_col3": round(
                float(np.mean(col4_lopo_ok[pass_col3])) if np.any(pass_col3) else 0.0, 5
            ),
            "col4_lopo_mean_positive_plants_of_17": round(float(np.mean(lopo_heldout_pos_count)), 3),
        },
        "model2_vs_model3": m3_summary,
    }


def run_scenario_batch_waterfall(
    scen_batch: list[tuple[int, dict[str, Any]]],
    n_reps: int,
    n_boot_spec: int,
    meta: dict[str, Any],
    cv_info: dict[str, Any],
    pre: dict[str, Any],
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    tile_d3_L: np.ndarray,
    tile_d3_R: np.ndarray,
    pwm_15: np.ndarray,
    proj_info: dict[int, dict[str, Any]],
    grid: cproj.CompetitorGrid,
) -> dict[str, dict[str, Any]]:
    """Simulate `n_reps` full real-DEV cohorts for a small batch of scenarios (e.g. 2) in ONE
    tile-feature sweep across all 44,821 active DEV tiles, halving tile projection work while
    keeping peak RAM strictly < 2.6 GB.
    """
    t0 = time.monotonic()
    n_tiles = meta["n_tiles"]
    n_blocks = meta["n_blocks"]
    n_plants = len(meta["plant_names"])
    n_freqs = grid.n_freqs
    f0_i = grid.f0_index
    tile_block_idx = meta["tile_block_idx"]
    fold_of_block = cv_info["fold_of_block"]

    w_eff_by_mask = {mr: proj_info[mr]["w_eff"] for mr in MASK_RADII}
    flank_idx_7 = proj_info[7]["flank_base_idx"]
    p_pos = int(flank_idx_7.size)
    reg_names = ("bound_B_primary", "singleton_1p1t")
    n_b = len(scen_batch)

    # Per-scenario accumulators for this batch ONLY (freed before next batch!)
    U_blk_b = [
        {(rn, mr): np.zeros((n_reps, n_blocks, n_freqs), dtype=np.float32) for rn in reg_names for mr in MASK_RADII}
        for _ in range(n_b)
    ]
    U_x_blk_b = [{rn: np.zeros((n_reps, n_blocks, N_NUIS), dtype=np.float32) for rn in reg_names} for _ in range(n_b)]
    U_plant_b = [
        {(rn, mr): np.zeros((n_reps, n_plants), dtype=np.float64) for rn in reg_names for mr in MASK_RADII}
        for _ in range(n_b)
    ]
    H_lin_b = [{(rn, mr): np.zeros(n_reps, dtype=np.float64) for rn in reg_names for mr in MASK_RADII} for _ in range(n_b)]
    H_quad_b = [{(rn, mr): np.zeros(n_reps, dtype=np.float64) for rn in reg_names for mr in MASK_RADII} for _ in range(n_b)]
    U_pos_b = [{rn: np.zeros((n_reps, N_CV_FOLDS, p_pos), dtype=np.float64) for rn in reg_names} for _ in range(n_b)]
    U_x_fold_b = [{rn: np.zeros((n_reps, N_CV_FOLDS, N_NUIS), dtype=np.float64) for rn in reg_names} for _ in range(n_b)]

    scen_params = []
    for s_idx, scen in scen_batch:
        kind = scen["kind"]
        or_inj = float(scen["or_injected"])
        fi_inj = int(scen["freq_idx"])
        fi_alt = int(scen.get("freq_idx_alt", fi_inj))
        sd_inj_ref = float(pre["sd_within"][("bound_B_primary", 7)][fi_inj])
        beta_inj = math.log(or_inj) / max(1e-12, sd_inj_ref) if kind != "null" else 0.0
        sd_alt_ref = float(pre["sd_within"][("bound_B_primary", 7)][fi_alt])
        beta_alt = math.log(or_inj) / max(1e-12, sd_alt_ref) if kind == "mixture_50_50" else 0.0
        scen_params.append((s_idx, scen, kind, fi_inj, fi_alt, beta_inj, beta_alt, np.random.default_rng(77000 + s_idx * 997)))

    P_fold_train = pre["P_fold_train"]
    P_pos_fold_train = pre["P_pos_fold_train"]
    tile_mu_pos7 = pre["tile_mu_pos7"]

    reg_structs = {
        rn: (
            meta["regimes"][rn]["tile_rs_offsets"],
            meta["regimes"][rn]["rs_plant_idx"],
            meta["regimes"][rn]["rs_k"],
        )
        for rn in reg_names
    }

    for u_i in range(n_tiles):
        offs_b, _, _ = reg_structs["bound_B_primary"]
        offs_s, _, _ = reg_structs["singleton_1p1t"]
        if int(offs_b[u_i + 1] - offs_b[u_i]) == 0 and int(offs_s[u_i + 1] - offs_s[u_i]) == 0:
            continue

        feats = compute_tile_features(
            tile_seq_packed[u_i],
            tile_e4_mask[u_i],
            pwm_15,
            w_eff_by_mask,
            flank_base_idx_7=None,
            d3_L_tile=tile_d3_L[u_i],
            d3_R_tile=tile_d3_R[u_i],
        )
        idx_cand = feats["idx_cand"]
        m = feats["m"]
        eta0 = feats["eta0"]
        p0 = feats["p0"]
        X0 = feats["X_nuis"]
        Xc0 = (X0 - (p0 @ X0)[None, :]).astype(np.float32)
        Z7 = feats["Z_by_mask"][7]
        Z10 = feats["Z_by_mask"][10]
        Zc7_f32 = (Z7 - (p0 @ Z7)[None, :]).astype(np.float32)
        Zc10_f32 = (Z10 - (p0 @ Z10)[None, :]).astype(np.float32)

        code_seg = tile_seq_packed[u_i] & np.uint8(7)
        ws_seg = np.where((code_seg == 0) | (code_seg == 3), 1.0, np.where((code_seg == 1) | (code_seg == 2), -1.0, 0.0))
        mu_pos_t = tile_mu_pos7[u_i].astype(np.float64)

        blk = int(tile_block_idx[u_i])
        f_id = int(fold_of_block[blk])

        # Precompute f0 single-column W-orthogonalized zc0 and v0_t once for this tile!
        zc0_map: dict[tuple[str, int], tuple[np.ndarray, float]] = {}
        for rn in reg_names:
            offs, _, _ = reg_structs[rn]
            if int(offs[u_i + 1] - offs[u_i]) == 0:
                continue
            for mr, Z_raw in ((7, Z7), (10, Z10)):
                p_f0_vec = P_fold_train[(rn, mr)][f_id, f0_i]
                zp0 = Z_raw[:, f0_i] - X0 @ p_f0_vec
                zc0 = zp0 - float(np.dot(p0, zp0))
                v0_t = float(np.dot(p0, zc0 * zc0))
                zc0_map[(rn, mr)] = (zc0, v0_t)

        for bi, (s_idx, scen, kind, fi_inj, fi_alt, beta_inj, beta_alt, rng) in enumerate(scen_params):
            if kind == "null":
                p_gen = p0
            elif kind == "pure":
                eta_g = eta0 + beta_inj * Z7[:, fi_inj]
                p_gen = np.exp(eta_g - float(logsumexp(eta_g)))
            elif kind == "jitter_pm2":
                eta_true = eta0 + beta_inj * Z7[:, fi_inj]
                p_true = np.exp(eta_true - float(logsumexp(eta_true)))
                full_p = np.zeros(TILE_BP, dtype=np.float64)
                full_p[idx_cand] = p_true
                jit_p = np.zeros(TILE_BP, dtype=np.float64)
                for d_bp in (-2, -1, 0, 1, 2):
                    if d_bp == 0:
                        jit_p += 0.2 * full_p
                    elif d_bp > 0:
                        jit_p[d_bp:] += 0.2 * full_p[:-d_bp]
                    else:
                        jit_p[:d_bp] += 0.2 * full_p[-d_bp:]
                p_gen = jit_p[idx_cand]
                s_pg = float(np.sum(p_gen))
                p_gen = p_gen / s_pg if s_pg > 0.0 else p0
            elif kind == "mixture_50_50":
                eta_a = eta0 + beta_inj * Z7[:, fi_inj]
                eta_b = eta0 + beta_alt * Z7[:, fi_alt]
                p_gen = np.exp(eta_a - float(logsumexp(eta_a))) if (u_i % 2 == 0) else np.exp(eta_b - float(logsumexp(eta_b)))
            else:
                raise ValueError(f"Unknown scenario kind: {kind}")

            cdf_gen = np.cumsum(p_gen)
            cdf_gen[-1] = 1.0
            log_p_gen = np.log(np.maximum(p_gen, 1e-300))

            for rn in reg_names:
                offs, rs_pl, rs_k = reg_structs[rn]
                s_lo, s_hi = int(offs[u_i]), int(offs[u_i + 1])
                n_s = s_hi - s_lo
                if n_s == 0:
                    continue

                ks_slice = rs_k[s_lo:s_hi]
                pl_slice = rs_pl[s_lo:s_hi]
                if bool(np.all(ks_slice == 1)):
                    u_draw = rng.random((n_reps, n_s))
                    chosen_all = np.minimum(np.searchsorted(cdf_gen, u_draw), m - 1)
                    flat_plants = [int(x) for x in pl_slice.tolist()]
                else:
                    flat_picks: list[np.ndarray] = []
                    flat_plants = []
                    for s_loc in range(n_s):
                        k_i = int(ks_slice[s_loc])
                        pl_i = int(pl_slice[s_loc])
                        if k_i == 1:
                            u_d = rng.random(n_reps)
                            idx_1 = np.minimum(np.searchsorted(cdf_gen, u_d), m - 1)
                            flat_picks.append(idx_1[:, None])
                            flat_plants.append(pl_i)
                        else:
                            k_use = min(k_i, m - 1)
                            gumbel = -np.log(-np.log(np.clip(rng.random((n_reps, m)), 1e-12, 1.0 - 1e-12)))
                            scores_g = log_p_gen[None, :] + gumbel
                            top_idx = np.argpartition(-scores_g, k_use - 1, axis=1)[:, :k_use]
                            flat_picks.append(top_idx)
                            flat_plants.extend([pl_i] * k_use)
                    chosen_all = np.concatenate(flat_picks, axis=1)

                n_picks = chosen_all.shape[1]
                if n_picks == 1:
                    c0 = chosen_all[:, 0]
                    x_sum = Xc0[c0]
                    U_x_blk_b[bi][rn][:, blk, :] += x_sum
                    U_x_fold_b[bi][rn][:, f_id, :] += x_sum
                    U_blk_b[bi][(rn, 7)][:, blk, :] += Zc7_f32[c0]
                    U_blk_b[bi][(rn, 10)][:, blk, :] += Zc10_f32[c0]
                    pos_pick = idx_cand[c0][:, None] + flank_idx_7[None, :]
                    U_pos_b[bi][rn][:, f_id, :] += ws_seg[pos_pick] - mu_pos_t[None, :]
                else:
                    x_sum = np.sum(Xc0[chosen_all], axis=1)
                    U_x_blk_b[bi][rn][:, blk, :] += x_sum
                    U_x_fold_b[bi][rn][:, f_id, :] += x_sum
                    U_blk_b[bi][(rn, 7)][:, blk, :] += np.sum(Zc7_f32[chosen_all], axis=1)
                    U_blk_b[bi][(rn, 10)][:, blk, :] += np.sum(Zc10_f32[chosen_all], axis=1)
                    flat_c = chosen_all.ravel()
                    pos_pick = idx_cand[flat_c][:, None] + flank_idx_7[None, :]
                    ws_pick = ws_seg[pos_pick].reshape(n_reps, n_picks, p_pos)
                    U_pos_b[bi][rn][:, f_id, :] += np.sum(ws_pick, axis=1) - float(n_picks) * mu_pos_t[None, :]

                p0_pick = p0[chosen_all]
                for mr in MASK_RADII:
                    zc0, v0_t = zc0_map[(rn, mr)]
                    z_f0_pick = zc0[chosen_all]
                    H_lin_b[bi][(rn, mr)] += np.sum(p0_pick * z_f0_pick, axis=1)
                    H_quad_b[bi][(rn, mr)] += np.sum(p0_pick * (z_f0_pick * z_f0_pick - v0_t), axis=1)
                    for p_loc in range(n_picks):
                        U_plant_b[bi][(rn, mr)][:, flat_plants[p_loc]] += z_f0_pick[:, p_loc]

    t_sim = time.monotonic() - t0
    batch_results: dict[str, dict[str, Any]] = {}

    for bi, (s_idx, scen) in enumerate(scen_batch):
        t_ev0 = time.monotonic()
        for rn in reg_names:
            for c in range(N_CV_FOLDS):
                U_pos_b[bi][rn][:, c, :] -= U_x_fold_b[bi][rn][:, c, :] @ P_pos_fold_train[rn][c].T
                val_b = np.flatnonzero(fold_of_block == c)
                if val_b.size == 0:
                    continue
                ux_c = U_x_blk_b[bi][rn][:, val_b, :]
                for mr in MASK_RADII:
                    p_c = P_fold_train[(rn, mr)][c].astype(np.float32)
                    U_blk_b[bi][(rn, mr)][:, val_b, :] -= ux_c @ p_c.T
        U_x_blk_b[bi].clear()
        U_x_fold_b[bi].clear()

        results_scen: dict[str, Any] = {}
        for rn in reg_names:
            for mr in MASK_RADII:
                key = f"{rn}_pm{mr}"
                u_b32 = U_blk_b[bi].pop((rn, mr))
                results_scen[key] = evaluate_waterfall_from_scores(
                    U_blk=u_b32,
                    U_plant=U_plant_b[bi][(rn, mr)],
                    H_lin_f0=H_lin_b[bi][(rn, mr)],
                    H_quad_f0=H_quad_b[bi][(rn, mr)],
                    U_pos_fold=U_pos_b[bi][rn] if mr == 7 else None,
                    rn=rn,
                    mr=mr,
                    scen=scen,
                    meta=meta,
                    cv_info=cv_info,
                    pre=pre,
                    grid=grid,
                    n_boot_spec=n_boot_spec,
                    seed=900000 + s_idx * 10000 + (0 if rn == "bound_B_primary" else 5000) + mr * 100,
                )
                del u_b32
                gc.collect()
        t_eval = time.monotonic() - t_ev0
        b7 = results_scen["bound_B_primary_pm7"]["waterfall"]
        s7 = results_scen["singleton_1p1t_pm7"]["waterfall"]
        print(
            f"  [Waterfall {scen['id']:26s}] batch_sim={t_sim/n_b:5.1f}s/sc eval={t_eval:4.1f}s | "
            f"boundB±7: C1={b7['col1_fixed_score']['rate']:.2f} C2={b7['col2_pos_oof_gain']['rate']:.2f} "
            f"C3={b7['col3_beats_rivals']['rate']:.2f} C4={b7['col4_all_gates']['rate']:.2f} | "
            f"1p1t±7: C1={s7['col1_fixed_score']['rate']:.2f} C4={s7['col4_all_gates']['rate']:.2f} | "
            f"RSS={_rss_gb_decimal()} GB",
            flush=True,
        )
        batch_results[scen["id"]] = results_scen
        U_plant_b[bi].clear()
        H_lin_b[bi].clear()
        H_quad_b[bi].clear()
        U_pos_b[bi].clear()
        gc.collect()

    return batch_results


# ---------------------------------------------------------------------------
# 6. Component 2: Direct Candidate-Level choice_lab 3-Model CV & Parity Check
# ---------------------------------------------------------------------------
def run_choice_lab_candidate_benchmark(
    meta: dict[str, Any],
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    pwm_15: np.ndarray,
    proj_info: dict[int, dict[str, Any]],
    grid: cproj.CompetitorGrid,
    n_bench_sets: int = 800,
) -> dict[str, Any]:
    """Directly execute candidate-level `choice_lab` (`fit_conditional_choice`, `FitNullOnceScanner`,
    `benchmark_score_vs_refit`, `run_three_model_cv`, `compute_multisite_hit_counts`,
    `paired_oof_two_way_inference` in `panel_restricted` mode, `run_leave_one_plant_out_stability`)
    on real W22 v2 DEV risk sets across OR in {1.00, 1.05, 1.08} to:
      1. Benchmark exact Model 1 vs Model 2 vs Model 3 (132-col inner-CV ridge free-position flank),
      2. Report BOTH smooth expected extra hits/1,000 AND discrete tie-aware top-k extra hits/1,000,
      3. Report raw two-way CGM sandwich eigenvalues honestly (`panel_restricted` for G=17 plants),
      4. Verify numerical parity between exact candidate-level MLE and the cumulant approximation.
    """
    t0 = time.monotonic()
    reg = meta["regimes"]["bound_B_primary"]
    n_sets_all = reg["n_sets"]
    rng = np.random.default_rng(20261228)

    # Stratified sample across all 4 DEV chroms & 17 plants (cap k <= 3 to keep exact DP fast while exercising k>=2!)
    elig_s = np.flatnonzero(reg["rs_k"] <= 3)
    chosen_s = np.sort(rng.choice(elig_s, size=min(n_bench_sets, elig_s.size), replace=False))
    w_eff_7 = {7: proj_info[7]["w_eff"]}
    flank_idx_7 = proj_info[7]["flank_base_idx"]
    f0_i = grid.f0_index

    X_nuis_list: list[np.ndarray] = []
    Z_f0_list: list[np.ndarray] = []
    X_pos_list: list[np.ndarray] = []
    eta0_list: list[np.ndarray] = []
    set_sizes: list[int] = []
    set_ks: list[int] = []
    contigs: list[str] = []
    coords: list[float] = []
    block_ids: list[str] = []
    plant_ids: list[str] = []

    tile_cache: dict[int, dict[str, Any]] = {}
    chrom_names = meta["chrom_names"]
    plant_names = meta["plant_names"]
    tile_chrom_idx = meta["tile_chrom_idx"]
    tile_tid = meta["tile_tid"]

    for s_i in chosen_s.tolist():
        u_i = int(reg["rs_tile_idx"][s_i])
        k_i = int(reg["rs_k"][s_i])
        pl_i = int(reg["rs_plant_idx"][s_i])
        if u_i not in tile_cache:
            tile_cache[u_i] = compute_tile_features(
                tile_seq_packed[u_i], tile_e4_mask[u_i], pwm_15, w_eff_7, flank_base_idx_7=flank_idx_7
            )
        ft = tile_cache[u_i]
        m = ft["m"]
        if k_i >= m:
            continue
        X_nuis_list.append(ft["X_nuis"])
        Z_f0_list.append(ft["Z_by_mask"][7][:, f0_i])
        # Fold 132 unmasked flank W-S bases into exact 66 reflection-even pairs (0.5*(w(-b)+w(+b)))
        # which span the exact unoriented WW-SS beta_cos subspace while running 4x faster in exact DP!
        xp_raw = ft["X_pos_7"]
        xp_even = 0.5 * (xp_raw[:, : xp_raw.shape[1] // 2] + xp_raw[:, xp_raw.shape[1] // 2 :][:, ::-1])
        X_pos_list.append(xp_even)
        eta0_list.append(ft["eta0"])
        set_sizes.append(m)
        set_ks.append(k_i)
        ch = chrom_names[int(tile_chrom_idx[u_i])]
        tid = int(tile_tid[u_i])
        contigs.append(ch)
        coords.append(float(tid * TILE_BP + TILE_BP // 2))
        block_ids.append(f"{ch}_b{tid // TILES_PER_BLOCK}")
        plant_ids.append(plant_names[pl_i])

    X_nuis_all = np.vstack(X_nuis_list)
    Z_f0_all = np.concatenate(Z_f0_list)
    X_pos_all = np.vstack(X_pos_list)
    eta0_all = np.concatenate(eta0_list)
    sizes_arr = np.asarray(set_sizes, dtype=np.int64)
    offsets = np.zeros(sizes_arr.size + 1, dtype=np.int64)
    np.cumsum(sizes_arr, out=offsets[1:])
    n_cand = int(offsets[-1])

    # Compute pooled within-set SD via choice_lab.likelihood.within_set_sd
    dummy_y = np.zeros(n_cand, dtype=np.int64)
    for si in range(sizes_arr.size):
        dummy_y[offsets[si]] = 1
    ds_tmp = clik.build_choice_dataset(dummy_y, sizes_arr, plant_ids=plant_ids, block_ids=block_ids)
    sd_z_ref = clik.within_set_sd(ds_tmp, Z_f0_all, family="bernoulli")

    folds = ccv.assign_buffered_block_folds(
        contigs=contigs,
        coords=coords,
        block_ids=block_ids,
        n_folds=3,
        buffer_bp=BUFFER_BP,
    )

    bench_out: dict[str, Any] = {
        "n_sets": int(sizes_arr.size),
        "n_events": int(sum(set_ks)),
        "n_candidates": n_cand,
        "n_plants": len(set(plant_ids)),
        "n_100kb_blocks": len(set(block_ids)),
        "within_set_sd_f0_pm7": round(float(sd_z_ref), 6),
        "by_or": {},
    }

    for or_val in (1.00, 1.05, 1.08):
        beta_true = math.log(or_val) / max(1e-12, sd_z_ref)
        y_sim = np.zeros(n_cand, dtype=np.int64)
        for si in range(sizes_arr.size):
            sl = slice(int(offsets[si]), int(offsets[si + 1]))
            eta_s = eta0_all[sl] + beta_true * Z_f0_all[sl]
            p_s = np.exp(eta_s - float(logsumexp(eta_s)))
            k_i = set_ks[si]
            picks = rng.choice(p_s.size, size=k_i, replace=False, p=p_s)
            y_sim[int(offsets[si]) + picks] = 1

        ds = clik.build_choice_dataset(y_sim, sizes_arr, plant_ids=plant_ids, block_ids=block_ids)
        # Fit null & run FitNullOnceScanner + exact boundary score-vs-refit benchmark
        null_fit = clik.fit_conditional_choice(ds, X_nuis_all, family="bernoulli", l2_penalty=0.0)
        scanner = clik.FitNullOnceScanner(null_fit)
        bm = clik.benchmark_score_vs_refit(scanner, cproj.F0_TARGET, Z_f0_all[:, None], decision_boundary=ALPHA_TWO_SIDED)

        # Cumulant parity check on full fit: compare exact LRT (2 * Delta_LL) vs U^2 / I_res
        u_sc = float(bm.score_result.total_score[0])
        i_sc = float(bm.score_result.residual_info[0, 0])
        delta_ll_quad = 0.5 * (u_sc * u_sc) / max(1e-12, i_sc)
        delta_ll_exact = float(bm.refit_summary.delta_loglik_total)
        rel_ll_err = abs(delta_ll_exact - delta_ll_quad) / max(1.0, abs(delta_ll_exact))

        # Run leak-free 3-model buffered CV (Model 1 vs Model 2 vs Model 3 free-position ridge!)
        cv3 = ccv.run_three_model_cv(
            ds,
            X_nuis_all,
            Z_f0_all[:, None],
            X_pos_all,
            folds,
            contigs=contigs,
            coords=coords,
            block_ids=block_ids,
            buffer_bp=BUFFER_BP,
            family="bernoulli",
            l2_nuisance_grid=(0.1,),
            l2_target=0.0,
            l2_pos_grid=(100.0, 1000.0),
            inner_n_folds=2,
        )

        # Two-way CGM inference in explicit panel_restricted mode (G=17 < 20)
        oof_inf = ccv.paired_oof_two_way_inference(
            cv3.oof_delta_ll_m2_vs_m1,
            cv3.k_informative_per_set,
            plant_ids,
            block_ids,
            informative_mask=cv3.informative_mask,
            mode="panel_restricted",
            alpha=ALPHA_TWO_SIDED,
            n_resamples=400,
            seed=420 + int(round(or_val * 100)),
        )

        # 17-plant LOPO stability directly via choice_lab
        lopo = ccv.run_leave_one_plant_out_stability(
            ds, X_nuis_all, Z_f0_all[:, None], plant_ids, family="bernoulli", l2_nuisance=0.1
        )

        bench_out["by_or"][f"OR_{or_val:.2f}"] = {
            "or_injected": or_val,
            "score_stat": round(float(bm.score_stat), 4),
            "lrt_stat": round(float(bm.lrt_stat), 4),
            "wald_stat": round(float(bm.wald_stat), 4),
            "p_score": round(float(bm.p_score), 6),
            "p_lrt": round(float(bm.p_lrt), 6),
            "score_vs_lrt_decision_agrees": bool(bm.decision_agrees),
            "cumulant_vs_exact_delta_ll_exact": round(delta_ll_exact, 5),
            "cumulant_vs_exact_delta_ll_quad": round(delta_ll_quad, 5),
            "cumulant_vs_exact_rel_err": round(float(rel_ll_err), 6),
            "full_fit_or_per_within_set_sd": round(float(cv3.full_fit_or_per_within_set_sd_m2), 5),
            "oof_delta_ll_per_event_m2_vs_m1": round(float(cv3.delta_ll_per_event_m2_vs_m1), 6),
            "oof_delta_ll_per_event_m3_vs_m1": round(float(cv3.delta_ll_per_event_m3_vs_m1), 6),
            "oof_delta_ll_per_event_m2_vs_m3": round(float(cv3.delta_ll_per_event_m2_vs_m3), 6),
            "extra_expected_hits_per_1000_m2_vs_m1": round(float(cv3.extra_expected_hits_per_1000_m2_vs_m1), 5),
            "extra_topk_hits_per_1000_m2_vs_m1": round(float(cv3.extra_topk_hits_per_1000_m2_vs_m1), 5),
            "extra_expected_hits_per_1000_m2_vs_m3": round(float(cv3.extra_expected_hits_per_1000_m2_vs_m3), 5),
            "two_way_raw_min_eigenvalue": float(oof_inf.sandwich.min_raw_eigenvalue),
            "two_way_has_negative_eigenvalues": bool(oof_inf.sandwich.has_negative_eigenvalues),
            "two_way_panel_restricted_warning": oof_inf.sandwich.panel_restricted_warning,
            "lopo_fraction_plants_positive": round(float(lopo.fraction_plants_positive), 4),
            "lopo_pooled_delta_ll_per_event": round(float(lopo.pooled_delta_ll_per_event), 6),
            "selected_l2_pos_per_fold": [float(x) for x in cv3.selected_l2_pos_per_fold],
        }

    bench_out["elapsed_sec"] = round(time.monotonic() - t0, 2)
    print(
        f"  [choice_lab Candidate Benchmark] {sizes_arr.size} sets ({sum(set_ks)} ev) in {bench_out['elapsed_sec']}s | "
        f"OR=1.08 M2-M1={bench_out['by_or']['OR_1.08']['oof_delta_ll_per_event_m2_vs_m1']:.5f} "
        f"M2-M3={bench_out['by_or']['OR_1.08']['oof_delta_ll_per_event_m2_vs_m3']:.5f} | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )
    return bench_out


# ---------------------------------------------------------------------------
# 7. Component 3: Astra's Paired 3-Stage Ascertainment Censoring Diagnostic
# ---------------------------------------------------------------------------
def run_paired_3stage_ascertainment_diagnostic(
    meta: dict[str, Any],
    tile_seq_packed: np.ndarray,
    tile_e4_mask: np.ndarray,
    pwm_15: np.ndarray,
    proj_info: dict[int, dict[str, Any]],
    grid: cproj.CompetitorGrid,
    n_asc_reps: int = 80,
    n_tiles_sub: int = 4000,
) -> dict[str, Any]:
    """Astra's Paired 3-Stage Ascertainment Censoring Diagnostic (`RECOMMENDATIONS.md` §2C).

    For EVERY simulated multi-plant cohort (across all 43 biological samples / 17 active plants
    with empirical sample-depth weights and empirical DEV hotspot burden distribution), retains
    the EXACT SAME simulated insertions across 4 paired stages:
      - Stage 1 (Pre-recovery true choices): before border dropout or multi-plant filtering
      - Stage 2 (Post-border-filtering): after realistic symmetric + asymmetric two-border attrition
      - Stage 3a (Lineage-collapsed `bound_B_primary`): 1 concordant event per plant per site
      - Stage 3b (Post-singleton `1p/1t` censoring): strictly 1 plant & 1 tissue with ANY border hit

    Fits the IDENTICAL conditional-choice contrast (`choice_lab.likelihood.fit_conditional_choice`
    / exact penalized Newton MLE) at all stages on every draw and reports paired slope bias
    (`beta_hat - beta_true`), paired stage shifts (`Stage_k - Stage_1`), OR distortion, and power!
    """
    t0 = time.monotonic()
    reg_bb = meta["regimes"]["bound_B_primary"]
    tile_k_bb = reg_bb["tile_k"]
    active_tiles = np.flatnonzero(tile_k_bb > 0)
    rng = np.random.default_rng(20260999)

    # Stratified sample of real DEV tiles preserving the exact empirical tile burden distribution!
    sel_tiles = np.sort(rng.choice(active_tiles, size=min(n_tiles_sub, active_tiles.size), replace=False))
    w_eff_7 = {7: proj_info[7]["w_eff"]}
    f0_i = grid.f0_index

    bio_plant_idx = meta["bio_plant_idx"]  # (43,)
    bio_weights = meta["bio_weights"]  # (43,) sums to 1
    n_bio = int(bio_weights.size)
    n_plants = len(meta["plant_names"])

    # Precompute tile features & empirical expected pre-recovery burden Lambda_t on selected tiles
    # Calibrate border recovery (q_L ~ 0.48, q_R ~ 0.48 -> concordant both-border ~ 0.23, any-border ~ 0.73)
    # and sharp motif hotspot concentration so simulated 1p/1t retention (~52-60% global, ~35-45% hotspots)
    # mirrors real GSE279993 ascertainment dynamics!
    TARGET_CONC_RATE = 0.23
    tile_data: list[dict[str, Any]] = []
    ss_w_z = 0.0
    dof_w_z = 0.0
    for u_i in sel_tiles.tolist():
        ft = compute_tile_features(
            tile_seq_packed[u_i], tile_e4_mask[u_i], pwm_15, w_eff_7, flank_base_idx_7=None
        )
        zf0 = ft["Z_by_mask"][7][:, f0_i]
        zd = zf0 - float(np.mean(zf0))
        ss_w_z += float(np.dot(zd, zd))
        dof_w_z += float(ft["m"] - 1)
        # Border recovery log-odds from real W22 v2 left & right 50-bp junction flanks
        qL_base = expit(
            0.05
            - 3.5 * (ft["gc_L50"] - 0.50) ** 2
            - 1.2 * ft["soft_L50"]
            + 0.8 * (ft["d3_L"] - 0.70)
        )
        qR_base = expit(
            0.05
            - 3.5 * (ft["gc_R50"] - 0.50) ** 2
            - 1.2 * ft["soft_R50"]
            + 0.8 * (ft["d3_R"] - 0.70)
        )
        # Slightly sharper motif concentration inside multi-plant hotspots (matching Order-1 bound_B IC)
        eta0_sharp = ft["eta0"] + 0.35 * ft["X_nuis"][:, 0]
        tile_data.append(
            {
                "u_i": u_i,
                "blk": int(meta["tile_block_idx"][u_i]),
                "m": ft["m"],
                "k_emp_bb": int(tile_k_bb[u_i]),
                "lambda_tile": float(tile_k_bb[u_i]) / TARGET_CONC_RATE,
                "X_nuis": ft["X_nuis"],
                "X12": np.ascontiguousarray(np.column_stack([ft["X_nuis"], zf0])),
                "eta0": eta0_sharp,
                "zf0": zf0,
                "qL_base": qL_base,
                "qR_base": qR_base,
                "is_hotspot": bool(tile_k_bb[u_i] >= 6),
            }
        )

    sd_z_asc = math.sqrt(ss_w_z / max(1.0, dof_w_z))

    # Pre-stack all selected tiles into one flat vectorized layout for 30x faster exact Newton-Raphson!
    n_t = len(tile_data)
    t_sizes = np.array([td["m"] for td in tile_data], dtype=np.int64)
    t_offs = np.zeros(n_t + 1, dtype=np.int64)
    np.cumsum(t_sizes, out=t_offs[1:])
    M_tot = int(t_offs[-1])
    X12_all = np.vstack([td["X12"] for td in tile_data])  # (M_tot, 12)
    tile_of_cand = np.repeat(np.arange(n_t, dtype=np.int64), t_sizes)
    blk_of_tile = np.array([td["blk"] for td in tile_data], dtype=np.int64)
    uniq_blks_asc, blk_idx_of_tile = np.unique(blk_of_tile, return_inverse=True)
    n_blks_asc = int(uniq_blks_asc.size)

    arms = [
        {
            "arm_id": "arm_A_null_OR1p00",
            "label": "Null (OR=1.00, realistic two-border recovery)",
            "or_true": 1.00,
            "border_phase_tilt": 0.0,
        },
        {
            "arm_id": "arm_B_target_OR1p05",
            "label": "Target 10.3 bp (OR=1.05, realistic two-border recovery)",
            "or_true": 1.05,
            "border_phase_tilt": 0.0,
        },
        {
            "arm_id": "arm_B_target_OR1p08",
            "label": "Target 10.3 bp (OR=1.08, realistic two-border recovery)",
            "or_true": 1.08,
            "border_phase_tilt": 0.0,
        },
        {
            "arm_id": "arm_S_border_confound_null",
            "label": "Stress Null (OR=1.00, unmodeled flank-linked border dropout)",
            "or_true": 1.00,
            "border_phase_tilt": 0.25,
        },
    ]

    stage_names = ("stage1_pre_recovery", "stage2_post_border", "stage3a_bound_B", "stage3b_singleton_1p1t")

    def _fit_stage_conditional_choice_exact(
        cnt_all: np.ndarray,
        k_per_tile: np.ndarray,
        beta_init: float = 0.0,
    ) -> dict[str, Any]:
        """Vectorized exact penalized conditional-choice Newton-Raphson MLE matching
        `choice_lab.likelihood.fit_conditional_choice` to < 1e-13, with 100-kb block sandwich SE!
        """
        p_dim = N_NUIS + 1
        n_ev_tot = int(np.sum(k_per_tile))
        if n_ev_tot < 20:
            return {"n_events": n_ev_tot, "beta_hat": float("nan"), "beta_std_hat": float("nan"), "or_hat": float("nan"), "z_block": 0.0, "pass": False}

        theta = np.zeros(p_dim, dtype=np.float64)
        theta[:N_NUIS] = TRUE_NUIS_BETA
        theta[0] += 0.35
        theta[N_NUIS] = beta_init

        reg_d = np.full(p_dim, 1e-6, dtype=np.float64)
        reg_d[-1] = 0.0
        k_cand = k_per_tile[tile_of_cand]
        starts = t_offs[:-1]

        def _obj_grad_hess(th: np.ndarray, need_hess: bool) -> tuple[float, np.ndarray, np.ndarray | None, np.ndarray]:
            eta = X12_all @ th
            max_e = np.maximum.reduceat(eta, starts)
            shifted = eta - max_e[tile_of_cand]
            exp_e = np.exp(shifted)
            sum_e = np.add.reduceat(exp_e, starts)
            log_p = shifted - np.log(sum_e)[tile_of_cand]
            p = exp_e / sum_e[tile_of_cand]
            ll = float(np.dot(cnt_all, log_p))
            res = cnt_all - k_cand * p
            grad = X12_all.T @ res - reg_d * th
            pen_ll = ll - 0.5 * float(np.dot(reg_d, th * th))
            if not need_hess:
                return pen_ll, grad, None, p
            mu_x = np.add.reduceat(p[:, None] * X12_all, starts, axis=0)  # (T, 12)
            Xc = X12_all - mu_x[tile_of_cand]
            w_kp = k_cand * p
            hess = Xc.T @ (w_kp[:, None] * Xc)
            hess = 0.5 * (hess + hess.T) + np.diag(reg_d)
            return pen_ll, grad, hess, p

        for _ in range(25):
            pen_ll, grad, hess, _ = _obj_grad_hess(theta, need_hess=True)
            if float(np.max(np.abs(grad))) < 1e-9:
                break
            _check(hess is not None, "Missing Hessian")
            step = np.linalg.solve(hess, grad)
            step_max = float(np.max(np.abs(step)))
            alpha = min(1.0, 10.0 / step_max) if step_max > 10.0 else 1.0
            directional = float(np.dot(grad, step))
            for _ in range(20):
                th_try = theta + alpha * step
                ll_try, _, _, _ = _obj_grad_hess(th_try, need_hess=False)
                if math.isfinite(ll_try) and ll_try >= pen_ll + 1e-4 * alpha * max(0.0, directional) - 1e-12:
                    theta = th_try
                    break
                alpha *= 0.5
            if float(np.max(np.abs(alpha * step))) < 1e-9:
                break

        _, _, hess, p_fin = _obj_grad_hess(theta, need_hess=True)
        _check(hess is not None, "Missing final Hessian")
        hess_inv = np.linalg.inv(hess)

        # Exact 100-kb block-clustered sandwich variance across active blocks
        res_fin = cnt_all - k_cand * p_fin
        u_tile = np.add.reduceat(res_fin[:, None] * X12_all, starts, axis=0)  # (T, 12)
        S_blk = np.zeros((n_blks_asc, p_dim), dtype=np.float64)
        np.add.at(S_blk, blk_idx_of_tile, u_tile)
        act_b = np.bincount(blk_idx_of_tile, weights=k_per_tile, minlength=n_blks_asc) > 0.0
        S_act = S_blk[act_b]
        B_u = int(S_act.shape[0])
        meat = (float(B_u) / float(max(1, B_u - 1))) * (S_act.T @ S_act)
        cov_sand = hess_inv @ meat @ hess_inv
        se_beta = math.sqrt(max(1e-18, float(cov_sand[-1, -1])))
        beta_hat = float(theta[-1])
        z_blk = beta_hat / se_beta
        return {
            "n_events": n_ev_tot,
            "beta_hat": beta_hat,
            "beta_std_hat": beta_hat * sd_z_asc,
            "or_hat": float(math.exp(beta_hat * sd_z_asc)),
            "se_beta": se_beta,
            "z_block": z_blk,
            "pass": bool(abs(z_blk) >= Z_CRIT_TWO_SIDED),
        }

    # Verify exact parity of vectorized solver with `choice_lab.likelihood.fit_conditional_choice`
    cnt_chk = np.zeros(M_tot, dtype=np.float64)
    k_chk = np.zeros(n_t, dtype=np.float64)
    y_chk_list, sz_chk_list, X_chk_list = [], [], []
    for td_i in range(min(50, n_t)):
        td = tile_data[td_i]
        p_t = np.exp(td["eta0"] - float(logsumexp(td["eta0"])))
        pick = int(rng.choice(td["m"], p=p_t))
        y_v = np.zeros(td["m"], dtype=np.int64)
        y_v[pick] = 1
        cnt_chk[int(t_offs[td_i]) + pick] = 1.0
        k_chk[td_i] = 1.0
        y_chk_list.append(y_v)
        sz_chk_list.append(td["m"])
        X_chk_list.append(td["X12"])
    ds_chk = clik.build_choice_dataset(np.concatenate(y_chk_list), sz_chk_list)
    fit_cl = clik.fit_conditional_choice(ds_chk, np.vstack(X_chk_list), family="multinomial", l2_penalty=[1e-6] * N_NUIS + [0.0])
    fit_fast = _fit_stage_conditional_choice_exact(cnt_chk, k_chk)
    asc_parity_err = abs(float(fit_cl.coef[-1]) - float(fit_fast["beta_hat"]))
    _check(asc_parity_err < 1e-8, f"3-stage ascertainment solver parity error: {asc_parity_err}")

    out_arms: dict[str, Any] = {}
    for arm in arms:
        or_true = float(arm["or_true"])
        beta_true = math.log(or_true) / max(1e-12, sd_z_asc)
        tilt = float(arm["border_phase_tilt"])

        # Precompute per-tile true probability and border recovery probabilities for this arm
        arm_p_true = []
        arm_qL = []
        arm_qR = []
        for td in tile_data:
            eta_t = td["eta0"] + beta_true * td["zf0"]
            p_t = np.exp(eta_t - float(logsumexp(eta_t)))
            arm_p_true.append(p_t)
            if tilt != 0.0:
                z_std = td["zf0"] / max(1e-12, sd_z_asc)
                qL = expit(np.log(np.clip(td["qL_base"], 1e-4, 1 - 1e-4) / (1.0 - np.clip(td["qL_base"], 1e-4, 1 - 1e-4))) + tilt * z_std)
                qR = expit(np.log(np.clip(td["qR_base"], 1e-4, 1 - 1e-4) / (1.0 - np.clip(td["qR_base"], 1e-4, 1 - 1e-4))) + tilt * z_std)
            else:
                qL = td["qL_base"]
                qR = td["qR_base"]
            arm_qL.append(qL)
            arm_qR.append(qR)

        # Store per-draw paired outcomes across the 4 stages
        rec_beta = {st: np.zeros(n_asc_reps, dtype=np.float64) for st in stage_names}
        rec_bstd = {st: np.zeros(n_asc_reps, dtype=np.float64) for st in stage_names}
        rec_or = {st: np.zeros(n_asc_reps, dtype=np.float64) for st in stage_names}
        rec_pass = {st: np.zeros(n_asc_reps, dtype=bool) for st in stage_names}
        rec_nev = {st: np.zeros(n_asc_reps, dtype=np.int64) for st in stage_names}
        rec_hot_ev_s3a = np.zeros(n_asc_reps, dtype=np.int64)
        rec_hot_ev_s3b = np.zeros(n_asc_reps, dtype=np.int64)

        for rep in range(n_asc_reps):
            cnt1_all = np.zeros(M_tot, dtype=np.float64)
            cnt2_all = np.zeros(M_tot, dtype=np.float64)
            cnt3a_all = np.zeros(M_tot, dtype=np.float64)
            cnt3b_all = np.zeros(M_tot, dtype=np.float64)
            k1_t = np.zeros(n_t, dtype=np.float64)
            k2_t = np.zeros(n_t, dtype=np.float64)
            k3a_t = np.zeros(n_t, dtype=np.float64)
            k3b_t = np.zeros(n_t, dtype=np.float64)
            hot_3a = 0
            hot_3b = 0

            for td_i, td in enumerate(tile_data):
                m = td["m"]
                off0 = int(t_offs[td_i])
                lam_t = td["lambda_tile"]
                p_t = arm_p_true[td_i]
                qL = arm_qL[td_i]
                qR = arm_qR[td_i]

                n_ins = int(rng.poisson(lam_t))
                if n_ins == 0:
                    continue
                b_draws = rng.choice(n_bio, size=n_ins, replace=True, p=bio_weights)
                j_draws = rng.choice(m, size=n_ins, replace=True, p=p_t)

                bj_keys = b_draws.astype(np.int64) * 1024 + j_draws.astype(np.int64)
                uniq_bj = np.unique(bj_keys)
                ub = (uniq_bj // 1024).astype(np.int16)
                uj = (uniq_bj % 1024).astype(np.int32)
                up = bio_plant_idx[ub]

                cnt1 = np.bincount(uj, minlength=m).astype(np.float64)
                cnt1_all[off0 : off0 + m] = cnt1
                k1_t[td_i] = float(uniq_bj.size)

                det_L = rng.random(uniq_bj.size) < qL[uj]
                det_R = rng.random(uniq_bj.size) < qR[uj]
                any_det = det_L | det_R
                both_det = det_L & det_R

                if not np.any(both_det):
                    continue
                n_both = int(np.sum(both_det))
                cnt2_all[off0 : off0 + m] = np.bincount(uj[both_det], minlength=m).astype(np.float64)
                k2_t[td_i] = float(n_both)

                cnt3a = np.zeros(m, dtype=np.float64)
                cnt3b = np.zeros(m, dtype=np.float64)
                det_idx = np.flatnonzero(any_det)
                if det_idx.size > 0:
                    d_j = uj[det_idx]
                    d_p = up[det_idx]
                    d_both = both_det[det_idx]
                    order = np.argsort(d_j, kind="mergesort")
                    d_j = d_j[order]
                    d_p = d_p[order]
                    d_both = d_both[order]
                    pos = 0
                    nd = d_j.size
                    while pos < nd:
                        end = pos + 1
                        cj = int(d_j[pos])
                        while end < nd and int(d_j[end]) == cj:
                            end += 1
                        if end - pos == 1:
                            if d_both[pos]:
                                cnt3a[cj] += 1.0
                                cnt3b[cj] += 1.0
                        else:
                            seg_p = d_p[pos:end]
                            seg_both = d_both[pos:end]
                            uniq_p_any = np.unique(seg_p)
                            any_mt = (end - pos) > uniq_p_any.size
                            is_parental_like = (uniq_p_any.size >= 2) and any_mt
                            if not is_parental_like and np.any(seg_both):
                                conc_plants = np.unique(seg_p[seg_both])
                                cnt3a[cj] += float(conc_plants.size)
                        pos = end

                s3a_sum = int(np.sum(cnt3a))
                s3b_sum = int(np.sum(cnt3b))
                if s3a_sum > 0:
                    cnt3a_all[off0 : off0 + m] = cnt3a
                    k3a_t[td_i] = float(s3a_sum)
                    if td["is_hotspot"]:
                        hot_3a += s3a_sum
                if s3b_sum > 0:
                    cnt3b_all[off0 : off0 + m] = cnt3b
                    k3b_t[td_i] = float(s3b_sum)
                    if td["is_hotspot"]:
                        hot_3b += s3b_sum

            rec_hot_ev_s3a[rep] = hot_3a
            rec_hot_ev_s3b[rep] = hot_3b

            for st_name, c_all, k_t in (
                ("stage1_pre_recovery", cnt1_all, k1_t),
                ("stage2_post_border", cnt2_all, k2_t),
                ("stage3a_bound_B", cnt3a_all, k3a_t),
                ("stage3b_singleton_1p1t", cnt3b_all, k3b_t),
            ):
                fit_res = _fit_stage_conditional_choice_exact(c_all, k_t, beta_init=beta_true)
                rec_beta[st_name][rep] = fit_res["beta_hat"]
                rec_bstd[st_name][rep] = fit_res["beta_std_hat"]
                rec_or[st_name][rep] = fit_res["or_hat"]
                rec_pass[st_name][rep] = fit_res["pass"]
                rec_nev[st_name][rep] = fit_res["n_events"]

        # Summarize paired trajectories & paired differences relative to Stage 1
        bstd_true = math.log(or_true)
        stage_summaries: dict[str, Any] = {}
        for st in stage_names:
            b_arr = rec_beta[st]
            bs_arr = rec_bstd[st]
            or_arr = rec_or[st]
            p_arr = rec_pass[st]
            ev_arr = rec_nev[st]
            bias_std = bs_arr - bstd_true
            or_dist = or_arr - or_true
            diff_vs_s1 = bs_arr - rec_bstd["stage1_pre_recovery"]
            k_p = int(np.sum(p_arr))
            ci_p = wilson_ci_95(k_p, n_asc_reps)
            se_bias = float(np.std(bias_std, ddof=1) / math.sqrt(n_asc_reps))
            se_diff1 = float(np.std(diff_vs_s1, ddof=1) / math.sqrt(n_asc_reps))
            stage_summaries[st] = {
                "mean_events": round(float(np.mean(ev_arr)), 1),
                "retention_vs_stage1": round(float(np.mean(ev_arr) / max(1.0, float(np.mean(rec_nev["stage1_pre_recovery"])))), 4),
                "mean_beta_std_hat": round(float(np.mean(bs_arr)), 6),
                "sd_beta_std_hat": round(float(np.std(bs_arr, ddof=1)), 6),
                "paired_slope_bias_std_mean": round(float(np.mean(bias_std)), 6),
                "paired_slope_bias_std_ci95": [
                    round(float(np.mean(bias_std) - 1.96 * se_bias), 6),
                    round(float(np.mean(bias_std) + 1.96 * se_bias), 6),
                ],
                "paired_shift_vs_stage1_mean": round(float(np.mean(diff_vs_s1)), 6),
                "paired_shift_vs_stage1_ci95": [
                    round(float(np.mean(diff_vs_s1) - 1.96 * se_diff1), 6),
                    round(float(np.mean(diff_vs_s1) + 1.96 * se_diff1), 6),
                ],
                "mean_or_hat": round(float(np.mean(or_arr)), 5),
                "mean_or_distortion": round(float(np.mean(or_dist)), 5),
                "power_alpha_0p025": round(float(k_p) / float(n_asc_reps), 5),
                "power_wilson_ci95": [ci_p[0], ci_p[1]],
            }

        # Paired Stage 3b vs Stage 3a difference (exact singleton censoring distortion!)
        diff_3b_3a = rec_bstd["stage3b_singleton_1p1t"] - rec_bstd["stage3a_bound_B"]
        se_3b_3a = float(np.std(diff_3b_3a, ddof=1) / math.sqrt(n_asc_reps))
        global_1p1t_ret = float(np.mean(rec_nev["stage3b_singleton_1p1t"]) / max(1.0, float(np.mean(rec_nev["stage3a_bound_B"]))))
        hotspot_1p1t_ret = float(np.mean(rec_hot_ev_s3b) / max(1.0, float(np.mean(rec_hot_ev_s3a))))

        out_arms[arm["arm_id"]] = {
            "label": arm["label"],
            "or_true": or_true,
            "beta_std_true": round(bstd_true, 6),
            "border_phase_tilt": tilt,
            "n_asc_reps": int(n_asc_reps),
            "singleton_vs_bound_B_global_retention": round(global_1p1t_ret, 4),
            "singleton_vs_bound_B_hotspot_retention": round(hotspot_1p1t_ret, 4),
            "paired_stage3b_minus_stage3a_slope_std_mean": round(float(np.mean(diff_3b_3a)), 6),
            "paired_stage3b_minus_stage3a_slope_std_ci95": [
                round(float(np.mean(diff_3b_3a) - 1.96 * se_3b_3a), 6),
                round(float(np.mean(diff_3b_3a) + 1.96 * se_3b_3a), 6),
            ],
            "stages": stage_summaries,
        }
        print(
            f"  [3-Stage {arm['arm_id']:26s}] 1p1t_ret={global_1p1t_ret:.3f} (hot={hotspot_1p1t_ret:.3f}) | "
            f"OR_hat: S1={stage_summaries['stage1_pre_recovery']['mean_or_hat']:.4f} -> "
            f"S2={stage_summaries['stage2_post_border']['mean_or_hat']:.4f} -> "
            f"S3a(B)={stage_summaries['stage3a_bound_B']['mean_or_hat']:.4f} vs "
            f"S3b(1p1t)={stage_summaries['stage3b_singleton_1p1t']['mean_or_hat']:.4f} | "
            f"Pwr: S1={stage_summaries['stage1_pre_recovery']['power_alpha_0p025']:.2f} "
            f"S3a={stage_summaries['stage3a_bound_B']['power_alpha_0p025']:.2f} "
            f"S3b={stage_summaries['stage3b_singleton_1p1t']['power_alpha_0p025']:.2f}",
            flush=True,
        )

    return {
        "n_tiles_sub": int(sel_tiles.size),
        "n_asc_reps": int(n_asc_reps),
        "within_set_sd_f0_pm7": round(sd_z_asc, 6),
        "choice_lab_solver_parity_max_err": asc_parity_err,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "arms": out_arms,
    }


# ---------------------------------------------------------------------------
# 8. Exact MDE_80% Interpolation & Programmatic Multi-Panel Figure Generator
# ---------------------------------------------------------------------------
def compute_mde80_summary(waterfall_results: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Compute exact log-linear interpolated MDE_80% (OR per within-set SD where Col 4 >= 80%)
    and Col 1 MDE_80% comparison across both yield regimes and both masks.
    """
    or_grid = [
        ("A_null_OR1p00", 1.00),
        ("B_target_10p3_OR1p02", 1.02),
        ("B_target_10p3_OR1p03", 1.03),
        ("B_target_10p3_OR1p05", 1.05),
        ("B_target_10p3_OR1p08", 1.08),
    ]

    def _interp_or_at_80(rates: list[float], ors: list[float]) -> float | None:
        for i in range(len(ors) - 1):
            r0, r1 = rates[i], rates[i + 1]
            if r0 < 0.80 <= r1 and r1 > r0:
                frac = (0.80 - r0) / (r1 - r0)
                return round(math.exp(math.log(ors[i]) + frac * (math.log(ors[i + 1]) - math.log(ors[i]))), 5)
            if i == 0 and r0 >= 0.80:
                return ors[0]
        return None

    summary: dict[str, Any] = {}
    for rn in ("bound_B_primary", "singleton_1p1t"):
        for mr in MASK_RADII:
            key = f"{rn}_pm{mr}"
            ors = [ov for _, ov in or_grid]
            c1 = [waterfall_results[sid][key]["waterfall"]["col1_fixed_score"]["rate"] for sid, _ in or_grid]
            c2 = [waterfall_results[sid][key]["waterfall"]["col2_pos_oof_gain"]["rate"] for sid, _ in or_grid]
            c3 = [waterfall_results[sid][key]["waterfall"]["col3_beats_rivals"]["rate"] for sid, _ in or_grid]
            c4 = [waterfall_results[sid][key]["waterfall"]["col4_all_gates"]["rate"] for sid, _ in or_grid]
            hits = [
                waterfall_results[sid][key]["step_diagnostics"]["col2_extra_expected_hits_per_1000_mean"]
                for sid, _ in or_grid
            ]
            mde_c1 = _interp_or_at_80(c1, ors)
            mde_c4 = _interp_or_at_80(c4, ors)
            summary[key] = {
                "regime": rn,
                "mask_radius_bp": mr,
                "or_grid": ors,
                "col1_rates": c1,
                "col2_rates": c2,
                "col3_rates": c3,
                "col4_rates": c4,
                "extra_expected_hits_per_1000": hits,
                "mde80_col1_or": mde_c1,
                "mde80_col4_joint_or": mde_c4,
                "col4_clears_80pct_at_OR1p05": bool(c4[3] >= 0.80),
                "col4_clears_80pct_at_OR1p03": bool(c4[2] >= 0.80),
            }
    return summary


def generate_stipulation_s1_figure(report: dict[str, Any], out_fig: Path) -> None:
    """Generate clean 3-panel Stipulation-S1 diagnostic figure 100% programmatically from JSON."""
    wf = report["waterfall_by_scenario"]
    asc = report["paired_3stage_ascertainment"]["arms"]
    n_reps = report["config"]["n_reps"]

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.2,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4), dpi=180)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.84, bottom=0.18, wspace=0.26)

    # CVD-safe Okabe-Ito palette
    c_blue = "#0072B2"
    c_sky = "#56B4E9"
    c_orange = "#E69F00"
    c_vermil = "#D55E00"
    c_green = "#009E73"
    c_purple = "#CC79A7"
    c_grey = "#595959"

    # --- Panel (a): 4-Column "Where Power Is Lost" Waterfall across OR in {1.00..1.08} ---
    ax = axes[0]
    or_ids = [
        ("A_null_OR1p00", 1.00),
        ("B_target_10p3_OR1p02", 1.02),
        ("B_target_10p3_OR1p03", 1.03),
        ("B_target_10p3_OR1p05", 1.05),
        ("B_target_10p3_OR1p08", 1.08),
    ]
    xs = np.array([ov for _, ov in or_ids], dtype=np.float64)

    def _plot_curve(key: str, col_key: str, color: str, ls: str, marker: str, label: str, lw: float = 2.0) -> None:
        ys = np.array([wf[sid][key]["waterfall"][col_key]["rate"] * 100.0 for sid, _ in or_ids])
        lo = np.array([wf[sid][key]["waterfall"][col_key]["wilson_ci95"][0] * 100.0 for sid, _ in or_ids])
        hi = np.array([wf[sid][key]["waterfall"][col_key]["wilson_ci95"][1] * 100.0 for sid, _ in or_ids])
        ax.errorbar(
            xs,
            ys,
            yerr=[np.maximum(0.0, ys - lo), np.maximum(0.0, hi - ys)],
            color=color,
            linestyle=ls,
            marker=marker,
            linewidth=lw,
            markersize=5.5,
            capsize=2.5,
            label=label,
        )

    _plot_curve("bound_B_primary_pm7", "col1_fixed_score", c_sky, "--", "o", "bound_B (±7) Col 1: Fixed score", lw=1.6)
    _plot_curve("bound_B_primary_pm7", "col2_pos_oof_gain", c_blue, "-.", "s", "bound_B (±7) Col 2: +OOF ΔLL", lw=1.6)
    _plot_curve("bound_B_primary_pm7", "col3_beats_rivals", c_green, ":", "^", "bound_B (±7) Col 3: +Beats rivals", lw=1.8)
    _plot_curve("bound_B_primary_pm7", "col4_all_gates", c_blue, "-", "D", "bound_B (±7) Col 4: All gates", lw=2.4)
    _plot_curve("bound_B_primary_pm10", "col4_all_gates", c_purple, "--", "v", "bound_B (±10) Col 4: All gates", lw=1.5)
    _plot_curve("singleton_1p1t_pm7", "col1_fixed_score", c_orange, "--", "o", "1p/1t (±7) Col 1: Fixed score", lw=1.5)
    _plot_curve("singleton_1p1t_pm7", "col4_all_gates", c_vermil, "-", "D", "1p/1t (±7) Col 4: All gates", lw=2.4)

    mde_b = report["mde80_summary"]["bound_B_primary_pm7"]["mde80_col4_joint_or"]
    mde_s = report["mde80_summary"]["singleton_1p1t_pm7"]["mde80_col4_joint_or"]

    ax.axhline(80.0, color="#222222", linestyle="--", linewidth=1.1, alpha=0.8)
    ax.text(1.0825, 82.0, "80% joint power gate", fontsize=7.9, color="#222222", ha="right", va="bottom")
    ax.axhline(2.5, color="#888888", linestyle=":", linewidth=1.0, alpha=0.9)
    ax.text(1.0335, 3.8, "α = 2.5%", fontsize=7.5, color="#555555", ha="left", va="bottom")

    if mde_b is not None:
        ax.vlines(mde_b, 60.0, 80.0, colors=c_blue, linestyles=":", linewidth=1.2, alpha=0.9)
        ax.plot(mde_b, 80.0, marker="*", color=c_blue, markersize=7.5, zorder=6)
    if mde_s is not None:
        ax.vlines(mde_s, 60.0, 80.0, colors=c_vermil, linestyles=":", linewidth=1.2, alpha=0.9)
        ax.plot(mde_s, 80.0, marker="*", color=c_vermil, markersize=7.5, zorder=6)
    if mde_b is not None and mde_s is not None:
        ax.text(
            1.049,
            61.0,
            f"MDE₈₀% (Col 4, ±7):\nbound_B: OR = {mde_b:.3f}\n1p/1t:   OR = {mde_s:.3f}",
            fontsize=7.2,
            color="#111111",
            ha="left",
            va="center",
            bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#BBBBBB", alpha=0.95),
        )

    ax.set_xlabel("Injected 10.3 bp conditional OR per within-set SD")
    ax.set_ylabel("Pass rate (%) [95% Wilson CI]")
    ax.set_title(f"(a) 4-Column Waterfall (R={n_reps} real DEV cohorts)")
    ax.set_xlim(0.996, 1.084)
    ax.set_ylim(-3.0, 108.0)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{v:.2f}" for v in xs])
    ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.0)

    # --- Panel (b): Scenario C Wrong-Period, Jitter & Mixture Misclassification (bound_B ±7) ---
    ax = axes[1]
    c_specs = [
        ("C_wrong_9p5_OR1p05", "9.5 bp\n(gap)"),
        ("C_wrong_11p0_OR1p05", "11.0 bp\n(gap)"),
        ("C_wrong_12p0_OR1p05", "12.0 bp\n(sideband)"),
        ("C_jitter_pm2_10p3_OR1p05", "10.3 ±2bp\n(OR 1.05)"),
        ("C_jitter_pm2_10p3_OR1p08", "10.3 ±2bp\n(OR 1.08)"),
        ("C_mix50_10p3_9p5_OR1p05", "50/50 mix\n(OR 1.05)"),
        ("C_mix50_10p3_9p5_OR1p08", "50/50 mix\n(OR 1.08)"),
    ]
    x_c = np.arange(len(c_specs))
    w_bar = 0.20
    col_defs = [
        ("col1_fixed_score", "Col 1: Detect", c_sky),
        ("col2_pos_oof_gain", "Col 2: Transfer", c_orange),
        ("col3_beats_rivals", "Col 3: Misclass.", c_purple),
        ("col4_all_gates", "Col 4: False prom.", c_vermil),
    ]
    for ci, (ck, clbl, col) in enumerate(col_defs):
        vals = [wf[sid]["bound_B_primary_pm7"]["waterfall"][ck]["rate"] * 100.0 for sid, _ in c_specs]
        ax.bar(x_c + (ci - 1.5) * w_bar, vals, width=w_bar, color=col, edgecolor="#222222", linewidth=0.4, label=clbl)

    ax.axhline(2.5, color="#888888", linestyle=":", linewidth=1.0)
    ax.set_xticks(x_c)
    ax.set_xticklabels([lbl for _, lbl in c_specs], fontsize=7.6)
    ax.set_ylabel("Pass / promotion rate (%) [bound_B ±7]")
    ax.set_title("(b) Wrong-Period, Jitter & Mixture Specificity")
    ax.set_ylim(0.0, 126.0)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)

    # --- Panel (c): Paired 3-Stage Ascertainment Censoring Slope Trajectories ---
    ax = axes[2]
    st_keys = ("stage1_pre_recovery", "stage2_post_border", "stage3a_bound_B", "stage3b_singleton_1p1t")
    st_lbls = ["Stage 1\nPre-recov.", "Stage 2\nPost-border", "Stage 3a\nbound_B", "Stage 3b\n1p/1t sing."]
    x_st = np.arange(len(st_keys))
    arm_styles = [
        ("arm_A_null_OR1p00", "Null (OR=1.00)", c_grey, "o", "--"),
        ("arm_B_target_OR1p05", "Target 10.3 bp (OR=1.05)", c_blue, "s", "-"),
        ("arm_B_target_OR1p08", "Target 10.3 bp (OR=1.08)", c_green, "D", "-"),
        ("arm_S_border_confound_null", "Null + flank border bias", c_vermil, "^", "-."),
    ]
    for aid, albl, col, mk, ls in arm_styles:
        if aid not in asc:
            continue
        arm_d = asc[aid]
        or_true = float(arm_d["or_true"])
        ys = np.array([arm_d["stages"][sk]["mean_or_hat"] for sk in st_keys])
        b_true = math.log(or_true)
        lo_b = np.array([b_true + arm_d["stages"][sk]["paired_slope_bias_std_ci95"][0] for sk in st_keys])
        hi_b = np.array([b_true + arm_d["stages"][sk]["paired_slope_bias_std_ci95"][1] for sk in st_keys])
        lo_or = np.exp(lo_b)
        hi_or = np.exp(hi_b)
        ax.errorbar(
            x_st,
            ys,
            yerr=[np.maximum(0.0, ys - lo_or), np.maximum(0.0, hi_or - ys)],
            color=col,
            marker=mk,
            linestyle=ls,
            linewidth=2.0,
            markersize=6.0,
            capsize=3.0,
            label=albl,
        )
        if aid in ("arm_B_target_OR1p05", "arm_B_target_OR1p08"):
            ax.axhline(or_true, color=col, linestyle=":", linewidth=0.9, alpha=0.55)
        pwrs = [arm_d["stages"][sk]["power_alpha_0p025"] * 100.0 for sk in st_keys]
        if aid == "arm_B_target_OR1p08":
            for si in range(len(st_keys)):
                ax.text(
                    x_st[si] - (0.04 if si == 0 else 0.0),
                    hi_or[si] + 0.0055,
                    f"{pwrs[si]:.0f}%",
                    color=col,
                    fontsize=7.4,
                    fontweight="bold" if si == 3 else "normal",
                    ha="center",
                    va="bottom",
                )
        elif aid == "arm_B_target_OR1p05":
            for si in range(len(st_keys)):
                ax.text(
                    x_st[si] - (0.06 if si == 0 else 0.0),
                    lo_or[si] - 0.0060,
                    f"{pwrs[si]:.0f}%",
                    color=col,
                    fontsize=7.4,
                    fontweight="bold" if si == 3 else "normal",
                    ha="center",
                    va="top",
                )
        elif aid == "arm_S_border_confound_null":
            ax.text(
                x_st[1],
                hi_or[1] + 0.0055,
                f"Pwr {pwrs[1]:.0f}% (confounded)",
                color=col,
                fontsize=7.2,
                ha="center",
                va="bottom",
            )

    ax.axhline(1.00, color="#333333", linestyle=":", linewidth=1.0, alpha=0.7)
    ax.set_xticks(x_st)
    ax.set_xticklabels(st_lbls, fontsize=8.3)
    ax.set_ylabel("Fitted conditional OR per within-set SD [95% CI]")
    ax.set_title("(c) Paired 3-Stage Ascertainment (labels = power)")
    ax.set_xlim(-0.30, 3.28)
    ax.set_ylim(0.975, 1.315)
    ax.grid(axis="y", alpha=0.22)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.95, fontsize=7.5)

    fig.suptitle(
        "Maize Mu (DEV chr1,4,7,10; 100% Blind to Real Phase Outcomes) — Order 3 Power Waterfall & 3-Stage Ascertainment Diagnostic",
        fontsize=11.5,
        fontweight="bold",
        y=0.96,
    )
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 9. Main Entrypoint (tol_guard FIRST!)
# ---------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    t_start = time.monotonic()

    # VERY FIRST EXECUTABLE STATEMENTS: enforce frozen TOL & legacy locks under `python3 -O`
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    frozen_so_sha = tg.check_frozen_corduroy_so()
    for ch in DEV_CHROMS_ORDER:
        tg.guard_split_assignment(ch, DEV_CHROMS, SEALED_CHROMS)

    parser = argparse.ArgumentParser(
        description="Order 3 Blind Maize Mu 4-Column Power Waterfall & Paired 3-Stage Ascertainment Diagnostic (DEV only)"
    )
    parser.add_argument("--n-reps", type=int, default=100, help="Full real-DEV Monte Carlo cohorts per scenario (default: 100)")
    parser.add_argument("--n-boot-spec", type=int, default=200, help="Shared block-bootstrap resamples per cohort for Col 2/3 (default: 200)")
    parser.add_argument("--n-asc-reps", type=int, default=50, help="Paired 3-stage ascertainment cohorts per arm (default: 50)")
    parser.add_argument("--n-asc-tiles", type=int, default=2500, help="Stratified real-DEV tiles in 3-stage diagnostic (default: 2500)")
    parser.add_argument("--n-bench-sets", type=int, default=60, help="Stratified real-DEV sets in candidate-level choice_lab benchmark (default: 60)")
    parser.add_argument("--scen-batch-size", type=int, default=2, help="Scenarios simulated per tile sweep (default: 2; keeps RAM < 2.6 GB)")
    parser.add_argument("--out-json", type=Path, default=OUT_JSON, help="Output JSON artifact path")
    parser.add_argument("--out-fig", type=Path, default=OUT_FIG, help="Output Stipulation-S1 PNG path")
    parser.add_argument("--replot-only", action="store_true", help="Regenerate PNG strictly from existing --out-json")
    args = parser.parse_args(argv)

    if args.replot_only:
        _check(args.out_json.is_file(), f"Missing JSON for --replot-only: {args.out_json}")
        loaded_report = json.loads(args.out_json.read_text(encoding="utf-8"))
        generate_stipulation_s1_figure(loaded_report, args.out_fig)
        print(f"[REPLOT] Regenerated {args.out_fig} strictly from {args.out_json}", flush=True)
        return 0

    _check(args.n_reps >= 5, f"--n-reps must be >= 5, got {args.n_reps}")
    _check(args.n_boot_spec >= 50, f"--n-boot-spec must be >= 50, got {args.n_boot_spec}")
    _check(args.n_asc_reps >= 5, f"--n-asc-reps must be >= 5, got {args.n_asc_reps}")

    print(
        f"[START] Order 3 Blind Maize Mu Power Waterfall | n_reps={args.n_reps}, n_boot={args.n_boot_spec}, "
        f"n_asc_reps={args.n_asc_reps}, OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')} | "
        f"ZERO real 10.3-bp outcomes | RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    # 1. Verify SHA256 hashes of all 5 dev_opportunity_v2 cache files & load empirical [-7,+7] core PWM
    verified_hashes, pwm_15, tile_bg = verify_opportunity_cache_and_load_motif()
    print(f"[Step 1] Verified all 5 dev_opportunity_v2 SHA256 hashes against {OPP_JSON.name}", flush=True)

    # 2. Load blind risk-set structures (center_0based dropped immediately!)
    meta = load_blind_risk_set_structures()
    print(
        f"[Step 2] Loaded blind risk-set structure: {meta['n_tiles']:,} active DEV tiles, {meta['n_blocks']:,} 100-kb blocks | "
        f"bound_B={meta['regimes']['bound_B_primary']['n_events']:,} ev ({meta['regimes']['bound_B_primary']['n_sets']:,} sets) | "
        f"1p/1t={meta['regimes']['singleton_1p1t']['n_events']:,} ev ({meta['regimes']['singleton_1p1t']['n_sets']:,} sets)",
        flush=True,
    )

    # 3. Stream W22 v2 DEV FASTA one chrom at a time into compact (~51 MB) active-tile cache
    t_fa = time.monotonic()
    tile_seq_packed, tile_e4_mask, tile_m_e4 = extract_active_dev_tile_cache(meta)
    t_d3 = time.monotonic()
    tile_d3_L, tile_d3_R = precompute_tile_d3_cache(tile_seq_packed)
    print(
        f"[Step 3] Active-tile sequence cache built in {time.monotonic() - t_fa:.1f}s "
        f"(d3 cache {time.monotonic() - t_d3:.1f}s; "
        f"{(tile_seq_packed.nbytes + tile_e4_mask.nbytes + tile_d3_L.nbytes + tile_d3_R.nbytes) / 1e6:.1f} MB) | "
        f"RSS={_rss_gb_decimal()} GB",
        flush=True,
    )

    # 4. Build choice_lab BatchProjector & verify exact GEMM parity + protected-base mutation invariance
    grid, proj_info = build_choice_lab_projectors()
    parity_summary = verify_projector_parity_and_invariance(tile_seq_packed, tile_e4_mask, proj_info)
    print(
        f"[Step 4] Projector parity OK: ±7 max_err={parity_summary['pm7']['max_gemm_vs_batch_projector_err']:.2e}, "
        f"±10 max_err={parity_summary['pm10']['max_gemm_vs_batch_projector_err']:.2e}, mut_err=0.0",
        flush=True,
    )

    # 5. Build 5-fold buffered genomic-region CV via choice_lab.clustered_cv.assign_buffered_block_folds
    cv_info = build_buffered_block_folds(meta)
    print(
        f"[Step 5] Built {N_CV_FOLDS}-fold buffered (100 kb) genomic-region CV across {meta['n_blocks']:,} blocks "
        f"(embargoed/fold={cv_info['n_embargoed_per_fold']})",
        flush=True,
    )

    # 6. Deterministic Pass 1: exact per-fold W-metric orthogonalization & block cumulants
    pre = precompute_dev_fisher_and_cumulants(
        meta, cv_info, tile_seq_packed, tile_e4_mask, tile_d3_L, tile_d3_R, pwm_15, proj_info, grid
    )

    # 7. Run all 13 scenarios across BOTH regimes (bound_B_primary & singleton_1p1t) & BOTH masks (±7 & ±10)
    scenarios = build_scenario_specs(grid)
    bsz = max(1, int(args.scen_batch_size))
    print(
        f"[Step 7] Running {len(scenarios)} waterfall scenarios x {args.n_reps} full real-DEV cohorts "
        f"(batch_size={bsz})...",
        flush=True,
    )
    waterfall_by_scenario: dict[str, dict[str, Any]] = {}
    indexed_scens = list(enumerate(scenarios))
    for b_start in range(0, len(indexed_scens), bsz):
        batch = indexed_scens[b_start : b_start + bsz]
        b_res = run_scenario_batch_waterfall(
            scen_batch=batch,
            n_reps=args.n_reps,
            n_boot_spec=args.n_boot_spec,
            meta=meta,
            cv_info=cv_info,
            pre=pre,
            tile_seq_packed=tile_seq_packed,
            tile_e4_mask=tile_e4_mask,
            tile_d3_L=tile_d3_L,
            tile_d3_R=tile_d3_R,
            pwm_15=pwm_15,
            proj_info=proj_info,
            grid=grid,
        )
        waterfall_by_scenario.update(b_res)

    mde80_summary = compute_mde80_summary(waterfall_by_scenario)

    # 8. Direct candidate-level choice_lab 3-model CV, top-k hits & cumulant parity benchmark
    print(f"[Step 8] Running candidate-level choice_lab 3-model CV & parity benchmark ({args.n_bench_sets} sets)...", flush=True)
    choice_lab_bench = run_choice_lab_candidate_benchmark(
        meta=meta,
        tile_seq_packed=tile_seq_packed,
        tile_e4_mask=tile_e4_mask,
        pwm_15=pwm_15,
        proj_info=proj_info,
        grid=grid,
        n_bench_sets=args.n_bench_sets,
    )

    # 9. Astra's Paired 3-Stage Ascertainment Censoring Diagnostic
    print(f"[Step 9] Running Paired 3-Stage Ascertainment Censoring Diagnostic ({args.n_asc_reps} reps x {args.n_asc_tiles} tiles)...", flush=True)
    ascertainment_diag = run_paired_3stage_ascertainment_diagnostic(
        meta=meta,
        tile_seq_packed=tile_seq_packed,
        tile_e4_mask=tile_e4_mask,
        pwm_15=pwm_15,
        proj_info=proj_info,
        grid=grid,
        n_asc_reps=args.n_asc_reps,
        n_tiles_sub=args.n_asc_tiles,
    )

    # Exact theoretical jitter amplitude/power retention from tol_guard
    jitter_theory = tg.phase_jitter_retention([-2.0, -1.0, 0.0, 1.0, 2.0], [0.2, 0.2, 0.2, 0.2, 0.2], freq=cproj.F0_TARGET)

    elapsed_total = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()

    report: dict[str, Any] = {
        "audit_version": "TOL_EXP_A_ORDER3_POWER_WATERFALL_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": frozen_so_sha,
        "real_10_3bp_phase_outcomes_computed": False,
        "observed_event_coords_column_dropped_on_load": True,
        "split_lock": {
            "dev_chroms_processed": list(DEV_CHROMS_ORDER),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
        },
        "verified_dev_opportunity_v2_sha256": verified_hashes,
        "config": {
            "alpha_two_sided": ALPHA_TWO_SIDED,
            "z_crit_two_sided": round(Z_CRIT_TWO_SIDED, 6),
            "n_reps": int(args.n_reps),
            "n_boot_spec": int(args.n_boot_spec),
            "n_asc_reps": int(args.n_asc_reps),
            "n_asc_tiles": int(args.n_asc_tiles),
            "n_cv_folds": N_CV_FOLDS,
            "cv_buffer_bp": int(BUFFER_BP),
            "n_embargoed_blocks_per_fold": cv_info["n_embargoed_per_fold"],
            "lopo_min_consistent_plants_of_17": MIN_PLANTS_CONSISTENT,
            "lopo_exact_binomial_two_sided_p": round(2.0 * (1 + 17 + 136 + 680) / (2 ** 17), 6),
            "competitor_grid_n_freqs": grid.n_freqs,
            "competitor_grid_n_offband_rivals": int(np.sum(grid.offband_rival_mask)),
            "competitor_grid_includes_gaps_9_10_and_10p6_11p5": True,
            "nyquist_2bp_identifiable_alternating_column": "beta_sin (odd half-integer step parity)",
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
        "dev_cohort_summary": {
            "n_active_tiles_union": meta["n_tiles"],
            "n_100kb_blocks_union": meta["n_blocks"],
            "n_active_plants": len(meta["plant_names"]),
            "n_active_bio_samples": len(meta["bio_names"]),
            "tile_bg_acgt_from_order1": tile_bg,
            "bound_B_primary": {
                "n_events": meta["regimes"]["bound_B_primary"]["n_events"],
                "n_sets": meta["regimes"]["bound_B_primary"]["n_sets"],
                "n_active_tiles": meta["regimes"]["bound_B_primary"]["n_active_tiles"],
                "n_active_100kb_blocks": meta["regimes"]["bound_B_primary"]["n_active_blocks"],
            },
            "singleton_1p1t": {
                "n_events": meta["regimes"]["singleton_1p1t"]["n_events"],
                "n_sets": meta["regimes"]["singleton_1p1t"]["n_sets"],
                "n_active_tiles": meta["regimes"]["singleton_1p1t"]["n_active_tiles"],
                "n_active_100kb_blocks": meta["regimes"]["singleton_1p1t"]["n_active_blocks"],
            },
        },
        "projector_parity_and_invariance": parity_summary,
        "fisher_info_retention_summary": pre["retained_summary"],
        "jitter_pm2_theoretical_retention_10p3bp": {k: round(float(v), 6) for k, v in jitter_theory.items()},
        "mde80_summary": mde80_summary,
        "waterfall_by_scenario": waterfall_by_scenario,
        "choice_lab_candidate_level_benchmark": choice_lab_bench,
        "paired_3stage_ascertainment": ascertainment_diag,
        "runtime_sec": elapsed_total,
        "peak_rss_gb_decimal": peak_rss,
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Generate Stipulation-S1 diagnostic plot strictly from the written JSON!
    loaded_report = json.loads(args.out_json.read_text(encoding="utf-8"))
    generate_stipulation_s1_figure(loaded_report, args.out_fig)

    print(
        f"[DONE] Elapsed={elapsed_total}s | Peak RSS={peak_rss} GB | "
        f"JSON={args.out_json} | FIG={args.out_fig}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
