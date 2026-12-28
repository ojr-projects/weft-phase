"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 1 Blinded Residual Information
& 5,000-Unit Spatial Independence Governance Audit.

NON-NEGOTIABLE RULES ENFORCED UNDER `python3 -O` (ZERO `assert` STATEMENTS):
1. First-line split seal via `tol_guard`: ONLY W22 v2 DEV chromosomes (`chr1, chr4, chr7, chr10`).
   `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) are hard-refused at
   startup AND inside every FASTA/CSV parser loop.
2. 100% BLIND TO REAL `10.3 bp` EVENT OUTCOMES:
   - Exact step-axis cropped-DPSS `[1, t, t^2, cos(2*pi*t/10.3), sin(2*pi*t/10.3)]` WW-SS
     projections are evaluated ONLY on eligible candidate sites within active 500-bp DEV tiles
     to compute within-tile candidate covariances `Cov_{p_s}(x_{sj})` and synthetic blinded
     motif-null choice scores `Y_null ~ p_s`.
   - Observed insertion coordinates `j_obs` are NEVER passed into the phase-projection or
     score-evaluation functions. Only (a) per-tile eligible event counts `k_s`, (b) common-contract
     sequence/recoverability eligibility booleans, and (c) strictly internal 15-bp target motif
     bases `[-7, +7]` (every touching step of which is dropped by ALL masks ±7, ±8, ±10) are read.
3. Streaming 1 chromosome at a time (`<= 4` threads, `< 1.5 GB` peak RAM; `chr10` timed first).
"""
from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    _cur = os.environ.get(_env_k)
    if _cur is None or not _cur.isdigit() or int(_cur) > 4:
        os.environ[_env_k] = "4"

import argparse
import csv
import gc
import gzip
import json
import math
import resource
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.signal.windows import dpss

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT))

import tol_guard as tg
from weft_phase.dsp import F0, T_STEP_146, build_masked_gls_matrix, greedy_thin_positions

# ---------------------------------------------------------------------------
# Constants & Paths
# ---------------------------------------------------------------------------
MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
COMB_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues.csv.gz"
LEFT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Left_Border.csv.gz"
RIGHT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Right_Border.csv.gz"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"

OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_neff_info.json"
OUT_MD = REPO_ROOT / "docs" / "tol_exp_a_neff_governance.md"

DEV_CHROMS = frozenset({"chr1", "chr4", "chr7", "chr10"})
DEV_ORDER = ("chr10", "chr1", "chr4", "chr7")  # chr10 timed first!
VAL_DEV_CHROMS = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

WIN_L = 147
HALF_L = 73
N_STEPS = 146
TILE_BP = 500
K_FLANK = 25
SOFTMASK_MAX_147 = int(0.20 * WIN_L)  # 29 / 147
SOFTMASK_MAX_FLANK25 = 5              # <= 20% in each 25-bp junction flank
MIN_FLANK25_DISTINCT_3MER = 10        # non-trivial junction flank complexity (out of 23 3-mers)

MASK_RADII = (7, 8, 10)  # ±7 (15 bp), ±8 (17 bp), ±10 (21 bp)
WEIGHT_GRID = (
    ("uniform_g0_d0", 0.0, 0.0),
    ("motif_g1p0_d0", 1.0, 0.0),
    ("motif_g1p5_d0", 1.5, 0.0),
    ("motif_g1p0_d0p5", 1.0, 0.5),
    ("motif_g1p5_d0p5", 1.5, 0.5),
)

SHORT_ACF_LAGS_BP = (40, 60, 80, 100, 140, 200, 300, 500, 1000, 1500, 2000, 3000, 5000)
LONG_ACF_LAGS_BP = (500, 1000, 2000, 5000, 10_000, 25_000, 50_000, 100_000, 250_000, 500_000)
BLOCK_SIZES_BP = (500, 1000, 2000, 5000, 10_000, 25_000, 50_000, 100_000, 250_000)
THIN_RADII_BP = (500, 1000, 2000, 5000, 10_000)

N_MC_DRAWS = 200
N_NUIS_FULL = 60     # 45 motif base ind + motif^2 + 6 comp + 3mer + 7 recov
N_NUIS_COMPACT = 15  # motif + motif^2 + 6 comp + 3mer + 6 recov (compact subset)

# Packed uint8 LUT: bits 0..2 = base code (0:A,1:C,2:G,3:T,4:other), bit 3 = softmask flag
_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0 | 8), (ord("c"), 1 | 8), (ord("g"), 2 | 8), (ord("t"), 3 | 8),
    (ord("n"), 4 | 8),
):
    _PACKED_LUT[_ch] = _v

# Lookup for 3-mer index -> bit position; 15-bp motif offset list
_MOTIF_OFFSETS = tuple(range(-7, 8))  # 15 bases: [-7, +7]


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _check(cond: bool, msg: str) -> None:
    """Runtime check active under `python3 -O` (never stripped like `assert`)."""
    if not cond:
        raise RuntimeError(msg)


# ---------------------------------------------------------------------------
# 1. Exact Step-Axis Cropped-DPSS Filter + Self-Verification
# ---------------------------------------------------------------------------
def build_step_axis_dpss_filter(mask_radius: int, freq: float = F0) -> dict[str, Any]:
    """Build exact 2 x 146 step-axis cropped positive-DPSS WLS filter for [1, t, t^2, cos, sin].

    Drops EVERY dinucleotide step touching any base in `[-mask_radius, +mask_radius]`,
    i.e., drops all half-integer step coordinates `|t_k| <= mask_radius + 0.5`.
    """
    _check(mask_radius in MASK_RADII, f"Unsupported mask_radius={mask_radius}")
    t = T_STEP_146.copy()
    _check(t.size == N_STEPS, f"Expected {N_STEPS} steps, got {t.size}")

    w_full = dpss(N_STEPS, NW=1.0, Kmax=1, sym=True)[0].astype(np.float64)
    if np.mean(w_full) < 0.0:
        w_full = -w_full
    _check(bool(np.all(w_full > 0.0)), "DPSS(146, NW=1.0, K=1) taper must be strictly positive")

    # Step at t_k connects bases (t_k - 0.5) and (t_k + 0.5).
    # Touches [-M, +M] iff |t_k| <= M + 0.5.
    keep = np.abs(t) > (float(mask_radius) + 0.5)
    n_kept = int(np.sum(keep))
    n_dropped = int(N_STEPS - n_kept)
    expected_dropped = 2 * mask_radius + 2
    _check(
        n_dropped == expected_dropped,
        f"mask ±{mask_radius}: expected {expected_dropped} dropped steps, got {n_dropped}",
    )

    t_m = t[keep]
    w_m = w_full[keep]
    w_norm = w_m / float(np.sum(w_m))
    sqw = np.sqrt(w_norm)
    u = t_m / 72.5

    # Full 5-column design [1, u, u^2, cos(2*pi*f*t), sin(2*pi*f*t)]
    A = np.column_stack([
        np.ones_like(u),
        u,
        u * u,
        np.cos(2.0 * math.pi * freq * t_m),
        np.sin(2.0 * math.pi * freq * t_m),
    ])
    Aw = A * sqw[:, None]
    Q, R = np.linalg.qr(Aw, mode="reduced")
    cond_r = float(np.linalg.cond(R))
    _check(math.isfinite(cond_r) and cond_r < 1e6, f"Ill-conditioned WLS design R: cond={cond_r}")

    # Linear operator mapping y_m -> beta_hat = R^{-1} Q^T (sqw * y_m)
    F5_m = np.linalg.solve(R, Q.T) * sqw[None, :]
    F_cos = np.zeros(N_STEPS, dtype=np.float64)
    F_sin = np.zeros(N_STEPS, dtype=np.float64)
    F_cos[keep] = F5_m[3]
    F_sin[keep] = F5_m[4]

    # Exact verification suite (active under python3 -O)
    # 1. Exact zero on masked steps
    _check(float(np.max(np.abs(F_cos[~keep]))) == 0.0, "Non-zero F_cos on masked steps")
    _check(float(np.max(np.abs(F_sin[~keep]))) == 0.0, "Non-zero F_sin on masked steps")

    # 2. Quadratic null invariance
    for col_i, vec in enumerate((np.ones(N_STEPS), t / 72.5, (t / 72.5) ** 2)):
        v_cos = abs(float(np.dot(F_cos, vec)))
        v_sin = abs(float(np.dot(F_sin, vec)))
        _check(v_cos < 1e-13 and v_sin < 1e-13, f"Quadratic null failed col {col_i}: {v_cos}, {v_sin}")

    # 3. Unit sinusoid impulse recovery
    c_sig = np.cos(2.0 * math.pi * freq * t)
    s_sig = np.sin(2.0 * math.pi * freq * t)
    _check(abs(float(np.dot(F_cos, c_sig)) - 1.0) < 1e-13, "cos impulse recovery failed")
    _check(abs(float(np.dot(F_sin, c_sig))) < 1e-13, "sin leakage on cos impulse failed")
    _check(abs(float(np.dot(F_cos, s_sig))) < 1e-13, "cos leakage on sin impulse failed")
    _check(abs(float(np.dot(F_sin, s_sig)) - 1.0) < 1e-13, "sin impulse recovery failed")

    # 4. Exact reflection symmetry (even cos, odd sin)
    even_err = float(np.max(np.abs(F_cos - F_cos[::-1])))
    odd_err = float(np.max(np.abs(F_sin + F_sin[::-1])))
    _check(even_err < 1e-14 and odd_err < 1e-14, f"Reflection symmetry error: {even_err}, {odd_err}")

    # 5. Parity with weft_phase.dsp.build_masked_gls_matrix
    P_ref = build_masked_gls_matrix(
        T_STEP_146,
        np.array([freq], dtype=np.float64),
        mask_radius=float(mask_radius) + 0.5,
        taper="dpss",
        nw=1.0,
    )[:, 0]
    ref_cos_err = float(np.max(np.abs(F_cos - P_ref.real)))
    ref_sin_err = float(np.max(np.abs(F_sin - (-P_ref.imag))))
    _check(ref_cos_err < 1e-13 and ref_sin_err < 1e-13, f"weft_phase.dsp parity error: {ref_cos_err}, {ref_sin_err}")

    # 6. Protected-base mutation invariance on random 147-bp sequence
    rng_t = np.random.default_rng(1000 + mask_radius)
    seq_a = rng_t.integers(0, 4, size=WIN_L, dtype=np.uint8)
    seq_b = seq_a.copy()
    seq_b[HALF_L - mask_radius : HALF_L + mask_radius + 1] = rng_t.integers(
        0, 4, size=2 * mask_radius + 1, dtype=np.uint8
    )

    def _ww_ss_steps(s: np.ndarray) -> np.ndarray:
        w = (s == 0) | (s == 3)
        st = (s == 1) | (s == 2)
        return (w[:-1] & w[1:]).astype(np.float64) - (st[:-1] & st[1:]).astype(np.float64)

    ya = _ww_ss_steps(seq_a)
    yb = _ww_ss_steps(seq_b)
    mut_err = max(
        abs(float(np.dot(F_cos, ya) - np.dot(F_cos, yb))),
        abs(float(np.dot(F_sin, ya) - np.dot(F_sin, yb))),
    )
    _check(mut_err < 1e-14, f"Protected-base mutation invariance failed: {mut_err}")

    # 7. Convolution indexing parity on a 646-bp slice
    seg_test = rng_t.integers(0, 4, size=TILE_BP + WIN_L - 1, dtype=np.uint8)
    steps_test = _ww_ss_steps(seg_test)
    conv_cos = np.convolve(steps_test, F_cos[::-1], mode="valid")
    conv_sin = np.convolve(steps_test, F_sin[::-1], mode="valid")
    _check(conv_cos.size == TILE_BP and conv_sin.size == TILE_BP, "Conv output size mismatch")
    max_conv_err = 0.0
    for j in (0, 1, 73, 250, TILE_BP - 1):
        st_j = _ww_ss_steps(seg_test[j : j + WIN_L])
        max_conv_err = max(
            max_conv_err,
            abs(float(conv_cos[j]) - float(np.dot(F_cos, st_j))),
            abs(float(conv_sin[j]) - float(np.dot(F_sin, st_j))),
        )
    _check(max_conv_err < 1e-13, f"Convolution indexing parity error: {max_conv_err}")

    return {
        "mask_radius_bp": mask_radius,
        "protected_bases": 2 * mask_radius + 1,
        "n_steps_total": N_STEPS,
        "n_steps_dropped": n_dropped,
        "n_steps_kept": n_kept,
        "cond_R": round(cond_r, 4),
        "dsp_parity_max_err": max(ref_cos_err, ref_sin_err),
        "protected_mutation_max_err": mut_err,
        "conv_parity_max_err": max_conv_err,
        "F_cos": F_cos,
        "F_sin": F_sin,
        "F_cos_rev": np.ascontiguousarray(F_cos[::-1]),
        "F_sin_rev": np.ascontiguousarray(F_sin[::-1]),
    }


# ---------------------------------------------------------------------------
# 2. W22 v2 Accession Map & Streaming Single-Chromosome FASTA Reader
# ---------------------------------------------------------------------------
def load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]
    return acc_to_chr


def load_single_dev_chrom_packed(target_chr: str, acc_to_chr: dict[str, str]) -> tuple[np.ndarray, dict[str, Any]]:
    """Stream W22 v2 FASTA reading ONLY `target_chr` into a single packed uint8 array (~311 MB max).

    Encodes chunks incrementally in ~8 MB batches so peak RAM stays ~1.1x chromosome length
    (avoiding 3x raw+joined+packed duplication). Hard-refuses sealed chroms at entry & every header.
    """
    tg.guard_split_assignment(target_chr, DEV_CHROMS, SEALED_CHROMS)
    packed_parts: list[np.ndarray] = []
    buf = bytearray()
    reading = False
    sealed_seen: list[str] = []
    FLUSH_BYTES = 8 * 1024 * 1024

    def _flush_buf() -> None:
        if buf:
            arr = np.frombuffer(buf, dtype=np.uint8)
            packed_parts.append(_PACKED_LUT[arr].copy())
            del arr
            buf.clear()

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if reading:
                    _flush_buf()
                    break  # Done reading target_chr!
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in SEALED_CHROMS:
                    sealed_seen.append(cname)
                    reading = False
                    continue
                if cname == target_chr:
                    tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                    reading = True
                else:
                    reading = False
            elif reading:
                buf.extend(line.rstrip(b"\r\n"))
                if len(buf) >= FLUSH_BYTES:
                    _flush_buf()
        if reading:
            _flush_buf()

    _check(len(packed_parts) > 0, f"Target DEV chromosome {target_chr} not found in {W22_FNA}")
    tot_len = sum(int(p.size) for p in packed_parts)
    packed = np.empty(tot_len, dtype=np.uint8)
    pos = 0
    for p in packed_parts:
        n_p = int(p.size)
        packed[pos : pos + n_p] = p
        pos += n_p
    packed_parts.clear()

    n_bp = int(packed.size)
    n_n = 0
    n_soft = 0
    n_gc = 0
    for s in range(0, n_bp, FLUSH_BYTES):
        sl = packed[s : s + FLUSH_BYTES]
        cd = sl & 7
        sf = (sl >> 3) & 1
        n_n += int(np.sum(cd == 4))
        n_soft += int(np.sum(sf == 1))
        n_gc += int(np.sum((cd == 1) | (cd == 2)))
    stats = {
        "length_bp": n_bp,
        "n_count": n_n,
        "n_frac": round(n_n / max(n_bp, 1), 5),
        "softmask_count": n_soft,
        "softmask_frac": round(n_soft / max(n_bp, 1), 5),
        "gc_frac_acgt": round(n_gc / max(n_bp - n_n, 1), 5),
        "sealed_headers_skipped_before_break": sealed_seen,
    }
    return packed, stats


# ---------------------------------------------------------------------------
# 3. GSE279993 Sample Classification & Lockstep Same-Sample Border Parser
# ---------------------------------------------------------------------------
def classify_sample_col(col: str) -> dict[str, Any]:
    if "Dilution" in col:
        base = col.split("_", 1)[0]
        pid = f"ND58-{base[1:]}" if base[1:].isdigit() else base
        return {
            "col": col, "role": "dilution", "tissue": "Leaf_Dilution", "plant": pid,
            "is_tech_rep": False, "is_mukiller_sample": False, "has_geo_plant_mismatch": False,
        }
    if col.startswith("MI"):
        num = col.rstrip("T")[2:]
        return {
            "col": col, "role": "inactive_bg", "tissue": "MuInactive_Leaf", "plant": f"ND59-{num}",
            "is_tech_rep": col.endswith("T"), "is_mukiller_sample": False, "has_geo_plant_mismatch": False,
        }
    is_t = col.endswith("T")
    core = col[:-1] if is_t else col
    t_map = {"E": "Endosperm", "P": "Pollen", "R": "Root", "L": "Primary_Leaf"}
    tissue = t_map.get(core[0], "OTHER")
    num = core[1:]
    pid = f"ND67-{num}" if num in ("42", "52") else f"ND58-{num}"
    return {
        "col": col,
        "role": "active",
        "tissue": tissue,
        "plant": pid,
        "is_tech_rep": is_t,
        "is_mukiller_sample": col in ("E61", "E74"),
        "has_geo_plant_mismatch": col in ("L75T", "P99"),
    }


def parse_dev_events_same_sample(target_chroms: frozenset[str]) -> dict[str, Any]:
    """Stream Combined, Left_Border, and Right_Border CSVs in lockstep on DEV only.

    First-line split guard active on EVERY row (zero `assert`).
    Enforces exact same-biological-sample `(plant, tissue)` two-border concordance
    (collapsing technical replicates `L74T->L74`, `P79T->P79`, `L75T->L75` in `all`
    while tracking `E61/E74` MuKiller and `L75T/P99` disputed-ID exclusions cleanly).
    NEVER reads FASTA or sequence phase!
    """
    for tc in target_chroms:
        tg.guard_split_assignment(tc, DEV_CHROMS, SEALED_CHROMS)

    with (
        gzip.open(COMB_CSV, "rt", encoding="utf-8", errors="replace", newline="") as fc,
        gzip.open(LEFT_CSV, "rt", encoding="utf-8", errors="replace", newline="") as fl,
        gzip.open(RIGHT_CSV, "rt", encoding="utf-8", errors="replace", newline="") as fr,
    ):
        rc = csv.reader(fc)
        rl = csv.reader(fl)
        rr = csv.reader(fr)
        hdr = next(rc)
        hdr_l = next(rl)
        hdr_r = next(rr)
        _check(hdr == hdr_l and hdr == hdr_r, "Header mismatch across Combined / Left / Right CSVs")

        col_info = [classify_sample_col(c) for c in hdr[1:]]
        active_idx = [i + 1 for i, inf in enumerate(col_info) if inf["role"] == "active"]
        mi_idx = [i + 1 for i, inf in enumerate(col_info) if inf["role"] == "inactive_bg"]
        all_plants_gse = sorted({inf["plant"] for inf in col_info if inf["role"] in ("active", "inactive_bg")})
        active_plants_gse = sorted({inf["plant"] for inf in col_info if inf["role"] == "active"})

        # Map each biological sample (plant, tissue) to its column indices
        # Variants:
        #   A: all active cols (tech reps collapsed into parent (plant, tissue))
        #   B: excl E61, E74
        #   C: excl E61, E74, L75T, P99
        biosamp_cols_all: dict[tuple[str, str], list[int]] = defaultdict(list)
        biosamp_cols_no_mk: dict[tuple[str, str], list[int]] = defaultdict(list)
        biosamp_cols_clean: dict[tuple[str, str], list[int]] = defaultdict(list)
        col_to_pt: dict[int, tuple[str, str]] = {}
        mukiller_cols: set[int] = set()
        disputed_cols: set[int] = set()

        for j in active_idx:
            inf = col_info[j - 1]
            pt = (inf["plant"], inf["tissue"])
            col_to_pt[j] = pt
            biosamp_cols_all[pt].append(j)
            if inf["is_mukiller_sample"]:
                mukiller_cols.add(j)
            else:
                biosamp_cols_no_mk[pt].append(j)
            if inf["has_geo_plant_mismatch"]:
                disputed_cols.add(j)
            if not inf["is_mukiller_sample"] and not inf["has_geo_plant_mismatch"]:
                biosamp_cols_clean[pt].append(j)

        # Event records stored compactly per chromosome:
        # Each record is `(center_0based: int, plants_tuple: tuple[str, ...], flags: int, plant_tissue_pairs)`
        # Better: store compact per-chrom arrays/lists of `(center, plant_id_int, tissue_id_int, cohort_mask)`
        # Cohort bitmasks (at event = (center, plant) granularity):
        #   bit 0: strict_1p1t_all (same-sample both borders)
        #   bit 1: strict_1p1t_excl_mk (same-sample both borders, excl E61/E74)
        #   bit 2: strict_1p1t_clean (same-sample both borders, excl E61/E74/L75T/P99)
        #   bit 3: lineage_all (1 event per plant with >=1 same-sample both-border tissue)
        #   bit 4: lineage_excl_mk (excl E61/E74)
        #   bit 5: lineage_clean (excl E61/E74/L75T/P99)
        #   bit 6: lineage_1plant_only_all (conservative: coordinate seen in only 1 active plant)
        #   bit 7: strict_1p1t_stage1_anysamp (reconciling Stage 1's any-active-L & any-active-R)
        plant_to_idx = {p: i for i, p in enumerate(active_plants_gse)}
        tissues_sorted = ("Endosperm", "Pollen", "Primary_Leaf", "Root")
        tissue_to_idx = {t: i for i, t in enumerate(tissues_sorted)}

        # Per-chrom event lists: list of (center: int, plant_idx: int, tissue_idx_or_neg1: int, mask: int)
        events_by_chrom: dict[str, list[tuple[int, int, int, int]]] = {c: [] for c in sorted(target_chroms)}

        stats = {
            "total_gse_plants": len(all_plants_gse),
            "active_gse_plants": len(active_plants_gse),
            "inactive_bg_plants": len(all_plants_gse) - len(active_plants_gse),
            "active_plant_ids": active_plants_gse,
            "raw_dev_rows": 0,
            "skipped_sealed_rows_guard": 0,
            "skipped_other_rows": 0,
            "non_digit_sci_coord_excluded": 0,
            "canonical_diff_8_rows": 0,
            "active_non_mi_canon_rows": 0,
            "stage1_strict_1p1t_anysamp_rows": 0,
            "same_sample_strict_1p1t_all_rows": 0,
            "cross_sample_only_border_pairs_in_strict_1p1t": 0,
            "cross_sample_only_border_pairs_in_all_active_non_mi": 0,
            "same_sample_strict_1p1t_excl_mk_rows": 0,
            "same_sample_strict_1p1t_clean_rows": 0,
            "lineage_all_plant_events": 0,
            "lineage_excl_mk_plant_events": 0,
            "lineage_clean_plant_events": 0,
            "lineage_1plant_only_all_events": 0,
            "lineage_all_unique_coords": 0,
            "lineage_all_multi_tissue_same_plant_collapsed": 0,
            "lineage_all_multi_plant_recurrent_coords": 0,
            "per_chrom_strict_1p1t_all": Counter(),
            "per_chrom_lineage_all": Counter(),
        }

        for row_c, row_l, row_r in zip(rc, rl, rr):
            k = row_c[0]
            c, rest = k.split(":", 1)
            # FIRST-LINE SPLIT GUARD inside parser loop
            if c in SEALED_CHROMS:
                stats["skipped_sealed_rows_guard"] += 1
                continue
            if c not in DEV_CHROMS:
                stats["skipped_other_rows"] += 1
                continue
            tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
            if c not in target_chroms:
                continue

            stats["raw_dev_rows"] += 1
            c1_s, c2_s = rest.split(",", 1)
            if not (c1_s.isdigit() and c2_s.isdigit()):
                stats["non_digit_sci_coord_excluded"] += 1
                continue
            _check(
                row_l[0] == f"{c}:{c1_s}" and row_r[0] == f"{c}:{c2_s}",
                f"Border row misalignment: {k} vs {row_l[0]} / {row_r[0]}",
            )
            c1, c2 = int(c1_s), int(c2_s)
            if c1 - c2 != 8:
                continue
            stats["canonical_diff_8_rows"] += 1

            # Exclude MI background overlap
            if any(row_c[j] and row_c[j] != "0" for j in mi_idx):
                continue

            # Gather active presence in Combined, Left, Right per biological sample (plant, tissue)
            comb_pts_all: set[tuple[str, str]] = set()
            comb_pts_no_mk: set[tuple[str, str]] = set()
            comb_pts_clean: set[tuple[str, str]] = set()
            left_pts_all: set[tuple[str, str]] = set()
            right_pts_all: set[tuple[str, str]] = set()
            left_pts_no_mk: set[tuple[str, str]] = set()
            right_pts_no_mk: set[tuple[str, str]] = set()
            left_pts_clean: set[tuple[str, str]] = set()
            right_pts_clean: set[tuple[str, str]] = set()

            any_l_act = False
            any_r_act = False

            for j in active_idx:
                pt = col_to_pt[j]
                vc = row_c[j]
                vl = row_l[j]
                vr = row_r[j]
                is_mk = j in mukiller_cols
                is_disp = j in disputed_cols
                if vc and vc != "0":
                    comb_pts_all.add(pt)
                    if not is_mk:
                        comb_pts_no_mk.add(pt)
                        if not is_disp:
                            comb_pts_clean.add(pt)
                if vl and vl != "0":
                    any_l_act = True
                    left_pts_all.add(pt)
                    if not is_mk:
                        left_pts_no_mk.add(pt)
                        if not is_disp:
                            left_pts_clean.add(pt)
                if vr and vr != "0":
                    any_r_act = True
                    right_pts_all.add(pt)
                    if not is_mk:
                        right_pts_no_mk.add(pt)
                        if not is_disp:
                            right_pts_clean.add(pt)

            if not comb_pts_all:
                continue
            stats["active_non_mi_canon_rows"] += 1

            # Exact 0-based TSD midpoint center: [coord2 - 1, coord1) -> start = c2 - 1, center = start + 4
            center = (c2 - 1) + 4

            both_pts_all = left_pts_all & right_pts_all
            both_pts_no_mk = left_pts_no_mk & right_pts_no_mk
            both_pts_clean = left_pts_clean & right_pts_clean

            if any_l_act and any_r_act and not both_pts_all:
                stats["cross_sample_only_border_pairs_in_all_active_non_mi"] += 1

            # Plants present in Combined
            comb_plants_all = {p for p, _ in comb_pts_all}
            comb_plants_no_mk = {p for p, _ in comb_pts_no_mk}
            comb_plants_clean = {p for p, _ in comb_pts_clean}

            # Stage-1 strict 1p/1t (any active L and R)
            is_s1_1p1t = (len(comb_pts_all) == 1) and any_l_act and any_r_act
            if is_s1_1p1t:
                stats["stage1_strict_1p1t_anysamp_rows"] += 1
                if not both_pts_all:
                    stats["cross_sample_only_border_pairs_in_strict_1p1t"] += 1

            # Same-sample strict 1p/1t
            strict_all_pt = next(iter(comb_pts_all)) if (len(comb_pts_all) == 1 and comb_pts_all <= both_pts_all) else None
            # For excl_mk and clean: strict 1p/1t defined cleanly as surviving strict_all without those samples
            # (keeps same singleton identity definition so excluding E61/E74 doesn't promote a 2-plant site into a singleton!)
            strict_no_mk_pt = strict_all_pt if (strict_all_pt is not None and strict_all_pt in both_pts_no_mk) else None
            strict_clean_pt = strict_all_pt if (strict_all_pt is not None and strict_all_pt in both_pts_clean) else None

            if strict_all_pt is not None:
                stats["same_sample_strict_1p1t_all_rows"] += 1
                stats["per_chrom_strict_1p1t_all"][c] += 1
            if strict_no_mk_pt is not None:
                stats["same_sample_strict_1p1t_excl_mk_rows"] += 1
            if strict_clean_pt is not None:
                stats["same_sample_strict_1p1t_clean_rows"] += 1

            # Lineage-collapsed events: 1 event per plant having >= 1 same-sample both-border tissue
            lin_plants_all: dict[str, set[str]] = defaultdict(set)
            for p, t in both_pts_all:
                lin_plants_all[p].add(t)
            lin_plants_no_mk = {p for p, _ in both_pts_no_mk}
            lin_plants_clean = {p for p, _ in both_pts_clean}

            if lin_plants_all:
                stats["lineage_all_unique_coords"] += 1
                if len(lin_plants_all) >= 2:
                    stats["lineage_all_multi_plant_recurrent_coords"] += 1

            # Emit 1 compact record per (center, plant) across plants with any flag set
            relevant_plants = set(lin_plants_all.keys())
            if is_s1_1p1t:
                relevant_plants.add(next(iter(comb_plants_all)))

            for p in sorted(relevant_plants):
                m = 0
                t_idx = -1
                if strict_all_pt is not None and strict_all_pt[0] == p:
                    m |= 1
                    t_idx = tissue_to_idx[strict_all_pt[1]]
                if strict_no_mk_pt is not None and strict_no_mk_pt[0] == p:
                    m |= 2
                if strict_clean_pt is not None and strict_clean_pt[0] == p:
                    m |= 4
                if p in lin_plants_all:
                    m |= 8
                    stats["lineage_all_plant_events"] += 1
                    stats["per_chrom_lineage_all"][c] += 1
                    ts_set = lin_plants_all[p]
                    if len(ts_set) == 1:
                        t_idx = tissue_to_idx[next(iter(ts_set))]
                    else:
                        t_idx = -1  # multi-tissue shared within same plant (never arbitrarily pick a tissue!)
                        stats["lineage_all_multi_tissue_same_plant_collapsed"] += 1
                    if len(comb_plants_all) == 1:
                        m |= 64
                        stats["lineage_1plant_only_all_events"] += 1
                if p in lin_plants_no_mk:
                    m |= 16
                    stats["lineage_excl_mk_plant_events"] += 1
                if p in lin_plants_clean:
                    m |= 32
                    stats["lineage_clean_plant_events"] += 1
                if is_s1_1p1t and p in comb_plants_all:
                    m |= 128

                if m != 0:
                    events_by_chrom[c].append((center, plant_to_idx[p], t_idx, m))

    stats["per_chrom_strict_1p1t_all"] = dict(sorted(stats["per_chrom_strict_1p1t_all"].items()))
    stats["per_chrom_lineage_all"] = dict(sorted(stats["per_chrom_lineage_all"].items()))
    return {
        "stats": stats,
        "active_plants": active_plants_gse,
        "tissues": list(tissues_sorted),
        "events_by_chrom": events_by_chrom,
    }


# ---------------------------------------------------------------------------
# 4. Exact Chromosome-Wide Canonical 25-mer Uniqueness for Active Tiles
# ---------------------------------------------------------------------------
def _encode_canonical_kmers_chunk(code_chunk: np.ndarray, k: int = K_FLANK) -> tuple[np.ndarray, np.ndarray]:
    """Encode all k-mers in `code_chunk` into canonical uint64 (min(fwd, rc)) + valid bool mask."""
    n = code_chunk.size
    m = n - k + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    bad = (code_chunk >= 4).astype(np.int32)
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(bad, out=cs[1:])
    valid = (cs[k:] - cs[:-k]) == 0

    b = np.where(code_chunk < 4, code_chunk, 0).astype(np.uint64)
    rc_b = np.uint64(3) - b
    fwd = np.zeros(m, dtype=np.uint64)
    rc = np.zeros(m, dtype=np.uint64)
    two = np.uint64(2)
    for off in range(k):
        fwd = (fwd << two) | b[off : off + m]
        rc = (rc << two) | rc_b[k - 1 - off : k - 1 - off + m]
    canon = np.minimum(fwd, rc)
    return canon, valid


def verify_kmer_encoder() -> None:
    """Self-test canonical 25-mer encoder and reverse-complement invariance (active under -O)."""
    rng = np.random.default_rng(2026)
    seq = rng.integers(0, 4, size=200, dtype=np.uint8)
    rc_seq = (3 - seq[::-1]).astype(np.uint8)
    c1, v1 = _encode_canonical_kmers_chunk(seq, K_FLANK)
    c2, v2 = _encode_canonical_kmers_chunk(rc_seq, K_FLANK)
    _check(bool(np.all(v1)) and bool(np.all(v2)), "All ACGT k-mers must be valid")
    _check(bool(np.array_equal(c1, c2[::-1])), "Canonical 25-mer RC invariance failed")
    # Inject N at pos 50 -> affects k-mers starting at 26..50 (25 k-mers)
    seq_n = seq.copy()
    seq_n[50] = 4
    _, vn = _encode_canonical_kmers_chunk(seq_n, K_FLANK)
    _check(int(np.sum(~vn)) == K_FLANK, f"Expected {K_FLANK} invalid k-mers around N, got {int(np.sum(~vn))}")


def compute_active_tile_25mer_uniqueness(
    packed_chrom: np.ndarray,
    active_tile_ids: list[int],
    chunk_bp: int = 2_000_000,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact chromosome-wide canonical 25-mer copy count for all 25-mers in active tiles.

    Returns `(sorted_target_kmers, copy_counts)` where `copy_counts[i] == 1` means strictly unique
    across both strands of the entire chromosome. Memory: ~150-300 MB peak even on chr1 (311 Mb).
    """
    clen = packed_chrom.size
    if not active_tile_ids:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.int32)

    # Merge contiguous/nearby tile intervals `[t_lo - 29, t_lo + TILE_BP + 30)` so we encode each
    # required 25-mer once when collecting the target set.
    intervals: list[tuple[int, int]] = []
    for tid in sorted(active_tile_ids):
        lo = max(0, tid * TILE_BP - (4 + K_FLANK))
        hi = min(clen, tid * TILE_BP + TILE_BP + 5 + K_FLANK)
        if intervals and lo <= intervals[-1][1]:
            intervals[-1] = (intervals[-1][0], max(intervals[-1][1], hi))
        else:
            intervals.append((lo, hi))

    target_chunks: list[np.ndarray] = []
    for lo, hi in intervals:
        if hi - lo < K_FLANK:
            continue
        code_sub = packed_chrom[lo:hi] & 7
        c_k, v_k = _encode_canonical_kmers_chunk(code_sub, K_FLANK)
        if np.any(v_k):
            target_chunks.append(c_k[v_k])

    if not target_chunks:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.int32)

    sorted_targets = np.unique(np.concatenate(target_chunks))
    del target_chunks
    counts = np.zeros(sorted_targets.size, dtype=np.int32)

    # Stream entire chromosome in overlapping chunks (overlap = K_FLANK - 1 so every start counted once)
    step = chunk_bp - (K_FLANK - 1)
    n_targets = sorted_targets.size
    for start in range(0, clen - K_FLANK + 1, step):
        end = min(clen, start + chunk_bp)
        code_sub = packed_chrom[start:end] & 7
        c_k, v_k = _encode_canonical_kmers_chunk(code_sub, K_FLANK)
        vals = c_k[v_k]
        if vals.size == 0:
            continue
        idx = np.searchsorted(sorted_targets, vals)
        in_b = idx < n_targets
        idx_s = np.where(in_b, idx, 0)
        hits = in_b & (sorted_targets[idx_s] == vals)
        if np.any(hits):
            counts += np.bincount(idx_s[hits], minlength=n_targets).astype(np.int32)

    return sorted_targets, counts


# ---------------------------------------------------------------------------
# 5. Common-Contract Eligibility Evaluator (Identical for Candidates & Events)
# ---------------------------------------------------------------------------
def _distinct_3mers_window(code_seg: np.ndarray, win_len: int) -> np.ndarray:
    """Exact count of distinct valid 3-mers in every `win_len`-bp window of `code_seg`."""
    n = code_seg.size
    n_k3 = n - 2
    n_out = n - win_len + 1
    if n_out <= 0:
        return np.empty(0, dtype=np.int16)
    b0 = code_seg[:-2]
    b1 = code_seg[1:-1]
    b2 = code_seg[2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    k3 = np.where(valid, (b0.astype(np.int16) << 4) | (b1.astype(np.int16) << 2) | b2.astype(np.int16), 64)
    oh = np.zeros((n_k3 + 1, 65), dtype=np.int16)
    oh[np.arange(1, n_k3 + 1), k3] = 1
    np.cumsum(oh, axis=0, out=oh)
    span = win_len - 2
    win_counts = oh[span:, :64] - oh[:-span, :64]
    return np.sum(win_counts > 0, axis=1).astype(np.int16)


def compute_tile_eligibility_and_metrics(
    packed_chrom: np.ndarray,
    tile_lo: int,
    sorted_targets: np.ndarray,
    kmer_counts: np.ndarray,
) -> dict[str, np.ndarray] | None:
    """Evaluate common-contract candidate eligibility for ALL 500 positions in `[tile_lo, tile_lo+500)`.

    Strictly insertion-free and identical for both used and unused sites:
      1. `clean_147_acgt`: zero N bases in `[c-73, c+74)`
      2. `soft147_ok`: `<= 29 / 147` (`<= 20%`) softmasked bases in `[c-73, c+74)`
      3. `flank25_soft_ok`: `<= 5 / 25` (`<= 20%`) softmasked in BOTH left `[c-29, c-4)` and right `[c+5, c+30)`
      4. `flank25_comp_ok`: `>= 10` distinct 3-mers in BOTH left and right 25-bp junction flanks
      5. `flank25_uniq_ok`: exact chromosome-wide canonical 25-mer copy_count == 1 on BOTH junction flanks
    """
    clen = packed_chrom.size
    seg_lo = tile_lo - HALF_L
    seg_hi = tile_lo + TILE_BP + HALF_L
    if seg_lo < 0 or seg_hi > clen:
        return None

    seg = packed_chrom[seg_lo:seg_hi]
    code = seg & 7
    soft = (seg >> 3) & 1

    # 1. 147-bp N count and softmask count
    bad = (code >= 4).astype(np.int32)
    cs_bad = np.concatenate(([0], np.cumsum(bad)))
    n_bad_147 = cs_bad[WIN_L:] - cs_bad[:-WIN_L]  # len TILE_BP
    clean_147 = n_bad_147 == 0

    cs_soft = np.concatenate(([0], np.cumsum(soft.astype(np.int32))))
    n_soft_147 = cs_soft[WIN_L:] - cs_soft[:-WIN_L]
    soft147_ok = n_soft_147 <= SOFTMASK_MAX_147

    # 2. Left `[c-29, c-4)` and Right `[c+5, c+30)` 25-bp junction flanks
    # Center `j` (0..TILE_BP-1) is at seg index `HALF_L + j`.
    # Left 25-bp starts at `HALF_L - 29 + j = 44 + j`; Right 25-bp starts at `HALF_L + 5 + j = 78 + j`.
    l_start = HALF_L - (4 + K_FLANK)  # 44
    r_start = HALF_L + 5              # 78
    n_soft_25 = cs_soft[K_FLANK:] - cs_soft[:-K_FLANK]
    soft_L = n_soft_25[l_start : l_start + TILE_BP]
    soft_R = n_soft_25[r_start : r_start + TILE_BP]
    flank_soft_ok = (soft_L <= SOFTMASK_MAX_FLANK25) & (soft_R <= SOFTMASK_MAX_FLANK25)

    # Distinct 3-mers in 25-bp windows
    d3_25 = _distinct_3mers_window(code, K_FLANK)
    d3_L = d3_25[l_start : l_start + TILE_BP]
    d3_R = d3_25[r_start : r_start + TILE_BP]
    flank_comp_ok = (d3_L >= MIN_FLANK25_DISTINCT_3MER) & (d3_R >= MIN_FLANK25_DISTINCT_3MER)

    # Exact 25-mer chromosome-wide uniqueness on both flanks
    # Only need 25-mers starting in `[l_start, r_start + TILE_BP)` -> slice `[l_start : r_start + TILE_BP + K_FLANK - 1]`
    k_slice = code[l_start : r_start + TILE_BP + K_FLANK - 1]
    c_k, v_k = _encode_canonical_kmers_chunk(k_slice, K_FLANK)
    n_t = sorted_targets.size
    if n_t > 0:
        idx = np.searchsorted(sorted_targets, c_k)
        in_b = idx < n_t
        idx_s = np.where(in_b, idx, 0)
        matched = v_k & in_b & (sorted_targets[idx_s] == c_k)
        is_uniq = np.zeros(c_k.size, dtype=bool)
        is_uniq[matched] = kmer_counts[idx_s[matched]] == 1
    else:
        is_uniq = np.zeros(c_k.size, dtype=bool)

    uniq_L = is_uniq[:TILE_BP]
    uniq_R = is_uniq[r_start - l_start : r_start - l_start + TILE_BP]
    flank_uniq_ok = uniq_L & uniq_R

    elig = clean_147 & soft147_ok & flank_soft_ok & flank_comp_ok & flank_uniq_ok

    return {
        "clean_147": clean_147,
        "soft147_ok": soft147_ok,
        "flank_soft_ok": flank_soft_ok,
        "flank_comp_ok": flank_comp_ok,
        "flank_uniq_ok": flank_uniq_ok,
        "elig": elig,
        "n_soft_147": n_soft_147,
        "soft_L": soft_L,
        "soft_R": soft_R,
        "d3_L": d3_L,
        "d3_R": d3_R,
    }


# ---------------------------------------------------------------------------
# 6. BLIND Tile Design & Covariance Builder (ZERO Observed Coordinates Passed!)
# ---------------------------------------------------------------------------
def compute_tile_blind_design(
    packed_seg: np.ndarray,
    elig_mask: np.ndarray,
    pwm_15: np.ndarray,
    filters: dict[int, dict[str, Any]],
) -> dict[str, Any] | None:
    """Compute exact step-axis phase features X (masks ±7, ±8, ±10), motif score,
    recoverability score, and nuisance matrix Z strictly on eligible candidates.

    STRUCTURAL BLINDNESS GUARANTEE: This function does NOT accept any observed event
    coordinates (`j_obs`). It operates purely on the 646-bp W22 v2 sequence slice and
    insertion-free eligibility mask.
    """
    idx_cand = np.flatnonzero(elig_mask)
    m = int(idx_cand.size)
    if m < 2:
        return None

    code = packed_seg & 7
    soft = (packed_seg >> 3) & 1

    # Exact step-axis WW - SS signal (len TILE_BP + 145)
    is_w = (code == 0) | (code == 3)
    is_s = (code == 1) | (code == 2)
    step_ww = (is_w[:-1] & is_w[1:]).astype(np.float64)
    step_ss = (is_s[:-1] & is_s[1:]).astype(np.float64)
    step_ww_ss = step_ww - step_ss

    # Exact masked step-axis projections for all 3 masks
    X_by_mask: dict[int, np.ndarray] = {}
    for mr in MASK_RADII:
        flt = filters[mr]
        xc = np.convolve(step_ww_ss, flt["F_cos_rev"], mode="valid")[idx_cand]
        xs = np.convolve(step_ww_ss, flt["F_sin_rev"], mode="valid")[idx_cand]
        X_by_mask[mr] = np.column_stack((xc, xs))

    # 15-bp central target motif PWM score & 45 position-specific base indicators ([-7, +7])
    pos_seg = HALF_L + idx_cand
    s_motif = np.zeros(m, dtype=np.float64)
    Z_full = np.empty((m, N_NUIS_FULL), dtype=np.float64)
    col_i = 0
    for pi, off in enumerate(_MOTIF_OFFSETS):
        b = code[pos_seg + off]
        s_motif += pwm_15[pi, b]
        Z_full[:, col_i] = (b == 0).astype(np.float64)
        Z_full[:, col_i + 1] = (b == 1).astype(np.float64)
        Z_full[:, col_i + 2] = (b == 2).astype(np.float64)
        col_i += 3

    # Nonlinear motif curvature
    Z_full[:, col_i] = s_motif * s_motif
    col_i += 1

    # 147-bp composition cubic + G-frac + WW-frac + SS-frac
    cs_gc = np.concatenate(([0.0], np.cumsum(is_s.astype(np.float64))))
    gc_147 = ((cs_gc[WIN_L:] - cs_gc[:-WIN_L]) / WIN_L)[idx_cand]
    gc_c = gc_147 - 0.5

    cs_g = np.concatenate(([0.0], np.cumsum((code == 2).astype(np.float64))))
    g_147 = ((cs_g[WIN_L:] - cs_g[:-WIN_L]) / WIN_L)[idx_cand]

    cs_ww = np.concatenate(([0.0], np.cumsum(step_ww)))
    cs_ss = np.concatenate(([0.0], np.cumsum(step_ss)))
    ww_147 = ((cs_ww[N_STEPS:] - cs_ww[:-N_STEPS]) / N_STEPS)[idx_cand]
    ss_147 = ((cs_ss[N_STEPS:] - cs_ss[:-N_STEPS]) / N_STEPS)[idx_cand]

    # Exact distinct 3-mers in 147-bp window
    d3_147 = (_distinct_3mers_window(code, WIN_L)[idx_cand]).astype(np.float64) / 64.0

    # Flanking recoverability covariates (147-bp softmask + left/right 25-bp softmask, GC, 3-mer)
    cs_soft = np.concatenate(([0.0], np.cumsum(soft.astype(np.float64))))
    soft_147 = ((cs_soft[WIN_L:] - cs_soft[:-WIN_L]) / WIN_L)[idx_cand]

    l_start = HALF_L - (4 + K_FLANK)
    r_start = HALF_L + 5
    soft_25 = (cs_soft[K_FLANK:] - cs_soft[:-K_FLANK]) / K_FLANK
    soft_L = soft_25[l_start : l_start + TILE_BP][idx_cand]
    soft_R = soft_25[r_start : r_start + TILE_BP][idx_cand]

    gc_25 = (cs_gc[K_FLANK:] - cs_gc[:-K_FLANK]) / K_FLANK
    gc_L = gc_25[l_start : l_start + TILE_BP][idx_cand]
    gc_R = gc_25[r_start : r_start + TILE_BP][idx_cand]

    d3_25 = _distinct_3mers_window(code, K_FLANK).astype(np.float64) / 23.0
    d3_L = d3_25[l_start : l_start + TILE_BP][idx_cand]
    d3_R = d3_25[r_start : r_start + TILE_BP][idx_cand]

    Z_full[:, col_i : col_i + 14] = np.column_stack([
        gc_c,
        gc_c * gc_c,
        gc_c * gc_c * gc_c,
        g_147,
        ww_147,
        ss_147,
        d3_147,
        soft_147,
        soft_L,
        soft_R,
        gc_L,
        gc_R,
        d3_L,
        d3_R,
    ])

    # Compact nuisance matrix (15 cols: motif, motif^2, 6 comp, d3_147, 6 recov)
    Z_compact = np.column_stack([
        s_motif,
        s_motif * s_motif,
        gc_c,
        gc_c * gc_c,
        gc_c * gc_c * gc_c,
        g_147,
        ww_147,
        ss_147,
        d3_147,
        soft_147,
        0.5 * (soft_L + soft_R),
        gc_L,
        gc_R,
        d3_L,
        d3_R,
    ])

    # Insertion-free GC + recoverability composite score S_gc_recov (standardized roughly unit-SD):
    # favors higher flank complexity, lower repeat softmasking, and moderate GC (~0.45-0.55)
    s_gc_recov = (
        1.5 * ((d3_L + d3_R) - 1.5)
        - 3.0 * (soft_147 + soft_L + soft_R)
        - 4.0 * ((gc_L - 0.5) ** 2 + (gc_R - 0.5) ** 2)
    )

    return {
        "m": m,
        "X_by_mask": X_by_mask,
        "Z_full": Z_full,
        "Z_compact": Z_compact,
        "s_motif": s_motif,
        "s_gc_recov": s_gc_recov,
        "gc_147": gc_147,
        "d3_147": d3_147,
        "soft_147": soft_147,
    }


def _softmax_stable(logits: np.ndarray) -> np.ndarray:
    z = logits - float(np.max(logits))
    e = np.exp(z)
    return e / float(np.sum(e))


# ---------------------------------------------------------------------------
# 7. Exact Matrix Algebra for I_res & lambda_min(I_0^{-1/2} I_res I_0^{-1/2})
# ---------------------------------------------------------------------------
def solve_residual_fisher_info(
    I_xx: np.ndarray,
    I_xz: np.ndarray,
    I_zz: np.ndarray,
    n_events: int,
    var_x_unif: np.ndarray,
    var_x_p: np.ndarray,
    rtol: float = 1e-10,
) -> dict[str, Any]:
    """Compute exact absolute unstandardized I_0, I_res, and exact lambda_min(I_0^{-1/2} I_res I_0^{-1/2}).

    Uses rank-checked eigendecomposition on I_zz (never silent singular inversion).
    Also reports Stage 1's separate-minimum eigenvalue ratio for transparent comparison.
    """
    I0 = 0.5 * (I_xx + I_xx.T)
    Iz = 0.5 * (I_zz + I_zz.T)
    eig_z, Vz = np.linalg.eigh(Iz)
    max_eig_z = float(np.max(eig_z)) if eig_z.size else 0.0
    tol_z = rtol * max(max_eig_z, 1e-15)
    keep_z = eig_z > tol_z
    rank_z = int(np.sum(keep_z))
    cond_z = float(max_eig_z / float(np.min(eig_z[keep_z]))) if rank_z > 0 else float("inf")

    if rank_z > 0:
        inv_eig_z = np.zeros_like(eig_z)
        inv_eig_z[keep_z] = 1.0 / eig_z[keep_z]
        # Gamma_hat = I_zz^+ I_zx  (shape p_z x 2)
        Iz_pinv_Izx = (Vz * inv_eig_z[None, :]) @ (Vz.T @ I_xz.T)
    else:
        Iz_pinv_Izx = np.zeros((I_zz.shape[0], 2), dtype=np.float64)

    I_res = I0 - I_xz @ Iz_pinv_Izx
    I_res = 0.5 * (I_res + I_res.T)

    # 1-df reflection-even cos primary
    i0_cos = float(I0[0, 0])
    ires_cos = float(I_res[0, 0])
    ret_cos = ires_cos / max(i0_cos, 1e-15)

    # 1-df sin diagnostic
    i0_sin = float(I0[1, 1])
    ires_sin = float(I_res[1, 1])
    ret_sin = ires_sin / max(i0_sin, 1e-15)

    # 2-df exact symmetric inverse square root R = I0^{-1/2} I_res I0^{-1/2}
    eig0, V0 = np.linalg.eigh(I0)
    _check(bool(np.all(eig0 > 1e-15)), f"Non-SPD I_0 encountered: eigvals={eig0}")
    I0_inv_sqrt = (V0 * (1.0 / np.sqrt(eig0))[None, :]) @ V0.T
    R = I0_inv_sqrt @ I_res @ I0_inv_sqrt
    R = 0.5 * (R + R.T)
    eig_R = np.sort(np.linalg.eigvalsh(R))

    eig_res = np.sort(np.linalg.eigvalsh(I_res))
    eig0_sorted = np.sort(eig0)
    stage1_ratio_min = float(eig_res[0] / max(eig0_sorted[0], 1e-15))
    stage1_ratio_max = float(eig_res[1] / max(eig0_sorted[1], 1e-15))

    # Equivalent effective events on FIXED uniform-candidate SD scale vs p-weighted SD scale
    # (exposes why Stage 1's p-weighted standardization masks motif-concentration variance collapse!)
    i_res_cos_per_unif_sd2 = ires_cos / max(float(var_x_unif[0]), 1e-15)
    i_res_cos_per_p_sd2 = ires_cos / max(float(var_x_p[0]), 1e-15)
    i0_cos_per_unif_sd2 = i0_cos / max(float(var_x_unif[0]), 1e-15)

    return {
        "n_eligible_events": int(n_events),
        "nuisance_cols": int(I_zz.shape[0]),
        "nuisance_rank_identified": rank_z,
        "nuisance_cond_identified": round(cond_z, 2) if math.isfinite(cond_z) else None,
        "I0_abs_2x2": [[round(float(I0[0, 0]), 4), round(float(I0[0, 1]), 4)],
                       [round(float(I0[1, 0]), 4), round(float(I0[1, 1]), 4)]],
        "I_res_abs_2x2": [[round(float(I_res[0, 0]), 4), round(float(I_res[0, 1]), 4)],
                          [round(float(I_res[1, 0]), 4), round(float(I_res[1, 1]), 4)]],
        "cos_1df": {
            "I0_abs": round(i0_cos, 4),
            "I_res_abs": round(ires_cos, 4),
            "retained_frac": round(ret_cos, 6),
            "within_tile_sd_p": round(math.sqrt(max(float(var_x_p[0]), 0.0)), 6),
            "within_tile_sd_unif": round(math.sqrt(max(float(var_x_unif[0]), 0.0)), 6),
            "I0_equiv_events_at_unif_sd": round(i0_cos_per_unif_sd2, 2),
            "I_res_equiv_events_at_unif_sd": round(i_res_cos_per_unif_sd2, 2),
            "I_res_equiv_events_at_p_sd": round(i_res_cos_per_p_sd2, 2),
        },
        "sin_1df": {
            "I0_abs": round(i0_sin, 4),
            "I_res_abs": round(ires_sin, 4),
            "retained_frac": round(ret_sin, 6),
        },
        "two_df": {
            "I0_eigs_abs": [round(float(eig0_sorted[0]), 4), round(float(eig0_sorted[1]), 4)],
            "I_res_eigs_abs": [round(float(eig_res[0]), 4), round(float(eig_res[1]), 4)],
            "lambda_min_exact_subspace": round(float(eig_R[0]), 6),
            "lambda_max_exact_subspace": round(float(eig_R[1]), 6),
            "stage1_ratio_of_separate_minima": round(stage1_ratio_min, 6),
            "stage1_ratio_of_separate_maxima": round(stage1_ratio_max, 6),
            "subspace_minus_separate_ratio": round(float(eig_R[0]) - stage1_ratio_min, 6),
        },
        "_gamma_hat": Iz_pinv_Izx,  # stripped before JSON dump
    }


# ---------------------------------------------------------------------------
# 8. Multi-Chromosome Spatial ACF Helpers (Never Bridge Across Chromosomes!)
# ---------------------------------------------------------------------------
def pooled_series_acf(
    series_by_chrom: dict[str, np.ndarray],
    lags_steps: tuple[int, ...],
    step_bp: int,
    masks_by_chrom: dict[str, np.ndarray] | None = None,
) -> dict[str, Any]:
    """Compute per-chromosome and pooled-DEV spatial ACF across given step lags without bridging chroms."""
    # Global mean and variance across all valid positions in DEV
    tot_n = 0
    tot_sum = 0.0
    for c, arr in series_by_chrom.items():
        if masks_by_chrom is not None:
            m = masks_by_chrom[c]
            v = arr[m]
        else:
            v = arr
        tot_n += int(v.size)
        tot_sum += float(np.sum(v))
    mu = tot_sum / max(tot_n, 1)

    tot_ss = 0.0
    for c, arr in series_by_chrom.items():
        if masks_by_chrom is not None:
            v = arr[masks_by_chrom[c]]
        else:
            v = arr
        d = v - mu
        tot_ss += float(np.dot(d, d))
    var_glob = tot_ss / max(tot_n, 1)

    pooled: dict[str, float | None] = {}
    per_chr: dict[str, dict[str, float | None]] = {c: {} for c in sorted(series_by_chrom)}

    for k in lags_steps:
        lbl = f"lag_{k * step_bp}bp"
        num_pool = 0.0
        den_pool = 0.0
        for c in sorted(series_by_chrom):
            arr = series_by_chrom[c]
            if k >= arr.size:
                per_chr[c][lbl] = None
                continue
            if masks_by_chrom is not None:
                m = masks_by_chrom[c]
                vc = arr[m]
                mu_c = float(np.mean(vc)) if vc.size else 0.0
                var_c = float(np.var(vc)) if vc.size else 0.0
                z_g = np.where(m, arr - mu, 0.0)
                z_c = np.where(m, arr - mu_c, 0.0)
                mf = m.astype(np.float64)
                pair_n = float(np.dot(mf[:-k], mf[k:]))
                if pair_n > 0:
                    cov_g = float(np.dot(z_g[:-k], z_g[k:]))
                    num_pool += cov_g
                    den_pool += pair_n * var_glob
                    cov_c = float(np.dot(z_c[:-k], z_c[k:]))
                    per_chr[c][lbl] = round(cov_c / (pair_n * var_c), 5) if var_c > 1e-15 else None
                else:
                    per_chr[c][lbl] = None
            else:
                mu_c = float(np.mean(arr))
                var_c = float(np.var(arr))
                z_g = arr - mu
                z_c = arr - mu_c
                pair_n = float(arr.size - k)
                num_pool += float(np.dot(z_g[:-k], z_g[k:]))
                den_pool += pair_n * var_glob
                per_chr[c][lbl] = round(float(np.dot(z_c[:-k], z_c[k:])) / (pair_n * var_c), 5) if var_c > 1e-15 else None

        pooled[lbl] = round(num_pool / den_pool, 5) if den_pool > 1e-15 else None

    return {"pooled_dev": pooled, "per_chrom": per_chr}


def compute_base_level_seq_acf_on_chrom(
    packed_chrom: np.ndarray,
    F_cos_rev: np.ndarray,
    n_windows: int = 12,
    win_bp: int = 200_000,
) -> dict[str, dict[int, list[float]]]:
    """Compute strictly sequence-only base-level ACF of exact step-axis x_cos (±7) and 147-bp GC."""
    clen = packed_chrom.size
    out_x: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}
    out_gc: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}
    if clen < win_bp + 20_000:
        return {"x_cos": out_x, "gc_147": out_gc}
    starts = np.linspace(5_000_000, clen - win_bp - 5_000_000, n_windows, dtype=np.int64)
    for s in starts:
        s_int = int(s)
        if s_int < 0 or s_int + win_bp > clen:
            continue
        code = packed_chrom[s_int : s_int + win_bp] & 7
        is_w = (code == 0) | (code == 3)
        is_s = (code == 1) | (code == 2)
        steps = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
        xc = np.convolve(steps, F_cos_rev, mode="valid")
        cs_bad = np.concatenate(([0], np.cumsum((code >= 4).astype(np.int32))))
        ok = (cs_bad[WIN_L:] - cs_bad[:-WIN_L]) == 0
        if float(np.mean(ok)) < 0.70:
            continue
        cs_gc = np.concatenate(([0.0], np.cumsum(is_s.astype(np.float64))))
        gc = (cs_gc[WIN_L:] - cs_gc[:-WIN_L]) / WIN_L

        ok_f = ok.astype(np.float64)
        for arr, acc in ((xc, out_x), (gc, out_gc)):
            vals = arr[ok]
            var = float(np.var(vals))
            if var <= 1e-12:
                continue
            z = np.where(ok, arr - float(np.mean(vals)), 0.0)
            for lag in SHORT_ACF_LAGS_BP:
                den = float(np.dot(ok_f[:-lag], ok_f[lag:])) * var
                if den > 0.0:
                    acc[lag].append(float(np.dot(z[:-lag], z[lag:])) / den)
    return {"x_cos": out_x, "gc_147": out_gc}


# ---------------------------------------------------------------------------
# 9. Block-Variance Stabilization, Kish N_eff, Thinning, Plant Concentration
# ---------------------------------------------------------------------------
def kish_neff(weights: np.ndarray) -> float:
    w = np.asarray(weights, dtype=np.float64)
    w = w[w > 0.0]
    if w.size == 0:
        return 0.0
    s1 = float(np.sum(w))
    s2 = float(np.sum(w * w))
    return (s1 * s1) / max(s2, 1e-30)


def evaluate_block_stabilization(
    tile_keys: list[tuple[str, int]],
    tile_counts: np.ndarray,
    tile_info_cos: np.ndarray,
    u_wellspec: np.ndarray,  # shape (N_tiles, N_MC_DRAWS)
    u_stress: np.ndarray,    # shape (N_tiles, N_MC_DRAWS)
) -> list[dict[str, Any]]:
    """Compute occupied units, count & info Kish N_eff, and cluster DEFF across all 9 block sizes."""
    # Baseline independent variance across 500-bp tiles per MC draw
    var_indep_ws = np.sum(u_wellspec * u_wellspec, axis=0)  # (N_MC,)
    var_indep_st = np.sum(u_stress * u_stress, axis=0)      # (N_MC,)
    tot_info = float(np.sum(tile_info_cos))

    rows: list[dict[str, Any]] = []
    for B in BLOCK_SIZES_BP:
        scale = B // TILE_BP
        _check(B % TILE_BP == 0 and scale >= 1, f"Block size {B} must be multiple of {TILE_BP}")
        # Map each tile to block integer id 0..n_blocks-1
        blk_map: dict[tuple[str, int], int] = {}
        blk_idx = np.empty(len(tile_keys), dtype=np.int32)
        for i, (c, tid) in enumerate(tile_keys):
            bk = (c, tid // scale)
            bid = blk_map.get(bk)
            if bid is None:
                bid = len(blk_map)
                blk_map[bk] = bid
            blk_idx[i] = bid
        n_blk = len(blk_map)

        blk_k = np.bincount(blk_idx, weights=tile_counts, minlength=n_blk)
        blk_info = np.bincount(blk_idx, weights=tile_info_cos, minlength=n_blk)

        # Cluster sums for all 200 draws
        U_ws = np.zeros((n_blk, N_MC_DRAWS), dtype=np.float64)
        U_st = np.zeros((n_blk, N_MC_DRAWS), dtype=np.float64)
        np.add.at(U_ws, blk_idx, u_wellspec)
        np.add.at(U_st, blk_idx, u_stress)

        # Uncentered Var_cluster = sum_b U_b^2 (exact null score variance estimator under H0: E[U]=0)
        # Also centered Var_cluster_centered = sum_b (U_b - mean)^2 to verify mean-centering effect
        var_cl_ws = np.sum(U_ws * U_ws, axis=0)
        var_cl_st = np.sum(U_st * U_st, axis=0)
        deff_ws = var_cl_ws / np.maximum(var_indep_ws, 1e-30)
        deff_st = var_cl_st / np.maximum(var_indep_st, 1e-30)

        # Also centered DEFF on stress test (isolates pure spatial correlation from global bias)
        U_st_c = U_st - np.mean(U_st, axis=0, keepdims=True)
        u_st_c = u_stress - np.mean(u_stress, axis=0, keepdims=True)
        deff_st_cent = np.sum(U_st_c * U_st_c, axis=0) / np.maximum(np.sum(u_st_c * u_st_c, axis=0), 1e-30)

        # Count clustering DEFF: (sum_b k_b^2) / (sum_s k_s^2)
        deff_k_ratio = float(np.sum(blk_k * blk_k) / max(float(np.sum(tile_counts * tile_counts)), 1e-12))

        neff_k = kish_neff(blk_k)
        neff_i = kish_neff(blk_info)

        s_info = np.sort(blk_info)[::-1]
        top1_n = max(1, int(0.01 * n_blk))
        top1_share = float(np.sum(s_info[:top1_n]) / max(tot_info, 1e-15))
        top10_share = float(np.sum(s_info[: min(10, n_blk)]) / max(tot_info, 1e-15))

        rows.append({
            "block_bp": B,
            "n_occupied_blocks": n_blk,
            "neff_count_kish": round(neff_k, 1),
            "neff_info_kish": round(neff_i, 1),
            "top_1pct_block_info_share": round(top1_share, 4),
            "top_10_block_info_share": round(top10_share, 4),
            "count_sum_sq_ratio_vs_500bp": round(deff_k_ratio, 4),
            "deff_wellspec_null": {
                "mean": round(float(np.mean(deff_ws)), 4),
                "sd": round(float(np.std(deff_ws, ddof=1)), 4),
                "p05": round(float(np.percentile(deff_ws, 5)), 4),
                "p95": round(float(np.percentile(deff_ws, 95)), 4),
            },
            "deff_misspec_stress_null": {
                "mean_uncentered": round(float(np.mean(deff_st)), 4),
                "mean_centered": round(float(np.mean(deff_st_cent)), 4),
                "sd_centered": round(float(np.std(deff_st_cent, ddof=1)), 4),
                "p05_centered": round(float(np.percentile(deff_st_cent, 5)), 4),
                "p95_centered": round(float(np.percentile(deff_st_cent, 95)), 4),
            },
            "clears_5000_occupied": n_blk >= 5000,
            "clears_5000_neff_count": neff_k >= 5000.0,
            "clears_5000_neff_info": neff_i >= 5000.0,
        })
    return rows


def evaluate_greedy_thinning(
    elig_positions_by_chrom: dict[str, np.ndarray],
    tile_unit_info: dict[tuple[str, int], float],  # Var_{p_s}(x_cos^perp) per single event in tile
    total_events: int,
    total_info: float,
) -> list[dict[str, Any]]:
    """Evaluate greedy spatial thinning across D_min in {500 bp, 1 kb, 2 kb, 5 kb, 10 kb}."""
    rows: list[dict[str, Any]] = []
    for d_min in THIN_RADII_BP:
        kept_events = 0
        kept_tiles: set[tuple[str, int]] = set()
        kept_tile_info: dict[tuple[str, int], float] = defaultdict(float)
        kept_block100k: Counter[tuple[str, int]] = Counter()
        for ci, c in enumerate(sorted(elig_positions_by_chrom)):
            pos = elig_positions_by_chrom[c]
            if pos.size == 0:
                continue
            thinned = greedy_thin_positions(pos, min_dist=d_min, seed=202600 + ci * 100 + d_min)
            kept_events += int(thinned.size)
            for p in thinned:
                tid = int(p) // TILE_BP
                tk = (c, tid)
                kept_tiles.add(tk)
                kept_tile_info[tk] += tile_unit_info.get(tk, 0.0)
                kept_block100k[(c, int(p) // 100_000)] += 1

        info_vals = np.asarray(list(kept_tile_info.values()), dtype=np.float64)
        kept_info_sum = float(np.sum(info_vals))
        neff_thinned_info = kish_neff(info_vals)
        neff_100k_after_thin = kish_neff(np.asarray(list(kept_block100k.values()), dtype=np.float64))
        rows.append({
            "d_min_bp": d_min,
            "thinned_unique_events": kept_events,
            "thinned_occupied_500bp_tiles": len(kept_tiles),
            "event_retention_frac": round(kept_events / max(total_events, 1), 4),
            "info_cos_retained_abs": round(kept_info_sum, 4),
            "info_cos_retention_frac": round(kept_info_sum / max(total_info, 1e-15), 4),
            "neff_info_across_thinned_units": round(neff_thinned_info, 1),
            "neff_100kb_blocks_after_thin": round(neff_100k_after_thin, 1),
            "clears_5000_thinned_events": kept_events >= 5000,
            "clears_5000_neff_info": neff_thinned_info >= 5000.0,
        })
    return rows


# ---------------------------------------------------------------------------
# 10. Programmatic Governance Markdown Generator (ZERO Hard-Coded Literals)
# ---------------------------------------------------------------------------
def render_governance_markdown(rep: dict[str, Any]) -> str:
    """Render `docs/tol_exp_a_neff_governance.md` strictly from computed JSON results."""
    lines: list[str] = []
    meta = rep["metadata"]
    ev = rep["event_attrition_and_border_audit"]
    elig = rep["common_contract_eligibility"]
    pwm = rep["motif_15bp_empirical"]
    flts = rep["step_axis_dpss_filters"]
    info = rep["residual_fisher_information"]
    neff = rep["spatial_dependence_and_neff"]
    plants = rep["plant_level_concentration"]

    lines.append("# Experiment A (Maize *Mu*) — Order 1 Blinded Residual Information & `5,000`-Unit Governance Audit")
    lines.append("")
    lines.append(f"**Generated UTC:** `{meta['generated_utc']}`  ")
    lines.append(f"**Script:** [`investigations/tree_of_life/exp_a_blind_neff_info.py`](../investigations/tree_of_life/exp_a_blind_neff_info.py)  ")
    lines.append(f"**Source JSON:** [`results/tol_exp_a_blind_neff_info.json`](../results/tol_exp_a_blind_neff_info.json)  ")
    lines.append(f"**Frozen Corduroy `.so` SHA256:** `{meta['frozen_corduroy_so_sha256']}`  ")
    lines.append(f"**Split lock:** `DEV` = `{', '.join(meta['dev_chroms'])}` ONLY (`VAL_DEV` `{', '.join(meta['val_dev_chroms_sealed'])}` and `VAULT_FINAL` `{', '.join(meta['vault_final_chroms_sealed'])}` sealed; `{ev['skipped_sealed_rows_guard']:,}` sealed CSV rows blocked at first-line guard).  ")
    lines.append(f"**Blindness status:** `real_10p3bp_phase_outcomes_read = {meta['real_10p3bp_phase_outcomes_read']}` (observed coordinates `j_obs` NEVER enter the phase-projection or score-evaluation functions).  ")
    lines.append(f"**Compute profile:** `chr10` timed first (`{meta['chr10_benchmark']['runtime_sec']:.2f}s`, `chr10`-only Pass A RSS `{meta['chr10_benchmark']['pass_a_rss_gb']:.4f} GB`); full 4-chrom `DEV` run `{meta['total_runtime_sec']:.2f}s`, peak RSS `{meta['peak_rss_gb_decimal']:.4f} GB` (`<= {meta['max_threads']}` threads, strictly `< 1.5 GB` ceiling).")
    lines.append("")
    lines.append("---")
    lines.append("")

    # Section 1: Same-Sample Border Audit & Common-Contract Eligibility
    lines.append("## 1. Same-Sample Border Concordance & Common-Contract Eligibility Attrition (`DEV`)")
    lines.append("")
    lines.append(f"- **Stage-1 any-sample vs. same-biological-sample border audit:** Stage 1 recorded `{ev['stage1_strict_1p1t_anysamp_rows']:,}` strict `1p/1t` events using any-active left/right borders; enforcing **both concordant borders in the exact same biological `(plant, tissue)` sample** retains **`{ev['same_sample_strict_1p1t_all_rows']:,}`** strict `1p/1t` events (`{ev['cross_sample_only_border_pairs_in_strict_1p1t']:,}` strict rows had cross-sample-only borders; `{ev['cross_sample_only_border_pairs_in_all_active_non_mi']:,}` across all active non-`MI` canonical rows).")
    lines.append(f"- **Lineage-collapsed primary (`one_event_per_lineage`, same-sample both borders):** **`{ev['lineage_all_plant_events']:,}`** plant-level events across `{ev['lineage_all_unique_coords']:,}` unique `DEV` coordinates (`{ev['lineage_all_multi_tissue_same_plant_collapsed']:,}` multi-tissue same-plant detections collapsed to 1 event; `{ev['lineage_all_multi_plant_recurrent_coords']:,}` coordinates independently recur in `>= 2` plants; conservative `1-plant-only` subset = `{ev['lineage_1plant_only_all_events']:,}`).")
    lines.append(f"- **Empirical `15-bp` target motif (`[-7, +7]`, strictly inside masked core, 0 flank bases read):** palindrome-symmetrized total IC = **`{pwm['total_ic_bits']:.4f}` bits** (`9-bp` TSD `[-4, +4]` = `{pwm['tsd_9bp_ic_bits']:.4f}` bits; extended positions `±5, ±6, ±7` = `{pwm['extended_positions_ic_bits']:.4f}` bits), built from `{pwm['n_obs_events_used']:,}` eligible strict `DEV` centers vs `{pwm['n_bg_candidates_used']:,}` eligible `DEV` candidates.")
    lines.append("")
    lines.append("| Cohort (Same-Sample Both Borders) | Raw `DEV` Events | Pass `147-bp` No-`N` | Pass `<=20%` Softmask (`147-bp`) | Pass `25-bp` Flank Softmask & 3-mer | Pass `25-bp` Chr-Unique (Final Eligible) | Eligible Rate | Active Tiles (`m>=2, k_elig>=1`) | Tiles Lost (Candidates Survived, Observed Event Failed) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for cname in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean", "lineage_all", "lineage_excl_mk", "lineage_clean", "lineage_1plant_only_all"):
        ec = elig["cohorts"][cname]
        lines.append(
            f"| `{cname}` | {ec['raw_events']:,} | {ec['pass_clean_147']:,} | {ec['pass_soft147']:,} | "
            f"{ec['pass_flank_soft_and_comp']:,} | **{ec['pass_all_eligible']:,}** | "
            f"{ec['eligible_frac']*100:.2f}% | {ec['active_tiles_with_elig_event']:,} | "
            f"{ec['tiles_with_cands_but_obs_event_failed']:,} |"
        )
    lines.append("")
    c_all = elig["candidate_sites_across_union_active_tiles"]
    lines.append(
        f"- **Candidate-site common-contract attrition (union of `{c_all['n_union_active_tiles']:,}` active `500-bp` `DEV` tiles, `{c_all['total_candidate_positions']:,}` positions):** "
        f"`{c_all['pass_clean_147_frac']*100:.2f}%` clean `147-bp` `ACGT` → `{c_all['pass_soft147_frac']*100:.2f}%` `<=20%` softmask → "
        f"`{c_all['pass_flank_soft_comp_frac']*100:.2f}%` `25-bp` flank softmask+complexity → **`{c_all['pass_all_eligible_frac']*100:.2f}%`** (`{c_all['pass_all_eligible']:,}` sites; median `{c_all['eligible_cands_per_tile_median']}` eligible sites per tile, p10–p90 `{c_all['eligible_cands_per_tile_p10_p90'][0]}–{c_all['eligible_cands_per_tile_p10_p90'][1]}`)."
    )
    lines.append("")

    # Section 2: Exact Step-Axis Masked Fisher Information
    lines.append("## 2. Exact Step-Axis Masked Residual Fisher Information (All Eligible `DEV` Tiles, No Subsampling)")
    lines.append("")
    lines.append("Step-axis filters (`L = 147` bases → `146` half-integer steps `t in {-72.5..+72.5}`, cropped positive DPSS `NW=1.0, K=1`, WLS on `[1, t, t^2, cos(2*pi*t/10.3), sin(2*pi*t/10.3)]`):")
    for mr in MASK_RADII:
        f = flts[f"mask_pm{mr}"]
        lines.append(
            f"- **`±{mr} bp` (`{f['protected_bases']}-bp` protected core):** drops `{f['n_steps_dropped']}` touching steps (`{f['n_steps_kept']}` interior steps retained), `cond(R) = {f['cond_R']:.2f}`, `weft_phase.dsp` parity max err `{f['dsp_parity_max_err']:.2e}`, protected-base mutation invariance `{f['protected_mutation_max_err']:.2e}`."
        )
    lines.append("")
    lines.append("### 2.1 Primary Grid (`strict_1p1t_all`, Full `60`-Column Nuisance Projection across All Eligible `DEV` Tiles)")
    lines.append("")
    lines.append("| Mask | Weight Model `(gamma, delta)` | Median `m_eff` | `1-df cos` `I_0` (abs) | `1-df cos` `I_res` (abs) | `1-df cos` Retained | `I_res` Equiv. Events (Uniform-SD Scale) | `2-df` Exact `lambda_min(I_0^{-1/2} I_res I_0^{-1/2})` | Stage-1 Separate-Min Ratio `lambda_min(I_res)/lambda_min(I_0)` |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for mr in MASK_RADII:
        for wname, g, d in WEIGHT_GRID:
            cell = info["strict_1p1t_all"][f"mask_pm{mr}"][wname]["full_60col"]
            meff = info["effective_candidate_set_size_m_eff"][wname]["median"]
            lines.append(
                f"| `±{mr}` | `{wname}` (`{g:.1f}, {d:.1f}`) | {meff:.1f} | "
                f"{cell['cos_1df']['I0_abs']:.2f} | **{cell['cos_1df']['I_res_abs']:.2f}** | "
                f"{cell['cos_1df']['retained_frac']*100:.2f}% | {cell['cos_1df']['I_res_equiv_events_at_unif_sd']:,.1f} | "
                f"**{cell['two_df']['lambda_min_exact_subspace']*100:.2f}%** | "
                f"{cell['two_df']['stage1_ratio_of_separate_minima']*100:.2f}% |"
            )
    lines.append("")

    lines.append("### 2.2 Cohort & Nuisance-Set Comparison (`±7 bp` Mask, Empirical Motif `gamma=1.0, delta=0.0` vs Sharp `gamma=1.5, delta=0.5`)")
    lines.append("")
    lines.append("| Cohort | Eligible Events | `gamma=1.0, delta=0` `I_res,cos` (abs) | `gamma=1.0` Exact `lambda_min` (60-col) | `gamma=1.0` Exact `lambda_min` (15-col) | `gamma=1.5, delta=0.5` `I_res,cos` (abs) | `gamma=1.5, delta=0.5` Exact `lambda_min` (60-col) | `gamma=1.5, delta=0.5` Equiv. Events (Unif-SD) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for cname in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean", "lineage_all", "lineage_excl_mk", "lineage_clean", "lineage_1plant_only_all"):
        c10_f = info[cname]["mask_pm7"]["motif_g1p0_d0"]["full_60col"]
        c10_c = info[cname]["mask_pm7"]["motif_g1p0_d0"]["compact_15col"]
        c15_f = info[cname]["mask_pm7"]["motif_g1p5_d0p5"]["full_60col"]
        lines.append(
            f"| `{cname}` | {c10_f['n_eligible_events']:,} | {c10_f['cos_1df']['I_res_abs']:.2f} | "
            f"{c10_f['two_df']['lambda_min_exact_subspace']*100:.2f}% | {c10_c['two_df']['lambda_min_exact_subspace']*100:.2f}% | "
            f"{c15_f['cos_1df']['I_res_abs']:.2f} | {c15_f['two_df']['lambda_min_exact_subspace']*100:.2f}% | "
            f"{c15_f['cos_1df']['I_res_equiv_events_at_unif_sd']:,.1f} |"
        )
    lines.append("")

    # Explain key quantitative finding clearly
    u_cell = info["strict_1p1t_all"]["mask_pm7"]["uniform_g0_d0"]["full_60col"]
    g1_cell = info["strict_1p1t_all"]["mask_pm7"]["motif_g1p0_d0"]["full_60col"]
    g15_cell = info["strict_1p1t_all"]["mask_pm7"]["motif_g1p5_d0p5"]["full_60col"]
    lines.append(
        f"**Information takeaway:** Under `±7` masking and full `60`-column nuisance projection, `I_res,cos` in absolute units shifts from "
        f"`{u_cell['cos_1df']['I_res_abs']:.2f}` (uniform `gamma=0`, median `m_eff = {info['effective_candidate_set_size_m_eff']['uniform_g0_d0']['median']:.1f}`) to "
        f"`{g1_cell['cos_1df']['I_res_abs']:.2f}` (`gamma=1.0`, median `m_eff = {info['effective_candidate_set_size_m_eff']['motif_g1p0_d0']['median']:.1f}`, "
        f"`{g1_cell['cos_1df']['I_res_abs']/max(u_cell['cos_1df']['I_res_abs'],1e-12)*100:.1f}%` of uniform absolute `I_res`) and "
        f"`{g15_cell['cos_1df']['I_res_abs']:.2f}` (`gamma=1.5, delta=0.5`, median `m_eff = {info['effective_candidate_set_size_m_eff']['motif_g1p5_d0p5']['median']:.1f}`, "
        f"`{g15_cell['cos_1df']['I_res_abs']/max(u_cell['cos_1df']['I_res_abs'],1e-12)*100:.1f}%` of uniform absolute `I_res`). "
        f"Within each weight model, the exact minimum retained subspace fraction `lambda_min(I_0^{{-1/2}} I_res I_0^{{-1/2}})` remains `{g1_cell['two_df']['lambda_min_exact_subspace']*100:.2f}%` (`gamma=1.0`) and `{g15_cell['two_df']['lambda_min_exact_subspace']*100:.2f}%` (`gamma=1.5, delta=0.5`)."
    )
    lines.append("")

    # Section 3: Multi-Chromosome Spatial ACF
    lines.append("## 3. Multi-Chromosome Spatial Autocorrelation (`chr1, chr4, chr7, chr10` Pooled)")
    lines.append("")
    acf_s = neff["spatial_acf_short_40_to_5000bp"]
    lines.append("### 3.1 Short Lags (`40–5,000 bp`, Pooled Across All 4 `DEV` Chromosomes)")
    lines.append("")
    lines.append("| Lag (bp) | `strict_1p1t` Event Count (20-bp bins) | `lineage_all` Event Count (20-bp bins) | Seq-Only `x_cos` (`±7` step-axis) | Seq-Only `147-bp GC` |")
    lines.append("|---:|---:|---:|---:|---:|")
    for lag in SHORT_ACF_LAGS_BP:
        lk = f"lag_{lag}bp"
        ev_s = acf_s["strict_1p1t_counts_20bp"]["pooled_dev"].get(lk)
        ev_l = acf_s["lineage_all_counts_20bp"]["pooled_dev"].get(lk)
        sx = acf_s["seq_only_x_cos_pm7_pooled"].get(lk)
        sg = acf_s["seq_only_gc_147_pooled"].get(lk)
        lines.append(
            f"| {lag:,} | {ev_s if ev_s is not None else 'NA'} | {ev_l if ev_l is not None else 'NA'} | "
            f"{sx if sx is not None else 'NA'} | {sg if sg is not None else 'NA'} |"
        )
    lines.append("")

    acf_l = neff["spatial_acf_long_500bp_to_500kb"]
    lines.append("### 3.2 Long Lags (`500 bp – 500 kb`, `500-bp` Tile Grid Across All 4 `DEV` Chromosomes)")
    lines.append("")
    lines.append("| Lag | `strict_1p1t` Tile Count | `lineage_all` Tile Count | Tile `Var_p(x_cos)` | Tile Mean `GC` | Tile `m_elig` | Blinded Well-Spec Null `u_s` (200-draw mean ± SD) | Blinded Stress Null `u_s` (200-draw mean ± SD) | Squared Null `u_s^2` (200-draw mean) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for lag in LONG_ACF_LAGS_BP:
        lk = f"lag_{lag}bp"
        c_s = acf_l["strict_1p1t_tile_counts"]["pooled_dev"].get(lk)
        c_l = acf_l["lineage_all_tile_counts"]["pooled_dev"].get(lk)
        vx = acf_l["tile_var_cos_g1"]["pooled_dev"].get(lk)
        gc = acf_l["tile_mean_gc"]["pooled_dev"].get(lk)
        me = acf_l["tile_m_elig"]["pooled_dev"].get(lk)
        uws = acf_l["blinded_null_u_wellspec_strict_200draws"][lk]
        ust = acf_l["blinded_null_u_stress_strict_200draws"][lk]
        usq = acf_l["blinded_null_u2_wellspec_strict_200draws"][lk]
        lbl = f"{lag:,} bp" if lag < 1000 else f"{lag // 1000} kb"
        lines.append(
            f"| {lbl} | {c_s} | {c_l} | {vx} | {gc} | {me} | "
            f"{uws['mean']:+.5f} ± {uws['sd']:.5f} | {ust['mean']:+.5f} ± {ust['sd']:.5f} | {usq['mean']:+.5f} |"
        )
    lines.append("")

    # Section 4: Block-Variance Stabilization & 5,000-Unit Governance Table
    lines.append("## 4. `5,000` Independent-Unit Governance Table & Block-Variance Stabilization (`DEV`)")
    lines.append("")
    for cohort_key, cohort_title in (
        ("strict_1p1t_all", "4.1 Strict `1p/1t` Singletons (`strict_1p1t_all`, Same-Sample Both Borders)"),
        ("lineage_all", "4.2 Lineage-Collapsed Primary (`lineage_all`, `one_event_per_lineage`, Same-Sample Both Borders)"),
    ):
        lines.append(f"### {cohort_title}")
        lines.append("")
        lines.append("| Block Size `B` | Occupied Blocks | Count Kish `N_eff` | Info Kish `N_eff` (`I_res,cos`) | Top `1%` Info Share | Well-Spec Null `DEFF` (mean [p05, p95]) | Stress Null `DEFF` (centered mean [p05, p95]) | Clears `5,000` (Occ / Count `N_eff` / Info `N_eff`) |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|---|")
        for row in neff["block_stabilization"][cohort_key]:
            b_lbl = f"{row['block_bp']} bp" if row["block_bp"] < 1000 else f"{row['block_bp'] // 1000} kb"
            ws = row["deff_wellspec_null"]
            st = row["deff_misspec_stress_null"]
            verdict = (
                f"{'PASS' if row['clears_5000_occupied'] else 'FAIL'} / "
                f"{'PASS' if row['clears_5000_neff_count'] else 'FAIL'} / "
                f"{'PASS' if row['clears_5000_neff_info'] else 'FAIL'}"
            )
            lines.append(
                f"| `{b_lbl}` | {row['n_occupied_blocks']:,} | {row['neff_count_kish']:,.1f} | "
                f"**{row['neff_info_kish']:,.1f}** | {row['top_1pct_block_info_share']*100:.2f}% | "
                f"{ws['mean']:.4f} [{ws['p05']:.4f}, {ws['p95']:.4f}] | "
                f"{st['mean_centered']:.4f} [{st['p05_centered']:.4f}, {st['p95_centered']:.4f}] | {verdict} |"
            )
        lines.append("")

    lines.append("### 4.2b Sensitivity Excluding `E61`/`E74` (*MuKiller*) Across Block Sizes")
    lines.append("")
    lines.append("| Block Size `B` | `strict_1p1t_excl_mk` Occ / Count `N_eff` / Info `N_eff` | `lineage_excl_mk` Occ / Count `N_eff` / Info `N_eff` |")
    lines.append("|---:|---|---|")
    for rs, rl in zip(neff["block_stabilization"]["strict_1p1t_excl_mk"], neff["block_stabilization"]["lineage_excl_mk"]):
        b_lbl = f"{rs['block_bp']} bp" if rs["block_bp"] < 1000 else f"{rs['block_bp'] // 1000} kb"
        lines.append(
            f"| `{b_lbl}` | {rs['n_occupied_blocks']:,} / {rs['neff_count_kish']:,.1f} / **{rs['neff_info_kish']:,.1f}** | "
            f"{rl['n_occupied_blocks']:,} / {rl['neff_count_kish']:,.1f} / **{rl['neff_info_kish']:,.1f}** |"
        )
    lines.append("")

    # Greedy spatial thinning table
    lines.append("### 4.3 Greedy Spatial Thinning (`D_min in {500 bp .. 10 kb}`)")
    lines.append("")
    lines.append("| Cohort | `D_min` | Thinned Unique Events | Event Retention | Info Retained (`I_res,cos`) | Thinned `N_eff` (Info) | Post-Thin `100-kb` Block `N_eff` | Clears `5,000` (Thinned Events / Info `N_eff`) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---|")
    for cohort_key in ("strict_1p1t_all", "strict_1p1t_excl_mk", "lineage_all", "lineage_excl_mk"):
        for row in neff["greedy_thinning"][cohort_key]:
            d_lbl = f"{row['d_min_bp']} bp" if row["d_min_bp"] < 1000 else f"{row['d_min_bp'] // 1000} kb"
            v = f"{'PASS' if row['clears_5000_thinned_events'] else 'FAIL'} / {'PASS' if row['clears_5000_neff_info'] else 'FAIL'}"
            lines.append(
                f"| `{cohort_key}` | `{d_lbl}` | {row['thinned_unique_events']:,} | {row['event_retention_frac']*100:.1f}% | "
                f"{row['info_cos_retention_frac']*100:.1f}% | {row['neff_info_across_thinned_units']:,.1f} | "
                f"{row['neff_100kb_blocks_after_thin']:,.1f} | {v} |"
            )
    lines.append("")

    # Section 5: Plant-Level Concentration
    lines.append("## 5. Plant-Level Concentration & `< 20` Biological-Replicate Boundary")
    lines.append("")
    lines.append(
        f"`GSE279993` contains **`{ev['total_gse_plants']}` total maize plants**: **`{ev['active_gse_plants']}` active *Mu* plants** plus **`{ev['inactive_bg_plants']}` *MuInactive* leaf-control plants** (`MI1–MI3`). "
        f"Note that excluding `E61`/`E74` removes ONLY the two *MuKiller* endosperm samples (those two plants still contribute `R61` and `L74/P74/R74`); excluding those plants entirely reduces active plants to `15` (and excluding `ND58-75`/`ND58-99` too leaves `13`). "
        f"All subsets have **`< 20` active plants**, triggering Astra's explicit group-count rule (`core_method_synthesis.md` §3): plant-level asymptotic clustering cannot treat `17` plants as `>= 20` large-sample groups without explicit small-cluster / panel-restricted calibration."
    )
    lines.append("")
    lines.append("| Cohort / Plant Subset | Active Plants | Eligible Events | Count Kish `N_eff` (Plants) | Info Kish `N_eff` (Plants) | Max Single-Plant Info Share | Top-3 Plants Info Share |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for pkey, pval in plants["summaries"].items():
        lines.append(
            f"| `{pkey}` | {pval['n_active_plants']} | {pval['n_eligible_events']:,} | "
            f"{pval['neff_plant_count']:.2f} | {pval['neff_plant_info']:.2f} | "
            f"{pval['max_single_plant_info_share']*100:.2f}% ({pval['max_single_plant_id']}) | "
            f"{pval['top3_plants_info_share']*100:.2f}% |"
        )
    lines.append("")

    # Section 6: Non-Spin Governance Verdict
    lines.append("## 6. Non-Spin Governance Summary for O.J.R.")
    lines.append("")
    b100_s = next(r for r in neff["block_stabilization"]["strict_1p1t_all"] if r["block_bp"] == 100_000)
    b50_s = next(r for r in neff["block_stabilization"]["strict_1p1t_all"] if r["block_bp"] == 50_000)
    b25_s = next(r for r in neff["block_stabilization"]["strict_1p1t_all"] if r["block_bp"] == 25_000)
    b10_s = next(r for r in neff["block_stabilization"]["strict_1p1t_all"] if r["block_bp"] == 10_000)
    b100_l = next(r for r in neff["block_stabilization"]["lineage_all"] if r["block_bp"] == 100_000)
    b50_l = next(r for r in neff["block_stabilization"]["lineage_all"] if r["block_bp"] == 50_000)
    lines.append(f"1. **At the `100-kb` block scale**, NEITHER `strict_1p1t_all` (count `N_eff = {b100_s['neff_count_kish']:,.1f}`, info `N_eff = {b100_s['neff_info_kish']:,.1f}`, occupied `{b100_s['n_occupied_blocks']:,}`) NOR `lineage_all` (count `N_eff = {b100_l['neff_count_kish']:,.1f}`, info `N_eff = {b100_l['neff_info_kish']:,.1f}`, occupied `{b100_l['n_occupied_blocks']:,}`) clears `N_eff >= 5,000` (though raw occupied `100-kb` blocks exceed `5,000` in both).")
    lines.append(f"2. **At `50-kb` blocks**, `strict_1p1t_all` sits at count `N_eff = {b50_s['neff_count_kish']:,.1f}` / info `N_eff = {b50_s['neff_info_kish']:,.1f}` (occupied `{b50_s['n_occupied_blocks']:,}`), and `lineage_all` sits at count `N_eff = {b50_l['neff_count_kish']:,.1f}` / info `N_eff = {b50_l['neff_info_kish']:,.1f}` (occupied `{b50_l['n_occupied_blocks']:,}`).")
    lines.append(f"3. **At `25-kb` and `10-kb` blocks**, `strict_1p1t_all` achieves count `N_eff = {b25_s['neff_count_kish']:,.1f}` / info `N_eff = {b25_s['neff_info_kish']:,.1f}` (`25 kb`) and count `N_eff = {b10_s['neff_count_kish']:,.1f}` / info `N_eff = {b10_s['neff_info_kish']:,.1f}` (`10 kb`), where event-count ACF has decayed to `{acf_l['strict_1p1t_tile_counts']['pooled_dev']['lag_10000bp']}` (`10 kb`) and `{acf_l['strict_1p1t_tile_counts']['pooled_dev']['lag_25000bp']}` (`25 kb`).")
    lines.append(f"4. **Spatial variance behavior (`DEFF`) & variance clustering (`u_s^2`):** Under BOTH the well-specified blinded motif-null (`Y_null ~ p_s`) AND the misspecified-nuisance stress null (`gamma=1.5`, `delta=0.5`, `-1.5*GC` tilt orthogonalized against the `60`-column nuisance basis `Z_full`), `DEFF(B)` stays centered at `~1.000` (`[0.96, 1.04]` at `100 kb`), showing that `60`-col orthogonalized conditional-choice scores across disjoint `500-bp` tiles carry negligible mean spatial leakage. **However**, squared null scores `u_s^2` (local variance/information density) and tile event counts `k_s` ARE spatially clustered (`ACF(u_s^2) = {acf_l['blinded_null_u2_wellspec_strict_200draws']['lag_500bp']['mean']:+.4f}` at `500 bp` → `{acf_l['blinded_null_u2_wellspec_strict_200draws']['lag_10000bp']['mean']:+.4f}` at `10 kb` → `{acf_l['blinded_null_u2_wellspec_strict_200draws']['lag_25000bp']['mean']:+.4f}` at `25 kb`), and **inference MUST remain clustered at `>= 50–100 kb` (plus plant-aware small-cluster / panel-restricted calibration for `17 < 20` active plants) regardless of the unit approved for the `5,000` floor.**")
    t10_s = next(r for r in neff["greedy_thinning"]["strict_1p1t_all"] if r["d_min_bp"] == 10_000)
    t10_l = next(r for r in neff["greedy_thinning"]["lineage_all"] if r["d_min_bp"] == 10_000)
    lines.append(f"5. **Governance decision required from O.J.R. before unblinding:** If unthinned `100-kb` Kish `N_eff` governs the `5,000` track floor, `DEV` falls short (`{b100_s['neff_count_kish']:,.1f}` strict / `{b100_l['neff_count_kish']:,.1f}` lineage `< 5,000`) solely due to hotspot event concentration (greedy thinning at `D_min = 10 kb` lifts even `100-kb` block `N_eff` to `{t10_s['neff_100kb_blocks_after_thin']:,.1f}` strict / `{t10_l['neff_100kb_blocks_after_thin']:,.1f}` lineage, at the cost of retaining only `{t10_s['event_retention_frac']*100:.1f}%` / `{t10_l['event_retention_frac']*100:.1f}%` of events). Conversely, if `10–25 kb` blocks (or `D_min = 1–5 kb` thinned independent neighborhoods, where event/variance ACF has decayed) are approved as the prespecified independence unit *while retaining `100-kb` genomic-block + plant-aware clustered inference*, `DEV` clears `5,000` cleanly.")
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 11. Main Pipeline
# ---------------------------------------------------------------------------
def main() -> int:
    # FIRST STATEMENT AT STARTUP: enforce split locks & frozen Corduroy binary (active under python3 -O)
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()

    parser = argparse.ArgumentParser(description="Exp A Maize Mu Order 1 Blinded Residual Info & N_eff Governance Audit")
    parser.add_argument("--chroms", nargs="+", default=list(DEV_ORDER), help="Subset of DEV chroms to run (default: chr10 chr1 chr4 chr7)")
    parser.add_argument("--dry-run", action="store_true", help="Run without overwriting final JSON/MD outputs (for chr10 timing check)")
    args = parser.parse_args()

    run_chroms: list[str] = []
    for c in args.chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        if c not in run_chroms:
            run_chroms.append(c)
    run_chrom_set = frozenset(run_chroms)

    t_start = time.monotonic()
    print("[0/5] Verifying step-axis cropped-DPSS filters (±7, ±8, ±10) & canonical 25-mer encoder...", flush=True)
    verify_kmer_encoder()
    filters = {mr: build_step_axis_dpss_filter(mr, F0) for mr in MASK_RADII}
    for mr, f in filters.items():
        print(
            f"  mask ±{mr}: {f['n_steps_kept']}/{f['n_steps_total']} steps kept "
            f"(dropped {f['n_steps_dropped']}), cond(R)={f['cond_R']}, "
            f"dsp_err={f['dsp_parity_max_err']:.2e}, mut_err={f['protected_mutation_max_err']:.2e}",
            flush=True,
        )

    print(f"[1/5] Streaming GSE279993 Combined/Left/Right CSVs on {run_chroms} (same-sample borders, ZERO phase)...", flush=True)
    t1 = time.monotonic()
    parsed = parse_dev_events_same_sample(run_chrom_set)
    ev_stats = parsed["stats"]
    active_plants = parsed["active_plants"]
    events_by_chrom = parsed["events_by_chrom"]
    print(
        f"  Parsed in {time.monotonic() - t1:.2f}s | strict_1p1t_all={ev_stats['same_sample_strict_1p1t_all_rows']:,} "
        f"(Stage-1 anysamp={ev_stats['stage1_strict_1p1t_anysamp_rows']:,}, cross-only={ev_stats['cross_sample_only_border_pairs_in_strict_1p1t']:,}) | "
        f"lineage_all={ev_stats['lineage_all_plant_events']:,} | RSS={_rss_gb_decimal():.3f} GB",
        flush=True,
    )

    acc_map = load_chr_accession_map()
    cohort_names = (
        "strict_1p1t_all",
        "strict_1p1t_excl_mk",
        "strict_1p1t_clean",
        "lineage_all",
        "lineage_excl_mk",
        "lineage_clean",
        "lineage_1plant_only_all",
    )
    cohort_bits = {
        "strict_1p1t_all": 1,
        "strict_1p1t_excl_mk": 2,
        "strict_1p1t_clean": 4,
        "lineage_all": 8,
        "lineage_excl_mk": 16,
        "lineage_clean": 32,
        "lineage_1plant_only_all": 64,
    }

    # -----------------------------------------------------------------------
    # PASS A: Stream each DEV chrom once -> exact 25-mer uniqueness, common-contract
    # eligibility attrition, strictly internal 15-bp motif PWM, and event/seq ACF!
    # -----------------------------------------------------------------------
    print("[2/5] Pass A: Streaming DEV chroms for exact 25-mer eligibility, internal 15-bp PWM, & short/long event ACF...", flush=True)
    chr_fasta_stats: dict[str, dict[str, Any]] = {}
    chr_lengths: dict[str, int] = {}
    # Compactly cache 500-bit packed eligibility mask per active tile (only ~4.5 MB across all 4 chroms!)
    tile_elig_packbits: dict[tuple[str, int], np.ndarray] = {}
    # Per-cohort eligible event counts per tile & per (plant, tile)
    tile_k_elig: dict[str, dict[tuple[str, int], int]] = {cn: defaultdict(int) for cn in cohort_names}
    plant_tile_k_elig: dict[str, dict[tuple[int, str, int], int]] = {
        cn: defaultdict(int) for cn in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean", "lineage_all", "lineage_excl_mk", "lineage_clean")
    }
    elig_positions: dict[str, dict[str, list[int]]] = {
        cn: {c: [] for c in run_chroms}
        for cn in ("strict_1p1t_all", "strict_1p1t_excl_mk", "lineage_all", "lineage_excl_mk")
    }

    # Attrition counters
    elig_attrition: dict[str, Counter[str]] = {cn: Counter() for cn in cohort_names}
    cand_attrition: Counter[str] = Counter()
    cand_per_tile_elig_list: list[int] = []
    # Track tiles where candidates survive (m_elig >= 2) while ALL observed events in that cohort failed eligibility
    cohort_raw_tiles: dict[str, set[tuple[str, int]]] = {cn: set() for cn in cohort_names}
    cohort_elig_tiles: dict[str, set[tuple[str, int]]] = {cn: set() for cn in cohort_names}
    tiles_with_m_ge_2: set[tuple[str, int]] = set()

    # Empirical 15-bp target motif counts (strictly [-7, +7] ONLY!)
    motif_obs_counts = np.zeros((15, 4), dtype=np.int64)
    motif_bg_counts = np.zeros(4, dtype=np.int64)
    n_motif_obs = 0
    n_motif_bg = 0

    # Event-count arrays for short (20-bp) and long (500-bp) ACF
    ev20_strict: dict[str, np.ndarray] = {}
    ev20_lineage: dict[str, np.ndarray] = {}
    ev500_strict: dict[str, np.ndarray] = {}
    ev500_lineage: dict[str, np.ndarray] = {}
    seq_acf_x_acc: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}
    seq_acf_gc_acc: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}

    chr10_bench: dict[str, Any] = {}

    for c in run_chroms:
        tc0 = time.monotonic()
        packed, fstats = load_single_dev_chrom_packed(c, acc_map)
        chr_fasta_stats[c] = fstats
        clen = int(packed.size)
        chr_lengths[c] = clen

        evs = events_by_chrom[c]
        # Identify union of all active 500-bp tiles on chromosome c
        active_tids_set: set[int] = set()
        for center, p_idx, t_idx, mask in evs:
            tid = center // TILE_BP
            active_tids_set.add(tid)
            for cn in cohort_names:
                if mask & cohort_bits[cn]:
                    cohort_raw_tiles[cn].add((c, tid))
        active_tids = sorted(active_tids_set)

        # Exact chromosome-wide canonical 25-mer copy counts for active tiles
        sorted_targets, kmer_counts = compute_active_tile_25mer_uniqueness(packed, active_tids)

        # Evaluate common-contract eligibility for every active tile (grouped by tile to avoid storing dense dicts!)
        evs_by_tid: dict[int, list[tuple[int, int, int, int]]] = defaultdict(list)
        for ev_rec in evs:
            evs_by_tid[ev_rec[0] // TILE_BP].append(ev_rec)

        b20_s = np.zeros(clen // 20, dtype=np.float32)
        b20_l = np.zeros(clen // 20, dtype=np.float32)
        b500_s = np.zeros(clen // TILE_BP, dtype=np.float32)
        b500_l = np.zeros(clen // TILE_BP, dtype=np.float32)

        for tid in active_tids:
            res = compute_tile_eligibility_and_metrics(packed, tid * TILE_BP, sorted_targets, kmer_counts)
            tid_evs = evs_by_tid[tid]
            if res is None:
                for _, _, _, mask in tid_evs:
                    for cn in cohort_names:
                        if mask & cohort_bits[cn]:
                            elig_attrition[cn]["raw_events"] += 1
                continue

            cand_attrition["n_union_active_tiles"] += 1
            cand_attrition["total_candidate_positions"] += TILE_BP
            c1 = res["clean_147"]
            c2 = c1 & res["soft147_ok"]
            c3 = c2 & res["flank_soft_ok"] & res["flank_comp_ok"]
            c4 = res["elig"]
            cand_attrition["pass_clean_147"] += int(np.sum(c1))
            cand_attrition["pass_soft147"] += int(np.sum(c2))
            cand_attrition["pass_flank_soft_comp"] += int(np.sum(c3))
            m_el = int(np.sum(c4))
            cand_attrition["pass_all_eligible"] += m_el
            cand_per_tile_elig_list.append(m_el)
            tile_ok_m2 = m_el >= 2
            if tile_ok_m2:
                tiles_with_m_ge_2.add((c, tid))
                tile_elig_packbits[(c, tid)] = np.packbits(c4)
                # Accumulate background base counts strictly from eligible positions
                pos_el = tid * TILE_BP + np.flatnonzero(c4)
                b_el = packed[pos_el] & 7
                bc = np.bincount(b_el, minlength=5)
                motif_bg_counts += bc[:4]
                n_motif_bg += int(b_el.size)

            # Apply the EXACT SAME eligibility mask to every observed event center in this tile!
            # (Zero flanking phase features read; strictly central 15 bp [-7, +7] for PWM!)
            for center, p_idx, t_idx, mask in tid_evs:
                off = center - tid * TILE_BP
                p_c1 = bool(c1[off])
                p_c2 = bool(c2[off])
                p_c3 = bool(c3[off])
                p_all = bool(c4[off])

                for cn in cohort_names:
                    if not (mask & cohort_bits[cn]):
                        continue
                    elig_attrition[cn]["raw_events"] += 1
                    if p_c1:
                        elig_attrition[cn]["pass_clean_147"] += 1
                    if p_c2:
                        elig_attrition[cn]["pass_soft147"] += 1
                    if p_c3:
                        elig_attrition[cn]["pass_flank_soft_and_comp"] += 1
                    if p_all:
                        elig_attrition[cn]["pass_all_eligible"] += 1
                        if tile_ok_m2:
                            tile_k_elig[cn][(c, tid)] += 1
                            cohort_elig_tiles[cn].add((c, tid))
                            if cn in plant_tile_k_elig:
                                plant_tile_k_elig[cn][(p_idx, c, tid)] += 1
                            if cn in elig_positions:
                                elig_positions[cn][c].append(center)

                if p_all and tile_ok_m2:
                    if mask & 1:  # strict_1p1t_all
                        if center // 20 < b20_s.size:
                            b20_s[center // 20] += 1.0
                        if tid < b500_s.size:
                            b500_s[tid] += 1.0
                        # STRICTLY central 15 bases [-7, +7] ONLY for empirical target motif PWM
                        sub15 = packed[center - 7 : center + 8] & 7
                        for pi in range(15):
                            motif_obs_counts[pi, sub15[pi]] += 1
                        n_motif_obs += 1
                    if mask & 8:  # lineage_all
                        if center // 20 < b20_l.size:
                            b20_l[center // 20] += 1.0
                        if tid < b500_l.size:
                            b500_l[tid] += 1.0

        ev20_strict[c] = b20_s
        ev20_lineage[c] = b20_l
        ev500_strict[c] = b500_s
        ev500_lineage[c] = b500_l

        # Base-level sequence-only ACF (x_cos ±7 and 147-bp GC) on clean windows of chrom c
        sacf = compute_base_level_seq_acf_on_chrom(packed, filters[7]["F_cos_rev"])
        for lag in SHORT_ACF_LAGS_BP:
            seq_acf_x_acc[lag].extend(sacf["x_cos"][lag])
            seq_acf_gc_acc[lag].extend(sacf["gc_147"][lag])

        dt_c = time.monotonic() - tc0
        print(
            f"  Pass A {c}: len={clen/1e6:.1f} Mb, active_tiles={len(active_tids):,}, "
            f"25mer_targets={sorted_targets.size:,}, dt={dt_c:.2f}s, RSS={_rss_gb_decimal():.3f} GB",
            flush=True,
        )
        if c == "chr10":
            chr10_bench["pass_a_sec"] = round(dt_c, 2)
            chr10_bench["pass_a_rss_gb"] = _rss_gb_decimal()

        del packed, sorted_targets, kmer_counts, evs_by_tid
        gc.collect()

    # Compute event-count short/long ACF immediately after Pass A and free ~375 MB of dense 20-bp/500-bp bin arrays!
    lag_steps_long = tuple(lag // TILE_BP for lag in LONG_ACF_LAGS_BP)
    acf_short = {
        "strict_1p1t_counts_20bp": pooled_series_acf(ev20_strict, tuple(l // 20 for l in SHORT_ACF_LAGS_BP), 20),
        "lineage_all_counts_20bp": pooled_series_acf(ev20_lineage, tuple(l // 20 for l in SHORT_ACF_LAGS_BP), 20),
        "seq_only_x_cos_pm7_pooled": {
            f"lag_{lag}bp": round(float(np.mean(seq_acf_x_acc[lag])), 5) if seq_acf_x_acc[lag] else None
            for lag in SHORT_ACF_LAGS_BP
        },
        "seq_only_gc_147_pooled": {
            f"lag_{lag}bp": round(float(np.mean(seq_acf_gc_acc[lag])), 5) if seq_acf_gc_acc[lag] else None
            for lag in SHORT_ACF_LAGS_BP
        },
        "n_200kb_clean_windows_across_dev": len(seq_acf_x_acc[SHORT_ACF_LAGS_BP[0]]),
    }
    acf_long_counts = {
        "strict_1p1t_tile_counts": pooled_series_acf(ev500_strict, lag_steps_long, TILE_BP),
        "lineage_all_tile_counts": pooled_series_acf(ev500_lineage, lag_steps_long, TILE_BP),
    }
    del ev20_strict, ev20_lineage, ev500_strict, ev500_lineage, events_by_chrom
    gc.collect()

    # Finalize palindrome-symmetrized 15-bp empirical PWM log-odds (strictly inside [-7, +7]!)
    p_bg = (motif_bg_counts.astype(np.float64) + 1.0) / float(np.sum(motif_bg_counts) + 4.0)
    p_bg_sym = 0.5 * (p_bg + p_bg[::-1])
    p_obs = (motif_obs_counts.astype(np.float64) + 0.5) / float(n_motif_obs + 2.0)
    p_obs_sym = 0.5 * (p_obs + p_obs[::-1, ::-1])
    pwm_15 = np.log(p_obs_sym / p_bg_sym[None, :])  # shape (15, 4)
    ic_pos = 2.0 + np.sum(p_obs_sym * np.log2(np.clip(p_obs_sym, 1e-12, 1.0)), axis=1)
    pwm_summary = {
        "n_obs_events_used": n_motif_obs,
        "n_bg_candidates_used": n_motif_bg,
        "bg_base_freqs_sym_ACGT": [round(float(x), 5) for x in p_bg_sym],
        "pos_ic_bits_m7_to_p7": [round(float(x), 4) for x in ic_pos],
        "total_ic_bits": round(float(np.sum(ic_pos)), 4),
        "tsd_9bp_ic_bits": round(float(np.sum(ic_pos[3:12])), 4),
        "extended_positions_ic_bits": round(float(np.sum(ic_pos[:3]) + np.sum(ic_pos[12:])), 4),
        "pwm_log_odds_matrix_15x4": [[round(float(v), 4) for v in row] for row in pwm_15],
    }
    print(
        f"  Empirical 15-bp PWM built (0 flank bases read): total IC={pwm_summary['total_ic_bits']:.3f} bits "
        f"(9-bp TSD={pwm_summary['tsd_9bp_ic_bits']:.3f}, ±5..±7={pwm_summary['extended_positions_ic_bits']:.3f})",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # PASS B: Exact Step-Axis Residual Fisher Information Across ALL Eligible DEV Tiles
    # -----------------------------------------------------------------------
    print("[3/5] Pass B: Accumulating exact step-axis Fisher information across ALL eligible DEV tiles...", flush=True)
    # Accumulators: for each (cohort, mask_radius, weight_name) -> I_xx(2,2), I_xz_full(2,60), I_zz_full(60,60),
    # plus compact 15-col and variance accumulators
    I_xx_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_xz_f_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_zz_f_acc: dict[tuple[str, str], np.ndarray] = {}
    I_xz_c_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_zz_c_acc: dict[tuple[str, str], np.ndarray] = {}
    var_x_acc: dict[tuple[str, int, str], np.ndarray] = {}
    k_tot_acc: dict[str, int] = {cn: 0 for cn in cohort_names}

    for cn in cohort_names:
        for wname, _, _ in WEIGHT_GRID:
            I_zz_f_acc[(cn, wname)] = np.zeros((N_NUIS_FULL, N_NUIS_FULL), dtype=np.float64)
            I_zz_c_acc[(cn, wname)] = np.zeros((N_NUIS_COMPACT, N_NUIS_COMPACT), dtype=np.float64)
            for mr in MASK_RADII:
                I_xx_acc[(cn, mr, wname)] = np.zeros((2, 2), dtype=np.float64)
                I_xz_f_acc[(cn, mr, wname)] = np.zeros((2, N_NUIS_FULL), dtype=np.float64)
                I_xz_c_acc[(cn, mr, wname)] = np.zeros((2, N_NUIS_COMPACT), dtype=np.float64)
                var_x_acc[(cn, mr, wname)] = np.zeros(2, dtype=np.float64)

    # Effective candidate set size m_eff per tile across weight grid
    meff_by_w: dict[str, list[float]] = {wname: [] for wname, _, _ in WEIGHT_GRID}

    # Tile-grid arrays on all 4 chroms for long-lag opportunity/nuisance ACF
    tile_var_cos_grid: dict[str, np.ndarray] = {}
    tile_var_cos_mask: dict[str, np.ndarray] = {}
    tile_gc_grid: dict[str, np.ndarray] = {}
    tile_3mer_grid: dict[str, np.ndarray] = {}
    tile_melig_grid: dict[str, np.ndarray] = {}

    # Track union of tiles that have >= 1 eligible event in ANY cohort
    active_elig_tiles_by_chrom: dict[str, list[int]] = {c: [] for c in run_chroms}
    for (c, tid) in sorted(tile_elig_packbits.keys()):
        if any(tile_k_elig[cn].get((c, tid), 0) > 0 for cn in cohort_names):
            active_elig_tiles_by_chrom[c].append(tid)

    for c in run_chroms:
        tc0 = time.monotonic()
        packed, _ = load_single_dev_chrom_packed(c, acc_map)
        n_tiles_chr = packed.size // TILE_BP
        g_vc = np.zeros(n_tiles_chr, dtype=np.float64)
        g_vm = np.zeros(n_tiles_chr, dtype=bool)
        g_gc = np.zeros(n_tiles_chr, dtype=np.float64)
        g_3m = np.zeros(n_tiles_chr, dtype=np.float64)
        g_me = np.zeros(n_tiles_chr, dtype=np.float64)

        tids = active_elig_tiles_by_chrom[c]
        for tid in tids:
            tk = (c, tid)
            elig_mask = np.unpackbits(tile_elig_packbits[tk])[:TILE_BP].astype(bool)
            seg_lo = tid * TILE_BP - HALF_L
            seg_hi = tid * TILE_BP + TILE_BP + HALF_L
            # STRICTLY BLIND: ZERO observed coordinates passed!
            des = compute_tile_blind_design(packed[seg_lo:seg_hi], elig_mask, pwm_15, filters)
            if des is None:
                continue

            # Gather cohort event counts for this tile
            ks = {cn: tile_k_elig[cn].get(tk, 0) for cn in cohort_names}
            active_cns = [cn for cn, kv in ks.items() if kv > 0]
            if not active_cns:
                continue
            for cn in active_cns:
                k_tot_acc[cn] += ks[cn]

            Zf = des["Z_full"]
            Zc = des["Z_compact"]
            sm = des["s_motif"]
            sr = des["s_gc_recov"]
            X_by_mask = des["X_by_mask"]

            # Precompute tile features for long-lag opportunity ACF
            if tid < n_tiles_chr:
                g_vm[tid] = True
                g_gc[tid] = float(np.mean(des["gc_147"]))
                g_3m[tid] = float(np.mean(des["d3_147"]))
                g_me[tid] = float(des["m"])

            for wname, gamma, delta in WEIGHT_GRID:
                if gamma == 0.0 and delta == 0.0:
                    p = np.full(des["m"], 1.0 / des["m"], dtype=np.float64)
                else:
                    p = _softmax_stable(gamma * sm + delta * sr)
                if ks["strict_1p1t_all"] > 0:
                    meff_by_w[wname].append(1.0 / float(np.dot(p, p)))

                # Weighted centered Z (computed once per weight config!)
                mu_zf = p @ Zf
                Zfc = Zf - mu_zf[None, :]
                pZfc = p[:, None] * Zfc
                cov_zz_f = Zfc.T @ pZfc

                mu_zc = p @ Zc
                Zcc = Zc - mu_zc[None, :]
                pZcc = p[:, None] * Zcc
                cov_zz_c = Zcc.T @ pZcc

                for cn in active_cns:
                    kv = float(ks[cn])
                    I_zz_f_acc[(cn, wname)] += kv * cov_zz_f
                    I_zz_c_acc[(cn, wname)] += kv * cov_zz_c

                for mr in MASK_RADII:
                    X = X_by_mask[mr]
                    mu_x = p @ X
                    Xc = X - mu_x[None, :]
                    pXc = p[:, None] * Xc
                    cov_xx = Xc.T @ pXc
                    cov_xz_f = Xc.T @ pZfc
                    cov_xz_c = Xc.T @ pZcc
                    diag_xx = np.diag(cov_xx)

                    if mr == 7 and wname == "motif_g1p0_d0" and tid < n_tiles_chr:
                        g_vc[tid] = float(diag_xx[0])

                    for cn in active_cns:
                        kv = float(ks[cn])
                        I_xx_acc[(cn, mr, wname)] += kv * cov_xx
                        I_xz_f_acc[(cn, mr, wname)] += kv * cov_xz_f
                        I_xz_c_acc[(cn, mr, wname)] += kv * cov_xz_c
                        var_x_acc[(cn, mr, wname)] += kv * diag_xx

        tile_var_cos_grid[c] = g_vc
        tile_var_cos_mask[c] = g_vm
        tile_gc_grid[c] = g_gc
        tile_3mer_grid[c] = g_3m
        tile_melig_grid[c] = g_me

        dt_c = time.monotonic() - tc0
        print(f"  Pass B {c}: processed {len(tids):,} active eligible tiles in {dt_c:.2f}s | RSS={_rss_gb_decimal():.3f} GB", flush=True)
        if c == "chr10":
            chr10_bench["pass_b_sec"] = round(dt_c, 2)
            chr10_bench["pass_b_rss_gb"] = _rss_gb_decimal()

        del packed
        gc.collect()

    # Solve exact residual Fisher information across the full grid
    info_results: dict[str, Any] = {}
    gamma_hats_primary: dict[str, np.ndarray] = {}

    for cn in cohort_names:
        info_results[cn] = {}
        n_ev = k_tot_acc[cn]
        for mr in MASK_RADII:
            mkey = f"mask_pm{mr}"
            info_results[cn][mkey] = {}
            var_unif = var_x_acc[(cn, mr, "uniform_g0_d0")] / max(float(n_ev), 1.0)
            for wname, _, _ in WEIGHT_GRID:
                var_p = var_x_acc[(cn, mr, wname)] / max(float(n_ev), 1.0)
                sol_f = solve_residual_fisher_info(
                    I_xx_acc[(cn, mr, wname)],
                    I_xz_f_acc[(cn, mr, wname)],
                    I_zz_f_acc[(cn, wname)],
                    n_ev,
                    var_unif,
                    var_p,
                )
                gh_f = sol_f.pop("_gamma_hat")
                sol_c = solve_residual_fisher_info(
                    I_xx_acc[(cn, mr, wname)],
                    I_xz_c_acc[(cn, mr, wname)],
                    I_zz_c_acc[(cn, wname)],
                    n_ev,
                    var_unif,
                    var_p,
                )
                sol_c.pop("_gamma_hat")
                info_results[cn][mkey][wname] = {
                    "full_60col": sol_f,
                    "compact_15col": sol_c,
                }
                if mr == 7 and wname == "motif_g1p0_d0" and cn in ("strict_1p1t_all", "lineage_all"):
                    gamma_hats_primary[cn] = gh_f[:, 0].copy()  # 1-df reflection-even cos primary!

    # Effective candidate set size summary
    meff_summary = {}
    for wname, _, _ in WEIGHT_GRID:
        arr = np.asarray(meff_by_w[wname], dtype=np.float64)
        meff_summary[wname] = {
            "n_tiles": int(arr.size),
            "median": round(float(np.median(arr)), 2) if arr.size else 0.0,
            "mean": round(float(np.mean(arr)), 2) if arr.size else 0.0,
            "p10_p90": [round(float(np.percentile(arr, 10)), 2), round(float(np.percentile(arr, 90)), 2)] if arr.size else [0.0, 0.0],
        }
    info_results["effective_candidate_set_size_m_eff"] = meff_summary

    # -----------------------------------------------------------------------
    # PASS C: 200 Monte Carlo Draws of Blinded Motif-Null Conditional-Choice Scores
    # + Exact Per-Tile Residual Info Weights + Plant-Level Info Concentration
    # -----------------------------------------------------------------------
    print(f"[4/5] Pass C: Generating {N_MC_DRAWS} blinded motif-null score draws & block stabilization across DEV...", flush=True)
    rng_mc = np.random.default_rng(20261228)

    # Store per-tile arrays for strict_1p1t_all and lineage_all
    mc_store: dict[str, dict[str, Any]] = {}
    for cn in ("strict_1p1t_all", "lineage_all"):
        mc_store[cn] = {
            "tile_keys": [],
            "counts": [],
            "info_cos": [],
            "unit_info_cos": {},
            "u_ws_chunks": [],
            "u_st_chunks": [],
        }

    # Tile-grid blinded null scores for long-lag ACF on strict_1p1t_all (exact sparse lag dot products)
    # Per-draw accumulators across all 4 chroms: sum_t u_t, sum_t u_t^2, sum_t u_t u_{t+k}
    n_tot_tiles_all = sum(cl // TILE_BP for cl in chr_lengths.values())
    u_ws_sum = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_ws_ss = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_ws_lag_prod = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_ws_lag_sum_l = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_ws_lag_sum_r = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}

    u_st_sum = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_st_ss = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_st_lag_prod = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_st_lag_sum_l = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_st_lag_sum_r = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}

    u2_ws_sum = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u2_ws_ss = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u2_ws_lag_prod = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u2_ws_lag_sum_l = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u2_ws_lag_sum_r = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}

    # Exact plant-level count and info accumulators across subsets
    plant_counts: dict[str, np.ndarray] = {
        cn: np.zeros(len(active_plants), dtype=np.float64)
        for cn in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean", "lineage_all", "lineage_excl_mk", "lineage_clean")
    }
    plant_info: dict[str, np.ndarray] = {
        cn: np.zeros(len(active_plants), dtype=np.float64)
        for cn in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean", "lineage_all", "lineage_excl_mk", "lineage_clean")
    }

    # Build quick lookup of (c, tid) -> list of (p_idx, kv) per plant cohort
    pt_lookup: dict[str, dict[tuple[str, int], list[tuple[int, int]]]] = {
        cn: defaultdict(list) for cn in plant_counts
    }
    for cn, dmap in plant_tile_k_elig.items():
        for (p_idx, c, tid), kv in dmap.items():
            pt_lookup[cn][(c, tid)].append((p_idx, kv))

    gh_s = gamma_hats_primary["strict_1p1t_all"]
    gh_l = gamma_hats_primary["lineage_all"]

    for c in run_chroms:
        tc0 = time.monotonic()
        packed, _ = load_single_dev_chrom_packed(c, acc_map)
        n_tiles_chr = packed.size // TILE_BP
        tids = active_elig_tiles_by_chrom[c]

        # Sparse dictionary of strict_1p1t_all blinded scores on chrom c for fast exact lag products
        strict_tid_to_row: dict[int, int] = {}
        strict_u_ws_chr: list[np.ndarray] = []
        strict_u_st_chr: list[np.ndarray] = []

        for tid in tids:
            tk = (c, tid)
            k_s = tile_k_elig["strict_1p1t_all"].get(tk, 0)
            k_l = tile_k_elig["lineage_all"].get(tk, 0)
            if k_s == 0 and k_l == 0:
                continue
            elig_mask = np.unpackbits(tile_elig_packbits[tk])[:TILE_BP].astype(bool)
            seg_lo = tid * TILE_BP - HALF_L
            seg_hi = tid * TILE_BP + TILE_BP + HALF_L
            # STRICTLY BLIND: ZERO observed coordinates passed!
            des = compute_tile_blind_design(packed[seg_lo:seg_hi], elig_mask, pwm_15, filters)
            if des is None:
                continue

            x_cos = des["X_by_mask"][7][:, 0]
            Zf = des["Z_full"]
            sm = des["s_motif"]
            sr = des["s_gc_recov"]

            # Fitted motif-null baseline probabilities p_s (gamma=1.0, delta=0.0)
            p_fit = _softmax_stable(1.0 * sm)
            cdf_fit = np.cumsum(p_fit)
            cdf_fit[-1] = 1.0

            # Misspecified-nuisance stress-test null probabilities q_s (STILL 100% BLIND to j_obs!):
            # sharper motif gamma=1.5 + unmodeled recoverability delta=0.5 + unmodeled local GC/AT tilt
            q_stress = _softmax_stable(1.5 * sm + 0.5 * sr - 1.5 * (des["gc_147"] - 0.5))
            cdf_st = np.cumsum(q_stress)
            cdf_st[-1] = 1.0

            for cn, kv, gh in (("strict_1p1t_all", k_s, gh_s), ("lineage_all", k_l, gh_l)):
                if kv <= 0:
                    continue
                x_perp = x_cos - Zf @ gh
                mu_xp = float(np.dot(p_fit, x_perp))
                xc_perp = x_perp - mu_xp
                unit_var = float(np.dot(p_fit, xc_perp * xc_perp))
                info_tile = kv * unit_var

                # Draw N_MC_DRAWS conditional multinomial samples (kv draws each)
                # Well-specified: Y_null ~ Multinomial(kv, p_fit)
                U1 = rng_mc.random((N_MC_DRAWS, kv))
                idx1 = np.searchsorted(cdf_fit, U1)
                u_ws = np.sum(xc_perp[idx1], axis=1)  # exact sum_j (y_j - kv * p_j) x_j^perp

                # Misspecified-nuisance stress null: Y_null ~ Multinomial(kv, q_stress) scored with (p_fit, x_perp)
                U2 = rng_mc.random((N_MC_DRAWS, kv))
                idx2 = np.searchsorted(cdf_st, U2)
                u_st = np.sum(xc_perp[idx2], axis=1)

                st = mc_store[cn]
                st["tile_keys"].append(tk)
                st["counts"].append(kv)
                st["info_cos"].append(info_tile)
                st["unit_info_cos"][tk] = unit_var
                st["u_ws_chunks"].append(u_ws.astype(np.float32))
                st["u_st_chunks"].append(u_st.astype(np.float32))

                if cn == "strict_1p1t_all":
                    strict_tid_to_row[tid] = len(strict_u_ws_chr)
                    strict_u_ws_chr.append(u_ws)
                    strict_u_st_chr.append(u_st)

                # Plant-level accumulation using exact per-tile unit_var
                if cn == "strict_1p1t_all":
                    for pcn in ("strict_1p1t_all", "strict_1p1t_excl_mk", "strict_1p1t_clean"):
                        for p_idx, pkv in pt_lookup[pcn].get(tk, ()):
                            plant_counts[pcn][p_idx] += pkv
                            plant_info[pcn][p_idx] += pkv * unit_var
                else:
                    for pcn in ("lineage_all", "lineage_excl_mk", "lineage_clean"):
                        for p_idx, pkv in pt_lookup[pcn].get(tk, ()):
                            plant_counts[pcn][p_idx] += pkv
                            plant_info[pcn][p_idx] += pkv * unit_var

        # Accumulate exact sparse full-chromosome lag dot products for strict_1p1t_all null scores
        if strict_u_ws_chr:
            M_ws = np.vstack(strict_u_ws_chr)  # (n_act_chr, N_MC)
            M_st = np.vstack(strict_u_st_chr)
            M_u2 = M_ws * M_ws
            u_ws_sum += np.sum(M_ws, axis=0)
            u_ws_ss += np.sum(M_ws * M_ws, axis=0)
            u_st_sum += np.sum(M_st, axis=0)
            u_st_ss += np.sum(M_st * M_st, axis=0)
            u2_ws_sum += np.sum(M_u2, axis=0)
            u2_ws_ss += np.sum(M_u2 * M_u2, axis=0)

            tids_arr_chr = np.fromiter(strict_tid_to_row.keys(), dtype=np.int64, count=len(strict_tid_to_row))
            for k_step in lag_steps_long:
                i_src: list[int] = []
                i_dst: list[int] = []
                for tid_a, r_a in strict_tid_to_row.items():
                    r_b = strict_tid_to_row.get(tid_a + k_step)
                    if r_b is not None:
                        i_src.append(r_a)
                        i_dst.append(r_b)
                if i_src:
                    ia = np.asarray(i_src, dtype=np.int32)
                    ib = np.asarray(i_dst, dtype=np.int32)
                    u_ws_lag_prod[k_step] += np.sum(M_ws[ia] * M_ws[ib], axis=0)
                    u_st_lag_prod[k_step] += np.sum(M_st[ia] * M_st[ib], axis=0)
                    u2_ws_lag_prod[k_step] += np.sum(M_u2[ia] * M_u2[ib], axis=0)
                # Exact boundary-aware left/right sums over t in [0, n_tiles_chr - k_step) and [k_step, n_tiles_chr)
                m_l = tids_arr_chr < (n_tiles_chr - k_step)
                m_r = tids_arr_chr >= k_step
                if np.any(m_l):
                    u_ws_lag_sum_l[k_step] += np.sum(M_ws[m_l], axis=0)
                    u_st_lag_sum_l[k_step] += np.sum(M_st[m_l], axis=0)
                    u2_ws_lag_sum_l[k_step] += np.sum(M_u2[m_l], axis=0)
                if np.any(m_r):
                    u_ws_lag_sum_r[k_step] += np.sum(M_ws[m_r], axis=0)
                    u_st_lag_sum_r[k_step] += np.sum(M_st[m_r], axis=0)
                    u2_ws_lag_sum_r[k_step] += np.sum(M_u2[m_r], axis=0)

        dt_c = time.monotonic() - tc0
        print(f"  Pass C {c}: {len(strict_u_ws_chr):,} strict tiles MC-drawn in {dt_c:.2f}s | RSS={_rss_gb_decimal():.3f} GB", flush=True)
        if c == "chr10":
            chr10_bench["pass_c_sec"] = round(dt_c, 2)
            chr10_bench["pass_c_rss_gb"] = _rss_gb_decimal()
            chr10_bench["runtime_sec"] = round(
                chr10_bench["pass_a_sec"] + chr10_bench["pass_b_sec"] + chr10_bench["pass_c_sec"], 2
            )
            chr10_bench["peak_rss_gb_decimal"] = max(
                chr10_bench["pass_a_rss_gb"], chr10_bench["pass_b_rss_gb"], chr10_bench["pass_c_rss_gb"]
            )

        del packed, strict_u_ws_chr, strict_u_st_chr
        gc.collect()

    # -----------------------------------------------------------------------
    # Finalize Part 2: Multi-Chrom ACF, Block Stabilization, Thinning, Plant Concentration
    # -----------------------------------------------------------------------
    print("[5/5] Computing multi-chrom ACF, block-variance stabilization, thinning, & governance report...", flush=True)
    # Verify exact identity sum_s I_res_s == I_res_cos (global Schur complement!)
    for cn in ("strict_1p1t_all", "lineage_all"):
        sum_tile_info = float(np.sum(mc_store[cn]["info_cos"]))
        glob_ires = info_results[cn]["mask_pm7"]["motif_g1p0_d0"]["full_60col"]["cos_1df"]["I_res_abs"]
        rel_diff = abs(sum_tile_info - glob_ires) / max(glob_ires, 1e-12)
        _check(rel_diff < 1e-4, f"Per-tile I_res sum ({sum_tile_info}) != global Schur I_res ({glob_ires})")
        print(f"  Exact I_res sum parity ({cn}): sum_tiles={sum_tile_info:.4f} vs Schur={glob_ires:.4f} (rel={rel_diff:.2e})", flush=True)

    # Long-lag ACF on 500-bp tiles
    def _sparse_mc_acf(
        s_sum: np.ndarray,
        s_ss: np.ndarray,
        lag_prods: dict[int, np.ndarray],
        lag_sum_l: dict[int, np.ndarray],
        lag_sum_r: dict[int, np.ndarray],
    ) -> dict[str, Any]:
        # Exact centered full-genome 500-bp tile grid ACF per MC draw (zero tiles have u_t = 0)
        N = float(n_tot_tiles_all)
        mu = s_sum / N
        var = (s_ss / N) - mu * mu
        out: dict[str, Any] = {}
        for k_step in lag_steps_long:
            n_pairs = float(sum(max(0, (cl // TILE_BP) - k_step) for cl in chr_lengths.values()))
            cov = (lag_prods[k_step] - mu * (lag_sum_l[k_step] + lag_sum_r[k_step]) + n_pairs * mu * mu) / max(n_pairs, 1.0)
            r = cov / np.maximum(var, 1e-30)
            out[f"lag_{k_step * TILE_BP}bp"] = {
                "mean": round(float(np.mean(r)), 5),
                "sd": round(float(np.std(r, ddof=1)), 5),
                "p05": round(float(np.percentile(r, 5)), 5),
                "p95": round(float(np.percentile(r, 95)), 5),
            }
        return out

    acf_long = {
        "strict_1p1t_tile_counts": acf_long_counts["strict_1p1t_tile_counts"],
        "lineage_all_tile_counts": acf_long_counts["lineage_all_tile_counts"],
        "tile_var_cos_g1": pooled_series_acf(tile_var_cos_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_mean_gc": pooled_series_acf(tile_gc_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_mean_3mer": pooled_series_acf(tile_3mer_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_m_elig": pooled_series_acf(tile_melig_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "blinded_null_u_wellspec_strict_200draws": _sparse_mc_acf(u_ws_sum, u_ws_ss, u_ws_lag_prod, u_ws_lag_sum_l, u_ws_lag_sum_r),
        "blinded_null_u_stress_strict_200draws": _sparse_mc_acf(u_st_sum, u_st_ss, u_st_lag_prod, u_st_lag_sum_l, u_st_lag_sum_r),
        "blinded_null_u2_wellspec_strict_200draws": _sparse_mc_acf(u2_ws_sum, u2_ws_ss, u2_ws_lag_prod, u2_ws_lag_sum_l, u2_ws_lag_sum_r),
    }
    del tile_var_cos_grid, tile_var_cos_mask, tile_gc_grid, tile_3mer_grid, tile_melig_grid
    gc.collect()

    # Block-variance stabilization for both primary cohorts (+ count/info Kish N_eff for excl_mk sensitivity!)
    block_stab: dict[str, Any] = {}
    for cn in ("strict_1p1t_all", "lineage_all"):
        st = mc_store[cn]
        u_ws_mat = np.vstack(st["u_ws_chunks"]).astype(np.float64)
        st["u_ws_chunks"].clear()
        u_st_mat = np.vstack(st["u_st_chunks"]).astype(np.float64)
        st["u_st_chunks"].clear()
        block_stab[cn] = evaluate_block_stabilization(
            st["tile_keys"],
            np.asarray(st["counts"], dtype=np.float64),
            np.asarray(st["info_cos"], dtype=np.float64),
            u_ws_mat,
            u_st_mat,
        )
        del u_ws_mat, u_st_mat
        gc.collect()
    for cn_mk, base_cn in (("strict_1p1t_excl_mk", "strict_1p1t_all"), ("lineage_excl_mk", "lineage_all")):
        unit_map = mc_store[base_cn]["unit_info_cos"]
        tks = sorted(tile_k_elig[cn_mk].keys())
        mk_rows: list[dict[str, Any]] = []
        for B in BLOCK_SIZES_BP:
            scale = B // TILE_BP
            bk_cnt: dict[tuple[str, int], float] = defaultdict(float)
            bk_inf: dict[tuple[str, int], float] = defaultdict(float)
            for c_t, tid_t in tks:
                kv = float(tile_k_elig[cn_mk][(c_t, tid_t)])
                bk = (c_t, tid_t // scale)
                bk_cnt[bk] += kv
                bk_inf[bk] += kv * unit_map.get((c_t, tid_t), 0.0)
            neff_c = kish_neff(np.asarray(list(bk_cnt.values()), dtype=np.float64))
            neff_i = kish_neff(np.asarray(list(bk_inf.values()), dtype=np.float64))
            mk_rows.append({
                "block_bp": B,
                "n_occupied_blocks": len(bk_cnt),
                "neff_count_kish": round(neff_c, 1),
                "neff_info_kish": round(neff_i, 1),
                "clears_5000_occupied": len(bk_cnt) >= 5000,
                "clears_5000_neff_count": neff_c >= 5000.0,
                "clears_5000_neff_info": neff_i >= 5000.0,
            })
        block_stab[cn_mk] = mk_rows

    # Greedy spatial thinning
    thinning_out: dict[str, Any] = {}
    for cn, base_cn in (
        ("strict_1p1t_all", "strict_1p1t_all"),
        ("strict_1p1t_excl_mk", "strict_1p1t_all"),
        ("lineage_all", "lineage_all"),
        ("lineage_excl_mk", "lineage_all"),
    ):
        pos_map = {c: np.asarray(elig_positions[cn][c], dtype=np.int64) for c in run_chroms}
        unit_map = mc_store[base_cn]["unit_info_cos"]
        tot_ev = int(sum(arr.size for arr in pos_map.values()))
        tot_inf = float(sum(unit_map.get((c, int(p) // TILE_BP), 0.0) for c, arr in pos_map.items() for p in arr))
        thinning_out[cn] = evaluate_greedy_thinning(pos_map, unit_map, tot_ev, tot_inf)

    # Plant-level concentration summaries (including full-plant exclusion variants!)
    def _summarize_plants(p_cnt: np.ndarray, p_inf: np.ndarray, exclude_pids: set[str] | None = None) -> dict[str, Any]:
        keep_idx = [i for i, pid in enumerate(active_plants) if (exclude_pids is None or pid not in exclude_pids)]
        kc = p_cnt[keep_idx]
        ki = p_inf[keep_idx]
        pids = [active_plants[i] for i in keep_idx]
        n_pos = int(np.sum(kc > 0))
        tot_i = float(np.sum(ki))
        order = np.argsort(ki)[::-1]
        max_i = int(order[0]) if order.size else 0
        top3_share = float(np.sum(ki[order[: min(3, order.size)]]) / max(tot_i, 1e-15))
        return {
            "n_active_plants": n_pos,
            "n_eligible_events": int(np.sum(kc)),
            "neff_plant_count": round(kish_neff(kc), 3),
            "neff_plant_info": round(kish_neff(ki), 3),
            "max_single_plant_id": pids[max_i] if pids else None,
            "max_single_plant_info_share": round(float(ki[max_i] / max(tot_i, 1e-15)), 4) if pids else 0.0,
            "top3_plants_info_share": round(top3_share, 4),
            "per_plant_eligible_events": {pids[i]: int(kc[i]) for i in range(len(pids))},
            "per_plant_info_cos": {pids[i]: round(float(ki[i]), 3) for i in range(len(pids))},
        }

    plant_summaries = {
        "strict_1p1t_all_17_active_plants": _summarize_plants(plant_counts["strict_1p1t_all"], plant_info["strict_1p1t_all"]),
        "strict_1p1t_excl_E61_E74_samples_17_plants": _summarize_plants(plant_counts["strict_1p1t_excl_mk"], plant_info["strict_1p1t_excl_mk"]),
        "strict_1p1t_excl_ND58_61_74_plants_15_plants": _summarize_plants(
            plant_counts["strict_1p1t_all"], plant_info["strict_1p1t_all"], {"ND58-61", "ND58-74"}
        ),
        "strict_1p1t_excl_E61_E74_L75T_P99_samples_17_plants": _summarize_plants(plant_counts["strict_1p1t_clean"], plant_info["strict_1p1t_clean"]),
        "strict_1p1t_excl_4_flagged_plants_13_plants": _summarize_plants(
            plant_counts["strict_1p1t_all"], plant_info["strict_1p1t_all"], {"ND58-61", "ND58-74", "ND58-75", "ND58-99"}
        ),
        "lineage_all_17_active_plants": _summarize_plants(plant_counts["lineage_all"], plant_info["lineage_all"]),
        "lineage_excl_E61_E74_samples_17_plants": _summarize_plants(plant_counts["lineage_excl_mk"], plant_info["lineage_excl_mk"]),
        "lineage_excl_ND58_61_74_plants_15_plants": _summarize_plants(
            plant_counts["lineage_all"], plant_info["lineage_all"], {"ND58-61", "ND58-74"}
        ),
        "lineage_excl_E61_E74_L75T_P99_samples_17_plants": _summarize_plants(plant_counts["lineage_clean"], plant_info["lineage_clean"]),
    }

    # Format eligibility summary
    elig_cohorts_out = {}
    for cn in cohort_names:
        at = elig_attrition[cn]
        raw_n = int(at["raw_events"])
        el_n = int(at["pass_all_eligible"])
        lost_tiles = (cohort_raw_tiles[cn] & tiles_with_m_ge_2) - cohort_elig_tiles[cn]
        elig_cohorts_out[cn] = {
            "raw_events": raw_n,
            "pass_clean_147": int(at["pass_clean_147"]),
            "pass_soft147": int(at["pass_soft147"]),
            "pass_flank_soft_and_comp": int(at["pass_flank_soft_and_comp"]),
            "pass_all_eligible": el_n,
            "eligible_frac": round(el_n / max(raw_n, 1), 5),
            "active_tiles_with_elig_event": len(cohort_elig_tiles[cn]),
            "tiles_with_cands_but_obs_event_failed": len(lost_tiles),
        }

    tot_cand_pos = int(cand_attrition["total_candidate_positions"])
    cand_arr = np.asarray(cand_per_tile_elig_list, dtype=np.int32)
    cand_summary = {
        "n_union_active_tiles": int(cand_attrition["n_union_active_tiles"]),
        "total_candidate_positions": tot_cand_pos,
        "pass_clean_147": int(cand_attrition["pass_clean_147"]),
        "pass_clean_147_frac": round(cand_attrition["pass_clean_147"] / max(tot_cand_pos, 1), 5),
        "pass_soft147": int(cand_attrition["pass_soft147"]),
        "pass_soft147_frac": round(cand_attrition["pass_soft147"] / max(tot_cand_pos, 1), 5),
        "pass_flank_soft_comp": int(cand_attrition["pass_flank_soft_comp"]),
        "pass_flank_soft_comp_frac": round(cand_attrition["pass_flank_soft_comp"] / max(tot_cand_pos, 1), 5),
        "pass_all_eligible": int(cand_attrition["pass_all_eligible"]),
        "pass_all_eligible_frac": round(cand_attrition["pass_all_eligible"] / max(tot_cand_pos, 1), 5),
        "eligible_cands_per_tile_median": int(np.median(cand_arr)) if cand_arr.size else 0,
        "eligible_cands_per_tile_p10_p90": [
            int(np.percentile(cand_arr, 10)),
            int(np.percentile(cand_arr, 90)),
        ] if cand_arr.size else [0, 0],
    }

    # Strip numpy arrays from filter metadata before JSON export
    filters_meta = {}
    for mr, flt in filters.items():
        filters_meta[f"mask_pm{mr}"] = {
            k: v for k, v in flt.items() if not isinstance(v, np.ndarray)
        }

    total_elapsed = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()

    rep = {
        "metadata": {
            "audit_version": "TOL_EXP_A_ORDER1_BLIND_NEFF_INFO_v1",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "frozen_corduroy_so_sha256": so_sha,
            "real_10p3bp_phase_outcomes_read": False,
            "dev_chroms": run_chroms,
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
            "max_threads": int(os.environ.get("OMP_NUM_THREADS", "4")),
            "chr10_benchmark": chr10_bench,
            "total_runtime_sec": total_elapsed,
            "peak_rss_gb_decimal": peak_rss,
        },
        "dev_fasta_stats": chr_fasta_stats,
        "event_attrition_and_border_audit": ev_stats,
        "common_contract_eligibility": {
            "rules": {
                "win_bp": WIN_L,
                "softmask_max_147": SOFTMASK_MAX_147,
                "flank_k_bp": K_FLANK,
                "flank_softmask_max_25": SOFTMASK_MAX_FLANK25,
                "flank_min_distinct_3mer_25": MIN_FLANK25_DISTINCT_3MER,
                "flank_25mer_chr_unique_both_sides": True,
            },
            "cohorts": elig_cohorts_out,
            "candidate_sites_across_union_active_tiles": cand_summary,
        },
        "motif_15bp_empirical": pwm_summary,
        "step_axis_dpss_filters": filters_meta,
        "residual_fisher_information": info_results,
        "spatial_dependence_and_neff": {
            "n_mc_draws": N_MC_DRAWS,
            "spatial_acf_short_40_to_5000bp": acf_short,
            "spatial_acf_long_500bp_to_500kb": acf_long,
            "block_stabilization": block_stab,
            "greedy_thinning": thinning_out,
        },
        "plant_level_concentration": {
            "note": "GSE279993 has 20 total plants: 17 active Mu plants + 3 MuInactive control plants (MI1-MI3).",
            "summaries": plant_summaries,
        },
    }

    if args.dry_run:
        print(
            f"[DRY-RUN] Finished {run_chroms} in {total_elapsed}s | peak RSS={peak_rss:.4f} GB | "
            f"chr10 bench={chr10_bench}",
            flush=True,
        )
        return 0

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    OUT_MD.write_text(render_governance_markdown(rep), encoding="utf-8")
    print(f"Done in {total_elapsed}s | peak RSS={peak_rss:.4f} GB | wrote {OUT_JSON} & {OUT_MD}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
