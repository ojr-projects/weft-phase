"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Order 1 Blinded Residual Information
& 5,000-Unit Spatial Independence Governance Audit (Unified Genome-Wide 31-mer E4_gw).

Closes Pass 37 Steers 153, 154, 156, 157, 159, and 161 cleanly on the rebuilt genome-wide
31-mer E4_gw `dev_opportunity_v2/` cache:
  - Steer 153 [BLOCKING]: Unified genome-wide 31-mer E4_gw eligibility loaded directly from
    `dev_opportunity_v2/` (with all 5 core `.npz` SHA256 hashes verified against
    `results/tol_exp_a_blind_opportunity.json`). Full block-scale, 5-offset, greedy-thinning,
    plant-concentration, and residual Fisher information tables for all five cohorts:
    `bound_B_primary_ts` (150,529), `bound_B_primary_all` (151,346), `bound_B_strict` (136,074),
    `singleton_1p1t` (74,209), and explicitly relabeled `bound_C_all` (217,999; never `lineage_all`).
  - Steer 154 [BLOCKING — O.J.R. Ruling 2026-12-28]: Records verbatim that under `E4_gw`,
    `bound_B_primary` Kish N_eff falls below 5,000 at 100 kb, 50 kb, and 25 kb (never claiming
    25/10/5 kb clears the floor), and records O.J.R.'s 2026-12-28 waiver of the 5,000-unit floor
    on demonstrated power under 100-kb block clustering (`17` active plants = `panel_restricted`
    scope), with `D_min = 10 kb` greedy thinning retained as a mandatory secondary sensitivity.
  - Steer 156 [BLOCKING] & Steer 161 [WORDING]: Adopts O.J.R.'s `±10` (124 interior steps) as
    primary mask alongside `±7` (130), `±8` (128), and `±15` (114, zero-inspected outer check);
    expands `_MOTIF_OFFSETS` to `[-10, +10]` (63 base indicators, 78 total full nuisance cols)
    so `±8..±10` shoulder bases are always adjusted when `±7`/`±8` is scored; reports within-tile
    cross-mask `r^2` cleanly separated from within-mask nuisance-projection retention (`lambda_min`).
  - Steer 157 [BLOCKING]: Relabels independent-tile `DEFF ~ 1` strictly as a score-aggregation
    code check (NOT evidence of genomic independence) and adds an explicit failing dependent-score
    oracle (injecting shared 50-kb block correlation + exact `bound_B_primary_ts` shared-coordinate
    coupling, `sum(c^2)/sum(c) = 1.284`) proving naive event and tile-level variances FAIL while
    `100-kb` block clustering absorbs it cleanly.
  - Steer 159 [WORDING]: Deletes raw parsed event structures cleanly after Pass A extraction,
    discloses `exp_a_blind_opportunity.py`'s `[-15, +15]` composition profile (`±15` = zero-inspected
    outer check), and states accurately that observed coordinates `j_obs` are never passed to
    `compute_tile_blind_design` or any phase-projection / scoring routine.

NON-NEGOTIABLE RULES ENFORCED UNDER `python3 -O` (ZERO `assert` STATEMENTS):
1. First-line split seal via `tol_guard`: ONLY W22 v2 DEV chromosomes (`chr1, chr4, chr7, chr10`).
   `VAL_DEV` (`chr2, chr5, chr8`) and `VAULT_FINAL` (`chr3, chr6, chr9`) are hard-refused at
   startup AND inside every FASTA/cache loop.
2. 100% BLIND TO REAL `10.3 bp` OBSERVED-EVENT PHASES:
   Observed insertion coordinates `j_obs` are NEVER passed into `compute_tile_blind_design`,
   step-axis phase filters, or score-evaluation functions.
3. Streaming 1 chromosome at a time (`<= 4` threads, `< 1.5 GB` peak RAM; `chr10` timed first).
"""
from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    _cur = os.environ.get(_env_k)
    if _cur is None or not _cur.isdigit() or int(_cur) > 4:
        os.environ[_env_k] = "4"

import argparse
import gc
import gzip
import hashlib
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
CACHE_V2_DIR = MAIZE_DIR / "dev_opportunity_v2"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"

OPP_JSON = REPO_ROOT / "results" / "tol_exp_a_blind_opportunity.json"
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
K_FLANK_RECOV = 31  # matches E4_gw immediate 31-bp junction flanks [c-35, c-4) & [c+5, c+36)

# Steer 156: ±10 primary mask (124 steps), alongside ±7 (130), ±8 (128), ±15 (114 zero-inspected outer check)
PRIMARY_MASK_RADIUS = 10
MASK_RADII = (7, 8, 10, 15)
CROSS_MASK_RADII = (0, 7, 8, 10, 15)  # includes unmasked ±0 strictly for cross-mask r^2 reference

WEIGHT_GRID = (
    ("uniform_g0_d0", 0.0, 0.0),
    ("motif_g1p0_d0", 1.0, 0.0),
    ("motif_g1p5_d0", 1.5, 0.0),
    ("motif_g1p0_d0p5", 1.0, 0.5),
    ("motif_g1p5_d0p5", 1.5, 0.5),
)

# Steer 153: All five required E4_gw cohorts (explicitly bound_C_all, NEVER lineage_all!)
MAIN_COHORTS = (
    "bound_B_primary_ts",
    "bound_B_primary_all",
    "bound_B_strict",
    "singleton_1p1t",
    "bound_C_all",
)
SENS_COHORTS = (
    "bound_B_primary_ts_excl_mk",
    "bound_B_primary_ts_clean",
    "singleton_1p1t_clean",
)
ALL_COHORTS = MAIN_COHORTS + SENS_COHORTS

SHORT_ACF_LAGS_BP = (40, 60, 80, 100, 140, 200, 300, 500, 1000, 1500, 2000, 3000, 5000)
LONG_ACF_LAGS_BP = (500, 1000, 2000, 5000, 10_000, 25_000, 50_000, 100_000, 250_000, 500_000)
BLOCK_SIZES_BP = (500, 1000, 2000, 5000, 10_000, 25_000, 50_000, 100_000, 250_000)
OFFSET_BLOCK_SIZES_BP = (5000, 10_000, 25_000, 50_000, 100_000, 250_000)  # all divisible by 5*500
N_BLOCK_OFFSETS = 5
THIN_RADII_BP = (500, 1000, 2000, 5000, 10_000)
N_THIN_SEEDS = 5

N_MC_DRAWS = 200
N_ORACLE_DRAWS = 2000

# Steer 156: Expanded motif offsets [-10, +10] (21 bases -> 63 base indicators)
# Always adjusts ±8..±10 shoulder bases whenever ±7 / ±8 is scored!
_MOTIF_OFFSETS = tuple(range(-10, 11))  # 21 bases: [-10, +10]
N_MOTIF_BASES = len(_MOTIF_OFFSETS)     # 21
N_NUIS_FULL = 3 * N_MOTIF_BASES + 1 + 14  # 63 motif base ind + motif^2 + 7 comp + 7 flank31 recov = 78
N_NUIS_COMPACT = 15  # motif + motif^2 + 7 comp + 6 flank31 recov

# Packed uint8 LUT: bits 0..2 = base code (0:A,1:C,2:G,3:T,4:other), bit 3 = softmask flag
_PACKED_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
    (ord("a"), 0 | 8), (ord("c"), 1 | 8), (ord("g"), 2 | 8), (ord("t"), 3 | 8),
    (ord("n"), 4 | 8),
):
    _PACKED_LUT[_ch] = _v


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _check(cond: bool, msg: str) -> None:
    """Runtime check active under `python3 -O` (never stripped like `assert`)."""
    if not cond:
        raise RuntimeError(msg)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 1. Verify `dev_opportunity_v2/` Cache SHA256s Against Opportunity Audit JSON
# ---------------------------------------------------------------------------
def verify_dev_opportunity_v2_cache(run_chroms: list[str]) -> dict[str, Any]:
    """Verify all 5 core `.npz` SHA256 hashes & byte sizes against `tol_exp_a_blind_opportunity.json`.

    Hard-fails if any file is missing, mismatched, or non-genome-wide.
    """
    _check(OPP_JSON.is_file(), f"Missing opportunity audit JSON: {OPP_JSON}")
    opp = json.loads(OPP_JSON.read_text(encoding="utf-8"))
    _check(
        opp.get("real_10_3bp_phase_outcomes_computed") is False,
        "Opportunity audit JSON must have real_10_3bp_phase_outcomes_computed == False",
    )
    cc = opp["common_contract_opportunity_and_motif"]
    cache_meta = cc["dev_opportunity_v2_cache"]
    _check(
        cache_meta.get("uniqueness_scope") == "genome_wide_w22_v2_all_191_contigs",
        f"Expected genome-wide E4_gw cache, got uniqueness_scope={cache_meta.get('uniqueness_scope')}",
    )
    _check(
        cache_meta.get("real_10_3bp_phase_stored") is False,
        "Cache metadata must confirm real_10_3bp_phase_stored == False",
    )
    expected_files = cache_meta["files"]
    core_names = (
        "dev_eligibility_chr10.npz",
        "dev_eligibility_chr7.npz",
        "dev_eligibility_chr4.npz",
        "dev_eligibility_chr1.npz",
        "dev_events_common_contract.npz",
    )
    verified: dict[str, dict[str, Any]] = {}
    for fname in core_names:
        _check(fname in expected_files, f"Missing expected cache entry {fname} in {OPP_JSON}")
        exp = expected_files[fname]
        fpath = CACHE_V2_DIR / fname
        _check(fpath.is_file(), f"Missing cache file on disk: {fpath}")
        actual_bytes = fpath.stat().st_size
        actual_sha = _sha256_file(fpath)
        _check(
            actual_bytes == int(exp["bytes"]),
            f"Byte-size mismatch for {fname}: disk={actual_bytes} vs json={exp['bytes']}",
        )
        _check(
            actual_sha == str(exp["sha256"]),
            f"SHA256 mismatch for {fname}: disk={actual_sha} vs json={exp['sha256']}",
        )
        verified[fname] = {
            "path": str(fpath),
            "bytes": actual_bytes,
            "sha256": actual_sha,
            "matches_opportunity_json": True,
        }

    # Verify requested chroms are strictly DEV
    for c in run_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)

    return {
        "cache_dir": str(CACHE_V2_DIR),
        "opportunity_json_path": str(OPP_JSON),
        "opportunity_audit_version": opp.get("audit_version"),
        "uniqueness_scope": cache_meta["uniqueness_scope"],
        "real_10_3bp_phase_stored": False,
        "split_lock_from_opportunity_json": opp.get("split_lock", {}),
        "verified_core_files": verified,
        "n_core_files_verified": len(verified),
    }


# ---------------------------------------------------------------------------
# 2. Exact Step-Axis Cropped-DPSS Filter (±0, ±7, ±8, ±10, ±15) + Self-Verification
# ---------------------------------------------------------------------------
def build_step_axis_dpss_filter(mask_radius: int, freq: float = F0) -> dict[str, Any]:
    """Build exact 2 x 146 step-axis cropped positive-DPSS WLS filter for [1, t, t^2, cos, sin].

    For mask_radius > 0: drops EVERY dinucleotide step touching any base in `[-mask_radius, +mask_radius]`,
    i.e., drops all half-integer step coordinates `|t_k| <= mask_radius + 0.5`.
    For mask_radius == 0: unmasked full 146-step DPSS WLS (used strictly for cross-mask r^2 reference).
    """
    _check(mask_radius in CROSS_MASK_RADII, f"Unsupported mask_radius={mask_radius}")
    t = T_STEP_146.copy()
    _check(t.size == N_STEPS, f"Expected {N_STEPS} steps, got {t.size}")

    w_full = dpss(N_STEPS, NW=1.0, Kmax=1, sym=True)[0].astype(np.float64)
    if np.mean(w_full) < 0.0:
        w_full = -w_full
    _check(bool(np.all(w_full > 0.0)), "DPSS(146, NW=1.0, K=1) taper must be strictly positive")

    if mask_radius > 0:
        keep = np.abs(t) > (float(mask_radius) + 0.5)
        expected_dropped = 2 * mask_radius + 2
        dsp_mask_rad = float(mask_radius) + 0.5
        protected_bases = 2 * mask_radius + 1
    else:
        keep = np.ones(N_STEPS, dtype=bool)
        expected_dropped = 0
        dsp_mask_rad = 0.0
        protected_bases = 0

    n_kept = int(np.sum(keep))
    n_dropped = int(N_STEPS - n_kept)
    _check(
        n_dropped == expected_dropped,
        f"mask ±{mask_radius}: expected {expected_dropped} dropped steps, got {n_dropped}",
    )

    t_m = t[keep]
    w_m = w_full[keep]
    w_norm = w_m / float(np.sum(w_m))
    sqw = np.sqrt(w_norm)
    u = t_m / 72.5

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

    F5_m = np.linalg.solve(R, Q.T) * sqw[None, :]
    F_cos = np.zeros(N_STEPS, dtype=np.float64)
    F_sin = np.zeros(N_STEPS, dtype=np.float64)
    F_cos[keep] = F5_m[3]
    F_sin[keep] = F5_m[4]

    # Exact verification suite (active under python3 -O)
    if n_dropped > 0:
        _check(float(np.max(np.abs(F_cos[~keep]))) == 0.0, "Non-zero F_cos on masked steps")
        _check(float(np.max(np.abs(F_sin[~keep]))) == 0.0, "Non-zero F_sin on masked steps")

    for col_i, vec in enumerate((np.ones(N_STEPS), t / 72.5, (t / 72.5) ** 2)):
        v_cos = abs(float(np.dot(F_cos, vec)))
        v_sin = abs(float(np.dot(F_sin, vec)))
        _check(v_cos < 1e-13 and v_sin < 1e-13, f"Quadratic null failed col {col_i}: {v_cos}, {v_sin}")

    c_sig = np.cos(2.0 * math.pi * freq * t)
    s_sig = np.sin(2.0 * math.pi * freq * t)
    _check(abs(float(np.dot(F_cos, c_sig)) - 1.0) < 1e-13, "cos impulse recovery failed")
    _check(abs(float(np.dot(F_sin, c_sig))) < 1e-13, "sin leakage on cos impulse failed")
    _check(abs(float(np.dot(F_cos, s_sig))) < 1e-13, "cos leakage on sin impulse failed")
    _check(abs(float(np.dot(F_sin, s_sig)) - 1.0) < 1e-13, "sin impulse recovery failed")

    even_err = float(np.max(np.abs(F_cos - F_cos[::-1])))
    odd_err = float(np.max(np.abs(F_sin + F_sin[::-1])))
    _check(even_err < 1e-14 and odd_err < 1e-14, f"Reflection symmetry error: {even_err}, {odd_err}")

    P_ref = build_masked_gls_matrix(
        T_STEP_146,
        np.array([freq], dtype=np.float64),
        mask_radius=dsp_mask_rad,
        taper="dpss",
        nw=1.0,
    )[:, 0]
    ref_cos_err = float(np.max(np.abs(F_cos - P_ref.real)))
    ref_sin_err = float(np.max(np.abs(F_sin - (-P_ref.imag))))
    _check(ref_cos_err < 1e-13 and ref_sin_err < 1e-13, f"weft_phase.dsp parity error: {ref_cos_err}, {ref_sin_err}")

    rng_t = np.random.default_rng(1000 + mask_radius)

    def _ww_ss_steps(s: np.ndarray) -> np.ndarray:
        w = (s == 0) | (s == 3)
        st = (s == 1) | (s == 2)
        return (w[:-1] & w[1:]).astype(np.float64) - (st[:-1] & st[1:]).astype(np.float64)

    mut_err = 0.0
    if mask_radius > 0:
        seq_a = rng_t.integers(0, 4, size=WIN_L, dtype=np.uint8)
        seq_b = seq_a.copy()
        seq_b[HALF_L - mask_radius : HALF_L + mask_radius + 1] = rng_t.integers(
            0, 4, size=2 * mask_radius + 1, dtype=np.uint8
        )
        ya = _ww_ss_steps(seq_a)
        yb = _ww_ss_steps(seq_b)
        mut_err = max(
            abs(float(np.dot(F_cos, ya) - np.dot(F_cos, yb))),
            abs(float(np.dot(F_sin, ya) - np.dot(F_sin, yb))),
        )
        _check(mut_err < 1e-14, f"Protected-base mutation invariance failed: {mut_err}")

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
        "protected_bases": protected_bases,
        "n_steps_total": N_STEPS,
        "n_steps_dropped": n_dropped,
        "n_steps_kept": n_kept,
        "is_primary_mask": mask_radius == PRIMARY_MASK_RADIUS,
        "is_zero_inspected_outer_check": mask_radius == 15,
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
# 3. W22 v2 Accession Map & Streaming Single-Chromosome FASTA Reader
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

    Hard-refuses sealed chroms at entry & every header.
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
                    break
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
# 4. Load Unified E4_gw Events from `dev_opportunity_v2/dev_events_common_contract.npz`
# ---------------------------------------------------------------------------
def load_dev_events_from_cache(run_chrom_set: frozenset[str]) -> dict[str, Any]:
    """Load pre-verified DEV-only common-contract concordant events from `dev_events_common_contract.npz`.

    Enforces `tol_guard` on every chromosome in the cache and verifies genome-wide E4_gw scope.
    """
    ev_path = CACHE_V2_DIR / "dev_events_common_contract.npz"
    with np.load(ev_path, allow_pickle=False) as z:
        scope = str(z["uniqueness_scope"].item())
        _check(scope == "genome_wide_w22_v2_all_191_contigs", f"Unexpected cache scope: {scope}")
        chrom_names = [str(x) for x in z["chrom_names"].tolist()]
        for c in chrom_names:
            tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        plant_names = [str(x) for x in z["plant_names"].tolist()]
        tissue_names = [str(x) for x in z["tissue_names"].tolist()]
        bio_names = [str(x) for x in z["bio_names"].tolist()]
        cols = [str(x) for x in z["columns"].tolist()]
        expected_cols = [
            "chrom_idx", "center_0based", "tile_500_id", "plant_idx", "bio_idx_or_neg1",
            "n_plants_any", "n_plants_conc", "n_tissues_in_plant_any",
            "flags_bitmask", "elig_bitmask", "left_reads", "right_reads",
        ]
        _check(cols == expected_cols, f"Unexpected columns in dev_events_common_contract.npz: {cols}")
        events = z["events"].copy()

    _check(len(plant_names) == 17, f"Expected 17 active plants, got {len(plant_names)}")
    _check(events.ndim == 2 and events.shape[1] == 12, f"Unexpected events shape: {events.shape}")

    # Filter to requested DEV chroms (first-line guard already verified chrom_names subset of DEV)
    keep_cidx = {i for i, c in enumerate(chrom_names) if c in run_chrom_set}
    ci = events[:, 0]
    row_keep = np.isin(ci, list(keep_cidx))
    events = events[row_keep]

    return {
        "chrom_names": chrom_names,
        "plant_names": plant_names,
        "tissue_names": tissue_names,
        "bio_names": bio_names,
        "events": events,
    }


def _cohort_masks_from_flags(flags: np.ndarray) -> dict[str, np.ndarray]:
    """Exact boolean cohort masks matching `exp_a_blind_opportunity.py` bitmask contract."""
    is_sing = (flags & 1) != 0
    is_mk = (flags & 4) != 0
    is_p99 = (flags & 8) != 0
    is_l75t = (flags & 16) != 0
    is_excl_prim = (flags & 32) != 0
    is_excl_strict = (flags & 64) != 0
    is_ts = (flags & 128) != 0
    is_clean = (~is_mk) & (~is_p99) & (~is_l75t)

    b_all = ~is_excl_prim
    b_ts = b_all & is_ts
    return {
        "bound_B_primary_ts": b_ts,
        "bound_B_primary_all": b_all,
        "bound_B_strict": ~is_excl_strict,
        "singleton_1p1t": is_sing,
        "bound_C_all": np.ones(flags.shape[0], dtype=bool),
        "bound_B_primary_ts_excl_mk": b_ts & (~is_mk),
        "bound_B_primary_ts_clean": b_ts & is_clean,
        "singleton_1p1t_clean": is_sing & is_clean,
    }


# ---------------------------------------------------------------------------
# 5. Distinct 3-mers Helper & BLIND Tile Design Builder (ZERO Observed Coords!)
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


def compute_tile_blind_design(
    packed_seg: np.ndarray,
    elig_mask: np.ndarray,
    pwm_21: np.ndarray,
    filters: dict[int, dict[str, Any]],
    include_unmasked_diag: bool = False,
) -> dict[str, Any] | None:
    """Compute exact step-axis phase features X (masks ±7, ±8, ±10, ±15), 21-bp motif score,
    recoverability score, and expanded 78-col nuisance matrix Z strictly on E4_gw candidates.

    STRUCTURAL BLINDNESS GUARANTEE (Steer 159): This function does NOT accept any observed
    insertion coordinates (`j_obs`). It operates purely on the 646-bp W22 v2 sequence slice
    and the insertion-free genome-wide E4_gw eligibility mask.
    """
    idx_cand = np.flatnonzero(elig_mask)
    m = int(idx_cand.size)
    if m < 2:
        return None

    code = packed_seg & 7
    soft = (packed_seg >> 3) & 1

    is_w = (code == 0) | (code == 3)
    is_s = (code == 1) | (code == 2)
    step_ww = (is_w[:-1] & is_w[1:]).astype(np.float64)
    step_ss = (is_s[:-1] & is_s[1:]).astype(np.float64)
    step_ww_ss = step_ww - step_ss

    radii = CROSS_MASK_RADII if include_unmasked_diag else MASK_RADII
    X_by_mask: dict[int, np.ndarray] = {}
    for mr in radii:
        flt = filters[mr]
        xc = np.convolve(step_ww_ss, flt["F_cos_rev"], mode="valid")[idx_cand]
        xs = np.convolve(step_ww_ss, flt["F_sin_rev"], mode="valid")[idx_cand]
        X_by_mask[mr] = np.column_stack((xc, xs))

    # Steer 156: 21-bp central target motif PWM score & 63 base indicators across [-10, +10]
    # (explicitly includes ±8..±10 shoulder bases whenever ±7 or ±8 is scored!)
    pos_seg = HALF_L + idx_cand
    s_motif = np.zeros(m, dtype=np.float64)
    Z_full = np.empty((m, N_NUIS_FULL), dtype=np.float64)
    col_i = 0
    for pi, off in enumerate(_MOTIF_OFFSETS):
        b = code[pos_seg + off]
        s_motif += pwm_21[pi, b]
        Z_full[:, col_i] = (b == 0).astype(np.float64)
        Z_full[:, col_i + 1] = (b == 1).astype(np.float64)
        Z_full[:, col_i + 2] = (b == 2).astype(np.float64)
        col_i += 3

    Z_full[:, col_i] = s_motif * s_motif
    col_i += 1

    # 147-bp composition cubic + G-frac + WW-frac + SS-frac + distinct 3-mers
    cs_gc = np.concatenate(([0.0], np.cumsum(is_s.astype(np.float64))))
    gc_147 = ((cs_gc[WIN_L:] - cs_gc[:-WIN_L]) / WIN_L)[idx_cand]
    gc_c = gc_147 - 0.5

    cs_g = np.concatenate(([0.0], np.cumsum((code == 2).astype(np.float64))))
    g_147 = ((cs_g[WIN_L:] - cs_g[:-WIN_L]) / WIN_L)[idx_cand]

    cs_ww = np.concatenate(([0.0], np.cumsum(step_ww)))
    cs_ss = np.concatenate(([0.0], np.cumsum(step_ss)))
    ww_147 = ((cs_ww[N_STEPS:] - cs_ww[:-N_STEPS]) / N_STEPS)[idx_cand]
    ss_147 = ((cs_ss[N_STEPS:] - cs_ss[:-N_STEPS]) / N_STEPS)[idx_cand]

    d3_147 = (_distinct_3mers_window(code, WIN_L)[idx_cand]).astype(np.float64) / 64.0

    # Immediate 31-bp junction flank recoverability covariates matching E4_gw:
    # Left [c-35, c-4) starts at HALF_L - 35 = 38; Right [c+5, c+36) starts at HALF_L + 5 = 78.
    cs_soft = np.concatenate(([0.0], np.cumsum(soft.astype(np.float64))))
    soft_147 = ((cs_soft[WIN_L:] - cs_soft[:-WIN_L]) / WIN_L)[idx_cand]

    l_start = HALF_L - (4 + K_FLANK_RECOV)  # 38
    r_start = HALF_L + 5                    # 78
    soft_31 = (cs_soft[K_FLANK_RECOV:] - cs_soft[:-K_FLANK_RECOV]) / K_FLANK_RECOV
    soft_L = soft_31[l_start : l_start + TILE_BP][idx_cand]
    soft_R = soft_31[r_start : r_start + TILE_BP][idx_cand]

    gc_31 = (cs_gc[K_FLANK_RECOV:] - cs_gc[:-K_FLANK_RECOV]) / K_FLANK_RECOV
    gc_L = gc_31[l_start : l_start + TILE_BP][idx_cand]
    gc_R = gc_31[r_start : r_start + TILE_BP][idx_cand]

    d3_31 = _distinct_3mers_window(code, K_FLANK_RECOV).astype(np.float64) / float(K_FLANK_RECOV - 2)
    d3_L = d3_31[l_start : l_start + TILE_BP][idx_cand]
    d3_R = d3_31[r_start : r_start + TILE_BP][idx_cand]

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
# 6. Exact Residual Fisher Information & Cross-Mask r^2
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
    """Compute exact absolute I_0, I_res, and within-mask lambda_min(I_0^{-1/2} I_res I_0^{-1/2}).

    Note (Steer 161): `retained_frac` and `lambda_min_exact_subspace` measure ONLY within-mask
    nuisance-projection collinearity, NOT the information cost of widening the mask (which is
    measured separately by within-tile cross-mask `r^2`).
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
        Iz_pinv_Izx = (Vz * inv_eig_z[None, :]) @ (Vz.T @ I_xz.T)
    else:
        Iz_pinv_Izx = np.zeros((I_zz.shape[0], 2), dtype=np.float64)

    I_res = I0 - I_xz @ Iz_pinv_Izx
    I_res = 0.5 * (I_res + I_res.T)

    i0_cos = float(I0[0, 0])
    ires_cos = float(I_res[0, 0])
    ret_cos = ires_cos / max(i0_cos, 1e-15)

    i0_sin = float(I0[1, 1])
    ires_sin = float(I_res[1, 1])
    ret_sin = ires_sin / max(i0_sin, 1e-15)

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

    i_res_cos_per_unif_sd2 = ires_cos / max(float(var_x_unif[0]), 1e-15)
    i_res_cos_per_p_sd2 = ires_cos / max(float(var_x_p[0]), 1e-15)
    i0_cos_per_unif_sd2 = i0_cos / max(float(var_x_unif[0]), 1e-15)

    return {
        "n_eligible_events": int(n_events),
        "nuisance_cols": int(I_zz.shape[0]),
        "nuisance_rank_identified": rank_z,
        "nuisance_cond_identified": round(cond_z, 2) if math.isfinite(cond_z) else None,
        "I0_abs_2x2": [
            [round(float(I0[0, 0]), 4), round(float(I0[0, 1]), 4)],
            [round(float(I0[1, 0]), 4), round(float(I0[1, 1]), 4)],
        ],
        "I_res_abs_2x2": [
            [round(float(I_res[0, 0]), 4), round(float(I_res[0, 1]), 4)],
            [round(float(I_res[1, 0]), 4), round(float(I_res[1, 1]), 4)],
        ],
        "cos_1df": {
            "I0_abs": round(i0_cos, 4),
            "I_res_abs": round(ires_cos, 4),
            "within_mask_nuisance_retained_frac": round(ret_cos, 6),
            "within_tile_sd_p": round(math.sqrt(max(float(var_x_p[0]), 0.0)), 6),
            "within_tile_sd_unif": round(math.sqrt(max(float(var_x_unif[0]), 0.0)), 6),
            "I0_equiv_events_at_unif_sd": round(i0_cos_per_unif_sd2, 2),
            "I_res_equiv_events_at_unif_sd": round(i_res_cos_per_unif_sd2, 2),
            "I_res_equiv_events_at_p_sd": round(i_res_cos_per_p_sd2, 2),
        },
        "sin_1df": {
            "I0_abs": round(i0_sin, 4),
            "I_res_abs": round(ires_sin, 4),
            "within_mask_nuisance_retained_frac": round(ret_sin, 6),
        },
        "two_df": {
            "I0_eigs_abs": [round(float(eig0_sorted[0]), 4), round(float(eig0_sorted[1]), 4)],
            "I_res_eigs_abs": [round(float(eig_res[0]), 4), round(float(eig_res[1]), 4)],
            "lambda_min_within_mask_nuisance_retention": round(float(eig_R[0]), 6),
            "lambda_max_within_mask_nuisance_retention": round(float(eig_R[1]), 6),
            "stage1_ratio_of_separate_minima": round(stage1_ratio_min, 6),
            "stage1_ratio_of_separate_maxima": round(stage1_ratio_max, 6),
        },
        "_gamma_hat": Iz_pinv_Izx,
    }


def summarize_cross_mask_r2(cov_cos: np.ndarray, cov_sin: np.ndarray, total_weight: float) -> dict[str, Any]:
    """Convert accumulated within-tile cross-mask covariance matrices into exact pairwise r^2."""
    n_m = len(CROSS_MASK_RADII)
    labels = [f"mask_pm{mr}" for mr in CROSS_MASK_RADII]

    def _mat_to_r2(C: np.ndarray) -> dict[str, Any]:
        diag = np.diag(C)
        r2_mat = np.zeros((n_m, n_m), dtype=np.float64)
        for i in range(n_m):
            for j in range(n_m):
                den = diag[i] * diag[j]
                r2_mat[i, j] = (C[i, j] * C[i, j]) / den if den > 1e-30 else 0.0
        var_per_unit = {labels[i]: round(float(diag[i] / max(total_weight, 1e-15)), 6) for i in range(n_m)}
        idx7 = CROSS_MASK_RADII.index(7)
        idx10 = CROSS_MASK_RADII.index(10)
        idx0 = CROSS_MASK_RADII.index(0)
        return {
            "mean_within_tile_var": var_per_unit,
            "r2_vs_mask_pm7": {labels[i]: round(float(r2_mat[idx7, i]), 4) for i in range(n_m)},
            "r2_vs_mask_pm10": {labels[i]: round(float(r2_mat[idx10, i]), 4) for i in range(n_m)},
            "r2_vs_unmasked_pm0": {labels[i]: round(float(r2_mat[idx0, i]), 4) for i in range(n_m)},
            "pairwise_r2_matrix": {
                labels[i]: {labels[j]: round(float(r2_mat[i, j]), 4) for j in range(n_m)}
                for i in range(n_m)
            },
        }

    return {
        "masks_bp": list(CROSS_MASK_RADII),
        "total_weight": round(float(total_weight), 2),
        "cos": _mat_to_r2(cov_cos),
        "sin": _mat_to_r2(cov_sin),
    }


# ---------------------------------------------------------------------------
# 7. Multi-Chromosome Spatial ACF Helpers (Never Bridge Across Chromosomes!)
# ---------------------------------------------------------------------------
class StreamingPooledACF:
    """Memory-lean exact streaming pooled & per-chrom spatial ACF (zero cross-chrom bridging).

    Produces numerically identical output to `pooled_series_acf` without keeping dense 20-bp
    arrays for all 4 chromosomes in RAM simultaneously.
    """

    def __init__(self, lags_steps: tuple[int, ...], step_bp: int) -> None:
        self.lags_steps = lags_steps
        self.step_bp = step_bp
        self.per_chr_stats: dict[str, dict[str, Any]] = {}
        self.tot_n = 0
        self.tot_sum = 0.0
        self.tot_ss = 0.0

    def add_chrom(self, chrom: str, arr: np.ndarray) -> None:
        a = np.asarray(arr, dtype=np.float64)
        n = int(a.size)
        s1 = float(np.sum(a))
        s2 = float(np.dot(a, a))
        mu_c = s1 / max(n, 1)
        var_c = max((s2 / max(n, 1)) - mu_c * mu_c, 0.0)
        z_c = a - mu_c

        self.tot_n += n
        self.tot_sum += s1
        self.tot_ss += s2

        lag_prod: dict[int, float] = {}
        lag_sum_l: dict[int, float] = {}
        lag_sum_r: dict[int, float] = {}
        per_chr_r: dict[str, float | None] = {}
        for k in self.lags_steps:
            lbl = f"lag_{k * self.step_bp}bp"
            if k >= n:
                per_chr_r[lbl] = None
                continue
            pair_n = float(n - k)
            dot_raw = float(np.dot(a[:-k], a[k:]))
            lag_prod[k] = dot_raw
            lag_sum_l[k] = float(np.sum(a[:-k]))
            lag_sum_r[k] = float(np.sum(a[k:]))
            if var_c > 1e-15:
                per_chr_r[lbl] = round(float(np.dot(z_c[:-k], z_c[k:])) / (pair_n * var_c), 5)
            else:
                per_chr_r[lbl] = None

        self.per_chr_stats[chrom] = {
            "n": n,
            "lag_prod": lag_prod,
            "lag_sum_l": lag_sum_l,
            "lag_sum_r": lag_sum_r,
            "per_chr_r": per_chr_r,
        }

    def finalize(self) -> dict[str, Any]:
        mu = self.tot_sum / max(self.tot_n, 1)
        var_glob = max((self.tot_ss / max(self.tot_n, 1)) - mu * mu, 0.0)
        pooled: dict[str, float | None] = {}
        per_chr = {c: self.per_chr_stats[c]["per_chr_r"] for c in sorted(self.per_chr_stats)}
        for k in self.lags_steps:
            lbl = f"lag_{k * self.step_bp}bp"
            num_pool = 0.0
            den_pool = 0.0
            for c, st in self.per_chr_stats.items():
                if k not in st["lag_prod"]:
                    continue
                pair_n = float(st["n"] - k)
                cov_sum = st["lag_prod"][k] - mu * (st["lag_sum_l"][k] + st["lag_sum_r"][k]) + pair_n * mu * mu
                num_pool += cov_sum
                den_pool += pair_n * var_glob
            pooled[lbl] = round(num_pool / den_pool, 5) if den_pool > 1e-15 else None
        return {"pooled_dev": pooled, "per_chrom": per_chr}


def pooled_series_acf(
    series_by_chrom: dict[str, np.ndarray],
    lags_steps: tuple[int, ...],
    step_bp: int,
    masks_by_chrom: dict[str, np.ndarray] | None = None,
) -> dict[str, Any]:
    """Compute per-chromosome and pooled-DEV spatial ACF across given step lags without bridging chroms."""
    tot_n = 0
    tot_sum = 0.0
    for c, arr in series_by_chrom.items():
        v = arr[masks_by_chrom[c]] if masks_by_chrom is not None else arr
        tot_n += int(v.size)
        tot_sum += float(np.sum(v))
    mu = tot_sum / max(tot_n, 1)

    tot_ss = 0.0
    for c, arr in series_by_chrom.items():
        v = arr[masks_by_chrom[c]] if masks_by_chrom is not None else arr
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
    """Compute strictly sequence-only base-level ACF of exact step-axis x_cos (±10) and 147-bp GC."""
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
# 8. Block Stabilization, 5-Offset Sensitivity, Dependent-Score Oracle, Thinning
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
    tile_uniq_counts: np.ndarray,
    tile_info_cos: np.ndarray,
    mc_block_stats: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Compute occupied blocks, count/uniq-coord/info Kish N_eff, and (optional) code-check DEFF."""
    tot_info = float(np.sum(tile_info_cos))
    n_tiles = len(tile_keys)

    rows: list[dict[str, Any]] = []
    for B in BLOCK_SIZES_BP:
        scale = B // TILE_BP
        _check(B % TILE_BP == 0 and scale >= 1, f"Block size {B} must be multiple of {TILE_BP}")
        blk_map: dict[tuple[str, int], int] = {}
        blk_idx = np.empty(n_tiles, dtype=np.int32)
        for i, (c, tid) in enumerate(tile_keys):
            bk = (c, tid // scale)
            bid = blk_map.get(bk)
            if bid is None:
                bid = len(blk_map)
                blk_map[bk] = bid
            blk_idx[i] = bid
        n_blk = len(blk_map)

        blk_k = np.bincount(blk_idx, weights=tile_counts, minlength=n_blk)
        blk_u = np.bincount(blk_idx, weights=tile_uniq_counts, minlength=n_blk)
        blk_info = np.bincount(blk_idx, weights=tile_info_cos, minlength=n_blk)

        neff_k = kish_neff(blk_k)
        neff_u = kish_neff(blk_u)
        neff_i = kish_neff(blk_info)

        s_info = np.sort(blk_info)[::-1]
        top1_n = max(1, int(0.01 * n_blk))
        top1_share = float(np.sum(s_info[:top1_n]) / max(tot_info, 1e-15))
        top10_share = float(np.sum(s_info[: min(10, n_blk)]) / max(tot_info, 1e-15))

        row: dict[str, Any] = {
            "block_bp": B,
            "n_occupied_blocks": n_blk,
            "neff_count_kish": round(neff_k, 1),
            "neff_uniq_coord_kish": round(neff_u, 1),
            "neff_info_kish": round(neff_i, 1),
            "top_1pct_block_info_share": round(top1_share, 4),
            "top_10_block_info_share": round(top10_share, 4),
            "clears_5000_occupied": n_blk >= 5000,
            "clears_5000_neff_count": neff_k >= 5000.0,
            "clears_5000_neff_uniq_coord": neff_u >= 5000.0,
            "clears_5000_neff_info": neff_i >= 5000.0,
        }

        if mc_block_stats is not None:
            _check(
                mc_block_stats["n_blocks"][B] == n_blk,
                f"Block count mismatch in streaming MC stats for B={B}: {mc_block_stats['n_blocks'][B]} vs {n_blk}",
            )
            var_indep_ws = mc_block_stats["var_indep_ws"]
            var_indep_st = mc_block_stats["var_indep_st"]
            sum_u_st = mc_block_stats["sum_u_st"]
            var_cl_ws = mc_block_stats["var_cl_ws"][B]
            var_cl_st = mc_block_stats["var_cl_st"][B]
            sum_U_st = mc_block_stats["sum_U_st"][B]

            deff_ws = var_cl_ws / np.maximum(var_indep_ws, 1e-30)
            deff_st = var_cl_st / np.maximum(var_indep_st, 1e-30)

            var_cl_st_cent = np.maximum(var_cl_st - (sum_U_st * sum_U_st) / max(float(n_blk), 1.0), 0.0)
            var_in_st_cent = np.maximum(var_indep_st - (sum_u_st * sum_u_st) / max(float(n_tiles), 1.0), 1e-30)
            deff_st_cent = var_cl_st_cent / var_in_st_cent

            # Steer 157: explicitly relabeled strictly as score-aggregation code check!
            row["score_aggregation_code_check_indep_tile_deff_wellspec"] = {
                "note": "Independent per-tile draws (E[DEFF]=1 by construction): code-aggregation check ONLY, NOT evidence of genomic independence.",
                "mean": round(float(np.mean(deff_ws)), 4),
                "sd": round(float(np.std(deff_ws, ddof=1)), 4),
                "p05": round(float(np.percentile(deff_ws, 5)), 4),
                "p95": round(float(np.percentile(deff_ws, 95)), 4),
            }
            row["score_aggregation_code_check_indep_tile_deff_stress"] = {
                "note": "Independent per-tile misspecified-nuisance draws (E[DEFF]=1 by construction): code-aggregation check ONLY.",
                "mean_uncentered": round(float(np.mean(deff_st)), 4),
                "mean_centered": round(float(np.mean(deff_st_cent)), 4),
                "sd_centered": round(float(np.std(deff_st_cent, ddof=1)), 4),
                "p05_centered": round(float(np.percentile(deff_st_cent, 5)), 4),
                "p95_centered": round(float(np.percentile(deff_st_cent, 95)), 4),
            }

        rows.append(row)
    return rows


def evaluate_block_offset_sensitivity(
    tile_keys: list[tuple[str, int]],
    tile_counts: np.ndarray,
    tile_info_cos: np.ndarray,
) -> list[dict[str, Any]]:
    """Evaluate 5-offset phase sensitivity (`offset = 0, B/5, 2B/5, 3B/5, 4B/5`) across block sizes."""
    rows: list[dict[str, Any]] = []
    for B in OFFSET_BLOCK_SIZES_BP:
        scale = B // TILE_BP
        step_tiles = scale // N_BLOCK_OFFSETS
        _check(scale % N_BLOCK_OFFSETS == 0, f"B={B} tiles ({scale}) must be divisible by {N_BLOCK_OFFSETS}")
        occ_list: list[int] = []
        cnt_list: list[float] = []
        inf_list: list[float] = []
        for oi in range(N_BLOCK_OFFSETS):
            shift_t = oi * step_tiles
            bk_c: dict[tuple[str, int], float] = defaultdict(float)
            bk_i: dict[tuple[str, int], float] = defaultdict(float)
            for idx, (c, tid) in enumerate(tile_keys):
                bk = (c, (tid + shift_t) // scale)
                bk_c[bk] += float(tile_counts[idx])
                bk_i[bk] += float(tile_info_cos[idx])
            occ_list.append(len(bk_c))
            cnt_list.append(round(kish_neff(np.asarray(list(bk_c.values()), dtype=np.float64)), 1))
            inf_list.append(round(kish_neff(np.asarray(list(bk_i.values()), dtype=np.float64)), 1))
        rows.append({
            "block_bp": B,
            "n_offsets": N_BLOCK_OFFSETS,
            "offsets_bp": [oi * step_tiles * TILE_BP for oi in range(N_BLOCK_OFFSETS)],
            "occupied_min_max": [min(occ_list), max(occ_list)],
            "neff_count_kish_per_offset": cnt_list,
            "neff_count_kish_min_max": [min(cnt_list), max(cnt_list)],
            "neff_info_kish_per_offset": inf_list,
            "neff_info_kish_min_max": [min(inf_list), max(inf_list)],
            "all_offsets_below_5000_count_kish": all(v < 5000.0 for v in cnt_list),
            "all_offsets_below_5000_info_kish": all(v < 5000.0 for v in inf_list),
        })
    return rows


def run_dependent_score_oracle_steer157(
    cohort_name: str,
    tile_keys: list[tuple[str, int]],
    tile_counts: np.ndarray,
    tile_c2_sums: np.ndarray,
    tile_unit_vars: np.ndarray,
    n_draws: int = N_ORACLE_DRAWS,
    seed: int = 2026157,
) -> dict[str, Any]:
    """Steer 157 [BLOCKING] Failing Dependent-Score Oracle.

    Injects exact shared-coordinate coupling (matching the cohort's real `sum(c^2)/sum(c)`
    coordinate multiplicity) PLUS shared 50-kb genomic-block correlation (`rho_50kb`), proving:
      1. Naive event-level Fisher variance FAILS (`DEFF >= sum(c^2)/sum(c)`, inflated Type-I error).
      2. Naive 500-bp tile-level variance FAILS under 50-kb block correlation (`DEFF > 1.28`,
         inflated Type-I error at nominal alpha=0.05).
      3. `100-kb` block clustering absorbs both shared-coordinate coupling and 50-kb block
         correlation cleanly (`Var_true / E[V_100kb] ~ 1.00`, nominal ~5% Type-I error).

    Mathematical exactness: inside each 500-bp tile `s` (nested in a 50-kb domain `g(s)`),
    with per-coordinate draw `z_j = sqrt(v_s) * (sqrt(rho_blk)*eta_{g(s)} + sqrt(1-rho_blk)*eps_j)`
    and `c_j` plant-events sharing exact coordinate `j`:
      `u_s = sum_{j in s} c_j z_j  =d  sqrt(v_s) * (k_s * sqrt(rho_blk) * eta_{g(s)} + sqrt(c2_s*(1-rho_blk)) * eps_s)`.
    """
    rng = np.random.default_rng(seed)
    n_tiles = len(tile_keys)
    k_s = np.asarray(tile_counts, dtype=np.float64)
    c2_s = np.asarray(tile_c2_sums, dtype=np.float64)
    v_s = np.asarray(tile_unit_vars, dtype=np.float64)
    sq_v = np.sqrt(np.maximum(v_s, 0.0))

    tot_k = float(np.sum(k_s))
    tot_c2 = float(np.sum(c2_s))
    mult_c2_over_c = tot_c2 / max(tot_k, 1.0)
    V_naive_event = float(np.sum(k_s * v_s))  # Fisher info assuming independent events!

    # Pre-build cluster indices for 100-kb blocks (primary) and 25-kb / 50-kb blocks
    def _build_blk_idx(block_bp: int, shift_bp: int = 0) -> tuple[np.ndarray, int]:
        scale = block_bp // TILE_BP
        sh_t = shift_bp // TILE_BP
        bmap: dict[tuple[str, int], int] = {}
        bidx = np.empty(n_tiles, dtype=np.int32)
        for i, (c, tid) in enumerate(tile_keys):
            bk = (c, (tid + sh_t) // scale)
            bid = bmap.get(bk)
            if bid is None:
                bid = len(bmap)
                bmap[bk] = bid
            bidx[i] = bid
        return bidx, len(bmap)

    blk100_idx, n_blk100 = _build_blk_idx(100_000, 0)
    blk50_aligned_idx, n_blk50_al = _build_blk_idx(50_000, 0)
    blk50_shifted_idx, n_blk50_sh = _build_blk_idx(50_000, 25_000)

    scenarios = (
        ("S0_indep_events_control", 0.0, False, 0, "Independent events (sanity check; all estimators nominal)"),
        ("S1_shared_coord_only_rho0", 0.0, True, 0, "Exact real shared-coordinate coupling only (rho_50kb=0): naive event variance FAILS"),
        ("S2_shared_coord_plus_50kb_rho0p05_aligned", 0.05, True, 0, "Real shared-coord + aligned 50-kb block correlation (rho=0.05): naive event & tile FAIL; 100-kb PASS"),
        ("S3_shared_coord_plus_50kb_rho0p10_aligned", 0.10, True, 0, "Real shared-coord + aligned 50-kb block correlation (rho=0.10): naive event & tile FAIL; 100-kb PASS"),
        ("S4_shared_coord_plus_50kb_rho0p05_shifted25kb", 0.05, True, 25_000, "Real shared-coord + boundary-straddling (+25-kb shifted) 50-kb correlation (rho=0.05)"),
    )

    out_scenarios: dict[str, Any] = {}
    z_crit = 1.959963984540054

    for sname, rho_blk, use_shared_coord, shift_bp, desc in scenarios:
        # Process in chunks of 200 draws to keep peak RAM < 100 MB
        chunk = 200
        S_tot_all = np.empty(n_draws, dtype=np.float64)
        V_tile_all = np.empty(n_draws, dtype=np.float64)
        V_100k_all = np.empty(n_draws, dtype=np.float64)

        dom_idx, n_dom = (blk50_shifted_idx, n_blk50_sh) if shift_bp > 0 else (blk50_aligned_idx, n_blk50_al)
        coord_var_factor = c2_s if use_shared_coord else k_s
        sd_indep = sq_v * np.sqrt(np.maximum(coord_var_factor * (1.0 - rho_blk), 0.0))
        sd_blk = sq_v * k_s * math.sqrt(rho_blk) if rho_blk > 0.0 else None

        for d0 in range(0, n_draws, chunk):
            d1 = min(n_draws, d0 + chunk)
            m_d = d1 - d0
            u = rng.standard_normal((n_tiles, m_d)) * sd_indep[:, None]
            if sd_blk is not None:
                eta = rng.standard_normal((n_dom, m_d))
                u += eta[dom_idx] * sd_blk[:, None]

            S_tot_all[d0:d1] = np.sum(u, axis=0)
            V_tile_all[d0:d1] = np.sum(u * u, axis=0)
            U100 = np.zeros((n_blk100, m_d), dtype=np.float64)
            np.add.at(U100, blk100_idx, u)
            V_100k_all[d0:d1] = np.sum(U100 * U100, axis=0)

        emp_var_S = float(np.var(S_tot_all, ddof=1))
        mean_V_tile = float(np.mean(V_tile_all))
        mean_V_100k = float(np.mean(V_100k_all))

        deff_true_vs_naive_event = emp_var_S / max(V_naive_event, 1e-30)
        deff_true_vs_tile = emp_var_S / max(mean_V_tile, 1e-30)
        deff_100k_vs_tile_mean = float(np.mean(V_100k_all / np.maximum(V_tile_all, 1e-30)))
        deff_100k_vs_naive_event_mean = mean_V_100k / max(V_naive_event, 1e-30)
        var_ratio_true_over_100k = emp_var_S / max(mean_V_100k, 1e-30)

        t1_naive_event = float(np.mean(np.abs(S_tot_all / math.sqrt(max(V_naive_event, 1e-30))) > z_crit))
        t1_naive_tile = float(np.mean(np.abs(S_tot_all / np.sqrt(np.maximum(V_tile_all, 1e-30))) > z_crit))
        t1_cluster_100k = float(np.mean(np.abs(S_tot_all / np.sqrt(np.maximum(V_100k_all, 1e-30))) > z_crit))

        out_scenarios[sname] = {
            "description": desc,
            "rho_50kb": rho_blk,
            "shared_coord_coupling_active": use_shared_coord,
            "domain_shift_bp": shift_bp,
            "n_oracle_draws": n_draws,
            "V_naive_event_fisher": round(V_naive_event, 4),
            "empirical_true_var_S_tot": round(emp_var_S, 4),
            "mean_V_tile_500bp": round(mean_V_tile, 4),
            "mean_V_cluster_100kb": round(mean_V_100k, 4),
            "true_var_over_naive_event_DEFF": round(deff_true_vs_naive_event, 4),
            "true_var_over_tile_DEFF": round(deff_true_vs_tile, 4),
            "mean_cluster100k_over_tile_DEFF": round(deff_100k_vs_tile_mean, 4),
            "mean_cluster100k_over_naive_event_DEFF": round(deff_100k_vs_naive_event_mean, 4),
            "true_var_over_cluster100k_ratio": round(var_ratio_true_over_100k, 4),
            "type1_err_alpha05_naive_event": round(t1_naive_event, 4),
            "type1_err_alpha05_naive_tile_500bp": round(t1_naive_tile, 4),
            "type1_err_alpha05_cluster_100kb": round(t1_cluster_100k, 4),
        }

    # Explicit oracle-fail verification checks (active under python3 -O!)
    s2 = out_scenarios["S2_shared_coord_plus_50kb_rho0p05_aligned"]
    _check(
        s2["true_var_over_tile_DEFF"] > 1.28 and s2["true_var_over_naive_event_DEFF"] > 1.28,
        f"Dependent-score oracle S2 failed to trigger DEFF > 1.28: {s2}",
    )
    _check(
        s2["type1_err_alpha05_naive_tile_500bp"] > 0.08,
        f"Dependent-score oracle S2 naive tile Type-I error did not inflate: {s2}",
    )
    _check(
        0.03 <= s2["type1_err_alpha05_cluster_100kb"] <= 0.075,
        f"Dependent-score oracle S2 100-kb clustering failed calibration: {s2}",
    )

    return {
        "cohort": cohort_name,
        "n_tiles": n_tiles,
        "total_events_sum_c": int(round(tot_k)),
        "total_sum_c2": int(round(tot_c2)),
        "exact_coord_variance_multiplier_sum_c2_over_sum_c": round(mult_c2_over_c, 5),
        "n_oracle_draws": n_draws,
        "seed": seed,
        "oracle_fail_verified": True,
        "scenarios": out_scenarios,
    }


def evaluate_greedy_thinning(
    elig_positions_by_chrom: dict[str, np.ndarray],
    tile_unit_info: dict[tuple[str, int], float],
    total_events: int,
    total_info: float,
) -> list[dict[str, Any]]:
    """Evaluate greedy spatial thinning across D_min in {500 bp..10 kb} over 5 seeds."""
    rows: list[dict[str, Any]] = []
    for d_min in THIN_RADII_BP:
        seed_kept: list[int] = []
        seed_tiles: list[int] = []
        seed_info_sum: list[float] = []
        seed_neff_thin: list[float] = []
        seed_neff_100k: list[float] = []

        for sd in range(N_THIN_SEEDS):
            kept_events = 0
            kept_tiles: set[tuple[str, int]] = set()
            kept_tile_info: dict[tuple[str, int], float] = defaultdict(float)
            kept_block100k: Counter[tuple[str, int]] = Counter()
            for ci, c in enumerate(sorted(elig_positions_by_chrom)):
                pos = elig_positions_by_chrom[c]
                if pos.size == 0:
                    continue
                thinned = greedy_thin_positions(pos, min_dist=d_min, seed=202600 + sd * 10000 + ci * 100 + d_min)
                kept_events += int(thinned.size)
                for p in thinned:
                    tid = int(p) // TILE_BP
                    tk = (c, tid)
                    kept_tiles.add(tk)
                    kept_tile_info[tk] += tile_unit_info.get(tk, 0.0)
                    kept_block100k[(c, int(p) // 100_000)] += 1

            info_vals = np.asarray(list(kept_tile_info.values()), dtype=np.float64)
            seed_kept.append(kept_events)
            seed_tiles.append(len(kept_tiles))
            seed_info_sum.append(float(np.sum(info_vals)))
            seed_neff_thin.append(kish_neff(info_vals))
            seed_neff_100k.append(kish_neff(np.asarray(list(kept_block100k.values()), dtype=np.float64)))

        rows.append({
            "d_min_bp": d_min,
            "n_seeds": N_THIN_SEEDS,
            "thinned_unique_events_seed0": seed_kept[0],
            "thinned_unique_events_min_max": [min(seed_kept), max(seed_kept)],
            "thinned_occupied_500bp_tiles_seed0": seed_tiles[0],
            "event_retention_frac_seed0": round(seed_kept[0] / max(total_events, 1), 4),
            "info_cos_retained_abs_seed0": round(seed_info_sum[0], 4),
            "info_cos_retention_frac_seed0": round(seed_info_sum[0] / max(total_info, 1e-15), 4),
            "neff_info_across_thinned_units_seed0": round(seed_neff_thin[0], 1),
            "neff_100kb_blocks_after_thin_seed0": round(seed_neff_100k[0], 1),
            "neff_100kb_blocks_after_thin_min_max": [round(min(seed_neff_100k), 1), round(max(seed_neff_100k), 1)],
            "all_seeds_clear_5000_100kb_after_thin": all(v >= 5000.0 for v in seed_neff_100k),
        })
    return rows


# ---------------------------------------------------------------------------
# 9. Programmatic Governance Markdown Generator (ZERO Hard-Coded Literals)
# ---------------------------------------------------------------------------
def render_governance_markdown(rep: dict[str, Any]) -> str:
    """Render `docs/tol_exp_a_neff_governance.md` 100% programmatically from computed JSON."""
    lines: list[str] = []
    meta = rep["metadata"]
    cache = rep["dev_opportunity_v2_cache_verification"]
    elig = rep["unified_e4_gw_cohorts"]
    pwm = rep["motif_21bp_empirical_pm10"]
    flts = rep["step_axis_dpss_filters"]
    cm = rep["cross_mask_r2_efficiency_steer161"]
    info = rep["residual_fisher_information"]
    neff = rep["spatial_dependence_and_neff"]
    oracle = rep["dependent_score_oracle_steer157"]
    plants = rep["plant_level_concentration"]
    gov = rep["governance_decision_steer154"]

    lines.append("# Experiment A (Maize *Mu*) — Order 1 Blinded Residual Information & `5,000`-Unit Governance Audit (Unified Genome-Wide `31-mer E4_gw`)")
    lines.append("")
    lines.append(f"**Generated UTC:** `{meta['generated_utc']}`  ")
    lines.append(f"**Script:** [`investigations/tree_of_life/exp_a_blind_neff_info.py`](../investigations/tree_of_life/exp_a_blind_neff_info.py)  ")
    lines.append(f"**Source JSON:** [`results/tol_exp_a_blind_neff_info.json`](../results/tol_exp_a_blind_neff_info.json)  ")
    lines.append(f"**Frozen Corduroy `.so` SHA256:** `{meta['frozen_corduroy_so_sha256']}`  ")
    lines.append(f"**Eligibility Contract (Steer 153):** Unified genome-wide `31-mer E4_gw` (`{cache['uniqueness_scope']}`), read directly from `dev_opportunity_v2/` (`{cache['n_core_files_verified']}/5` core `.npz` SHA256 hashes verified against `results/tol_exp_a_blind_opportunity.json`).  ")
    lines.append(f"**Split Lock:** `DEV` = `{', '.join(meta['dev_chroms'])}` ONLY (`VAL_DEV` `{', '.join(meta['val_dev_chroms_sealed'])}` and `VAULT_FINAL` `{', '.join(meta['vault_final_chroms_sealed'])}` sealed; `0` held-out event rows read; `{cache['split_lock_from_opportunity_json'].get('held_out_event_rows_skipped_by_guard', 0):,}` sealed rows skipped during cache construction).  ")
    lines.append(f"**Blindness & Mask Disclosure (Steers 156 & 159):** `real_10p3bp_phase_outcomes_read = {meta['real_10p3bp_phase_outcomes_read']}`. Observed coordinates `j_obs` are read only in Pass A (for tile/cohort counts, coordinate multiplicity, thinning/ACF distances, and internal `[-10, +10]` PWM), raw parsed event arrays are deleted immediately after Pass A, and `j_obs` are NEVER passed to `compute_tile_blind_design` or any phase-projection / scoring function. Because `exp_a_blind_opportunity.py` previously reported per-offset base composition across `[-15, +15]` (`per_offset_pm15`), **`±10 bp` (`124/146` interior steps)** is adopted as the O.J.R.-authorized primary mask alongside `±7`, `±8`, and **`±15 bp` (`114/146` steps, zero-inspected outer check)**.  ")
    lines.append(f"**Compute Profile:** `chr10` timed first (`{meta['chr10_benchmark']['runtime_sec']:.2f}s`, `chr10`-only Pass A RSS `{meta['chr10_benchmark']['pass_a_rss_gb']:.4f} GB`); full 4-chrom `DEV` run `{meta['total_runtime_sec']:.2f}s`, peak RSS `{meta['peak_rss_gb_decimal']:.4f} GB` (`<= {meta['max_threads']}` threads, strictly `< 1.5 GB` ceiling).")
    lines.append("")
    lines.append("---")
    lines.append("")

    # Section 1: Unified E4_gw Cache Verification & Five-Cohort Summary
    lines.append("## 1. Unified Genome-Wide `31-mer E4_gw` Cache Verification & Five-Cohort Contract (Steer 153)")
    lines.append("")
    lines.append(
        f"All governance metrics below share the **exact same genome-wide `31-mer E4_gw` eligibility rule** used by Order 4 (`dev_opportunity_v2/`). "
        f"The old discordant `25-mer` chr-unique Pass A has been removed, and the former `lineage_all` label is explicitly renamed **`bound_C_all`** "
        f"(`{elig['cohorts']['bound_C_all']['raw_events']:,}` raw / `{elig['cohorts']['bound_C_all']['e4_gw_eligible_events']:,}` `E4_gw`)."
    )
    lines.append("")
    lines.append("| Verified `dev_opportunity_v2/` Core Cache File | Bytes | SHA256 (Matched to `tol_exp_a_blind_opportunity.json`) |")
    lines.append("|---|---:|---|")
    for fname, fmeta in cache["verified_core_files"].items():
        lines.append(f"| `{fname}` | {fmeta['bytes']:,} | `{fmeta['sha256']}` |")
    lines.append("")

    lines.append("| Cohort (`E4_gw` Same-Sample Both Borders) | Raw `DEV` Events | `E4_gw` Eligible Events (`m>=2`) | `E4_gw` Rate | Unique `E4_gw` Coords | Shared-Coord Event Frac | `sum(c^2)/sum(c)` Var Multiplier | Active `500-bp` Tiles |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for cn in ALL_COHORTS:
        ec = elig["cohorts"][cn]
        lines.append(
            f"| `{cn}` | {ec['raw_events']:,} | **{ec['e4_gw_eligible_events']:,}** | {ec['e4_gw_rate']*100:.2f}% | "
            f"{ec['unique_coords_e4_gw']:,} | {ec['frac_events_at_shared_coords']*100:.2f}% | "
            f"{ec['variance_multiplier_sum_c2_over_sum_c']:.5f} | {ec['active_500bp_tiles_e4_gw']:,} |"
        )
    lines.append("")
    c_all = elig["candidate_space_union_active_tiles"]
    lines.append(
        f"- **Candidate-site space across `{c_all['n_union_active_tiles']:,}` union active `500-bp` `DEV` tiles (`{c_all['total_positions']:,}` bp):** "
        f"`{c_all['e4_gw_eligible_positions']:,}` genome-wide `E4_gw`-eligible candidate positions (`{c_all['e4_gw_eligible_frac']*100:.2f}%`; median `{c_all['eligible_cands_per_tile_median']}` per tile, p10–p90 `{c_all['eligible_cands_per_tile_p10_p90'][0]}–{c_all['eligible_cands_per_tile_p10_p90'][1]}`)."
    )
    lines.append(
        f"- **Empirical `21-bp` target motif (`[-10, +10]`, palindrome-symmetrized on `{pwm['n_obs_unique_coords_used']:,}` `bound_B_primary_ts` unique `E4_gw` coords vs `{pwm['n_bg_candidates_used']:,}` `E4_gw` candidates):** "
        f"total `[-10, +10]` IC = **`{pwm['total_ic_bits_pm10']:.4f}` bits** (`9-bp` TSD `[-4, +4]` = `{pwm['tsd_9bp_ic_bits']:.4f}` bits; `±5..±7` = `{pwm['inner_flank_pm5_to_pm7_ic_bits']:.4f}` bits; **`±8..±10` shoulder = `{pwm['shoulder_pm8_to_pm10_ic_bits']:.4f}` bits**, max single-position shoulder IC = `{pwm['max_shoulder_pos_ic_bits']:.4f}` bits)."
    )
    lines.append("")

    # Section 2: Masks, Cross-Mask r^2 (Steer 161), and Residual Fisher Information (Steer 156)
    lines.append("## 2. Step-Axis Masks (`±10` Primary), Cross-Mask `r^2` Efficiency (Steer 161), & Residual Fisher Information (Steer 156)")
    lines.append("")
    lines.append(f"All step-axis cropped-DPSS (`NW=1.0, K=1`) WLS filters on `[1, t, t^2, cos(2*pi*t/10.3), sin(2*pi*t/10.3)]` pass 7 exact invariants (`weft_phase.dsp` parity `< 1e-13`, quadratic null `< 1e-13`, protected-base mutation invariance `< 1e-14`, convolution parity `< 1e-13`):")
    for mr in MASK_RADII:
        f = flts[f"mask_pm{mr}"]
        role = "**PRIMARY (O.J.R. 2026-12-28)**" if f["is_primary_mask"] else ("**Zero-inspected outer check**" if f["is_zero_inspected_outer_check"] else "Sensitivity")
        lines.append(
            f"- **`±{mr} bp` (`{f['protected_bases']}-bp` protected core, {role}):** drops `{f['n_steps_dropped']}` touching steps (`{f['n_steps_kept']}/146` interior steps retained), `cond(R) = {f['cond_R']:.2f}`, `weft_phase.dsp` max err `{f['dsp_parity_max_err']:.2e}`, mutation invariance `{f['protected_mutation_max_err']:.2e}`."
        )
    lines.append("")

    lines.append("### 2.1 Mask-Widening Cost: Within-Tile Cross-Mask `r^2` (Steer 161 — Strictly Separate from Nuisance Retention)")
    lines.append("")
    lines.append(
        f"> **Steer 161 distinction:** Within-mask nuisance-projection retention (`lambda_min(I_0^{{-1/2}} I_res I_0^{{-1/2}})`, §2.2 below) measures **only** collinearity lost to nuisance terms inside a fixed mask. "
        f"The **information cost of widening the mask** (`±7 -> ±8 -> ±10 -> ±15`) is measured strictly by the within-tile cross-mask squared correlation `r^2` below across all `{elig['cohorts']['bound_B_primary_ts']['active_500bp_tiles_e4_gw']:,}` active `E4_gw` `DEV` tiles:"
    )
    lines.append("")
    cm_u = cm["uniform_g0_d0_tile_equal"]
    cm_b = cm["motif_g1p0_d0_bound_B_primary_ts_weighted"]
    lines.append("| Mask | Retained Steps | Uniform `cos / sin` `r^2` vs `±7` | Uniform `cos / sin` `r^2` vs `±10` (Primary) | Uniform `cos / sin` `r^2` vs Unmasked `±0` | `bound_B_primary_ts` (`gamma=1.0`) `cos / sin` `r^2` vs `±7` | `bound_B_primary_ts` (`gamma=1.0`) `cos / sin` `r^2` vs `±10` |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for mr in CROSS_MASK_RADII:
        mk = f"mask_pm{mr}"
        n_st = flts[mk]["n_steps_kept"]
        lines.append(
            f"| `±{mr}` | {n_st} | "
            f"{cm_u['cos']['r2_vs_mask_pm7'][mk]:.4f} / {cm_u['sin']['r2_vs_mask_pm7'][mk]:.4f} | "
            f"{cm_u['cos']['r2_vs_mask_pm10'][mk]:.4f} / {cm_u['sin']['r2_vs_mask_pm10'][mk]:.4f} | "
            f"{cm_u['cos']['r2_vs_unmasked_pm0'][mk]:.4f} / {cm_u['sin']['r2_vs_unmasked_pm0'][mk]:.4f} | "
            f"{cm_b['cos']['r2_vs_mask_pm7'][mk]:.4f} / {cm_b['sin']['r2_vs_mask_pm7'][mk]:.4f} | "
            f"{cm_b['cos']['r2_vs_mask_pm10'][mk]:.4f} / {cm_b['sin']['r2_vs_mask_pm10'][mk]:.4f} |"
        )
    lines.append("")

    lines.append(f"### 2.2 Within-Mask Residual Fisher Information (`bound_B_primary_ts`, Full `{N_NUIS_FULL}`-Column Nuisance Projection incl. `[-10, +10]` Base Indicators)")
    lines.append("")
    lines.append(f"Per Steer 156, `_MOTIF_OFFSETS` is expanded to `[-10, +10]` (`63` base indicators + `s_motif^2` + `7` `147-bp` composition/3-mer + `7` `31-bp` flank recoverability = **`{N_NUIS_FULL}` full nuisance columns**), ensuring `±8..±10` motif shoulder bases are always adjusted when `±7` or `±8` is scored.")
    lines.append("")
    lines.append(f"| Mask | Weight Model `(gamma, delta)` | Median `m_eff` | `1-df cos` `I_0` (abs) | `1-df cos` `I_res` (abs) | Within-Mask Nuisance Retention (`cos`) | `I_res` Equiv. Events (Unif-SD) | `2-df` Within-Mask `lambda_min` (`{N_NUIS_FULL}`-col) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|")
    for mr in MASK_RADII:
        for wname, g, d in WEIGHT_GRID:
            cell = info["bound_B_primary_ts"][f"mask_pm{mr}"][wname]["full_78col"]
            meff = info["effective_candidate_set_size_m_eff_bound_B_primary_ts"][wname]["median"]
            lines.append(
                f"| `±{mr}` | `{wname}` (`{g:.1f}, {d:.1f}`) | {meff:.1f} | "
                f"{cell['cos_1df']['I0_abs']:.2f} | **{cell['cos_1df']['I_res_abs']:.2f}** | "
                f"{cell['cos_1df']['within_mask_nuisance_retained_frac']*100:.2f}% | "
                f"{cell['cos_1df']['I_res_equiv_events_at_unif_sd']:,.1f} | "
                f"**{cell['two_df']['lambda_min_within_mask_nuisance_retention']*100:.2f}%** |"
            )
    lines.append("")

    lines.append("### 2.3 All-Cohort Residual Fisher Information Comparison (Primary `±10 bp` Mask, `gamma=1.0, delta=0.0` vs Sharp `gamma=1.5, delta=0.5`)")
    lines.append("")
    lines.append(f"| Cohort (`E4_gw`) | Eligible Events | `±10` `gamma=1.0` `I_res,cos` (abs) | Within-Mask `lambda_min` (`{N_NUIS_FULL}`-col) | Within-Mask `lambda_min` (`{N_NUIS_COMPACT}`-col) | `±10` `gamma=1.5, delta=0.5` `I_res,cos` (abs) | `±15` `gamma=1.0` `I_res,cos` (abs) | `±7` `gamma=1.0` `I_res,cos` (abs) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for cn in ALL_COHORTS:
        c10 = info[cn]["mask_pm10"]["motif_g1p0_d0"]["full_78col"]
        c10c = info[cn]["mask_pm10"]["motif_g1p0_d0"]["compact_15col"]
        c10s = info[cn]["mask_pm10"]["motif_g1p5_d0p5"]["full_78col"]
        c15 = info[cn]["mask_pm15"]["motif_g1p0_d0"]["full_78col"]
        c7 = info[cn]["mask_pm7"]["motif_g1p0_d0"]["full_78col"]
        lines.append(
            f"| `{cn}` | {c10['n_eligible_events']:,} | **{c10['cos_1df']['I_res_abs']:.2f}** | "
            f"{c10['two_df']['lambda_min_within_mask_nuisance_retention']*100:.2f}% | "
            f"{c10c['two_df']['lambda_min_within_mask_nuisance_retention']*100:.2f}% | "
            f"{c10s['cos_1df']['I_res_abs']:.2f} | {c15['cos_1df']['I_res_abs']:.2f} | {c7['cos_1df']['I_res_abs']:.2f} |"
        )
    lines.append("")

    # Section 3: Multi-Chromosome Spatial ACF
    lines.append("## 3. Multi-Chromosome Spatial Autocorrelation (`chr1, chr4, chr7, chr10` Pooled, `E4_gw`)")
    lines.append("")
    acf_s = neff["spatial_acf_short_40_to_5000bp"]
    lines.append("### 3.1 Short Lags (`40–5,000 bp`)")
    lines.append("")
    def _fmt5(v: float | None) -> str:
        return "NA" if v is None else f"{v:.5f}"

    lines.append("| Lag (bp) | `bound_B_primary_ts` Event Count (20-bp bins) | `singleton_1p1t` Event Count (20-bp bins) | `bound_C_all` Event Count (20-bp bins) | Seq-Only `x_cos` (`±10` primary) | Seq-Only `147-bp GC` |")
    lines.append("|---:|---:|---:|---:|---:|---:|")
    for lag in SHORT_ACF_LAGS_BP:
        lk = f"lag_{lag}bp"
        lines.append(
            f"| {lag:,} | {_fmt5(acf_s['bound_B_primary_ts_counts_20bp']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_s['singleton_1p1t_counts_20bp']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_s['bound_C_all_counts_20bp']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_s['seq_only_x_cos_pm10_pooled'].get(lk))} | "
            f"{_fmt5(acf_s['seq_only_gc_147_pooled'].get(lk))} |"
        )
    lines.append("")

    acf_l = neff["spatial_acf_long_500bp_to_500kb"]
    lines.append("### 3.2 Long Lags (`500 bp – 500 kb`, `500-bp` Tile Grid)")
    lines.append("")
    lines.append("| Lag | `bound_B_primary_ts` Tile Count | `singleton_1p1t` Tile Count | `bound_C_all` Tile Count | Tile `Var_p(x_cos ±10)` | Tile Mean `GC` | Tile `m_elig (E4_gw)` | Indep-Tile Code-Check `u_s` (mean ± SD) | Indep-Tile Squared `u_s^2` (mean) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for lag in LONG_ACF_LAGS_BP:
        lk = f"lag_{lag}bp"
        lbl = f"{lag:,} bp" if lag < 1000 else f"{lag // 1000} kb"
        uws = acf_l["code_check_indep_tile_u_wellspec_bound_B_ts_200draws"][lk]
        usq = acf_l["code_check_indep_tile_u2_wellspec_bound_B_ts_200draws"][lk]
        lines.append(
            f"| {lbl} | {_fmt5(acf_l['bound_B_primary_ts_tile_counts']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_l['singleton_1p1t_tile_counts']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_l['bound_C_all_tile_counts']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_l['tile_var_cos_pm10_g1']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_l['tile_mean_gc']['pooled_dev'].get(lk))} | "
            f"{_fmt5(acf_l['tile_m_elig_e4_gw']['pooled_dev'].get(lk))} | "
            f"{uws['mean']:+.5f} ± {uws['sd']:.5f} | {usq['mean']:+.5f} |"
        )
    lines.append("")

    # Section 4: 5,000-Unit Governance, Block Scales, 5-Offset Sensitivity, Dependent-Score Oracle, Thinning
    lines.append("## 4. `5,000`-Unit Governance (`E4_gw`), Block Scales, 5-Offset Sensitivity, Dependent-Score Oracle & Thinning")
    lines.append("")
    lines.append(
        f"> **Steer 154 Verbatim Shortfall & O.J.R. Ruling (`2026-12-28`):** Under the unified genome-wide `31-mer E4_gw` eligibility rule, "
        f"**`bound_B_primary_ts` (`{elig['cohorts']['bound_B_primary_ts']['e4_gw_eligible_events']:,}`) and `bound_B_primary_all` (`{elig['cohorts']['bound_B_primary_all']['e4_gw_eligible_events']:,}`) "
        f"count Kish `N_eff` and info Kish `N_eff` fall strictly below `5,000` at `100 kb`, `50 kb`, AND `25 kb`** (across all 5 block offsets). "
        f"Shorter blocks (`25 kb`, `10 kb`, `5 kb`) are **NOT** claimed to clear the prespecified `5,000`-unit floor. "
        f"Instead, O.J.R. explicitly issued the following ruling on `2026-12-28`: **{gov['ojr_waiver_verbatim']}**"
    )
    lines.append("")

    lines.append(
        f"### 4.1 Primary Endpoint `bound_B_primary_ts` (`{elig['cohorts']['bound_B_primary_ts']['e4_gw_eligible_events']:,}` `E4_gw` Events, `±{PRIMARY_MASK_RADIUS} bp` Primary Info Weights)"
    )
    lines.append("")
    lines.append("*Note (Steer 157):* The independent-tile `DEFF` columns below are strictly a **score-aggregation code check** (`E[DEFF]=1` by construction because Pass C draws tiles independently) and are **NOT** evidence of genomic independence. See §4.4 for the failing dependent-score oracle.")
    lines.append("")
    lines.append("| Block Size `B` | Occupied Blocks | Count Kish `N_eff` | Uniq-Coord Kish `N_eff` | Info Kish `N_eff` (`±10 I_res,cos`) | Top `1%` Info Share | Code-Check Indep-Tile `DEFF` (Well-Spec, mean [p05, p95]) | Code-Check Indep-Tile `DEFF` (Stress, mean [p05, p95]) | Raw `>= 5,000` (Occ / Count / Info) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for row in neff["block_stabilization"]["bound_B_primary_ts"]:
        b_lbl = f"{row['block_bp']} bp" if row["block_bp"] < 1000 else f"{row['block_bp'] // 1000} kb"
        ws = row["score_aggregation_code_check_indep_tile_deff_wellspec"]
        st = row["score_aggregation_code_check_indep_tile_deff_stress"]
        v = (
            f"{'PASS' if row['clears_5000_occupied'] else 'FAIL'} / "
            f"{'PASS' if row['clears_5000_neff_count'] else 'FAIL'} / "
            f"{'PASS' if row['clears_5000_neff_info'] else 'FAIL'}"
        )
        lines.append(
            f"| `{b_lbl}` | {row['n_occupied_blocks']:,} | **{row['neff_count_kish']:,.1f}** | "
            f"{row['neff_uniq_coord_kish']:,.1f} | **{row['neff_info_kish']:,.1f}** | "
            f"{row['top_1pct_block_info_share']*100:.2f}% | "
            f"{ws['mean']:.4f} [{ws['p05']:.4f}, {ws['p95']:.4f}] | "
            f"{st['mean_centered']:.4f} [{st['p05_centered']:.4f}, {st['p95_centered']:.4f}] | {v} |"
        )
    lines.append("")

    lines.append("### 4.2 All Five `E4_gw` Cohorts Across Block Scales (`500 bp`..`250 kb`, Count Kish `N_eff` / Info Kish `N_eff`)")
    lines.append("")
    hdr_cols = [
        f"`{cn}` (`{elig['cohorts'][cn]['e4_gw_eligible_events']:,}`)"
        for cn in MAIN_COHORTS
    ]
    lines.append("| Block Size `B` | " + " | ".join(hdr_cols) + " |")
    lines.append("|---:|---|---|---|---|---|")
    for idx_b, B in enumerate(BLOCK_SIZES_BP):
        b_lbl = f"{B} bp" if B < 1000 else f"{B // 1000} kb"
        cells = []
        for cn in MAIN_COHORTS:
            r = neff["block_stabilization"][cn][idx_b]
            cells.append(f"{r['neff_count_kish']:,.1f} / **{r['neff_info_kish']:,.1f}**")
        lines.append(f"| `{b_lbl}` | " + " | ".join(cells) + " |")
    lines.append("")

    lines.append("### 4.3 Five-Offset Block-Phase Sensitivity (`offset = 0, B/5, 2B/5, 3B/5, 4B/5`, `25 kb`–`250 kb`)")
    lines.append("")
    lines.append("| Cohort (`E4_gw`) | `25 kb` Count `N_eff` (min–max) | `25 kb` Info `N_eff` (min–max) | `50 kb` Count `N_eff` (min–max) | `50 kb` Info `N_eff` (min–max) | `100 kb` Count `N_eff` (min–max) | `100 kb` Info `N_eff` (min–max) |")
    lines.append("|---|---|---|---|---|---|---|")
    for cn in MAIN_COHORTS:
        omap = {r["block_bp"]: r for r in neff["block_offset_sensitivity_5offsets"][cn]}
        r25, r50, r100 = omap[25_000], omap[50_000], omap[100_000]
        lines.append(
            f"| `{cn}` | {r25['neff_count_kish_min_max'][0]:,.1f}–{r25['neff_count_kish_min_max'][1]:,.1f} | "
            f"{r25['neff_info_kish_min_max'][0]:,.1f}–{r25['neff_info_kish_min_max'][1]:,.1f} | "
            f"{r50['neff_count_kish_min_max'][0]:,.1f}–{r50['neff_count_kish_min_max'][1]:,.1f} | "
            f"{r50['neff_info_kish_min_max'][0]:,.1f}–{r50['neff_info_kish_min_max'][1]:,.1f} | "
            f"{r100['neff_count_kish_min_max'][0]:,.1f}–{r100['neff_count_kish_min_max'][1]:,.1f} | "
            f"{r100['neff_info_kish_min_max'][0]:,.1f}–{r100['neff_info_kish_min_max'][1]:,.1f} |"
        )
    lines.append("")

    # Section 4.4: Failing Dependent-Score Oracle (Steer 157)
    lines.append("### 4.4 Failing Dependent-Score Oracle (`bound_B_primary_ts`, Steer 157)")
    lines.append("")
    ob = oracle["bound_B_primary_ts"]
    lines.append(
        f"Evaluated over `{ob['n_oracle_draws']:,}` Monte Carlo draws on all `{ob['n_tiles']:,}` `E4_gw` `bound_B_primary_ts` tiles "
        f"(`{ob['total_events_sum_c']:,}` events, exact shared-coordinate multiplier `sum(c^2)/sum(c) = {ob['exact_coord_variance_multiplier_sum_c2_over_sum_c']:.5f}`, `{elig['cohorts']['bound_B_primary_ts']['frac_events_at_shared_coords']*100:.2f}%` shared-coord events). "
        f"Proves that **naive event-level and `500-bp` tile-level variances FAIL** (`DEFF > 1.28`, inflated Type-I error at nominal `alpha = 0.05`) while **`100-kb` block clustering absorbs both shared-coordinate coupling and `50-kb` block correlation cleanly**:"
    )
    lines.append("")
    lines.append("| Oracle Scenario | True `Var(S) / V_naive_event` (`DEFF`) | True `Var(S) / V_tile` (`DEFF`) | Mean `V_100kb / V_tile` (`DEFF`) | True `Var(S) / V_100kb` | Type-I Err (`alpha=0.05`) Naive Event | Type-I Err (`alpha=0.05`) Naive `500-bp` Tile | Type-I Err (`alpha=0.05`) `100-kb` Clustered |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for sname, sc in ob["scenarios"].items():
        lines.append(
            f"| `{sname}` | **{sc['true_var_over_naive_event_DEFF']:.4f}** | **{sc['true_var_over_tile_DEFF']:.4f}** | "
            f"{sc['mean_cluster100k_over_tile_DEFF']:.4f} | {sc['true_var_over_cluster100k_ratio']:.4f} | "
            f"{sc['type1_err_alpha05_naive_event']*100:.2f}% | {sc['type1_err_alpha05_naive_tile_500bp']*100:.2f}% | "
            f"**{sc['type1_err_alpha05_cluster_100kb']*100:.2f}%** |"
        )
    lines.append("")

    # Section 4.5: Greedy Spatial Thinning across all 5 cohorts (5 seeds)
    lines.append("### 4.5 Greedy Spatial Thinning (`D_min = 500 bp .. 10 kb`, 5 Seeds; `D_min = 10 kb` Mandatory Secondary Sensitivity)")
    lines.append("")
    lines.append("| Cohort (`E4_gw`) | `D_min` | Thinned Unique Events (seed0 / 5-seed range) | Event Retention | Info Retained (`±10 I_res,cos`) | Thinned Unit Info `N_eff` | Post-Thin `100-kb` Block Kish `N_eff` (5-seed range) |")
    lines.append("|---|---:|---|---:|---:|---:|---|")
    for cn in MAIN_COHORTS:
        for row in neff["greedy_thinning"][cn]:
            d_lbl = f"{row['d_min_bp']} bp" if row["d_min_bp"] < 1000 else f"{row['d_min_bp'] // 1000} kb"
            emin, emax = row["thinned_unique_events_min_max"]
            kmin, kmax = row["neff_100kb_blocks_after_thin_min_max"]
            lines.append(
                f"| `{cn}` | `{d_lbl}` | {row['thinned_unique_events_seed0']:,} ({emin:,}–{emax:,}) | "
                f"{row['event_retention_frac_seed0']*100:.1f}% | {row['info_cos_retention_frac_seed0']*100:.1f}% | "
                f"{row['neff_info_across_thinned_units_seed0']:,.1f} | **{kmin:,.1f}–{kmax:,.1f}** |"
            )
    lines.append("")

    # Section 5: Plant-Level Concentration (17 Active Plants = panel_restricted scope)
    lines.append("## 5. Plant-Level Concentration & `panel_restricted` Scope (`17` Active Plants: `15 ND58` + `2 ND67`)")
    lines.append("")
    lines.append(
        "`GSE279993` contains `20` total maize plants: **`17` active *Mu* plants** (`15` `ND58` + `2` `ND67`) plus `3` *MuInactive* leaf-control plants (`MI1–MI3`). "
        "Because `17 < 20` active plants, Order 4 operates under **`panel_restricted` scope** (no claim to maize plants outside this panel), requiring `100-kb` genomic-block clustering, small-sample plant-cluster calibration, and leave-one-plant-out checks."
    )
    lines.append("")
    lines.append("| Cohort / Plant Subset (`E4_gw`, `±10` Info) | Active Plants | Eligible Events | Count Kish `N_eff` (Plants) | Info Kish `N_eff` (Plants) | Max Single-Plant Info Share | Top-3 Plants Info Share |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for pkey, pval in plants["summaries"].items():
        lines.append(
            f"| `{pkey}` | {pval['n_active_plants']} | {pval['n_eligible_events']:,} | "
            f"{pval['neff_plant_count']:.2f} | {pval['neff_plant_info']:.2f} | "
            f"{pval['max_single_plant_info_share']*100:.2f}% ({pval['max_single_plant_id']}) | "
            f"{pval['top3_plants_info_share']*100:.2f}% |"
        )
    lines.append("")

    # Section 6: Verbatim Governance Verdict & Steer Closure Ledger
    lines.append("## 6. Non-Spin Governance Record & Pass 37 Steer Closure")
    lines.append("")
    b100_ts = next(r for r in neff["block_stabilization"]["bound_B_primary_ts"] if r["block_bp"] == 100_000)
    b50_ts = next(r for r in neff["block_stabilization"]["bound_B_primary_ts"] if r["block_bp"] == 50_000)
    b25_ts = next(r for r in neff["block_stabilization"]["bound_B_primary_ts"] if r["block_bp"] == 25_000)
    o25_ts = next(r for r in neff["block_offset_sensitivity_5offsets"]["bound_B_primary_ts"] if r["block_bp"] == 25_000)
    t10_ts = next(r for r in neff["greedy_thinning"]["bound_B_primary_ts"] if r["d_min_bp"] == 10_000)
    s2 = ob["scenarios"]["S2_shared_coord_plus_50kb_rho0p05_aligned"]

    lines.append(
        f"1. **Steer 153 (`E4_gw` unified contract & `bound_B_primary` endpoint):** Rebuilt strictly on `dev_opportunity_v2/` (`5/5` core `.npz` SHA256s verified). All five cohorts (`bound_B_primary_ts = {elig['cohorts']['bound_B_primary_ts']['e4_gw_eligible_events']:,}`, `bound_B_primary_all = {elig['cohorts']['bound_B_primary_all']['e4_gw_eligible_events']:,}`, `bound_B_strict = {elig['cohorts']['bound_B_strict']['e4_gw_eligible_events']:,}`, `singleton_1p1t = {elig['cohorts']['singleton_1p1t']['e4_gw_eligible_events']:,}`, and explicitly relabeled `bound_C_all = {elig['cohorts']['bound_C_all']['e4_gw_eligible_events']:,}`) share one exact genome-wide `31-mer E4_gw` denominator."
    )
    lines.append(
        f"2. **Steer 154 (`5,000`-unit shortfall & O.J.R. waiver):** Under `E4_gw`, `bound_B_primary_ts` count / info Kish `N_eff` is **`{b100_ts['neff_count_kish']:,.1f}` / `{b100_ts['neff_info_kish']:,.1f}` at `100 kb`**, **`{b50_ts['neff_count_kish']:,.1f}` / `{b50_ts['neff_info_kish']:,.1f}` at `50 kb`**, and **`{b25_ts['neff_count_kish']:,.1f}` / `{b25_ts['neff_info_kish']:,.1f}` at `25 kb`** (`{o25_ts['neff_count_kish_min_max'][0]:,.1f}–{o25_ts['neff_count_kish_min_max'][1]:,.1f}` across 5 offsets) — falling below `5,000` at all three scales. No shorter block scale is claimed to clear the floor. Per O.J.R.'s `2026-12-28` ruling: **{gov['ojr_waiver_verbatim']}** (post-thin `100-kb` Kish `N_eff` at `D_min = 10 kb`: `{t10_ts['neff_100kb_blocks_after_thin_min_max'][0]:,.1f}–{t10_ts['neff_100kb_blocks_after_thin_min_max'][1]:,.1f}` across 5 seeds)."
    )
    lines.append(
        f"3. **Steers 156 & 161 (`±10` primary mask, `[-10, +10]` base indicators, cross-mask `r^2`):** Primary mask is **`±10 bp` (`124` interior steps)** alongside `±7` (`130`), `±8` (`128`), and `±15` (`114`, zero-inspected outer check). `_MOTIF_OFFSETS` spans `[-10, +10]` (`63` base indicators in `{N_NUIS_FULL}`-col `Z_full`). Within-tile cross-mask `r^2` (`±7` vs `±10`: `{cm_u['cos']['r2_vs_mask_pm7']['mask_pm10']:.4f}` cos / `{cm_u['sin']['r2_vs_mask_pm7']['mask_pm10']:.4f}` sin uniform; `{cm_b['cos']['r2_vs_mask_pm7']['mask_pm10']:.4f}` / `{cm_b['sin']['r2_vs_mask_pm7']['mask_pm10']:.4f}` `bound_B_primary_ts`) is reported separately from within-mask nuisance retention (`lambda_min`)."
    )
    lines.append(
        f"4. **Steer 157 (tautological `DEFF` withdrawn + failing dependent-score oracle):** Independent-tile `DEFF ~ 1` is relabeled strictly as a score-aggregation code check. Under the failing dependent-score oracle (`S2`, `rho_50kb = 0.05` + exact `bound_B_primary_ts` shared-coord multiplier `{ob['exact_coord_variance_multiplier_sum_c2_over_sum_c']:.4f}`), naive event variance FAILS (`DEFF = {s2['true_var_over_naive_event_DEFF']:.4f}`, Type-I error `{s2['type1_err_alpha05_naive_event']*100:.2f}%`) and naive `500-bp` tile variance FAILS (`DEFF = {s2['true_var_over_tile_DEFF']:.4f}`, Type-I error `{s2['type1_err_alpha05_naive_tile_500bp']*100:.2f}%`), while **`100-kb` block clustering absorbs both cleanly (`Var/V_100kb = {s2['true_var_over_cluster100k_ratio']:.4f}`, Type-I error `{s2['type1_err_alpha05_cluster_100kb']*100:.2f}%`)**."
    )
    lines.append(
        "5. **Steer 159 (accurate blindness disclosure):** Raw parsed event arrays are deleted immediately after Pass A, `per_offset_pm15` (`[-15, +15]`) prior inspection is explicitly disclosed (`±15` = zero-inspected outer check), and observed coordinates `j_obs` are never passed to `compute_tile_blind_design` or scoring."
    )
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 10. Main Pipeline
# ---------------------------------------------------------------------------
def main() -> int:
    # FIRST STATEMENT AT STARTUP: enforce split locks & frozen Corduroy binary (active under python3 -O)
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()

    parser = argparse.ArgumentParser(description="Exp A Maize Mu Order 1 Blinded Residual Info & N_eff Governance Audit (E4_gw)")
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
    print("[0/5] Verifying dev_opportunity_v2/ E4_gw cache SHA256s & step-axis DPSS filters (±0, ±7, ±8, ±10, ±15)...", flush=True)
    cache_verif = verify_dev_opportunity_v2_cache(run_chroms)
    print(
        f"  Verified {cache_verif['n_core_files_verified']}/5 core .npz SHA256 hashes ({cache_verif['uniqueness_scope']})",
        flush=True,
    )
    filters = {mr: build_step_axis_dpss_filter(mr, F0) for mr in CROSS_MASK_RADII}
    for mr in MASK_RADII:
        f = filters[mr]
        tag = " [PRIMARY]" if mr == PRIMARY_MASK_RADIUS else (" [ZERO-INSPECTED]" if mr == 15 else "")
        print(
            f"  mask ±{mr}{tag}: {f['n_steps_kept']}/{f['n_steps_total']} steps kept "
            f"(dropped {f['n_steps_dropped']}), cond(R)={f['cond_R']}, "
            f"dsp_err={f['dsp_parity_max_err']:.2e}, mut_err={f['protected_mutation_max_err']:.2e}",
            flush=True,
        )

    print(f"[1/5] Loading pre-verified E4_gw DEV events from dev_events_common_contract.npz ({run_chroms})...", flush=True)
    t1 = time.monotonic()
    ev_loaded = load_dev_events_from_cache(run_chrom_set)
    cache_chrom_names = ev_loaded["chrom_names"]
    active_plants = ev_loaded["plant_names"]
    ev_arr = ev_loaded["events"]
    del ev_loaded  # Steer 159: no lingering container reference!
    gc.collect()

    ci_col = ev_arr[:, 0]
    cen_col = ev_arr[:, 1]
    tid_col = ev_arr[:, 2]
    pi_col = ev_arr[:, 3]
    fl_col = ev_arr[:, 8]
    eb_col = ev_arr[:, 9]
    is_e4_gw = (eb_col & 16) != 0
    cohort_masks = _cohort_masks_from_flags(fl_col)

    print(
        f"  Loaded {ev_arr.shape[0]:,} DEV rows in {time.monotonic() - t1:.2f}s | "
        f"E4_gw bound_B_primary_ts={int(np.sum(cohort_masks['bound_B_primary_ts'] & is_e4_gw)):,}, "
        f"bound_B_primary_all={int(np.sum(cohort_masks['bound_B_primary_all'] & is_e4_gw)):,}, "
        f"bound_B_strict={int(np.sum(cohort_masks['bound_B_strict'] & is_e4_gw)):,}, "
        f"singleton_1p1t={int(np.sum(cohort_masks['singleton_1p1t'] & is_e4_gw)):,}, "
        f"bound_C_all={int(np.sum(cohort_masks['bound_C_all'] & is_e4_gw)):,} | RSS={_rss_gb_decimal():.3f} GB",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # PASS A: Stream each DEV chrom once -> load E4_gw eligibility bitmasks from cache,
    # extract per-tile counts / unique-coord counts / sum(c^2) / plant counts,
    # empirical 21-bp [-10, +10] PWM, and event/seq ACF; then DELETE raw event arrays!
    # -----------------------------------------------------------------------
    print("[2/5] Pass A: Extracting E4_gw tile masks, cohort counts, [-10,+10] PWM, & event/seq ACF...", flush=True)
    acc_map = load_chr_accession_map()
    chr_fasta_stats: dict[str, dict[str, Any]] = {}
    chr_lengths: dict[str, int] = {}

    tile_elig_packbits: dict[tuple[str, int], np.ndarray] = {}
    tile_k_elig: dict[str, dict[tuple[str, int], int]] = {cn: defaultdict(int) for cn in ALL_COHORTS}
    tile_u_elig: dict[str, dict[tuple[str, int], int]] = {cn: defaultdict(int) for cn in ALL_COHORTS}
    tile_c2_elig: dict[str, dict[tuple[str, int], int]] = {cn: defaultdict(int) for cn in ALL_COHORTS}
    plant_tile_k_elig: dict[str, dict[tuple[int, str, int], int]] = {cn: defaultdict(int) for cn in ALL_COHORTS}
    elig_positions: dict[str, dict[str, np.ndarray]] = {cn: {} for cn in ALL_COHORTS}

    cohort_summary: dict[str, dict[str, Any]] = {}
    for cn in ALL_COHORTS:
        m_raw = cohort_masks[cn]
        m_e4 = m_raw & is_e4_gw
        n_raw = int(np.sum(m_raw))
        n_e4 = int(np.sum(m_e4))
        # Exact coordinate multiplicity across DEV
        ckeys = ci_col[m_e4].astype(np.int64) * 1_000_000_000 + cen_col[m_e4].astype(np.int64)
        _, c_mult = np.unique(ckeys, return_counts=True)
        n_uniq = int(c_mult.size)
        n_shared_ev = int(np.sum(c_mult[c_mult >= 2]))
        c2_over_c = float(np.sum(c_mult.astype(np.float64) ** 2) / max(float(n_e4), 1.0))
        cohort_summary[cn] = {
            "raw_events": n_raw,
            "e4_gw_eligible_events": n_e4,
            "e4_gw_rate": round(n_e4 / max(n_raw, 1), 5),
            "unique_coords_e4_gw": n_uniq,
            "events_at_shared_coords": n_shared_ev,
            "frac_events_at_shared_coords": round(n_shared_ev / max(n_e4, 1), 5),
            "variance_multiplier_sum_c2_over_sum_c": round(c2_over_c, 5),
            "active_500bp_tiles_e4_gw": 0,  # filled after Pass A
        }

    # Candidate-space summary across union of active E4_gw tiles
    cand_total_pos = 0
    cand_elig_pos = 0
    cand_per_tile_elig_list: list[int] = []

    # Empirical 21-bp target motif counts strictly on [-10, +10] (built on bound_B_primary_ts unique E4_gw coords)
    motif_obs_counts = np.zeros((N_MOTIF_BASES, 4), dtype=np.int64)
    motif_bg_counts = np.zeros(4, dtype=np.int64)
    n_motif_obs_uniq = 0
    n_motif_bg = 0

    short_lags_20 = tuple(l // 20 for l in SHORT_ACF_LAGS_BP)
    lag_steps_long = tuple(lag // TILE_BP for lag in LONG_ACF_LAGS_BP)
    acf20_b_ts = StreamingPooledACF(short_lags_20, 20)
    acf20_sing = StreamingPooledACF(short_lags_20, 20)
    acf20_c = StreamingPooledACF(short_lags_20, 20)
    acf500_b_ts = StreamingPooledACF(lag_steps_long, TILE_BP)
    acf500_sing = StreamingPooledACF(lag_steps_long, TILE_BP)
    acf500_c = StreamingPooledACF(lag_steps_long, TILE_BP)
    seq_acf_x_acc: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}
    seq_acf_gc_acc: dict[int, list[float]] = {lag: [] for lag in SHORT_ACF_LAGS_BP}

    chr10_bench: dict[str, Any] = {}
    cname_to_cidx = {c: i for i, c in enumerate(cache_chrom_names)}

    for c in run_chroms:
        tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
        tc0 = time.monotonic()
        c_idx = cname_to_cidx[c]

        # Load E4_gw eligibility cache for chromosome c (kept bit-packed: ~39 MB max on chr1!)
        el_path = CACHE_V2_DIR / f"dev_eligibility_{c}.npz"
        with np.load(el_path, allow_pickle=False) as z_el:
            _check(str(z_el["chrom"].item()) == c, f"Chrom mismatch in {el_path}")
            _check(str(z_el["uniqueness_scope"].item()) == "genome_wide_w22_v2_all_191_contigs", "Non-GW scope in elig npz")
            chr_len_npz = int(z_el["chr_len"].item())
            tile_bp_npz = int(z_el["tile_bp"].item())
            _check(tile_bp_npz == TILE_BP, f"Unexpected tile_bp={tile_bp_npz}")
            elig_e4_packed = z_el["elig_e4_packed"].copy()
            tile_m_e4 = z_el["tile_m_e4"].copy()

        packed, fstats = load_single_dev_chrom_packed(c, acc_map)
        clen = int(packed.size)
        _check(clen == chr_len_npz, f"{c} length mismatch: FASTA={clen} vs npz={chr_len_npz}")
        chr_fasta_stats[c] = fstats
        chr_lengths[c] = clen

        # Filter events on chrom c that pass E4_gw
        on_c_e4 = (ci_col == c_idx) & is_e4_gw
        tids_union_c = np.unique(tid_col[on_c_e4]).astype(np.int64)

        # Unpack ONLY 64-byte per-tile slices (0 MB full-chrom bool copy!)
        for tid_i in tids_union_c:
            tid = int(tid_i)
            m_el = int(tile_m_e4[tid])
            _check(m_el >= 2, f"Expected m_e4 >= 2 on active E4_gw tile {(c, tid)}, got {m_el}")
            lo = tid * TILE_BP
            hi = lo + TILE_BP
            _check(lo - HALF_L >= 0 and hi + HALF_L <= clen, f"Active E4_gw tile {(c, tid)} out of 147-bp bounds")
            b_lo = lo >> 3
            b_hi = (hi + 7) >> 3
            bit_off = lo - (b_lo << 3)
            t_mask = np.unpackbits(elig_e4_packed[b_lo:b_hi])[bit_off : bit_off + TILE_BP].astype(bool)
            _check(int(np.sum(t_mask)) == m_el, f"Tile m_e4 mismatch at {(c, tid)}: {int(np.sum(t_mask))} vs {m_el}")
            tile_elig_packbits[(c, tid)] = np.packbits(t_mask)
            cand_total_pos += TILE_BP
            cand_elig_pos += m_el
            cand_per_tile_elig_list.append(m_el)

            pos_el = lo + np.flatnonzero(t_mask)
            b_el = packed[pos_el] & 7
            bc = np.bincount(b_el, minlength=5)
            motif_bg_counts += bc[:4]
            n_motif_bg += int(b_el.size)

        # Extract per-cohort tile counts, unique-coord counts, sum(c^2), plant counts, & positions
        for cn in ALL_COHORTS:
            m_cn = on_c_e4 & cohort_masks[cn]
            cens = cen_col[m_cn].astype(np.int64)
            tids = tid_col[m_cn].astype(np.int64)
            pis = pi_col[m_cn].astype(np.int64)
            elig_positions[cn][c] = cens.copy()

            # Verify every E4_gw event position has bit == 1 directly in packed bitmask!
            if cens.size > 0:
                bit_ok = ((elig_e4_packed[cens >> 3] >> (7 - (cens & 7))) & 1) == 1
                _check(bool(np.all(bit_ok)), f"E4_gw event not marked eligible in elig_e4_packed ({c}, {cn})")
                u_tids, t_cnts = np.unique(tids, return_counts=True)
                for ti_v, tc_v in zip(u_tids.tolist(), t_cnts.tolist()):
                    tile_k_elig[cn][(c, ti_v)] = tc_v

                u_cens, c_cnts = np.unique(cens, return_counts=True)
                u_cen_tids = u_cens // TILE_BP
                for tid_v, c_v in zip(u_cen_tids.tolist(), c_cnts.tolist()):
                    tk = (c, tid_v)
                    tile_u_elig[cn][tk] += 1
                    tile_c2_elig[cn][tk] += c_v * c_v

                pt_keys = pis * 10_000_000 + tids
                u_pt, pt_cnts = np.unique(pt_keys, return_counts=True)
                for ptk, ptv in zip(u_pt.tolist(), pt_cnts.tolist()):
                    p_i = ptk // 10_000_000
                    t_i = ptk % 10_000_000
                    plant_tile_k_elig[cn][(p_i, c, t_i)] = ptv

                if cn == "bound_B_primary_ts":
                    for cen_v in u_cens.tolist():
                        sub21 = packed[cen_v - 10 : cen_v + 11] & 7
                        for pi_m in range(N_MOTIF_BASES):
                            motif_obs_counts[pi_m, sub21[pi_m]] += 1
                    n_motif_obs_uniq += int(u_cens.size)

        # Stream 20-bp & 500-bp event-count ACF per chrom and free immediately (0 MB retained!)
        def _bin_counts_i16(pos_arr: np.ndarray, bin_bp: int) -> np.ndarray:
            arr = np.zeros(clen // bin_bp, dtype=np.int16)
            idx_b = pos_arr // bin_bp
            valid = idx_b < arr.size
            if np.any(valid):
                np.add.at(arr, idx_b[valid], 1)
            return arr

        for cn_acf, acc20, acc500 in (
            ("bound_B_primary_ts", acf20_b_ts, acf500_b_ts),
            ("singleton_1p1t", acf20_sing, acf500_sing),
            ("bound_C_all", acf20_c, acf500_c),
        ):
            b20 = _bin_counts_i16(elig_positions[cn_acf][c], 20)
            acc20.add_chrom(c, b20)
            del b20
            b500 = _bin_counts_i16(elig_positions[cn_acf][c], TILE_BP)
            acc500.add_chrom(c, b500)
            del b500

        # Sequence-only base-level ACF (using primary ±10 step-axis x_cos and 147-bp GC)
        sacf = compute_base_level_seq_acf_on_chrom(packed, filters[PRIMARY_MASK_RADIUS]["F_cos_rev"])
        for lag in SHORT_ACF_LAGS_BP:
            seq_acf_x_acc[lag].extend(sacf["x_cos"][lag])
            seq_acf_gc_acc[lag].extend(sacf["gc_147"][lag])

        dt_c = time.monotonic() - tc0
        print(
            f"  Pass A {c}: len={clen/1e6:.1f} Mb, active_E4_tiles={tids_union_c.size:,}, "
            f"dt={dt_c:.2f}s, RSS={_rss_gb_decimal():.3f} GB",
            flush=True,
        )
        if c == "chr10":
            chr10_bench["pass_a_sec"] = round(dt_c, 2)
            chr10_bench["pass_a_rss_gb"] = _rss_gb_decimal()

        del packed, elig_e4_packed, tile_m_e4
        gc.collect()

    # Steer 159: Delete raw parsed event arrays cleanly right after Pass A extraction!
    del ev_arr, ci_col, cen_col, tid_col, pi_col, fl_col, eb_col, is_e4_gw, cohort_masks
    gc.collect()

    for cn in ALL_COHORTS:
        cohort_summary[cn]["active_500bp_tiles_e4_gw"] = len(tile_k_elig[cn])

    # Finalize exact streaming short/long event-count ACF
    acf_short = {
        "bound_B_primary_ts_counts_20bp": acf20_b_ts.finalize(),
        "singleton_1p1t_counts_20bp": acf20_sing.finalize(),
        "bound_C_all_counts_20bp": acf20_c.finalize(),
        "seq_only_x_cos_pm10_pooled": {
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
        "bound_B_primary_ts_tile_counts": acf500_b_ts.finalize(),
        "singleton_1p1t_tile_counts": acf500_sing.finalize(),
        "bound_C_all_tile_counts": acf500_c.finalize(),
    }
    del acf20_b_ts, acf20_sing, acf20_c, acf500_b_ts, acf500_sing, acf500_c
    gc.collect()

    # Finalize palindrome-symmetrized 21-bp [-10, +10] empirical PWM log-odds
    p_bg = (motif_bg_counts.astype(np.float64) + 1.0) / float(np.sum(motif_bg_counts) + 4.0)
    p_bg_sym = 0.5 * (p_bg + p_bg[::-1])
    p_obs = (motif_obs_counts.astype(np.float64) + 0.5) / float(n_motif_obs_uniq + 2.0)
    p_obs_sym = 0.5 * (p_obs + p_obs[::-1, ::-1])
    pwm_21 = np.log(p_obs_sym / p_bg_sym[None, :])  # shape (21, 4)
    ic_pos = 2.0 + np.sum(p_obs_sym * np.log2(np.clip(p_obs_sym, 1e-12, 1.0)), axis=1)
    # Offsets: index 0..2 = -10..-8, 3..5 = -7..-5, 6..14 = -4..+4 (9-bp TSD), 15..17 = +5..+7, 18..20 = +8..+10
    shoulder_ic = float(np.sum(ic_pos[:3]) + np.sum(ic_pos[18:]))
    inner_flank_ic = float(np.sum(ic_pos[3:6]) + np.sum(ic_pos[15:18]))
    tsd_ic = float(np.sum(ic_pos[6:15]))
    pwm_summary = {
        "offsets_bp": list(_MOTIF_OFFSETS),
        "n_obs_unique_coords_used": n_motif_obs_uniq,
        "n_bg_candidates_used": n_motif_bg,
        "bg_base_freqs_sym_ACGT": [round(float(x), 5) for x in p_bg_sym],
        "pos_ic_bits_m10_to_p10": [round(float(x), 4) for x in ic_pos],
        "total_ic_bits_pm10": round(float(np.sum(ic_pos)), 4),
        "tsd_9bp_ic_bits": round(tsd_ic, 4),
        "inner_flank_pm5_to_pm7_ic_bits": round(inner_flank_ic, 4),
        "shoulder_pm8_to_pm10_ic_bits": round(shoulder_ic, 4),
        "max_shoulder_pos_ic_bits": round(float(np.max(np.concatenate((ic_pos[:3], ic_pos[18:])))), 4),
        "pwm_log_odds_matrix_21x4": [[round(float(v), 4) for v in row] for row in pwm_21],
    }
    print(
        f"  Empirical 21-bp [-10,+10] PWM built: total IC={pwm_summary['total_ic_bits_pm10']:.4f} bits "
        f"(9-bp TSD={tsd_ic:.4f}, ±5..±7={inner_flank_ic:.4f}, ±8..±10 shoulder={shoulder_ic:.4f})",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # PASS B: Exact Step-Axis Residual Fisher Information & Cross-Mask r^2 (Steers 156 & 161)
    # -----------------------------------------------------------------------
    print("[3/5] Pass B: Accumulating exact step-axis Fisher info (masks ±7,±8,±10,±15; 78-col Z) & cross-mask r^2...", flush=True)
    I_xx_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_xz_f_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_zz_f_acc: dict[tuple[str, str], np.ndarray] = {}
    I_xz_c_acc: dict[tuple[str, int, str], np.ndarray] = {}
    I_zz_c_acc: dict[tuple[str, str], np.ndarray] = {}
    var_x_acc: dict[tuple[str, int, str], np.ndarray] = {}
    k_tot_acc: dict[str, int] = {cn: 0 for cn in ALL_COHORTS}

    for cn in ALL_COHORTS:
        for wname, _, _ in WEIGHT_GRID:
            I_zz_f_acc[(cn, wname)] = np.zeros((N_NUIS_FULL, N_NUIS_FULL), dtype=np.float64)
            I_zz_c_acc[(cn, wname)] = np.zeros((N_NUIS_COMPACT, N_NUIS_COMPACT), dtype=np.float64)
            for mr in MASK_RADII:
                I_xx_acc[(cn, mr, wname)] = np.zeros((2, 2), dtype=np.float64)
                I_xz_f_acc[(cn, mr, wname)] = np.zeros((2, N_NUIS_FULL), dtype=np.float64)
                I_xz_c_acc[(cn, mr, wname)] = np.zeros((2, N_NUIS_COMPACT), dtype=np.float64)
                var_x_acc[(cn, mr, wname)] = np.zeros(2, dtype=np.float64)

    # Steer 161: Within-tile cross-mask 5x5 covariance accumulators (±0, ±7, ±8, ±10, ±15)
    n_cm = len(CROSS_MASK_RADII)
    cm_cov_unif_cos = np.zeros((n_cm, n_cm), dtype=np.float64)
    cm_cov_unif_sin = np.zeros((n_cm, n_cm), dtype=np.float64)
    cm_w_unif = 0.0
    cm_cov_bts_cos = np.zeros((n_cm, n_cm), dtype=np.float64)
    cm_cov_bts_sin = np.zeros((n_cm, n_cm), dtype=np.float64)
    cm_w_bts = 0.0

    meff_by_w: dict[str, list[float]] = {wname: [] for wname, _, _ in WEIGHT_GRID}

    tile_var_cos_grid: dict[str, np.ndarray] = {}
    tile_var_cos_mask: dict[str, np.ndarray] = {}
    tile_gc_grid: dict[str, np.ndarray] = {}
    tile_3mer_grid: dict[str, np.ndarray] = {}
    tile_melig_grid: dict[str, np.ndarray] = {}

    active_elig_tiles_by_chrom: dict[str, list[int]] = {c: [] for c in run_chroms}
    for (c, tid) in sorted(tile_elig_packbits.keys()):
        if any(tile_k_elig[cn].get((c, tid), 0) > 0 for cn in ALL_COHORTS):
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
            des = compute_tile_blind_design(
                packed[seg_lo:seg_hi], elig_mask, pwm_21, filters, include_unmasked_diag=True
            )
            if des is None:
                continue

            ks = {cn: tile_k_elig[cn].get(tk, 0) for cn in ALL_COHORTS}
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

            if tid < n_tiles_chr:
                g_vm[tid] = True
                g_gc[tid] = float(np.mean(des["gc_147"]))
                g_3m[tid] = float(np.mean(des["d3_147"]))
                g_me[tid] = float(des["m"])

            # Cross-mask matrices for Steer 161 (shape n_cm x m)
            V_cos = np.vstack([X_by_mask[mr][:, 0] for mr in CROSS_MASK_RADII])
            V_sin = np.vstack([X_by_mask[mr][:, 1] for mr in CROSS_MASK_RADII])

            k_bts = ks["bound_B_primary_ts"]

            for wname, gamma, delta in WEIGHT_GRID:
                if gamma == 0.0 and delta == 0.0:
                    p = np.full(des["m"], 1.0 / des["m"], dtype=np.float64)
                    # Accumulate uniform tile-equal cross-mask covariance across bound_B_primary_ts active tiles
                    if k_bts > 0:
                        Vc = V_cos - np.mean(V_cos, axis=1, keepdims=True)
                        Vs = V_sin - np.mean(V_sin, axis=1, keepdims=True)
                        cm_cov_unif_cos += (Vc @ Vc.T) / float(des["m"])
                        cm_cov_unif_sin += (Vs @ Vs.T) / float(des["m"])
                        cm_w_unif += 1.0
                else:
                    p = _softmax_stable(gamma * sm + delta * sr)
                    if wname == "motif_g1p0_d0" and k_bts > 0:
                        mu_vc = V_cos @ p
                        mu_vs = V_sin @ p
                        Vc = V_cos - mu_vc[:, None]
                        Vs = V_sin - mu_vs[:, None]
                        cm_cov_bts_cos += float(k_bts) * ((Vc * p[None, :]) @ Vc.T)
                        cm_cov_bts_sin += float(k_bts) * ((Vs * p[None, :]) @ Vs.T)
                        cm_w_bts += float(k_bts)

                if k_bts > 0:
                    meff_by_w[wname].append(1.0 / float(np.dot(p, p)))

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

                    if mr == PRIMARY_MASK_RADIUS and wname == "motif_g1p0_d0" and tid < n_tiles_chr:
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
        print(f"  Pass B {c}: processed {len(tids):,} active E4_gw tiles in {dt_c:.2f}s | RSS={_rss_gb_decimal():.3f} GB", flush=True)
        if c == "chr10":
            chr10_bench["pass_b_sec"] = round(dt_c, 2)
            chr10_bench["pass_b_rss_gb"] = _rss_gb_decimal()

        del packed
        gc.collect()

    cross_mask_r2 = {
        "note_steer161": (
            "Within-tile cross-mask r^2 measures the genuine information cost of widening the central mask "
            "(±7 -> ±8 -> ±10 -> ±15). This is strictly distinct from within-mask nuisance-projection retention "
            "lambda_min(I_0^{-1/2} I_res I_0^{-1/2}) (~99.5-99.8%)."
        ),
        "uniform_g0_d0_tile_equal": summarize_cross_mask_r2(cm_cov_unif_cos, cm_cov_unif_sin, cm_w_unif),
        "motif_g1p0_d0_bound_B_primary_ts_weighted": summarize_cross_mask_r2(cm_cov_bts_cos, cm_cov_bts_sin, cm_w_bts),
    }

    # Solve exact residual Fisher information across all cohorts, masks, and weight models
    info_results: dict[str, Any] = {}
    gamma_hats_primary: dict[str, np.ndarray] = {}

    for cn in ALL_COHORTS:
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
                    "full_78col": sol_f,
                    "compact_15col": sol_c,
                }
                if mr == PRIMARY_MASK_RADIUS and wname == "motif_g1p0_d0" and cn in MAIN_COHORTS:
                    gamma_hats_primary[cn] = gh_f[:, 0].copy()

    meff_summary = {}
    for wname, _, _ in WEIGHT_GRID:
        arr = np.asarray(meff_by_w[wname], dtype=np.float64)
        meff_summary[wname] = {
            "n_tiles": int(arr.size),
            "median": round(float(np.median(arr)), 2) if arr.size else 0.0,
            "mean": round(float(np.mean(arr)), 2) if arr.size else 0.0,
            "p10_p90": [round(float(np.percentile(arr, 10)), 2), round(float(np.percentile(arr, 90)), 2)] if arr.size else [0.0, 0.0],
        }
    info_results["effective_candidate_set_size_m_eff_bound_B_primary_ts"] = meff_summary

    # -----------------------------------------------------------------------
    # PASS C: Per-Tile Residual Info (Primary ±10 Mask) for ALL 5 Cohorts,
    # Score-Aggregation Code Check (Indep-Tile MC), & Plant-Level Concentration
    # -----------------------------------------------------------------------
    print(f"[4/5] Pass C: Per-tile ±10 residual info (5 cohorts), code-check MC ({N_MC_DRAWS} draws), & plant concentration...", flush=True)
    rng_mc = np.random.default_rng(20261228)

    mc_cohorts = ("bound_B_primary_ts", "singleton_1p1t", "bound_C_all")
    tile_store: dict[str, dict[str, Any]] = {}
    mc_stream: dict[str, dict[str, Any]] = {}
    for cn in MAIN_COHORTS:
        tile_store[cn] = {
            "tile_keys": [],
            "counts": [],
            "uniq_counts": [],
            "c2_sums": [],
            "unit_vars": [],
            "info_cos": [],
            "unit_info_cos": {},
        }
    for cn in mc_cohorts:
        mc_stream[cn] = {
            "var_indep_ws": np.zeros(N_MC_DRAWS, dtype=np.float64),
            "var_indep_st": np.zeros(N_MC_DRAWS, dtype=np.float64),
            "sum_u_st": np.zeros(N_MC_DRAWS, dtype=np.float64),
            "n_blocks": {B: 0 for B in BLOCK_SIZES_BP},
            "var_cl_ws": {B: np.zeros(N_MC_DRAWS, dtype=np.float64) for B in BLOCK_SIZES_BP},
            "var_cl_st": {B: np.zeros(N_MC_DRAWS, dtype=np.float64) for B in BLOCK_SIZES_BP},
            "sum_U_st": {B: np.zeros(N_MC_DRAWS, dtype=np.float64) for B in BLOCK_SIZES_BP},
        }

    n_tot_tiles_all = sum(cl // TILE_BP for cl in chr_lengths.values())
    u_ws_sum = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_ws_ss = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u_ws_lag_prod = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_ws_lag_sum_l = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u_ws_lag_sum_r = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}

    u2_ws_sum = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u2_ws_ss = np.zeros(N_MC_DRAWS, dtype=np.float64)
    u2_ws_lag_prod = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u2_ws_lag_sum_l = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}
    u2_ws_lag_sum_r = {k: np.zeros(N_MC_DRAWS, dtype=np.float64) for k in lag_steps_long}

    plant_counts: dict[str, np.ndarray] = {cn: np.zeros(len(active_plants), dtype=np.float64) for cn in ALL_COHORTS}
    plant_info: dict[str, np.ndarray] = {cn: np.zeros(len(active_plants), dtype=np.float64) for cn in ALL_COHORTS}
    pt_lookup: dict[str, dict[tuple[str, int], list[tuple[int, int]]]] = {cn: defaultdict(list) for cn in ALL_COHORTS}
    for cn, dmap in plant_tile_k_elig.items():
        for (p_idx, c, tid), kv in dmap.items():
            pt_lookup[cn][(c, tid)].append((p_idx, kv))

    for c in run_chroms:
        tc0 = time.monotonic()
        packed, _ = load_single_dev_chrom_packed(c, acc_map)
        n_tiles_chr = packed.size // TILE_BP
        tids = active_elig_tiles_by_chrom[c]

        bts_tid_to_row: dict[int, int] = {}
        bts_u_ws_chr: list[np.ndarray] = []
        chr_mc_tids: dict[str, list[int]] = {cn: [] for cn in mc_cohorts}
        chr_mc_ws: dict[str, list[np.ndarray]] = {cn: [] for cn in mc_cohorts}
        chr_mc_st: dict[str, list[np.ndarray]] = {cn: [] for cn in mc_cohorts}

        for tid in tids:
            tk = (c, tid)
            elig_mask = np.unpackbits(tile_elig_packbits[tk])[:TILE_BP].astype(bool)
            seg_lo = tid * TILE_BP - HALF_L
            seg_hi = tid * TILE_BP + TILE_BP + HALF_L
            # STRICTLY BLIND: ZERO observed coordinates passed!
            des = compute_tile_blind_design(
                packed[seg_lo:seg_hi], elig_mask, pwm_21, filters, include_unmasked_diag=False
            )
            if des is None:
                continue

            x_cos = des["X_by_mask"][PRIMARY_MASK_RADIUS][:, 0]
            Zf = des["Z_full"]
            sm = des["s_motif"]
            sr = des["s_gc_recov"]

            p_fit = _softmax_stable(1.0 * sm)
            cdf_fit = np.cumsum(p_fit)
            cdf_fit[-1] = 1.0

            q_stress = _softmax_stable(1.5 * sm + 0.5 * sr - 1.5 * (des["gc_147"] - 0.5))
            cdf_st = np.cumsum(q_stress)
            cdf_st[-1] = 1.0

            unit_var_by_cn: dict[str, float] = {}
            for cn in MAIN_COHORTS:
                kv = tile_k_elig[cn].get(tk, 0)
                if kv <= 0:
                    continue
                gh = gamma_hats_primary[cn]
                x_perp = x_cos - Zf @ gh
                mu_xp = float(np.dot(p_fit, x_perp))
                xc_perp = x_perp - mu_xp
                unit_var = float(np.dot(p_fit, xc_perp * xc_perp))
                info_tile = kv * unit_var
                unit_var_by_cn[cn] = unit_var

                st = tile_store[cn]
                st["tile_keys"].append(tk)
                st["counts"].append(kv)
                st["uniq_counts"].append(tile_u_elig[cn][tk])
                st["c2_sums"].append(tile_c2_elig[cn][tk])
                st["unit_vars"].append(unit_var)
                st["info_cos"].append(info_tile)
                st["unit_info_cos"][tk] = unit_var

                if cn in mc_cohorts:
                    # Independent-tile draws: strictly a score-aggregation code check (Steer 157)!
                    U1 = rng_mc.random((N_MC_DRAWS, kv))
                    idx1 = np.searchsorted(cdf_fit, U1)
                    u_ws = np.sum(xc_perp[idx1], axis=1)

                    U2 = rng_mc.random((N_MC_DRAWS, kv))
                    idx2 = np.searchsorted(cdf_st, U2)
                    u_st = np.sum(xc_perp[idx2], axis=1)

                    chr_mc_tids[cn].append(tid)
                    chr_mc_ws[cn].append(u_ws)
                    chr_mc_st[cn].append(u_st)

                    if cn == "bound_B_primary_ts":
                        bts_tid_to_row[tid] = len(bts_u_ws_chr)
                        bts_u_ws_chr.append(u_ws)

                for p_idx, pkv in pt_lookup[cn].get(tk, ()):
                    plant_counts[cn][p_idx] += pkv
                    plant_info[cn][p_idx] += pkv * unit_var

            # Sensitivity plant subsets inherit their parent cohort's exact per-tile unit_var
            for sens_cn, parent_cn in (
                ("bound_B_primary_ts_excl_mk", "bound_B_primary_ts"),
                ("bound_B_primary_ts_clean", "bound_B_primary_ts"),
                ("singleton_1p1t_clean", "singleton_1p1t"),
            ):
                uv = unit_var_by_cn.get(parent_cn)
                if uv is not None:
                    for p_idx, pkv in pt_lookup[sens_cn].get(tk, ()):
                        plant_counts[sens_cn][p_idx] += pkv
                        plant_info[sens_cn][p_idx] += pkv * uv

        if bts_u_ws_chr:
            M_ws = np.vstack(bts_u_ws_chr)
            M_u2 = M_ws * M_ws
            u_ws_sum += np.sum(M_ws, axis=0)
            u_ws_ss += np.sum(M_ws * M_ws, axis=0)
            u2_ws_sum += np.sum(M_u2, axis=0)
            u2_ws_ss += np.sum(M_u2 * M_u2, axis=0)

            tids_arr_chr = np.fromiter(bts_tid_to_row.keys(), dtype=np.int64, count=len(bts_tid_to_row))
            for k_step in lag_steps_long:
                i_src: list[int] = []
                i_dst: list[int] = []
                for tid_a, r_a in bts_tid_to_row.items():
                    r_b = bts_tid_to_row.get(tid_a + k_step)
                    if r_b is not None:
                        i_src.append(r_a)
                        i_dst.append(r_b)
                if i_src:
                    ia = np.asarray(i_src, dtype=np.int32)
                    ib = np.asarray(i_dst, dtype=np.int32)
                    u_ws_lag_prod[k_step] += np.sum(M_ws[ia] * M_ws[ib], axis=0)
                    u2_ws_lag_prod[k_step] += np.sum(M_u2[ia] * M_u2[ib], axis=0)
                m_l = tids_arr_chr < (n_tiles_chr - k_step)
                m_r = tids_arr_chr >= k_step
                if np.any(m_l):
                    u_ws_lag_sum_l[k_step] += np.sum(M_ws[m_l], axis=0)
                    u2_ws_lag_sum_l[k_step] += np.sum(M_u2[m_l], axis=0)
                if np.any(m_r):
                    u_ws_lag_sum_r[k_step] += np.sum(M_ws[m_r], axis=0)
                    u2_ws_lag_sum_r[k_step] += np.sum(M_u2[m_r], axis=0)

        # Stream exact per-chrom code-check block variance sums and free immediately (0 MB retained!)
        for cn in mc_cohorts:
            if not chr_mc_ws[cn]:
                continue
            M_w = np.vstack(chr_mc_ws[cn])
            M_s = np.vstack(chr_mc_st[cn])
            tids_c = np.asarray(chr_mc_tids[cn], dtype=np.int64)
            ms = mc_stream[cn]
            ms["var_indep_ws"] += np.sum(M_w * M_w, axis=0)
            ms["var_indep_st"] += np.sum(M_s * M_s, axis=0)
            ms["sum_u_st"] += np.sum(M_s, axis=0)
            for B in BLOCK_SIZES_BP:
                scale = B // TILE_BP
                b_raw = tids_c // scale
                _, inv = np.unique(b_raw, return_inverse=True)
                n_b = int(np.max(inv)) + 1
                Uw = np.zeros((n_b, N_MC_DRAWS), dtype=np.float64)
                Us = np.zeros((n_b, N_MC_DRAWS), dtype=np.float64)
                np.add.at(Uw, inv, M_w)
                np.add.at(Us, inv, M_s)
                ms["n_blocks"][B] += n_b
                ms["var_cl_ws"][B] += np.sum(Uw * Uw, axis=0)
                ms["var_cl_st"][B] += np.sum(Us * Us, axis=0)
                ms["sum_U_st"][B] += np.sum(Us, axis=0)
            del M_w, M_s, tids_c
        del chr_mc_tids, chr_mc_ws, chr_mc_st

        dt_c = time.monotonic() - tc0
        print(f"  Pass C {c}: {len(bts_u_ws_chr):,} bound_B_primary_ts tiles scored in {dt_c:.2f}s | RSS={_rss_gb_decimal():.3f} GB", flush=True)
        if c == "chr10":
            chr10_bench["pass_c_sec"] = round(dt_c, 2)
            chr10_bench["pass_c_rss_gb"] = _rss_gb_decimal()
            chr10_bench["runtime_sec"] = round(
                chr10_bench["pass_a_sec"] + chr10_bench["pass_b_sec"] + chr10_bench["pass_c_sec"], 2
            )
            chr10_bench["peak_rss_gb_decimal"] = max(
                chr10_bench["pass_a_rss_gb"], chr10_bench["pass_b_rss_gb"], chr10_bench["pass_c_rss_gb"]
            )

        del packed, bts_u_ws_chr
        gc.collect()

    # -----------------------------------------------------------------------
    # Finalize: Schur Parity, ACF, Block Stabilization, 5-Offset, Oracle, Thinning, Plants
    # -----------------------------------------------------------------------
    print("[5/5] Finalizing Schur parity, block stabilization, 5-offset sensitivity, dependent oracle, thinning, & MD...", flush=True)
    for cn in MAIN_COHORTS:
        sum_tile_info = float(np.sum(tile_store[cn]["info_cos"]))
        glob_ires = info_results[cn][f"mask_pm{PRIMARY_MASK_RADIUS}"]["motif_g1p0_d0"]["full_78col"]["cos_1df"]["I_res_abs"]
        rel_diff = abs(sum_tile_info - glob_ires) / max(glob_ires, 1e-12)
        _check(rel_diff < 1e-4, f"Per-tile I_res sum ({sum_tile_info}) != global Schur I_res ({glob_ires}) for {cn}")
        print(f"  Exact ±10 I_res parity ({cn}): sum_tiles={sum_tile_info:.4f} vs Schur={glob_ires:.4f} (rel={rel_diff:.2e})", flush=True)

    def _sparse_mc_acf(
        s_sum: np.ndarray,
        s_ss: np.ndarray,
        lag_prods: dict[int, np.ndarray],
        lag_sum_l: dict[int, np.ndarray],
        lag_sum_r: dict[int, np.ndarray],
    ) -> dict[str, Any]:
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
        "bound_B_primary_ts_tile_counts": acf_long_counts["bound_B_primary_ts_tile_counts"],
        "singleton_1p1t_tile_counts": acf_long_counts["singleton_1p1t_tile_counts"],
        "bound_C_all_tile_counts": acf_long_counts["bound_C_all_tile_counts"],
        "tile_var_cos_pm10_g1": pooled_series_acf(tile_var_cos_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_mean_gc": pooled_series_acf(tile_gc_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_mean_3mer": pooled_series_acf(tile_3mer_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "tile_m_elig_e4_gw": pooled_series_acf(tile_melig_grid, lag_steps_long, TILE_BP, tile_var_cos_mask),
        "code_check_indep_tile_u_wellspec_bound_B_ts_200draws": _sparse_mc_acf(u_ws_sum, u_ws_ss, u_ws_lag_prod, u_ws_lag_sum_l, u_ws_lag_sum_r),
        "code_check_indep_tile_u2_wellspec_bound_B_ts_200draws": _sparse_mc_acf(u2_ws_sum, u2_ws_ss, u2_ws_lag_prod, u2_ws_lag_sum_l, u2_ws_lag_sum_r),
    }
    del tile_var_cos_grid, tile_var_cos_mask, tile_gc_grid, tile_3mer_grid, tile_melig_grid
    gc.collect()

    # Block stabilization & 5-offset sensitivity for ALL 5 main cohorts
    block_stab: dict[str, Any] = {}
    offset_sens: dict[str, Any] = {}
    for cn in MAIN_COHORTS:
        st = tile_store[cn]
        cnt_arr = np.asarray(st["counts"], dtype=np.float64)
        uniq_arr = np.asarray(st["uniq_counts"], dtype=np.float64)
        inf_arr = np.asarray(st["info_cos"], dtype=np.float64)

        block_stab[cn] = evaluate_block_stabilization(
            st["tile_keys"], cnt_arr, uniq_arr, inf_arr, mc_stream.get(cn)
        )
        offset_sens[cn] = evaluate_block_offset_sensitivity(st["tile_keys"], cnt_arr, inf_arr)
        gc.collect()

    # Steer 157 Failing Dependent-Score Oracle on bound_B_primary_ts & bound_C_all
    dep_oracle = {}
    for o_idx, cn in enumerate(("bound_B_primary_ts", "bound_C_all")):
        st = tile_store[cn]
        dep_oracle[cn] = run_dependent_score_oracle_steer157(
            cohort_name=cn,
            tile_keys=st["tile_keys"],
            tile_counts=np.asarray(st["counts"], dtype=np.float64),
            tile_c2_sums=np.asarray(st["c2_sums"], dtype=np.float64),
            tile_unit_vars=np.asarray(st["unit_vars"], dtype=np.float64),
            n_draws=N_ORACLE_DRAWS,
            seed=2026157 + o_idx * 100,
        )
        s2 = dep_oracle[cn]["scenarios"]["S2_shared_coord_plus_50kb_rho0p05_aligned"]
        print(
            f"  Dependent-score oracle ({cn}, S2 rho_50kb=0.05 + shared-coord): "
            f"DEFF_vs_event={s2['true_var_over_naive_event_DEFF']:.3f} (T1={s2['type1_err_alpha05_naive_event']*100:.1f}%), "
            f"DEFF_vs_tile={s2['true_var_over_tile_DEFF']:.3f} (T1={s2['type1_err_alpha05_naive_tile_500bp']*100:.1f}%), "
            f"100kb_T1={s2['type1_err_alpha05_cluster_100kb']*100:.1f}%",
            flush=True,
        )

    # Greedy spatial thinning (5 seeds) for ALL 5 main cohorts + key clean sensitivities
    thinning_out: dict[str, Any] = {}
    for cn, parent_cn in (
        ("bound_B_primary_ts", "bound_B_primary_ts"),
        ("bound_B_primary_all", "bound_B_primary_all"),
        ("bound_B_strict", "bound_B_strict"),
        ("singleton_1p1t", "singleton_1p1t"),
        ("bound_C_all", "bound_C_all"),
        ("bound_B_primary_ts_excl_mk", "bound_B_primary_ts"),
        ("bound_B_primary_ts_clean", "bound_B_primary_ts"),
        ("singleton_1p1t_clean", "singleton_1p1t"),
    ):
        pos_map = {c: elig_positions[cn][c] for c in run_chroms}
        unit_map = tile_store[parent_cn]["unit_info_cos"]
        tot_ev = int(sum(arr.size for arr in pos_map.values()))
        tot_inf = float(sum(unit_map.get((c, int(p) // TILE_BP), 0.0) for c, arr in pos_map.items() for p in arr))
        thinning_out[cn] = evaluate_greedy_thinning(pos_map, unit_map, tot_ev, tot_inf)

    # Plant-level concentration summaries (all 5 main cohorts + excl_mk/clean/15-plant/13-plant)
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
        "bound_B_primary_ts_17_active_plants": _summarize_plants(plant_counts["bound_B_primary_ts"], plant_info["bound_B_primary_ts"]),
        "bound_B_primary_ts_excl_E61_E74_samples_17_plants": _summarize_plants(plant_counts["bound_B_primary_ts_excl_mk"], plant_info["bound_B_primary_ts_excl_mk"]),
        "bound_B_primary_ts_excl_ND58_61_74_plants_15_plants": _summarize_plants(plant_counts["bound_B_primary_ts"], plant_info["bound_B_primary_ts"], {"ND58-61", "ND58-74"}),
        "bound_B_primary_ts_clean_17_plants": _summarize_plants(plant_counts["bound_B_primary_ts_clean"], plant_info["bound_B_primary_ts_clean"]),
        "bound_B_primary_ts_excl_4_flagged_plants_13_plants": _summarize_plants(plant_counts["bound_B_primary_ts"], plant_info["bound_B_primary_ts"], {"ND58-61", "ND58-74", "ND58-75", "ND58-99"}),
        "bound_B_primary_all_17_active_plants": _summarize_plants(plant_counts["bound_B_primary_all"], plant_info["bound_B_primary_all"]),
        "bound_B_strict_17_active_plants": _summarize_plants(plant_counts["bound_B_strict"], plant_info["bound_B_strict"]),
        "singleton_1p1t_17_active_plants": _summarize_plants(plant_counts["singleton_1p1t"], plant_info["singleton_1p1t"]),
        "singleton_1p1t_clean_17_plants": _summarize_plants(plant_counts["singleton_1p1t_clean"], plant_info["singleton_1p1t_clean"]),
        "bound_C_all_17_active_plants": _summarize_plants(plant_counts["bound_C_all"], plant_info["bound_C_all"]),
    }

    cand_arr = np.asarray(cand_per_tile_elig_list, dtype=np.int32)
    cand_summary = {
        "n_union_active_tiles": int(cand_arr.size),
        "total_positions": cand_total_pos,
        "e4_gw_eligible_positions": cand_elig_pos,
        "e4_gw_eligible_frac": round(cand_elig_pos / max(cand_total_pos, 1), 5),
        "eligible_cands_per_tile_median": int(np.median(cand_arr)) if cand_arr.size else 0,
        "eligible_cands_per_tile_p10_p90": [
            int(np.percentile(cand_arr, 10)),
            int(np.percentile(cand_arr, 90)),
        ] if cand_arr.size else [0, 0],
    }

    filters_meta = {
        f"mask_pm{mr}": {k: v for k, v in flt.items() if not isinstance(v, np.ndarray)}
        for mr, flt in filters.items()
    }

    # Explicit Steer 154 verbatim governance decision record
    b100_bts = next(r for r in block_stab["bound_B_primary_ts"] if r["block_bp"] == 100_000)
    b50_bts = next(r for r in block_stab["bound_B_primary_ts"] if r["block_bp"] == 50_000)
    b25_bts = next(r for r in block_stab["bound_B_primary_ts"] if r["block_bp"] == 25_000)
    o25_bts = next(r for r in offset_sens["bound_B_primary_ts"] if r["block_bp"] == 25_000)
    t10_bts = next(r for r in thinning_out["bound_B_primary_ts"] if r["d_min_bp"] == 10_000)

    gov_decision_154 = {
        "primary_endpoint": "bound_B_primary_ts",
        "eligibility_rule": "E4_gw_genome_wide_31mer",
        "prespecified_clustering_unit_bp": 100_000,
        "bound_B_primary_ts_100kb_count_kish_neff": b100_bts["neff_count_kish"],
        "bound_B_primary_ts_100kb_info_kish_neff": b100_bts["neff_info_kish"],
        "bound_B_primary_ts_50kb_count_kish_neff": b50_bts["neff_count_kish"],
        "bound_B_primary_ts_50kb_info_kish_neff": b50_bts["neff_info_kish"],
        "bound_B_primary_ts_25kb_count_kish_neff": b25_bts["neff_count_kish"],
        "bound_B_primary_ts_25kb_info_kish_neff": b25_bts["neff_info_kish"],
        "bound_B_primary_ts_25kb_5offset_count_kish_min_max": o25_bts["neff_count_kish_min_max"],
        "clears_5000_floor_at_100kb_50kb_or_25kb": False,
        "post_hoc_shorter_block_unit_claimed": False,
        "waiver_status": "WAIVED — O.J.R. 2026-12-28",
        "scope_restriction": "panel_restricted (17 active plants: 15 ND58 + 2 ND67; no generalization to maize plants outside this panel)",
        "mandatory_secondary_sensitivity": "D_min = 10 kb greedy spatial thinning",
        "d_min_10kb_post_thin_100kb_kish_neff_5seed_min_max": t10_bts["neff_100kb_blocks_after_thin_min_max"],
        "ojr_waiver_verbatim": (
            "5,000-unit floor [WAIVED — O.J.R. 2026-12-28] on demonstrated power under 100-kb block clustering "
            "(17 active plants = panel_restricted scope), with D_min = 10 kb greedy thinning retained as a "
            "mandatory secondary sensitivity check."
        ),
    }

    total_elapsed = round(time.monotonic() - t_start, 2)
    peak_rss = _rss_gb_decimal()
    _check(peak_rss < 1.5, f"Peak RSS {peak_rss:.4f} GB exceeded < 1.5 GB ceiling!")

    rep = {
        "metadata": {
            "audit_version": "TOL_EXP_A_ORDER1_BLIND_NEFF_INFO_v2_E4_GW",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "frozen_corduroy_so_sha256": so_sha,
            "real_10p3bp_phase_outcomes_read": False,
            "primary_mask_radius_bp": PRIMARY_MASK_RADIUS,
            "masks_evaluated_bp": list(MASK_RADII),
            "motif_nuisance_offsets_bp": list(_MOTIF_OFFSETS),
            "n_nuisance_cols_full": N_NUIS_FULL,
            "n_nuisance_cols_compact": N_NUIS_COMPACT,
            "dev_chroms": run_chroms,
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
            "max_threads": int(os.environ.get("OMP_NUM_THREADS", "4")),
            "blindness_and_steer159_disclosure": {
                "raw_event_arrays_deleted_after_pass_a": True,
                "j_obs_passed_to_compute_tile_blind_design_or_scoring": False,
                "prior_pm15_composition_profile_disclosed": True,
                "zero_inspected_outer_check_mask_bp": 15,
            },
            "chr10_benchmark": chr10_bench,
            "total_runtime_sec": total_elapsed,
            "peak_rss_gb_decimal": peak_rss,
        },
        "dev_opportunity_v2_cache_verification": cache_verif,
        "dev_fasta_stats": chr_fasta_stats,
        "unified_e4_gw_cohorts": {
            "eligibility_rule": "E4_gw (genome_wide_w22_v2_all_191_contigs, 31-mer both 50-bp flanks, <=20% softmask 147-bp, no >=10-bp homopolymer, >=10 distinct 3-mers in immediate 31-bp flanks)",
            "cohorts": cohort_summary,
            "candidate_space_union_active_tiles": cand_summary,
        },
        "motif_21bp_empirical_pm10": pwm_summary,
        "step_axis_dpss_filters": filters_meta,
        "cross_mask_r2_efficiency_steer161": cross_mask_r2,
        "residual_fisher_information": info_results,
        "spatial_dependence_and_neff": {
            "n_mc_draws_code_check": N_MC_DRAWS,
            "spatial_acf_short_40_to_5000bp": acf_short,
            "spatial_acf_long_500bp_to_500kb": acf_long,
            "block_stabilization": block_stab,
            "block_offset_sensitivity_5offsets": offset_sens,
            "greedy_thinning": thinning_out,
        },
        "dependent_score_oracle_steer157": dep_oracle,
        "plant_level_concentration": {
            "note": "GSE279993 has 20 total plants: 17 active Mu plants (15 ND58 + 2 ND67 = panel_restricted scope) + 3 MuInactive control plants (MI1-MI3).",
            "summaries": plant_summaries,
        },
        "governance_decision_steer154": gov_decision_154,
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
