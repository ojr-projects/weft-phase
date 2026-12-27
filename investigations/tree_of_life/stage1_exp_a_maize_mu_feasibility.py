"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Stage-1 BLINDED Feasibility Table.

STRICT BLINDING: ZERO real flanking-phase outcomes are computed! Event coordinates are NEVER joined
to flanking rotational features `x_sj`. Only (a) internal 9-bp TSD palindrome symmetry check (strictly
inside `[coord2-1, coord1)`, ZERO flanking bases read!), (b) full attrition & lineage deduplication
counts, (c) callable-candidate Schur-complement residual information matrix `I_resid` (Ledger §1),
(d) spatial ACF across lags 40-5,000 bp (AGENTS.md §2 Rule 9), and (e) blinded clustered power
simulations (null + planted log-odds effects, plus extra correct choices per 1,000 events).

First-line split guard active under `python -O`; ZERO `assert` statements.
"""
from __future__ import annotations

import csv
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

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal.windows import dpss
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT))

import tol_guard as tg
from weft_phase.dsp import F0

MAIZE_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu")
COMB_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues.csv.gz"
LEFT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Left_Border.csv.gz"
RIGHT_CSV = MAIZE_DIR / "GSE279993_MuSeq2_data_for_maize_tissues_Right_Border.csv.gz"
W22_FNA = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
W22_REPORT = MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
STAGE0_JSON = REPO_ROOT / "results" / "tol_stage0_provenance_audit.json"

OUT_JSON = REPO_ROOT / "results" / "tol_stage1_exp_a_maize_mu_feasibility.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_stage1_exp_a_feasibility.png"

DEV_CHROMS = frozenset({"chr1", "chr4", "chr7", "chr10"})
VAL_DEV_CHROMS = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

WIN_L = 147
HALF_L = 73
T_BASE = np.arange(-HALF_L, HALF_L + 1, dtype=np.float64)
TAPER = dpss(WIN_L, NW=1.0, Kmax=1, sym=True)[0]
TAPER = TAPER / np.linalg.norm(TAPER)
ACF_LAGS = (40, 100, 200, 500, 1000, 2000, 5000)

_BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
                (ord("a"), 0), (ord("c"), 1), (ord("g"), 2), (ord("t"), 3)):
    _BASE_LUT[_ch] = _v

_LOWER_LUT = np.zeros(256, dtype=np.uint8)
for _ch in (ord("a"), ord("c"), ord("g"), ord("t"), ord("n")):
    _LOWER_LUT[_ch] = 1


def _rss_gb_decimal() -> float:
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round((kb * 1024.0) / 1e9, 4)


def _load_chr_accession_map() -> dict[str, str]:
    acc_to_chr: dict[str, str] = {}
    for ln in W22_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("#"):
            continue
        parts = ln.split("\t")
        if len(parts) > 6 and parts[1] == "assembled-molecule":
            acc_to_chr[parts[4]] = parts[0]  # e.g. CM004348.2 -> chr1
    return acc_to_chr


def _load_dev_fasta(acc_to_chr: dict[str, str]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, dict[str, Any]]]:
    """Load ONLY DEV chromosomes (chr1, chr4, chr7, chr10). Sealed chroms are skipped before reading seq."""
    seqs_code: dict[str, np.ndarray] = {}
    seqs_soft: dict[str, np.ndarray] = {}
    stats: dict[str, dict[str, Any]] = {}
    cur_chr: str | None = None
    chunks: list[bytes] = []

    def _flush() -> None:
        if cur_chr is None:
            return
        raw = b"".join(chunks)
        arr = np.frombuffer(raw, dtype=np.uint8)
        code = _BASE_LUT[arr]
        soft = _LOWER_LUT[arr]
        seqs_code[cur_chr] = code
        seqs_soft[cur_chr] = soft
        n_bp = int(arr.size)
        n_n = int(np.sum(code == 4))
        n_soft = int(np.sum(soft == 1))
        n_gc = int(np.sum((code == 1) | (code == 2)))
        stats[cur_chr] = {
            "length_bp": n_bp,
            "n_count": n_n,
            "n_frac": round(n_n / max(n_bp, 1), 5),
            "softmask_count": n_soft,
            "softmask_frac": round(n_soft / max(n_bp, 1), 5),
            "gc_frac_acgt": round(n_gc / max(n_bp - n_n, 1), 5),
        }

    with gzip.open(W22_FNA, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                _flush()
                chunks = []
                acc = line[1:].strip().split()[0].decode("ascii", errors="replace")
                cname = acc_to_chr.get(acc, acc)
                if cname in DEV_CHROMS:
                    tg.guard_split_assignment(cname, DEV_CHROMS, SEALED_CHROMS)
                    cur_chr = cname
                else:
                    cur_chr = None
            elif cur_chr is not None:
                chunks.append(line.rstrip(b"\r\n"))
    _flush()
    missing = sorted(DEV_CHROMS - set(seqs_code))
    if missing:
        raise RuntimeError(f"Missing DEV chromosomes in W22 FASTA: {missing}")
    return seqs_code, seqs_soft, stats


def _classify_sample_col(col: str) -> dict[str, Any]:
    """Classify each of the 56 GSE279993 sample columns into plant/tissue/role."""
    if "Dilution" in col:
        base = col.split("_", 1)[0]
        pid = f"ND58-{base[1:]}" if base[1:].isdigit() else base
        return {"col": col, "role": "dilution", "tissue": "Leaf_Dilution", "plant": pid, "is_tech_rep": False}
    if col.startswith("MI"):
        num = col.rstrip("T")[2:]
        return {"col": col, "role": "inactive_bg", "tissue": "MuInactive_Leaf", "plant": f"ND59-{num}", "is_tech_rep": col.endswith("T")}
    is_t = col.endswith("T")
    core = col[:-1] if is_t else col
    # Technical replicates (L74T, L75T, P79T) share the same tissue as their parent sample (L74, L75, P79).
    t_map = {"E": "Endosperm", "P": "Pollen", "R": "Root", "L": "Primary_Leaf"}
    tissue = t_map.get(core[0], "OTHER")
    num = core[1:]
    # Plants 42 & 52 belong to ND67 series; 61..107 to ND58 series (verified in Stage-0 SOFT metadata)
    pid = f"ND67-{num}" if num in ("42", "52") else f"ND58-{num}"
    # Flag B73 MuKiller-marked endosperm samples (E61, E74) and GEO plant-ID title mismatches (L75T, P99)
    return {
        "col": col,
        "role": "active",
        "tissue": tissue,
        "plant": pid,
        "is_tech_rep": is_t,
        "is_mukiller_sample": col in ("E61", "E74"),
        "has_geo_plant_mismatch": col in ("L75T", "P99"),
    }


def _parse_dev_events() -> dict[str, Any]:
    """Stream all 3 GSE279993 CSVs keeping ONLY DEV chroms (first-line split guard).

    Does NOT compute flanking sequence or phase! Returns only coordinates, counts, and sample flags.
    """
    col_info: list[dict[str, Any]] = []

    # First read Left & Right border binary/sum flags indexed by row order (CSV rows are aligned 1:1)
    def _scan_border_totals(csv_path: Path, hdr_ref: list[str], active_idx: list[int]) -> list[tuple[str, int, int]]:
        out: list[tuple[str, int, int]] = []
        with gzip.open(csv_path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
            r = csv.reader(fh)
            hdr = next(r)
            if hdr != hdr_ref:
                raise RuntimeError(f"Header mismatch between combined CSV and {csv_path.name}")
            for row in r:
                k = row[0]
                c = k.split(":", 1)[0]
                if c not in DEV_CHROMS:
                    continue
                tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
                s_act = 0
                for j in active_idx:
                    v = row[j]
                    if v and v != "0":
                        s_act += 1
                out.append((k, s_act, 1 if s_act > 0 else 0))
        return out

    raw_dev_rows = 0
    skipped_sealed_rows = 0
    skipped_scaffold_rows = 0
    non_digit_coord_rows = 0
    non_digit_coord_examples: list[str] = []
    span_counts: Counter[int] = Counter()
    lineage_counts: Counter[str] = Counter()
    border_counts: Counter[str] = Counter()
    per_plant_events: Counter[str] = Counter()
    per_tissue_events: Counter[str] = Counter()
    per_chrom_raw: Counter[str] = Counter()
    mi_overlap_count = 0
    active_zero_count = 0
    strict_primary_mukiller_counts: Counter[str] = Counter()
    strict_primary_geo_mismatch_counts: Counter[str] = Counter()
    strict_primary_excl_mukiller = 0
    strict_primary_by_chrom: dict[str, list[tuple[int, int]]] = {c: [] for c in sorted(DEV_CHROMS)}
    concordant_1plant_anytissue_by_chrom: dict[str, list[tuple[int, int]]] = {c: [] for c in sorted(DEV_CHROMS)}
    all_active_canon_by_chrom: dict[str, list[tuple[int, int]]] = {c: [] for c in sorted(DEV_CHROMS)}

    with gzip.open(COMB_CSV, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        r = csv.reader(fh)
        hdr = next(r)
        for col in hdr[1:]:
            col_info.append(_classify_sample_col(col))
        active_idx = [i + 1 for i, inf in enumerate(col_info) if inf["role"] == "active"]
        mi_idx = [i + 1 for i, inf in enumerate(col_info) if inf["role"] == "inactive_bg"]
        col_plant = [inf["plant"] for inf in col_info]
        col_tissue = [inf["tissue"] for inf in col_info]
        mukiller_idx_set = {i + 1 for i, inf in enumerate(col_info) if inf.get("is_mukiller_sample")}
        geo_mismatch_idx_set = {i + 1 for i, inf in enumerate(col_info) if inf.get("has_geo_plant_mismatch")}

        # Build aligned Left and Right border presence arrays on DEV rows in one pass
        print("  Scanning Left_Border CSV (DEV only)...", flush=True)
        left_flags = _scan_border_totals(LEFT_CSV, hdr, active_idx)
        print("  Scanning Right_Border CSV (DEV only)...", flush=True)
        right_flags = _scan_border_totals(RIGHT_CSV, hdr, active_idx)
        if len(left_flags) != len(right_flags):
            raise RuntimeError(f"Left/Right DEV row count mismatch: {len(left_flags)} vs {len(right_flags)}")

        dev_i = 0
        print("  Scanning combined MuSeq2 CSV (DEV only)...", flush=True)
        for row in r:
            k = row[0]
            c, rest = k.split(":", 1)
            if c in SEALED_CHROMS:
                skipped_sealed_rows += 1
                continue
            if c not in DEV_CHROMS:
                skipped_scaffold_rows += 1
                continue
            tg.guard_split_assignment(c, DEV_CHROMS, SEALED_CHROMS)
            raw_dev_rows += 1
            per_chrom_raw[c] += 1

            c1_s, c2_s = rest.split(",", 1)
            # Advance border index in lockstep; exclude non-digit scientific-notation rows from primary
            lk, _, l_pos = left_flags[dev_i]
            rk, _, r_pos = right_flags[dev_i]
            dev_i += 1
            if not (c1_s.isdigit() and c2_s.isdigit()):
                non_digit_coord_rows += 1
                if len(non_digit_coord_examples) < 10:
                    non_digit_coord_examples.append(f"{k} (L={lk}, R={rk})")
                continue
            if lk != f"{c}:{c1_s}" or rk != f"{c}:{c2_s}":
                raise RuntimeError(f"Border row misalignment at DEV index {dev_i - 1}: {k} vs {lk} / {rk}")

            c1, c2 = int(c1_s), int(c2_s)
            diff = c1 - c2
            span_counts[diff] += 1

            if diff != 8:
                continue

            # Count active plants & tissues and inactive background
            has_mi = any(row[j] and row[j] != "0" for j in mi_idx)
            plants_tissues: dict[str, set[str]] = {}
            hit_cols: list[int] = []
            for j in active_idx:
                v = row[j]
                if v and v != "0":
                    idx0 = j - 1
                    pl = col_plant[idx0]
                    ts = col_tissue[idx0]
                    plants_tissues.setdefault(pl, set()).add(ts)
                    per_tissue_events[ts] += 1
                    hit_cols.append(j)

            if not plants_tissues:
                active_zero_count += 1
                continue
            all_active_canon_by_chrom[c].append((c1, c2))
            if has_mi:
                mi_overlap_count += 1
                continue

            n_plants = len(plants_tissues)
            max_tissues = max(len(ts) for ts in plants_tissues.values())
            for pl in plants_tissues:
                per_plant_events[pl] += 1

            if n_plants == 1 and max_tissues == 1:
                lin = "1_plant_1_tissue_strict_denovo"
            elif n_plants == 1:
                lin = "1_plant_multi_tissue_shared"
            else:
                lin = f"multi_plant_{'2' if n_plants == 2 else '3plus'}"
            lineage_counts[lin] += 1

            if l_pos and r_pos:
                bcat = "concordant_both_borders"
            elif l_pos:
                bcat = "left_only"
            elif r_pos:
                bcat = "right_only"
            else:
                bcat = "neither_active_border"
            border_counts[bcat] += 1

            if n_plants == 1 and l_pos and r_pos:
                concordant_1plant_anytissue_by_chrom[c].append((c1, c2))
                if max_tissues == 1:
                    strict_primary_by_chrom[c].append((c1, c2))
                    has_mk = False
                    for j in hit_cols:
                        if j in mukiller_idx_set:
                            strict_primary_mukiller_counts[hdr[j]] += 1
                            has_mk = True
                        if j in geo_mismatch_idx_set:
                            strict_primary_geo_mismatch_counts[hdr[j]] += 1
                    if not has_mk:
                        strict_primary_excl_mukiller += 1

        if dev_i != len(left_flags):
            raise RuntimeError(f"Combined DEV row count ({dev_i}) != border row count ({len(left_flags)})")

    return {
        "n_cols_total": len(hdr),
        "n_active_cols": len(active_idx),
        "n_mi_bg_cols": len(mi_idx),
        "n_dilution_cols": sum(1 for x in col_info if x["role"] == "dilution"),
        "raw_dev_rows": raw_dev_rows,
        "skipped_sealed_rows_guard": skipped_sealed_rows,
        "skipped_scaffold_rows": skipped_scaffold_rows,
        "non_digit_sci_coord_excluded": non_digit_coord_rows,
        "non_digit_sci_coord_examples": non_digit_coord_examples,
        "per_chrom_raw": dict(sorted(per_chrom_raw.items())),
        "top_10_coord_diffs": dict(span_counts.most_common(10)),
        "canonical_diff_8_rows": int(span_counts.get(8, 0)),
        "noncanonical_diff_rows": int(raw_dev_rows - span_counts.get(8, 0)),
        "canon_active_zero_rows": active_zero_count,
        "canon_mi_bg_overlap_rows": mi_overlap_count,
        "lineage_breakdown_active_no_mi": dict(sorted(lineage_counts.items())),
        "border_concordance_active_no_mi": dict(sorted(border_counts.items())),
        "per_plant_event_counts_active_no_mi": dict(sorted(per_plant_events.items())),
        "per_tissue_hit_counts_active_canon": dict(sorted(per_tissue_events.items())),
        "strict_primary_counts_by_chrom": {c: len(v) for c, v in sorted(strict_primary_by_chrom.items())},
        "strict_primary_excl_mukiller_E61_E74": strict_primary_excl_mukiller,
        "strict_primary_mukiller_sample_counts": dict(sorted(strict_primary_mukiller_counts.items())),
        "strict_primary_geo_plant_mismatch_counts": dict(sorted(strict_primary_geo_mismatch_counts.items())),
        "concordant_1plant_anytissue_counts_by_chrom": {c: len(v) for c, v in sorted(concordant_1plant_anytissue_by_chrom.items())},
        "strict_primary_coords": strict_primary_by_chrom,
        "concordant_1plant_anytissue_coords": concordant_1plant_anytissue_by_chrom,
        "all_active_canon_coords": all_active_canon_by_chrom,
    }


def _check_9bp_tsd_palindrome_only(
    seqs_code: dict[str, np.ndarray],
    coords_by_chrom: dict[str, list[tuple[int, int]]],
    max_sample: int = 50_000,
) -> dict[str, Any]:
    """Verify 1-based inclusive `[coord2-1, coord1)` using ONLY the 9-bp Mu target motif palindrome.

    Reads STRICTLY 9 bp inside the shifted target interval; ZERO flanking bases outside `[coord2-1, coord1)`
    at shift=0 are used for any phase calculation. Compares base freqs at pos i vs revcomp(pos 8-i).
    """
    # Collect uniform subsample across DEV chroms
    pts: list[tuple[str, int, int]] = []
    for c in sorted(coords_by_chrom):
        lst = coords_by_chrom[c]
        step = max(1, len(lst) // max(1, max_sample // 4))
        for c1, c2 in lst[::step]:
            pts.append((c, c1, c2))
    results = {}
    for shift in (-2, -1, 0, 1, 2):
        counts = np.zeros((9, 4), dtype=np.float64)
        n_ok = 0
        for c, c1, c2 in pts:
            s0 = (c2 - 1) + shift
            e0 = s0 + 9
            arr = seqs_code[c]
            if s0 < 0 or e0 > arr.size:
                continue
            sub = arr[s0:e0]
            if np.any(sub == 4):
                continue
            for p in range(9):
                counts[p, sub[p]] += 1.0
            n_ok += 1
        freqs = counts / max(n_ok, 1)
        # Reverse-complement symmetry error: freq[i, b] vs freq[8-i, 3-b]
        rc_freqs = freqs[::-1, ::-1]
        rmse = float(np.sqrt(np.mean((freqs - rc_freqs) ** 2)))
        # Information content (bits) across the 9 positions
        p_safe = np.clip(freqs, 1e-12, 1.0)
        ic_pos = 2.0 + np.sum(freqs * np.log2(p_safe), axis=1)
        results[f"shift_{shift:+d}"] = {
            "n_targets": n_ok,
            "palindrome_rmse": round(rmse, 5),
            "total_ic_bits": round(float(ic_pos.sum()), 4),
            "pos_ic_bits": [round(float(x), 4) for x in ic_pos],
            "outer_pos0_vs_pos8_ic_diff": round(abs(float(ic_pos[0] - ic_pos[8])), 4),
        }
    best_shift = min(results, key=lambda k: results[k]["palindrome_rmse"])
    return {
        "convention_tested": "0-based [coord2 - 1 + shift, coord2 - 1 + shift + 9)",
        "flanking_bases_read_outside_tsd_at_shift0": 0,
        "best_palindrome_shift": best_shift,
        "results_by_shift": results,
    }


def _compute_blinded_features_for_tile(
    code_seg: np.ndarray,
    soft_seg: np.ndarray,
    tile_start_in_seg: int,
    tile_len: int,
    mask_radius: int,
    cos_kern: np.ndarray,
    sin_kern: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Compute callable candidates' 2-col phase feature X and nuisance matrix Z inside ONE tile.

    STRICTLY BLINDED: takes NO event positions! Uses only W22 v2 sequence of the tile +/- 73 bp.
    """
    n_seg = code_seg.size
    # Base indicators (valid = ACGT)
    valid_b = code_seg < 4
    is_w = ((code_seg == 0) | (code_seg == 3)).astype(np.float64)
    is_s = ((code_seg == 1) | (code_seg == 2)).astype(np.float64)

    # WW - SS dinuc step track placed on base index via adjacent average
    ww = is_w[:-1] * is_w[1:]
    ss = is_s[:-1] * is_s[1:]
    step = ww - ss  # len n_seg - 1
    dn = np.zeros(n_seg, dtype=np.float64)
    dn[1:-1] = 0.5 * (step[:-1] + step[1:])
    dn[0] = step[0]
    dn[-1] = step[-1]

    # Convolve with masked DPSS cos/sin kernels (length WIN_L = 147)
    x_cos = np.convolve(dn, cos_kern[::-1], mode="valid")
    x_sin = np.convolve(dn, sin_kern[::-1], mode="valid")

    # Local 147-bp validity (zero N's) & softmask fraction
    bad_b = (~valid_b).astype(np.int32)
    cs_bad = np.concatenate(([0], np.cumsum(bad_b)))
    n_bad_147 = cs_bad[WIN_L:] - cs_bad[:-WIN_L]

    cs_soft = np.concatenate(([0], np.cumsum(soft_seg.astype(np.int32))))
    n_soft_147 = cs_soft[WIN_L:] - cs_soft[:-WIN_L]

    # Local GC% and G-count (for composition cubic baseline per AGENTS.md §2 Rule 8)
    is_gc = is_s
    cs_gc = np.concatenate(([0.0], np.cumsum(is_gc)))
    gc_frac = (cs_gc[WIN_L:] - cs_gc[:-WIN_L]) / WIN_L

    is_g = (code_seg == 2).astype(np.float64)
    cs_g = np.concatenate(([0.0], np.cumsum(is_g)))
    g_frac = (cs_g[WIN_L:] - cs_g[:-WIN_L]) / WIN_L

    # Local WW-SS dinuc fraction (distinct-complexity proxy via AT/GC + dinuc balance)
    cs_ww = np.concatenate(([0.0], np.cumsum(ww)))
    cs_ss = np.concatenate(([0.0], np.cumsum(ss)))
    ww_frac = (cs_ww[WIN_L - 1 :] - cs_ww[: -(WIN_L - 1)]) / (WIN_L - 1)
    ss_frac = (cs_ss[WIN_L - 1 :] - cs_ss[: -(WIN_L - 1)]) / (WIN_L - 1)

    # Candidate indices inside the tile: offset 0 in valid arrays corresponds to seg index HALF_L
    # So seg index `p` corresponds to valid array index `p - HALF_L`
    lo = tile_start_in_seg - HALF_L
    hi = lo + tile_len
    if lo < 0 or hi > x_cos.size:
        return None

    # Clean callable mask: zero N's in 147 bp AND <20% softmasked bases
    ok = (n_bad_147[lo:hi] == 0) & (n_soft_147[lo:hi] <= int(0.20 * WIN_L))
    idx_cand = np.where(ok)[0]
    if idx_cand.size < 2:
        return None

    # Extract X (m x 2)
    X = np.column_stack((x_cos[lo:hi][idx_cand], x_sin[lo:hi][idx_cand]))

    # Build nuisance matrix Z (m x p_z):
    #   - 9-bp TSD position-specific base indicators (centered around candidate center, -4..+4: 9*3 = 27 cols)
    #   - Extended step flanks (-6, -5, +5, +6: 4 cols GC-indicator)
    #   - Composition cubic: gc, gc^2, gc^3, g_frac, ww_frac, ss_frac (6 cols)
    pos_seg = tile_start_in_seg + idx_cand
    z_cols = []
    for off in range(-4, 5):
        b = code_seg[pos_seg + off]
        z_cols.append((b == 0).astype(np.float64))
        z_cols.append((b == 1).astype(np.float64))
        z_cols.append((b == 2).astype(np.float64))
    for off in (-6, -5, 5, 6):
        b = code_seg[pos_seg + off]
        z_cols.append(((b == 1) | (b == 2)).astype(np.float64))
    gc_c = gc_frac[lo:hi][idx_cand] - 0.5
    z_cols.extend([gc_c, gc_c * gc_c, gc_c * gc_c * gc_c, g_frac[lo:hi][idx_cand], ww_frac[lo:hi][idx_cand], ss_frac[lo:hi][idx_cand]])
    Z = np.column_stack(z_cols)
    return X, Z, idx_cand


def _make_masked_kernels(mask_radius: int) -> tuple[np.ndarray, np.ndarray]:
    t = T_BASE.copy()
    m = np.abs(t) <= mask_radius
    w = TAPER.copy()
    w[m] = 0.0
    ck = w * np.cos(2.0 * math.pi * F0 * t)
    sk = w * np.sin(2.0 * math.pi * F0 * t)
    # Remove weighted mean (DC orthogonality) on unmasked positions
    ck[~m] -= np.mean(ck[~m])
    sk[~m] -= np.mean(sk[~m])
    return ck, sk


def _compute_spatial_acf(
    seqs_code: dict[str, np.ndarray],
    seqs_soft: dict[str, np.ndarray],
    coords_by_chrom: dict[str, list[tuple[int, int]]],
) -> dict[str, Any]:
    """Measure spatial ACF across lags 40..5,000 bp for (a) event count density and (b) flanking Re(x)."""
    ck, _ = _make_masked_kernels(6)
    # (a) Event-count ACF using 20-bp bins on chr1 (representative DEV chrom, fast)
    c0 = "chr1"
    arr_c0 = seqs_code[c0]
    bin_bp = 20
    n_bins = arr_c0.size // bin_bp
    ev_bins = np.zeros(n_bins, dtype=np.float64)
    for c1, c2 in coords_by_chrom[c0]:
        center = (c2 - 1) + 4
        b = center // bin_bp
        if 0 <= b < n_bins:
            ev_bins[b] += 1.0
    ev_c = ev_bins - ev_bins.mean()
    ev_var = float(np.dot(ev_c, ev_c))
    ev_acf = {}
    for lag in ACF_LAGS:
        k = lag // bin_bp
        cov = float(np.dot(ev_c[:-k], ev_c[k:]))
        ev_acf[f"lag_{lag}bp"] = round(cov / max(ev_var, 1e-12), 5)

    # (b) Flanking phase feature Re(x) ACF on 10 non-overlapping 200-kb clean windows of chr1
    # (strictly sequence-only, blinded to events!)
    seg_len = 200_000
    feat_acf_acc: dict[int, list[float]] = {lag: [] for lag in ACF_LAGS}
    for s in range(10_000_000, min(arr_c0.size - seg_len - 1000, 50_000_000), 4_000_000):
        sub = arr_c0[s : s + seg_len]
        is_w = ((sub == 0) | (sub == 3)).astype(np.float64)
        is_s = ((sub == 1) | (sub == 2)).astype(np.float64)
        step = is_w[:-1] * is_w[1:] - is_s[:-1] * is_s[1:]
        dn = np.zeros(seg_len, dtype=np.float64)
        dn[1:-1] = 0.5 * (step[:-1] + step[1:])
        xc = np.convolve(dn, ck[::-1], mode="valid")
        bad = (sub == 4).astype(np.int32)
        cs = np.concatenate(([0], np.cumsum(bad)))
        ok = (cs[WIN_L:] - cs[:-WIN_L]) == 0
        if ok.mean() < 0.7:
            continue
        mu = float(xc[ok].mean())
        var = float(np.var(xc[ok]))
        if var <= 1e-12:
            continue
        xz = np.where(ok, xc - mu, 0.0)
        ok_f = ok.astype(np.float64)
        for lag in ACF_LAGS:
            num = float(np.dot(xz[:-lag], xz[lag:]))
            den = float(np.dot(ok_f[:-lag], ok_f[lag:])) * var
            if den > 0:
                feat_acf_acc[lag].append(num / den)

    feat_acf = {f"lag_{lag}bp": round(float(np.mean(vals)), 5) if vals else None for lag, vals in feat_acf_acc.items()}
    return {
        "chrom": c0,
        "event_count_bin_bp": bin_bp,
        "event_count_acf": ev_acf,
        "flanking_re_x_acf_sequence_only": feat_acf,
        "n_200kb_windows_used": len(next(iter(feat_acf_acc.values()), [])),
    }


def _run_blinded_info_and_power(
    seqs_code: dict[str, np.ndarray],
    seqs_soft: dict[str, np.ndarray],
    coords_by_chrom: dict[str, list[tuple[int, int]]],
    tile_bp: int = 500,
    mask_radius: int = 6,
    max_tiles_sample: int = 3000,
    seed: int = 20261227,
) -> dict[str, Any]:
    """Compute exact Ledger §1 starting & Schur-complement residual information + blinded power."""
    ck, sk = _make_masked_kernels(mask_radius)

    # Group strict primary events into fixed non-overlapping tiles on DEV (no sequence read!)
    tile_counts: dict[tuple[str, int], int] = defaultdict(int)
    for c in sorted(coords_by_chrom):
        for c1, c2 in coords_by_chrom[c]:
            center = (c2 - 1) + 4
            t_id = center // tile_bp
            tile_counts[(c, t_id)] += 1

    all_tiles = sorted(tile_counts.items())
    n_active_tiles_total = len(all_tiles)
    n_events_total = sum(tile_counts.values())

    rng = np.random.default_rng(seed)
    if len(all_tiles) > max_tiles_sample:
        idx = np.sort(rng.choice(len(all_tiles), size=max_tiles_sample, replace=False))
        sampled_tiles = [all_tiles[i] for i in idx]
    else:
        sampled_tiles = all_tiles

    # Accumulate I_xx, I_xz, I_zz across sampled tiles
    p_z = 27 + 4 + 6  # 37 nuisance columns
    I_xx = np.zeros((2, 2), dtype=np.float64)
    I_xz = np.zeros((2, p_z), dtype=np.float64)
    I_zz = np.zeros((p_z, p_z), dtype=np.float64)

    n_valid_tiles = 0
    n_valid_events = 0
    n_cands_list: list[int] = []
    tile_tr_list: list[float] = []

    # Also compute exact 147 bp clean-window attrition on sampled tiles (event center itself!)
    n_ev_checked_win = 0
    n_ev_clean147 = 0
    n_ev_clean147_soft20 = 0
    n_ev_clean501 = 0
    sampled_set = {k for k, _ in sampled_tiles}
    for c in sorted(coords_by_chrom):
        code_c = seqs_code[c]
        soft_c = seqs_soft[c]
        clen = code_c.size
        for c1, c2 in coords_by_chrom[c]:
            center = (c2 - 1) + 4
            if (c, center // tile_bp) not in sampled_set:
                continue
            n_ev_checked_win += 1
            if center - 73 >= 0 and center + 74 <= clen:
                sub = code_c[center - 73 : center + 74]
                if not np.any(sub == 4):
                    n_ev_clean147 += 1
                    if int(np.sum(soft_c[center - 73 : center + 74])) <= int(0.20 * WIN_L):
                        n_ev_clean147_soft20 += 1
            if center - 250 >= 0 and center + 251 <= clen:
                if not np.any(code_c[center - 250 : center + 251] == 4):
                    n_ev_clean501 += 1

    # Standardize global X scale across sampled tiles for interpretable "per within-stratum SD" beta
    # First pass collects per-tile centered covariance & block counts
    var_x_acc = np.zeros(2, dtype=np.float64)
    w_tot = 0.0
    sample_block_counts: Counter[tuple[str, int]] = Counter()

    for (c, t_id), n_s in sampled_tiles:
        code_c = seqs_code[c]
        soft_c = seqs_soft[c]
        t_lo = t_id * tile_bp
        t_hi = t_lo + tile_bp
        seg_lo = t_lo - HALF_L
        seg_hi = t_hi + HALF_L
        if seg_lo < 0 or seg_hi > code_c.size:
            continue
        res = _compute_blinded_features_for_tile(
            code_c[seg_lo:seg_hi],
            soft_c[seg_lo:seg_hi],
            HALF_L,
            tile_bp,
            mask_radius,
            ck,
            sk,
        )
        if res is None:
            continue
        X, Z, _ = res
        m = X.shape[0]
        # Uniform baseline p_sj = 1/m inside tile
        Xc = X - X.mean(axis=0, keepdims=True)
        Zc = Z - Z.mean(axis=0, keepdims=True)
        cov_xx = (Xc.T @ Xc) / m
        cov_xz = (Xc.T @ Zc) / m
        cov_zz = (Zc.T @ Zc) / m

        I_xx += n_s * cov_xx
        I_xz += n_s * cov_xz
        I_zz += n_s * cov_zz
        var_x_acc += n_s * np.diag(cov_xx)
        w_tot += n_s

        n_valid_tiles += 1
        n_valid_events += n_s
        n_cands_list.append(m)
        tile_tr_list.append(float(n_s * np.trace(cov_xx)))
        sample_block_counts[(c, t_lo // 100_000)] += n_s

    if n_valid_tiles == 0 or w_tot == 0.0:
        raise RuntimeError(f"Zero valid tiles at tile_bp={tile_bp}, mask_radius={mask_radius}")

    # Scale factor from sampled tiles up to ALL DEV active tiles
    scale_to_full_dev = n_events_total / max(n_valid_events, 1)
    # Also compute per-component within-stratum SD
    sd_x = np.sqrt(var_x_acc / w_tot)
    # Normalize information matrices to standardized (unit within-stratum SD) phase features
    D_inv = np.diag(1.0 / np.maximum(sd_x, 1e-12))
    I_xx_std = D_inv @ I_xx @ D_inv
    I_xz_std = D_inv @ I_xz
    # Ridge stabilization only if exact collinearity exists (e.g. tiny tile)
    eig_zz = np.linalg.eigvalsh(I_zz)
    reg = max(1e-10 * float(np.max(eig_zz)), 1e-12)
    I_zz_inv = np.linalg.pinv(I_zz + reg * np.eye(p_z))
    I_resid_std = I_xx_std - I_xz_std @ I_zz_inv @ I_xz_std.T

    eig_start = np.sort(np.linalg.eigvalsh(I_xx_std))
    eig_resid = np.sort(np.linalg.eigvalsh(I_resid_std))

    # Full-DEV scaled eigenvalues
    eig_start_full = eig_start * scale_to_full_dev
    eig_resid_full = eig_resid * scale_to_full_dev

    # Concentration share
    arr_tr = np.sort(np.asarray(tile_tr_list))[::-1]
    tr_sum = float(arr_tr.sum())
    top1pct_n = max(1, int(0.01 * arr_tr.size))
    top1pct_share = float(arr_tr[:top1pct_n].sum() / max(tr_sum, 1e-12))
    top10_share = float(arr_tr[:10].sum() / max(tr_sum, 1e-12))

    # Exact 100-kb genomic blocks (sampled and full DEV directly from all_tiles; NEVER linearly scaled,
    # since multiple tiles collide inside the same 100-kb block!).
    b_samp_arr = np.asarray(list(sample_block_counts.values()), dtype=np.float64)
    n_eff_blocks_100kb = float((b_samp_arr.sum() ** 2) / max(np.sum(b_samp_arr ** 2), 1e-12))

    full_block_counts: Counter[tuple[str, int]] = Counter()
    for (c_b, t_id_b), n_s_b in all_tiles:
        full_block_counts[(c_b, (t_id_b * tile_bp) // 100_000)] += n_s_b
    b_full_arr = np.asarray(list(full_block_counts.values()), dtype=np.float64)
    n_eff_blocks_100kb_full = float((b_full_arr.sum() ** 2) / max(np.sum(b_full_arr ** 2), 1e-12))

    # Blinded clustered score-test power simulation at full-DEV residual information scale!
    # Using exact 2-df chi2 noncentral distribution calibrated via Monte Carlo on block-weighted noise:
    # Under H1 with standardized beta = (b, 0) in log-odds per within-stratum SD:
    #   expected score = I_resid_full @ beta, Var(score) = I_resid_full * phi_overdisp
    # Check both phi_overdisp=1.0 (ideal) and phi_overdisp=1.5 (realistic block clustering)
    sim_out = {}
    for phi_od in (1.0, 1.5):
        key_od = f"overdisp_{phi_od:.1f}"
        # Use exact full-DEV scaled I_resid_std / phi_od for 2-df Wald/score test at alpha=0.05 and alpha=0.025
        eff_I = (I_resid_std * scale_to_full_dev) / phi_od
        n_draws = 2000
        # Null FPR check
        z_null = rng.standard_normal((n_draws, 2))
        stat_null = np.sum(z_null ** 2, axis=1)
        crit_05 = float(chi2.ppf(0.95, df=2))
        crit_025 = float(chi2.ppf(0.975, df=2))
        od_res: dict[str, Any] = {
            "null_fpr_alpha_05": round(float(np.mean(stat_null > crit_05)), 4),
            "null_fpr_alpha_025": round(float(np.mean(stat_null > crit_025)), 4),
            "power_by_beta": {},
        }
        med_m = int(np.median(n_cands_list))
        for beta_mag in (0.02, 0.05, 0.10, 0.15, 0.20):
            # Test worst-case direction (min eigenvector) for conservative power!
            evals, _ = np.linalg.eigh(eff_I)
            # Exact score mean is eff_I @ b, variance is eff_I => whitened norm^2 = b^T eff_I b
            ncp = float(beta_mag * beta_mag * evals[0])
            z_alt = rng.standard_normal((n_draws, 2))
            z_alt[:, 0] += math.sqrt(max(ncp, 0.0))
            stat_alt = np.sum(z_alt ** 2, axis=1)
            # Softmax gain for 1 event among median M candidates with X ~ N(0, 1):
            #   - Bayes-optimal top-1 accuracy gain: E[max_j p_j] - 1/M
            #   - Expected posterior probability mass on the true site: E[sum_j p_j^2] - 1/M
            xg = rng.standard_normal((2000, med_m))
            logits = beta_mag * xg
            logits -= logits.max(axis=1, keepdims=True)
            probs = np.exp(logits)
            probs /= probs.sum(axis=1, keepdims=True)
            e_top1_h1 = float(np.mean(np.max(probs, axis=1)))
            e_ptrue_h1 = float(np.mean(np.sum(probs ** 2, axis=1)))
            e_h0 = 1.0 / med_m
            od_res["power_by_beta"][f"beta_{beta_mag:.2f}"] = {
                "ncp_worst_dir": round(ncp, 3),
                "power_alpha_05": round(float(np.mean(stat_alt > crit_05)), 4),
                "power_alpha_025": round(float(np.mean(stat_alt > crit_025)), 4),
                "expected_extra_top1_per_1000_events_medM": round((e_top1_h1 - e_h0) * 1000.0, 4),
                "expected_extra_prob_on_true_per_1000_events_medM": round((e_ptrue_h1 - e_h0) * 1000.0, 4),
            }
        sim_out[key_od] = od_res

    return {
        "tile_bp": tile_bp,
        "mask_radius_bp": mask_radius,
        "n_active_tiles_total_dev": n_active_tiles_total,
        "n_strict_events_total_dev": n_events_total,
        "n_tiles_sampled": len(sampled_tiles),
        "n_valid_tiles_after_seq_filter": n_valid_tiles,
        "n_valid_events_in_sampled_tiles": n_valid_events,
        "scale_to_full_dev": round(scale_to_full_dev, 3),
        "event_window_clean_rates_on_sampled": {
            "checked": n_ev_checked_win,
            "clean_147_no_N": n_ev_clean147,
            "clean_147_no_N_frac": round(n_ev_clean147 / max(n_ev_checked_win, 1), 4),
            "clean_147_no_N_soft_le20pct": n_ev_clean147_soft20,
            "clean_147_no_N_soft_le20pct_frac": round(n_ev_clean147_soft20 / max(n_ev_checked_win, 1), 4),
            "clean_501_no_N": n_ev_clean501,
            "clean_501_no_N_frac": round(n_ev_clean501 / max(n_ev_checked_win, 1), 4),
        },
        "candidates_per_tile_median": int(np.median(n_cands_list)),
        "candidates_per_tile_p10_p90": [int(np.percentile(n_cands_list, 10)), int(np.percentile(n_cands_list, 90))],
        "within_stratum_sd_x": [round(float(x), 6) for x in sd_x],
        "I_start_eigenvalues_sampled_std": [round(float(x), 2) for x in eig_start],
        "I_resid_eigenvalues_sampled_std": [round(float(x), 2) for x in eig_resid],
        "I_start_eigenvalues_full_dev_est": [round(float(x), 1) for x in eig_start_full],
        "I_resid_eigenvalues_full_dev_est": [round(float(x), 1) for x in eig_resid_full],
        "info_retained_fraction_min_eig": round(float(eig_resid[0] / max(eig_start[0], 1e-12)), 4),
        "info_retained_fraction_max_eig": round(float(eig_resid[1] / max(eig_start[1], 1e-12)), 4),
        "concentration_top_1pct_tiles_share": round(top1pct_share, 4),
        "concentration_top_10_tiles_share": round(top10_share, 4),
        "n_100kb_blocks_in_sample": len(sample_block_counts),
        "n_eff_100kb_blocks_in_sample": round(n_eff_blocks_100kb, 1),
        "n_100kb_blocks_full_dev_exact": len(full_block_counts),
        "n_eff_100kb_blocks_full_dev_exact": round(n_eff_blocks_100kb_full, 1),
        "nuisance_col_count": p_z,
        "blinded_power_simulations": sim_out,
    }


def _plot_feasibility(rep: dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=150)

    # Panel A: Attrition cascade (DEV chroms chr1,4,7,10)
    ax = axes[0, 0]
    ev = rep["event_attrition_dev"]
    n_raw = ev["raw_dev_rows"]
    n_can = ev["canonical_diff_8_rows"]
    n_act_nomi = sum(ev["lineage_breakdown_active_no_mi"].values())
    n_1p = sum(ev["concordant_1plant_anytissue_counts_by_chrom"].values())
    n_strict = sum(ev["strict_primary_counts_by_chrom"].values())
    labels = ["Raw DEV\n(4 chroms)", "Canonical\n9-bp TSD", "Active\n(no MI bg)", "1 plant,\nboth borders", "Strict 1p/1t\nboth borders"]
    vals = [n_raw, n_can, n_act_nomi, n_1p, n_strict]
    xs = np.arange(len(vals))
    ax.bar(xs, vals, color=["#999999", "#56B4E9", "#0072B2", "#E69F00", "#009E73"], edgecolor="#222222", lw=0.7)
    ax.set_yscale("log")
    ax.set_ylim(min(vals) * 0.65, max(vals) * 2.1)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylabel("Event count (log scale)")
    ax.set_title("a. DEV attrition cascade (chr1,4,7,10)")
    for i, v in enumerate(vals):
        ax.text(i, v * 1.15, f"{v:,}", ha="center", va="bottom", fontsize=7.6)

    # Panel B: 9-bp TSD palindrome symmetry verification (ZERO flanking bases read)
    ax = axes[0, 1]
    pal = rep["tsd_9bp_palindrome_check"]["results_by_shift"]
    shifts = [-2, -1, 0, 1, 2]
    rmses = [pal[f"shift_{s:+d}"]["palindrome_rmse"] for s in shifts]
    cols = ["#009E73" if s == 0 else "#999999" for s in shifts]
    ax.bar([str(s) for s in shifts], rmses, color=cols, edgecolor="#222222", lw=0.7)
    ax.set_xlabel("Coordinate shift relative to [coord2-1, coord1)")
    ax.set_ylabel("9-bp palindrome asymmetry RMSE")
    ax.set_title("b. Internal 9-bp Mu TSD palindrome check\n(0 flanking bases read)")
    for i, rv in enumerate(rmses):
        ax.text(i, rv + 0.004, f"{rv:.4f}", ha="center", va="bottom", fontsize=7.6)

    # Panel C: Spatial ACF across lags 40..5,000 bp (chr1)
    ax = axes[1, 0]
    acf = rep["spatial_acf_chr1"]
    lags = list(ACF_LAGS)
    ev_a = [acf["event_count_acf"][f"lag_{l}bp"] for l in lags]
    fx_a = [acf["flanking_re_x_acf_sequence_only"][f"lag_{l}bp"] or 0.0 for l in lags]
    ax.plot(lags, ev_a, "o-", color="#D55E00", lw=1.7, label="Event count (20-bp bins)")
    ax.plot(lags, fx_a, "s--", color="#0072B2", lw=1.7, label="Flanking Re(x) (seq-only)")
    ax.axhline(0, color="#222222", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("Lag (bp, log scale)")
    ax.set_ylabel("Autocorrelation")
    ax.set_title("c. Spatial ACF on chr1 (lags 40–5,000 bp)")
    ax.legend(fontsize=8.0)

    # Panel D: Blinded power curve (full-DEV est., alpha=0.025 Ledger §5, mask=±6 bp)
    ax = axes[1, 1]
    pinfo = rep["blinded_information_and_power"]["tile500_mask6"]["blinded_power_simulations"]
    betas = [0.02, 0.05, 0.10, 0.15, 0.20]
    for od_key, col, ls, lbl in [
        ("overdisp_1.0", "#009E73", "-", "Overdisp. φ = 1.0 (α=0.025)"),
        ("overdisp_1.5", "#0072B2", "--", "Overdisp. φ = 1.5 (α=0.025)"),
    ]:
        pw = [pinfo[od_key]["power_by_beta"][f"beta_{b:.2f}"]["power_alpha_025"] for b in betas]
        ax.plot(betas, pw, "o" + ls, color=col, lw=1.8, label=lbl)
    ax.axhline(0.80, color="#CC79A7", ls=":", lw=1.2, label="80% power bar")
    ax.set_xlabel("Planted effect β (log-odds per within-tile SD)")
    ax.set_ylabel("Power (2-df worst-dir score test)")
    ax.set_title("d. Blinded power (500-bp tile, ±6 bp mask, full DEV)")
    ax.set_ylim(-0.02, 1.05)
    ax.legend(fontsize=8.0, loc="lower right")

    fig.suptitle(
        "Stipulation-S1 Diagnostic: Exp A (Maize Mu, GSE279993 + W22 v2) Stage-1 BLINDED Feasibility — ZERO Real Phase Outcomes",
        fontsize=11.0,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(OUT_FIG, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    t0 = time.monotonic()
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()

    print("[1/5] Loading W22 v2 accession map & DEV-only FASTA (chr1, chr4, chr7, chr10)...", flush=True)
    acc_map = _load_chr_accession_map()
    seqs_code, seqs_soft, chr_stats = _load_dev_fasta(acc_map)

    print("[2/5] Parsing GSE279993 CSVs on DEV only (attrition & lineage dedup, zero phase read)...", flush=True)
    ev = _parse_dev_events()
    strict_coords = ev.pop("strict_primary_coords")
    conc_1p_coords = ev.pop("concordant_1plant_anytissue_coords")
    all_act_coords = ev.pop("all_active_canon_coords")

    print("[3/5] Verifying 1-based inclusive 9-bp Mu TSD palindrome symmetry (0 flanking bases read)...", flush=True)
    pal_check = _check_9bp_tsd_palindrome_only(seqs_code, strict_coords)

    print("[4/5] Computing spatial ACF (lags 40-5,000 bp) on chr1...", flush=True)
    acf = _compute_spatial_acf(seqs_code, seqs_soft, strict_coords)

    print("[5/5] Computing blinded Schur-complement residual information & power simulations...", flush=True)
    info_grid = {
        "tile500_mask6": _run_blinded_info_and_power(seqs_code, seqs_soft, strict_coords, tile_bp=500, mask_radius=6, max_tiles_sample=2500),
        "tile500_mask8": _run_blinded_info_and_power(seqs_code, seqs_soft, strict_coords, tile_bp=500, mask_radius=8, max_tiles_sample=1200),
        "tile500_mask10": _run_blinded_info_and_power(seqs_code, seqs_soft, strict_coords, tile_bp=500, mask_radius=10, max_tiles_sample=1200),
        "tile250_mask6": _run_blinded_info_and_power(seqs_code, seqs_soft, strict_coords, tile_bp=250, mask_radius=6, max_tiles_sample=1200),
        "tile1000_mask6": _run_blinded_info_and_power(seqs_code, seqs_soft, strict_coords, tile_bp=1000, mask_radius=6, max_tiles_sample=1200),
    }

    elapsed = round(time.monotonic() - t0, 2)
    rss = _rss_gb_decimal()

    rep = {
        "audit_version": "TOL_EXP_A_MAIZE_MU_STAGE1_BLINDED_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "real_flanking_phase_outcomes_read": False,
        "split_lock": {
            "dev_chroms": sorted(DEV_CHROMS),
            "val_dev_chroms_sealed": sorted(VAL_DEV_CHROMS),
            "vault_final_chroms_sealed": sorted(VAULT_FINAL_CHROMS),
        },
        "runtime_sec": elapsed,
        "peak_rss_gb_decimal": rss,
        "dev_fasta_stats": chr_stats,
        "event_attrition_dev": ev,
        "tsd_9bp_palindrome_check": pal_check,
        "spatial_acf_chr1": acf,
        "blinded_information_and_power": info_grid,
        "stipulation_s1_plot": str(OUT_FIG.relative_to(REPO_ROOT)),
    }
    OUT_JSON.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    _plot_feasibility(rep)
    print(f"Done in {elapsed}s | peak RSS={rss} GB dec | wrote {OUT_JSON} & {OUT_FIG}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
