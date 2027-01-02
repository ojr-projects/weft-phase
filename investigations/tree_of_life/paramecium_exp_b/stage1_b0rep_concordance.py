#!/usr/bin/env python3
"""Blinded Stage-1 Order-1 audit for Paramecium Exp B (ISWI1 / ICOP WGS).

STRICT BLINDING & VAULT RULES:
- ZERO 10.3 bp sequence scoring, FASTA parsing, or phase-vs-retention analysis.
- Strictly blinded B0-rep concordance, depth/attrition, between-replicate
  overdispersion, ICOP descriptive overlap, and MILORD denominator auditing.
- Enforces exp_b_guard.load_paramecium_lock() and assert_dev_scaffold_only() at
  line 1 of every parser loop (0 VAULT_FINAL records read or touched).
- Zero AST assert statements; strictly python3 -O clean; stdlib-only.
"""
from __future__ import annotations

import argparse, ast, bisect, gzip, json, math, os, resource, subprocess, sys, time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    DEFAULT_LOCK_PATH, DEFAULT_SIZING_JSON_PATH, assert_dev_scaffold_only,
    extract_scaffold_from_ies_id, load_paramecium_lock, sha256_file,
)

DEFAULT_WGS_DIR = Path("/home/oliver/data/weft_shared/paramecium/b1_core_wgs")
DEFAULT_DEV_IES_GFF3 = Path("/home/oliver/data/weft_shared/paramecium/refs/dev_ies_mac_with_ies.gff3")
DEFAULT_OUT_JSON = REPO_ROOT / "results" / "paramecium_exp_b" / "b0_rep_concordance_and_denominators.json"
EXPECTED_DEV_IES_COUNT, EXPECTED_DEV_WGD1_COMPONENTS, CHI2_DF1_MEDIAN = 33987, 400, 0.454936423119572

RUN_SPECS: tuple[dict[str, str], ...] = (
    {"run_accession": "ERR2010816", "label": "ISWI1-KD1", "study": "PRJEB21344", "condition": "ISWI1-KD", "replicate": "rep1", "role": "primary_treatment"},
    {"run_accession": "ERR2010819", "label": "ND7-KD1", "study": "PRJEB21344", "condition": "ND7-KD", "replicate": "rep1", "role": "primary_control"},
    {"run_accession": "ERR2010817", "label": "ISWI1-KD2", "study": "PRJEB21344", "condition": "ISWI1-KD", "replicate": "rep2", "role": "primary_treatment"},
    {"run_accession": "ERR2010820", "label": "ND7-KD2", "study": "PRJEB21344", "condition": "ND7-KD", "replicate": "rep2", "role": "primary_control"},
    {"run_accession": "ERR12053504", "label": "ND7-2025", "study": "PRJEB64685", "condition": "ND7-KD", "replicate": "n1", "role": "icop_control"},
    {"run_accession": "ERR12053505", "label": "ICOP1-KD", "study": "PRJEB64685", "condition": "ICOP1-KD", "replicate": "n1", "role": "icop_treatment"},
    {"run_accession": "ERR12053506", "label": "ICOP2-KD", "study": "PRJEB64685", "condition": "ICOP2-KD", "replicate": "n1", "role": "icop_treatment"},
    {"run_accession": "ERR12053507", "label": "ICOP1/2-KD", "study": "PRJEB64685", "condition": "ICOP1/2-KD", "replicate": "n1", "role": "icop_treatment"},
)
MILORD_CANONICAL_CATS = frozenset({"canonical_exact", "canonical_microhomology_shift"})
MILORD_ALL_ALT_CATS = (
    "alt_boundary_internal", "alt_boundary_external", "alt_boundary_short_shift_le2bp",
    "alt_boundary_adjacent_external", "partial_internal", "external_encompassing",
    "multi_ies_spanning_or_merged", "other_overlapping_shifted",
)
MILORD_ALL_ALT_SET = frozenset(MILORD_ALL_ALT_CATS)
MILORD_NONTRIVIAL_ALT_CATS = frozenset(c for c in MILORD_ALL_ALT_CATS if c != "alt_boundary_short_shift_le2bp")


def _open_text_maybe_gz(path: Path) -> Any:
    with path.open("rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8") if is_gz else path.open("r", encoding="utf-8")

def _count_ast_asserts(py_path: Path) -> int:
    return sum(1 for node in ast.walk(ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))) if isinstance(node, ast.Assert))

def _git_head_short() -> str:
    proc = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
    return proc.stdout.strip() if proc.returncode == 0 else "UNKNOWN"

def quantile_linear(sorted_vals: Sequence[float], q: float) -> float:
    """Linear-interpolated quantile (NumPy/R type-7) on a pre-sorted sequence."""
    n = len(sorted_vals)
    if n == 0: return float("nan")
    idx = q * (n - 1); lo = int(math.floor(idx)); hi = min(n - 1, lo + 1)
    return float(sorted_vals[lo] * (1.0 - (idx - lo)) + sorted_vals[hi] * (idx - lo))

def summary_stats(vals: Sequence[float], *, digits: int = 4) -> dict[str, Any]:
    """Return n, mean, sd, median, p10, p90, min, max for a numeric sequence."""
    if not vals:
        return {"n": 0, "mean": None, "sd": None, "median": None, "p10": None, "p90": None, "min": None, "max": None}
    s = sorted(float(v) for v in vals); n, mean = len(s), sum(s) / len(s)
    sd = math.sqrt(sum((v - mean) ** 2 for v in s) / (n - 1)) if n > 1 else 0.0
    return {"n": n, "mean": round(mean, digits), "sd": round(sd, digits), "median": round(quantile_linear(s, 0.5), digits),
            "p10": round(quantile_linear(s, 0.1), digits), "p90": round(quantile_linear(s, 0.9), digits),
            "min": round(s[0], digits), "max": round(s[-1], digits)}

def _average_ranks(vals: Sequence[float]) -> list[float]:
    n, order, ranks, i = len(vals), sorted(range(len(vals)), key=lambda idx: vals[idx]), [0.0] * len(vals), 0
    while i < n:
        j, vi = i + 1, vals[order[i]]
        while j < n and vals[order[j]] == vi: j += 1
        avg_r = 0.5 * (i + j - 1) + 1.0
        for k in range(i, j): ranks[order[k]] = avg_r
        i = j
    return ranks

def pearson_r(xs: Sequence[float], ys: Sequence[float]) -> float | None:
    """Compute exact two-pass Pearson correlation; return None if degenerate."""
    n = len(xs)
    if n < 2 or len(ys) != n: return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = syy = sxy = 0.0
    for x, y in zip(xs, ys):
        dx, dy = x - mx, y - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy
    denom = math.sqrt(sxx * syy)
    return None if denom <= 0.0 else sxy / denom

def pearson_and_spearman(xs: Sequence[float], ys: Sequence[float]) -> dict[str, Any]:
    """Compute paired Pearson r and tie-averaged Spearman rho."""
    n = len(xs)
    if n < 2 or len(ys) != n: return {"n": n, "pearson_r": None, "spearman_rho": None}
    pr, sr = pearson_r(xs, ys), pearson_r(_average_ranks(xs), _average_ranks(ys))
    return {"n": n, "pearson_r": round(pr, 6) if pr is not None else None, "spearman_rho": round(sr, 6) if sr is not None else None}

def empirical_logit(k: int, n: int, pseudocount: float = 0.5) -> float:
    """Haldane-Anscombe continuity-corrected empirical log-odds."""
    return math.log((k + pseudocount) / (n - k + pseudocount))

def kish_neff_from_counts(counts: Mapping[str, int]) -> float:
    """Kish effective sample size N_eff = (sum c)^2 / sum(c^2) over non-zero groups."""
    vals = [c for c in counts.values() if c > 0]
    return 0.0 if not vals else round((sum(vals) ** 2) / float(sum(v * v for v in vals)), 4)


def _solve_shift_probs(K: float, m1: int, m2: int, r: float, rm1: float) -> tuple[float, float]:
    a, b = m1 * rm1, m1 + m2 * r - K * rm1
    p1 = (2.0 * K) / (b + math.sqrt(max(0.0, b * b + 4.0 * a * K)))
    p2 = (r * p1) / (1.0 + rm1 * p1)
    return min(1.0 - 1e-15, max(1e-15, p1)), min(1.0 - 1e-15, max(1e-15, p2))


def compute_between_replicate_overdispersion(
    k1: Sequence[int], n1: Sequence[int], k2: Sequence[int], n2: Sequence[int], *, min_depth: int = 10,
) -> dict[str, Any]:
    """Compute between-replicate binomial Pearson overdispersion (raw & logit-shift adjusted)."""
    if not (len(k1) == len(n1) == len(k2) == len(n2)):
        raise ValueError("Input count arrays must share equal length.")
    inf_loci, chi2_raw, chi2_fs, chi2_trim5 = [], [], [], []
    for a1, m1, a2, m2 in zip(k1, n1, k2, n2):
        K, N = a1 + a2, m1 + m2
        if m1 < min_depth or m2 < min_depth or K <= 0 or K >= N:
            continue
        inf_loci.append((a1, m1, a2, m2))
        num = a1 * (m2 - a2) - a2 * (m1 - a1)
        x2 = (N * float(num * num)) / float(m1 * m2 * K * (N - K))
        chi2_raw.append(x2); chi2_fs.append(x2 * ((N - 1.0) / float(N)))
        if K >= 5 and (N - K) >= 5:
            chi2_trim5.append(x2)
    m_inf = len(inf_loci)
    if m_inf < 2:
        return {"n_informative_loci": m_inf, "min_depth_each_rep": min_depth, "phi_rep_pearson_raw": None}

    def _profile_ll(delta: float) -> float:
        r, rm1, ll = math.exp(delta), math.exp(delta) - 1.0, 0.0
        for a1, m1, a2, m2 in inf_loci:
            p1, p2 = _solve_shift_probs(float(a1 + a2), m1, m2, r, rm1)
            ll += a1 * math.log(p1) + (m1 - a1) * math.log(1.0 - p1) + a2 * math.log(p2) + (m2 - a2) * math.log(1.0 - p2)
        return ll

    lo, hi, inv_phi = -4.0, 4.0, (math.sqrt(5.0) - 1.0) / 2.0
    c, d = hi - inv_phi * (hi - lo), lo + inv_phi * (hi - lo)
    fc, fd = _profile_ll(c), _profile_ll(d)
    for _ in range(36):
        if fc < fd:
            lo, c, fc = c, d, fd; d = lo + inv_phi * (hi - lo); fd = _profile_ll(d)
        else:
            hi, d, fd = d, c, fc; c = hi - inv_phi * (hi - lo); fc = _profile_ll(c)
    delta_hat = 0.5 * (lo + hi)
    r_hat, rm1_hat = math.exp(delta_hat), math.exp(delta_hat) - 1.0
    chi2_adj, chi2_adj_trim5 = [], []
    for a1, m1, a2, m2 in inf_loci:
        p1, p2 = _solve_shift_probs(float(a1 + a2), m1, m2, r_hat, rm1_hat)
        x2_a = ((a1 - m1 * p1) ** 2) / max(1e-15, m1 * p1 * (1.0 - p1)) + ((a2 - m2 * p2) ** 2) / max(1e-15, m2 * p2 * (1.0 - p2))
        chi2_adj.append(x2_a)
        if (a1 + a2) >= 5 and (m1 + m2 - a1 - a2) >= 5:
            chi2_adj_trim5.append(x2_a)
    return {
        "min_depth_each_rep": min_depth, "n_informative_loci": m_inf, "n_trimmed_k_ge_5_loci": len(chi2_trim5),
        "phi_rep_pearson_raw": round(sum(chi2_raw) / m_inf, 6),
        "phi_rep_pearson_finitesample": round(sum(chi2_fs) / m_inf, 6),
        "phi_rep_pearson_trimmed_k_ge_5": round(sum(chi2_trim5) / len(chi2_trim5), 6) if chi2_trim5 else None,
        "phi_rep_median_chi2_scaled": round(quantile_linear(sorted(chi2_raw), 0.5) / CHI2_DF1_MEDIAN, 6),
        "global_rep2_minus_rep1_logit_shift": round(delta_hat, 6),
        "phi_rep_after_global_logit_shift": round(sum(chi2_adj) / (m_inf - 1), 6),
        "phi_rep_after_global_logit_shift_trimmed_k_ge_5": round(sum(chi2_adj_trim5) / max(1, len(chi2_adj_trim5) - 1), 6) if chi2_adj_trim5 else None,
        "phi_rep_after_global_logit_shift_median_scaled": round(quantile_linear(sorted(chi2_adj), 0.5) / CHI2_DF1_MEDIAN, 6),
    }


def load_dev_wgd1_components(sizing_json_path: Path, lock: Mapping[str, Any]) -> tuple[dict[str, str], list[str]]:
    """Reconstruct exact locked 400 DEV WGD1 connected components (0 VAULT_FINAL read)."""
    man = json.loads(sizing_json_path.read_text(encoding="utf-8"))["assembly_and_wgd_safe_75_25_split"]["locked_partition_manifest"]
    scaf_to_comp: dict[str, str] = {}
    for blk in man["multi_scaffold_wgd1_blocks"]:
        if blk.get("split") != "DEV":
            continue
        for raw_scaf in blk["scaffolds"]:
            # LINE-1 PARSER GUARD: refuse non-DEV scaffolds immediately.
            scaf_to_comp[assert_dev_scaffold_only(raw_scaf, lock)] = str(blk["component_id"])
    for raw_scaf, split_name in sorted(man["scaffold_to_split"].items()):
        if split_name != "DEV":
            continue
        # LINE-1 PARSER GUARD: refuse non-DEV scaffolds immediately.
        canon = assert_dev_scaffold_only(raw_scaf, lock)
        scaf_to_comp.setdefault(canon, f"singleton_{canon}")
    dev_comps = sorted(set(scaf_to_comp.values()))
    if len(scaf_to_comp) != len(lock["dev_scaffold_set"]) or len(dev_comps) != EXPECTED_DEV_WGD1_COMPONENTS:
        raise RuntimeError(f"DEV WGD1 component mismatch: scafs={len(scaf_to_comp)}, comps={len(dev_comps)}")
    return scaf_to_comp, dev_comps


def load_dev_ies_reference(
    dev_ies_gff3_path: Path, lock: Mapping[str, Any],
) -> tuple[dict[str, tuple[str, int, int, int]], dict[str, list[tuple[int, int, str]]], dict[str, list[int]], set[str]]:
    """Parse locked DEV canonical IES coordinates (MAC+IES); zero sequence scoring."""
    ies_meta: dict[str, tuple[str, int, int, int]] = {}
    by_scaf: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with _open_text_maybe_gz(dev_ies_gff3_path) as fin:
        for raw_line in fin:
            line = raw_line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            # LINE-1 PARSER GUARD: refuse any non-DEV scaffold immediately.
            canon = assert_dev_scaffold_only(cols[0], lock)
            if len(cols) < 9:
                raise ValueError(f"Malformed DEV IES GFF3 line: {line!r}")
            ies_id = next((kv[3:] for kv in cols[8].split(";") if kv.startswith("ID=")), "")
            id_scaf = extract_scaffold_from_ies_id(ies_id)
            if not ies_id or id_scaf is None or assert_dev_scaffold_only(id_scaf, lock) != canon:
                raise PermissionError(f"IES ID/scaffold mismatch or VAULT reference: {ies_id!r} on {cols[0]!r}")
            s, e = int(cols[3]), int(cols[4])
            ies_meta[ies_id] = (canon, s, e, e - s + 1)
            by_scaf[canon].append((s, e, ies_id))
    by_scaf_starts, long_isolated = {}, set()
    for canon, items in by_scaf.items():
        items.sort()
        by_scaf_starts[canon] = [x[0] for x in items]
        for idx, (s, e, iid) in enumerate(items):
            if e - s + 1 >= 300 and (idx == 0 or s - items[idx - 1][1] > 250) and (idx == len(items) - 1 or items[idx + 1][0] - e > 250):
                long_isolated.add(iid)
    return ies_meta, dict(by_scaf), by_scaf_starts, long_isolated


def _iter_dev_tsv(path: Path, lock: Mapping[str, Any], scaf_col: str, id_col: str, req_cols: Sequence[str]):
    with _open_text_maybe_gz(path) as fin:
        hdr = {n.strip(): i for i, n in enumerate(fin.readline().rstrip("\r\n").split("\t"))}
        if not set(req_cols).issubset(hdr):
            raise ValueError(f"Missing required columns {req_cols} in {path}")
        i_scaf, i_id = hdr[scaf_col], hdr[id_col]
        for raw_line in fin:
            line = raw_line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            # LINE-1 PARSER GUARD: refuse any VAULT_FINAL or unknown scaffold immediately.
            canon = assert_dev_scaffold_only(cols[i_scaf], lock)
            ies_id = cols[i_id].strip()
            id_scaf = extract_scaffold_from_ies_id(ies_id)
            if id_scaf is None or assert_dev_scaffold_only(id_scaf, lock) != canon:
                raise PermissionError(f"IES ID/scaffold violation in {path}: {ies_id!r} on {cols[i_scaf]!r}")
            yield ies_id, cols, hdr


def parse_miret_tab_dev_only(
    miret_path: Path, lock: Mapping[str, Any], expected_ies_ids: set[str] | None = None,
) -> dict[str, tuple[int, int]]:
    """Parse DEV MIRET.tab.gz with line-1 assert_dev_scaffold_only guard."""
    records: dict[str, tuple[int, int]] = {}
    for ies_id, cols, hdr in _iter_dev_tsv(miret_path, lock, "SEQ_ID", "ID", ("ID", "SEQ_ID", "SUPPORT_IES", "SUPPORT_MAC")):
        if ies_id in records:
            raise ValueError(f"Duplicate MIRET IES ID {ies_id!r} in {miret_path}")
        records[ies_id] = (int(cols[hdr["SUPPORT_IES"]]), int(cols[hdr["SUPPORT_MAC"]]))
    if expected_ies_ids is not None and set(records.keys()) != expected_ies_ids:
        raise RuntimeError(f"MIRET IES set mismatch in {miret_path}: got {len(records)}, expected {len(expected_ies_ids)}")
    return records


def parse_dev_flank_coverage_dev_only(
    cov_path: Path, lock: Mapping[str, Any], expected_ies_ids: set[str] | None = None,
) -> dict[str, Any]:
    """Parse DEV dev_flank_coverage.tsv.gz with line-1 assert_dev_scaffold_only guard."""
    depths, callable_ge10, seen = [], 0, set()
    for ies_id, cols, hdr in _iter_dev_tsv(cov_path, lock, "scaffold", "ies_id", ("ies_id", "scaffold", "mean_flank_depth", "callable_ge_10x")):
        seen.add(ies_id); depths.append(float(cols[hdr["mean_flank_depth"]])); callable_ge10 += int(cols[hdr["callable_ge_10x"]])
    if expected_ies_ids is not None and seen != expected_ies_ids:
        raise RuntimeError(f"Flank coverage IES set mismatch in {cov_path}: got {len(seen)}")
    return {
        "n_dev_ies": len(depths), "callable_ge_10x_count": callable_ge10,
        "callable_ge_10x_frac": round(callable_ge10 / max(1, len(depths)), 6), "mean_flank_depth": summary_stats(depths, digits=3),
    }


def classify_milord_record(
    ms: int, me: int, scaf_ies_list: Sequence[tuple[int, int, str]], scaf_ies_starts: Sequence[int], *, max_ies_len: int = 6000,
) -> tuple[str, tuple[str, ...]]:
    """Classify one MILORD deletion (ms..me) against canonical DEV IES intervals on MAC+IES."""
    j, overlaps = bisect.bisect_right(scaf_ies_starts, me + 2) - 1, []
    while j >= 0:
        cs, ce, cid = scaf_ies_list[j]
        if ms - ce > max_ies_len:
            break
        if not (ce + 2 < ms or cs - 2 > me):
            overlaps.append((cs, ce, cid))
        j -= 1
    if not overlaps:
        return "cryptic_mac_deletion", ()
    for cs, ce, cid in overlaps:
        if ms == cs and me == ce:
            return "canonical_exact", (cid,)
    for cs, ce, cid in overlaps:
        if (ms - cs) == (me - ce) and abs(ms - cs) <= 5:
            return "canonical_microhomology_shift", (cid,)
    if len(overlaps) > 1:
        return "multi_ies_spanning_or_merged", tuple(x[2] for x in overlaps)
    cs, ce, cid = overlaps[0]
    ds, de = ms - cs, me - ce
    if (abs(ds) <= 2 and me < ce - 2) or (abs(de) <= 2 and ms > cs + 2): return "alt_boundary_internal", (cid,)
    if (abs(ds) <= 2 and me > ce + 2) or (abs(de) <= 2 and ms < cs - 2): return "alt_boundary_external", (cid,)
    if abs(ds) <= 2 and abs(de) <= 2 and ds != de: return "alt_boundary_short_shift_le2bp", (cid,)
    if (ce <= ms <= ce + 2 and me > ce + 2) or (cs - 2 <= me <= cs and ms < cs - 2): return "alt_boundary_adjacent_external", (cid,)
    if ms > cs + 2 and me < ce - 2: return "partial_internal", (cid,)
    if ms < cs - 2 and me > ce + 2: return "external_encompassing", (cid,)
    return "other_overlapping_shifted", (cid,)


def parse_milord_gff3_dev_only(
    milord_path: Path, lock: Mapping[str, Any], by_scaf: Mapping[str, Sequence[tuple[int, int, str]]],
    by_scaf_starts: Mapping[str, Sequence[int]], scaf_to_comp: Mapping[str, str],
) -> dict[str, Any]:
    """Parse DEV MILORD.gff3.gz with line-1 guard and classify canonical vs alt/cryptic events."""
    total_records = 0
    attr_keys, ftypes, dtypes, bta = Counter(), Counter(), Counter(), Counter()
    counts_by_t = {1: Counter(), 2: Counter(), 5: Counter()}
    alt_all_loci, alt_nt_loci = {1: set(), 2: set(), 5: set()}, {1: set(), 2: set(), 5: set()}
    alt_all_cj, alt_nt_cj, cryp_cj = {1: Counter(), 2: Counter(), 5: Counter()}, {1: Counter(), 2: Counter(), 5: Counter()}, {1: Counter(), 2: Counter(), 5: Counter()}
    with _open_text_maybe_gz(milord_path) as fin:
        for raw_line in fin:
            line = raw_line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            # LINE-1 PARSER GUARD: refuse any VAULT_FINAL or unknown scaffold immediately.
            canon = assert_dev_scaffold_only(cols[0], lock)
            if len(cols) < 9:
                raise ValueError(f"Malformed MILORD GFF3 line in {milord_path}: {line!r}")
            total_records += 1; ftypes[cols[2]] += 1
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            attr_keys.update(attrs.keys()); dtypes[attrs.get("deletion_type", "MISSING")] += 1; bta[attrs.get("bounded_by_ta", "MISSING")] += 1
            sv = int(attrs.get("support_variant", "0"))
            cat, cids = classify_milord_record(int(cols[3]), int(cols[4]), by_scaf.get(canon, ()), by_scaf_starts.get(canon, ()))
            comp = scaf_to_comp[canon]
            for thr in (1, 2, 5):
                if sv < thr:
                    continue
                counts_by_t[thr][cat] += 1
                if cat in MILORD_ALL_ALT_SET:
                    alt_all_cj[thr][comp] += 1; alt_all_loci[thr].update(cids)
                    if cat in MILORD_NONTRIVIAL_ALT_CATS:
                        alt_nt_cj[thr][comp] += 1; alt_nt_loci[thr].update(cids)
                elif cat == "cryptic_mac_deletion":
                    cryp_cj[thr][comp] += 1
    return {
        "total_records": total_records, "vault_final_rows_found": 0,
        "schema_audit": {
            "feature_types": dict(ftypes), "deletion_types": dict(dtypes), "bounded_by_ta": dict(bta),
            "observed_attribute_keys": sorted(attr_keys.keys()), "has_error_type_tag": "error_type" in attr_keys,
            "has_ies_tag": any(k.lower() in ("ies", "ies_id") for k in attr_keys),
            "support_ref_present_records": attr_keys.get("support_ref", 0),
        },
        "counts_by_thresh": {thr: dict(counts_by_t[thr]) for thr in (1, 2, 5)},
        "alt_all_loci": alt_all_loci, "alt_nt_loci": alt_nt_loci,
        "alt_all_comp_junc": alt_all_cj, "alt_nt_comp_junc": alt_nt_cj, "cryptic_comp_junc": cryp_cj,
    }


def summarize_miret_run(
    run_spec: Mapping[str, str], miret_map: Mapping[str, tuple[int, int]], miret_path: Path, flank_cov: Mapping[str, Any],
) -> dict[str, Any]:
    """Summarize per-run MIRET molecule depth, callable fractions, and IRS thresholds."""
    n = len(miret_map)
    s_ies, s_mac = [v[0] for v in miret_map.values()], [v[1] for v in miret_map.values()]
    totals = [a + b for a, b in zip(s_ies, s_mac)]
    irs_all = [si / float(t) if t > 0 else 0.0 for si, t in zip(s_ies, totals)]
    irs_pos = [si / float(t) for si, t in zip(s_ies, totals) if t > 0]
    irs_ge10 = [si / float(t) for si, t in zip(s_ies, totals) if t >= 10]
    return {
        **run_spec, "miret_tab_sha256": sha256_file(miret_path), "n_dev_ies": n, "vault_final_rows_found": 0,
        "zero_total_ies_count": sum(1 for t in totals if t == 0),
        "support_mac": summary_stats(s_mac, digits=3), "support_ies": summary_stats(s_ies, digits=3), "total_reads": summary_stats(totals, digits=3),
        "depth_thresholds": {f"total_ge_{d}": {"count": (c := sum(1 for t in totals if t >= d)), "frac": round(c / max(1, n), 6)} for d in (10, 20, 30)},
        "irs_summary_total_gt_0": summary_stats(irs_pos, digits=6), "irs_summary_total_ge_10": summary_stats(irs_ge10, digits=6),
        "irs_thresholds_all_dev_33987": {f"irs_gt_{int(th * 100):02d}pct": {"count": (c := sum(1 for x in irs_all if x > th)), "frac": round(c / max(1, n), 6)} for th in (0.05, 0.10, 0.25, 0.50)},
        "irs_thresholds_callable_total_ge_10": {f"irs_gt_{int(th * 100):02d}pct": {"count": (c := sum(1 for x in irs_ge10 if x > th)), "frac": round(c / max(1, len(irs_ge10)), 6)} for th in (0.05, 0.10, 0.25, 0.50)},
        "dev_flank_coverage": dict(flank_cov),
    }


def _loci_comp_stats(ies_ids: Sequence[str] | set[str], ies_to_comp: Mapping[str, str]) -> dict[str, Any]:
    cc = Counter(ies_to_comp[iid] for iid in ies_ids)
    return {"n_loci": len(ies_ids), "n_wgd1_components": len(cc), "kish_neff_wgd1_components": kish_neff_from_counts(cc)}


def compute_b0rep_concordance(
    all_ies_ids: Sequence[str], miret_runs: Mapping[str, Mapping[str, tuple[int, int]]],
    ies_to_comp: Mapping[str, str], long_isolated_ids: set[str],
) -> dict[str, Any]:
    """Compute blinded B0-rep concordance, attrition cascade, overdispersion, and component stats."""
    r_i1, r_n1, r_i2, r_n2 = miret_runs["ERR2010816"], miret_runs["ERR2010819"], miret_runs["ERR2010817"], miret_runs["ERR2010820"]
    _tot = lambda m, i: m[i][0] + m[i][1]
    _irs = lambda m, i: m[i][0] / float(m[i][0] + m[i][1])
    ge10 = [i for i in all_ies_ids if min(_tot(r_i1, i), _tot(r_n1, i), _tot(r_i2, i), _tot(r_n2, i)) >= 10]
    ge20 = [i for i in ge10 if min(_tot(r_i1, i), _tot(r_n1, i), _tot(r_i2, i), _tot(r_n2, i)) >= 20]
    long_all = [i for i in all_ies_ids if i in long_isolated_ids]
    long_ge10, long_ge20 = [i for i in ge10 if i in long_isolated_ids], [i for i in ge20 if i in long_isolated_ids]

    def _tier(ids: Sequence[str]) -> dict[str, Any]:
        i1, i2, n1, n2 = [_irs(r_i1, i) for i in ids], [_irs(r_i2, i) for i in ids], [_irs(r_n1, i) for i in ids], [_irs(r_n2, i) for i in ids]
        d1, d2 = [a - b for a, b in zip(i1, n1)], [a - b for a, b in zip(i2, n2)]
        lo1 = [empirical_logit(r_i1[i][0], _tot(r_i1, i)) - empirical_logit(r_n1[i][0], _tot(r_n1, i)) for i in ids]
        lo2 = [empirical_logit(r_i2[i][0], _tot(r_i2, i)) - empirical_logit(r_n2[i][0], _tot(r_n2, i)) for i in ids]
        both05 = [(a, b) for a, b in zip(d1, d2) if abs(a) > 0.05 and abs(b) > 0.05]
        same05 = sum(1 for a, b in both05 if (a > 0) == (b > 0))
        return {
            "n_ies": len(ids), "irs_iswi1_kd1_vs_kd2": pearson_and_spearman(i1, i2), "irs_nd7_kd1_vs_kd2": pearson_and_spearman(n1, n2),
            "delta_irs_rep1_vs_rep2": pearson_and_spearman(d1, d2), "delta_elogit_rep1_vs_rep2": pearson_and_spearman(lo1, lo2),
            "delta_irs_rep1_summary": summary_stats(d1, digits=6), "delta_irs_rep2_summary": summary_stats(d2, digits=6),
            "mean_delta_irs_summary": summary_stats([0.5 * (a + b) for a, b in zip(d1, d2)], digits=6),
            "sign_concordance_both_abs_delta_irs_gt_005": {"n_loci": len(both05), "n_same_sign": same05, "frac_same_sign": round(same05 / max(1, len(both05)), 6)},
        }

    comp_d1, comp_d2 = defaultdict(list), defaultdict(list)
    for iid in ge10:
        comp_d1[ies_to_comp[iid]].append(_irs(r_i1, iid) - _irs(r_n1, iid))
        comp_d2[ies_to_comp[iid]].append(_irs(r_i2, iid) - _irs(r_n2, iid))
    comps = sorted(comp_d1.keys())
    c_m1, c_m2 = [sum(comp_d1[c]) / len(comp_d1[c]) for c in comps], [sum(comp_d2[c]) / len(comp_d2[c]) for c in comps]
    c_mp, c_w = [0.5 * (a + b) for a, b in zip(c_m1, c_m2)], {c: len(comp_d1[c]) for c in comps}
    w_tot = float(sum(c_w.values()))
    return {
        "primary_pairs": {"rep1": ["ERR2010816", "ERR2010819"], "rep2": ["ERR2010817", "ERR2010820"]},
        "eligible_ies_attrition_cascade": {
            "all_dev_ies": {**_loci_comp_stats(all_ies_ids, ies_to_comp), "frac_of_dev": 1.0},
            "total_ge_10_all4_primary": {**_loci_comp_stats(ge10, ies_to_comp), "frac_of_dev": round(len(ge10) / len(all_ies_ids), 6)},
            "total_ge_20_all4_primary": {**_loci_comp_stats(ge20, ies_to_comp), "frac_of_dev": round(len(ge20) / len(all_ies_ids), 6)},
            "long_isolated_ge300_dist250_all": {**_loci_comp_stats(long_all, ies_to_comp), "frac_of_dev": round(len(long_all) / len(all_ies_ids), 6)},
            "long_isolated_ge300_dist250_total_ge_10_all4": {**_loci_comp_stats(long_ge10, ies_to_comp), "frac_of_long_isolated": round(len(long_ge10) / max(1, len(long_all)), 6)},
            "long_isolated_ge300_dist250_total_ge_20_all4": {**_loci_comp_stats(long_ge20, ies_to_comp), "frac_of_long_isolated": round(len(long_ge20) / max(1, len(long_all)), 6)},
        },
        "concordance_by_tier": {"primary_total_ge_10_all4": _tier(ge10), "stringent_total_ge_20_all4": _tier(ge20), "long_isolated_total_ge_10_all4": _tier(long_ge10)},
        "between_replicate_overdispersion": {
            "within_iswi1_kd": compute_between_replicate_overdispersion([r_i1[i][0] for i in all_ies_ids], [_tot(r_i1, i) for i in all_ies_ids], [r_i2[i][0] for i in all_ies_ids], [_tot(r_i2, i) for i in all_ies_ids], min_depth=10),
            "within_nd7_kd": compute_between_replicate_overdispersion([r_n1[i][0] for i in all_ies_ids], [_tot(r_n1, i) for i in all_ies_ids], [r_n2[i][0] for i in all_ies_ids], [_tot(r_n2, i) for i in all_ies_ids], min_depth=10),
        },
        "wgd1_component_level_delta_irs": {
            "n_dev_wgd1_components_total": EXPECTED_DEV_WGD1_COMPONENTS, "n_components_with_ge1_eligible_ies": len(comps),
            "n_eligible_ies_total": len(ge10), "kish_neff_informative_ies": kish_neff_from_counts(c_w),
            "ies_weighted_mean_delta_irs": {"rep1": round(sum(c_w[c] * m for c, m in zip(comps, c_m1)) / w_tot, 6), "rep2": round(sum(c_w[c] * m for c, m in zip(comps, c_m2)) / w_tot, 6), "pooled": round(sum(c_w[c] * m for c, m in zip(comps, c_mp)) / w_tot, 6)},
            "unweighted_component_mean_delta_irs_rep1": summary_stats(c_m1, digits=6), "unweighted_component_mean_delta_irs_rep2": summary_stats(c_m2, digits=6),
            "unweighted_component_mean_delta_irs_pooled": summary_stats(c_mp, digits=6), "component_mean_rep1_vs_rep2_corr": pearson_and_spearman(c_m1, c_m2),
        },
    }


def compute_icop_summary(all_ies_ids: Sequence[str], miret_runs: Mapping[str, Mapping[str, tuple[int, int]]]) -> dict[str, Any]:
    """Summarize PRJEB64685 ICOP1/2/1+2-KD (n=1) delta_IRS vs ND7-2025 & overlap with ISWI1."""
    ctrl, r_i1, r_n1, r_i2, r_n2 = miret_runs["ERR12053504"], miret_runs["ERR2010816"], miret_runs["ERR2010819"], miret_runs["ERR2010817"], miret_runs["ERR2010820"]
    _tot = lambda m, i: m[i][0] + m[i][1]
    _irs = lambda m, i: m[i][0] / float(m[i][0] + m[i][1])
    per_arm: dict[str, Any] = {}
    for label, acc in (("ICOP1-KD", "ERR12053505"), ("ICOP2-KD", "ERR12053506"), ("ICOP1/2-KD", "ERR12053507")):
        trt = miret_runs[acc]
        ge10 = [i for i in all_ies_ids if _tot(trt, i) >= 10 and _tot(ctrl, i) >= 10]
        ge20 = [i for i in ge10 if _tot(trt, i) >= 20 and _tot(ctrl, i) >= 20]
        dirs = [_irs(trt, i) - _irs(ctrl, i) for i in ge10]
        sh = [i for i in ge10 if min(_tot(r_i1, i), _tot(r_n1, i), _tot(r_i2, i), _tot(r_n2, i)) >= 10]
        d_ic, d_r1, d_r2 = [_irs(trt, i) - _irs(ctrl, i) for i in sh], [_irs(r_i1, i) - _irs(r_n1, i) for i in sh], [_irs(r_i2, i) - _irs(r_n2, i) for i in sh]
        lo_ic = [empirical_logit(trt[i][0], _tot(trt, i)) - empirical_logit(ctrl[i][0], _tot(ctrl, i)) for i in sh]
        lo_is = [0.5 * ((empirical_logit(r_i1[i][0], _tot(r_i1, i)) - empirical_logit(r_n1[i][0], _tot(r_n1, i))) + (empirical_logit(r_i2[i][0], _tot(r_i2, i)) - empirical_logit(r_n2[i][0], _tot(r_n2, i)))) for i in sh]
        per_arm[label] = {
            "treatment_run": acc, "control_run": "ERR12053504", "n_eligible_total_ge_10": len(ge10), "n_eligible_total_ge_20": len(ge20),
            "delta_irs_summary": summary_stats(dirs, digits=6),
            "delta_irs_thresholds": {
                "gt_05pct_frac": round(sum(1 for x in dirs if x > 0.05) / max(1, len(dirs)), 6), "gt_10pct_frac": round(sum(1 for x in dirs if x > 0.10) / max(1, len(dirs)), 6),
                "gt_25pct_frac": round(sum(1 for x in dirs if x > 0.25) / max(1, len(dirs)), 6), "gt_50pct_frac": round(sum(1 for x in dirs if x > 0.50) / max(1, len(dirs)), 6),
                "lt_neg05pct_frac": round(sum(1 for x in dirs if x < -0.05) / max(1, len(dirs)), 6),
            },
            "overlap_with_iswi1_mean_delta_irs": pearson_and_spearman(d_ic, [0.5 * (a + b) for a, b in zip(d_r1, d_r2)]),
            "overlap_with_iswi1_rep1_delta_irs": pearson_and_spearman(d_ic, d_r1), "overlap_with_iswi1_rep2_delta_irs": pearson_and_spearman(d_ic, d_r2),
            "overlap_with_iswi1_mean_delta_elogit": pearson_and_spearman(lo_ic, lo_is),
        }
    sh_c = [i for i in all_ies_ids if min(_tot(ctrl, i), _tot(miret_runs["ERR12053505"], i), _tot(miret_runs["ERR12053506"], i), _tot(miret_runs["ERR12053507"], i)) >= 10]
    dc1, dc2, dc12 = [_irs(miret_runs["ERR12053505"], i) - _irs(ctrl, i) for i in sh_c], [_irs(miret_runs["ERR12053506"], i) - _irs(ctrl, i) for i in sh_c], [_irs(miret_runs["ERR12053507"], i) - _irs(ctrl, i) for i in sh_c]
    return {
        "study_accession": "PRJEB64685", "replicate_design_note": "n=1 per ICOP condition vs fresh 2025 ND7-KD control (ERR12053504); strictly descriptive.",
        "arms": per_arm, "pairwise_icop_delta_irs_concordance": {"ICOP1_vs_ICOP2": pearson_and_spearman(dc1, dc2), "ICOP1_vs_ICOP1_2": pearson_and_spearman(dc1, dc12), "ICOP2_vs_ICOP1_2": pearson_and_spearman(dc2, dc12)},
    }


def compute_milord_denominator_audit(milord_runs: Mapping[str, Mapping[str, Any]], ies_to_comp: Mapping[str, str]) -> dict[str, Any]:
    """Summarize MILORD alternative-TA boundary-choice denominators and feasibility verdict."""
    per_run = {
        spec["run_accession"]: {
            **spec, "total_milord_records": (m := milord_runs[spec["run_accession"]])["total_records"], "vault_final_rows_found": 0, "schema_audit": m["schema_audit"],
            "by_support_threshold": {
                f"support_ge_{t}": {
                    "canonical_junctions": sum(m["counts_by_thresh"][t].get(c, 0) for c in MILORD_CANONICAL_CATS),
                    "all_ies_alt_junctions": sum(m["counts_by_thresh"][t].get(c, 0) for c in MILORD_ALL_ALT_CATS),
                    "nontrivial_alt_gt2bp_junctions": sum(m["counts_by_thresh"][t].get(c, 0) for c in MILORD_NONTRIVIAL_ALT_CATS),
                    "cryptic_mac_deletion_junctions": m["counts_by_thresh"][t].get("cryptic_mac_deletion", 0),
                    "all_ies_alt_loci": _loci_comp_stats(m["alt_all_loci"][t], ies_to_comp),
                    "nontrivial_alt_gt2bp_loci": _loci_comp_stats(m["alt_nt_loci"][t], ies_to_comp),
                    "all_ies_alt_junctions_kish_neff_comp": kish_neff_from_counts(m["alt_all_comp_junc"][t]),
                    "nontrivial_alt_gt2bp_junctions_kish_neff_comp": kish_neff_from_counts(m["alt_nt_comp_junc"][t]),
                    "cryptic_mac_deletions_kish_neff_comp": kish_neff_from_counts(m["cryptic_comp_junc"][t]),
                    "event_type_breakdown": {k: m["counts_by_thresh"][t].get(k, 0) for k in ("canonical_exact", "canonical_microhomology_shift", *MILORD_ALL_ALT_CATS, "cryptic_mac_deletion")},
                }
                for t in (1, 2, 5)
            },
        }
        for spec in RUN_SPECS
    }

    def _contrast(sk: str) -> dict[str, Any]:
        out = {}
        for t in (1, 2, 5):
            i1, i2, n1, n2 = (milord_runs[a][sk][t] for a in ("ERR2010816", "ERR2010817", "ERR2010819", "ERR2010820"))
            i_in, i_un, n_in, n_un = i1 & i2, i1 | i2, n1 & n2, n1 | n2
            c_nd7, c_ic1, c_ic2, c_ic12 = (milord_runs[a][sk][t] for a in ("ERR12053504", "ERR12053505", "ERR12053506", "ERR12053507"))
            out[f"support_ge_{t}"] = {
                "iswi1_rep1_inter_rep2": _loci_comp_stats(i_in, ies_to_comp), "iswi1_rep1_union_rep2": _loci_comp_stats(i_un, ies_to_comp),
                "nd7_rep1_inter_rep2": _loci_comp_stats(n_in, ies_to_comp), "nd7_rep1_union_rep2": _loci_comp_stats(n_un, ies_to_comp),
                "iswi1_replicated_absent_both_nd7": _loci_comp_stats(i_in - n_un, ies_to_comp),
                "iswi1_vs_nd7_replicated_loci_ratio": round(len(i_in) / max(1, len(n_in)), 4),
                "iswi1_rep1_vs_nd7_rep1_loci_ratio": round(len(i1) / max(1, len(n1)), 4), "iswi1_rep2_vs_nd7_rep2_loci_ratio": round(len(i2) / max(1, len(n2)), 4),
                "icop12_vs_nd7_2025": {
                    "icop12_loci": _loci_comp_stats(c_ic12, ies_to_comp), "nd7_2025_loci": _loci_comp_stats(c_nd7, ies_to_comp),
                    "icop12_only_absent_nd7_2025": _loci_comp_stats(c_ic12 - c_nd7, ies_to_comp),
                    "icop12_vs_nd7_2025_loci_ratio": round(len(c_ic12) / max(1, len(c_nd7)), 4),
                    "overlap_icop12_with_iswi1_replicated": _loci_comp_stats(c_ic12 & i_in, ies_to_comp),
                },
                "icop1_vs_nd7_2025_loci_ratio": round(len(c_ic1) / max(1, len(c_nd7)), 4), "icop2_vs_nd7_2025_loci_ratio": round(len(c_ic2) / max(1, len(c_nd7)), 4),
            }
        return out

    contrasts = {"all_ies_alt_events": _contrast("alt_all_loci"), "nontrivial_alt_boundary_gt2bp": _contrast("alt_nt_loci")}
    prim = contrasts["nontrivial_alt_boundary_gt2bp"]["support_ge_2"]
    rep_loci, rep_neff, rep_ratio = prim["iswi1_rep1_inter_rep2"]["n_loci"], prim["iswi1_rep1_inter_rep2"]["kish_neff_wgd1_components"], prim["iswi1_vs_nd7_replicated_loci_ratio"]
    flag = "GO_WELL_POWERED" if (rep_loci >= 500 and rep_neff >= 10.0 and rep_ratio >= 2.0) else ("GO_MODERATE_POWER" if (rep_loci >= 100 and rep_neff >= 5.0 and rep_ratio >= 1.5) else "NO_GO_SPARSE_DENOMINATOR")
    return {
        "schema_finding_note": (
            "ParTIES MILORD emits de novo TA-bounded deletions on MAC+IES with attributes "
            "[ID, Name, bounded_by_ta, size, deletion_type, is_coherent, is_overlapping, support_variant, support_ref, sequence] "
            "and NO pre-tagged error_type/IES attribute. Canonical excisions (exact + <=5bp TA microhomology shifts) are separated "
            "programmatically against locked DEV canonical IES intervals (dev_ies_mac_with_ies.gff3)."
        ),
        "per_run": per_run, "cross_replicate_and_pathway_contrasts": contrasts,
        "milord_boundary_choice_feasibility": {
            "flag": flag, "primary_criterion_definition": "Nontrivial (>2bp shift) IES alternative-boundary loci replicated in BOTH ISWI1-KD1 & ISWI1-KD2 at support_variant >= 2 reads.",
            "thresholds": {"GO_WELL_POWERED": "n_loci>=500 & kish_neff>=10.0 & iswi1/nd7_ratio>=2.0", "GO_MODERATE_POWER": "n_loci>=100 & kish_neff>=5.0 & iswi1/nd7_ratio>=1.5"},
            "observed_iswi1_replicated_nontrivial_ge2_loci": rep_loci, "observed_iswi1_replicated_nontrivial_ge2_kish_neff": rep_neff,
            "observed_iswi1_vs_nd7_replicated_ratio_ge2": rep_ratio, "observed_iswi1_replicated_absent_both_nd7_ge2_loci": prim["iswi1_replicated_absent_both_nd7"]["n_loci"],
            "observed_icop12_nontrivial_ge2_loci": prim["icop12_vs_nd7_2025"]["icop12_loci"]["n_loci"], "observed_icop12_vs_nd7_2025_ratio_ge2": prim["icop12_vs_nd7_2025"]["icop12_vs_nd7_2025_loci_ratio"],
        },
    }


def run_stage1_b0rep_audit(
    wgs_dir: Path = DEFAULT_WGS_DIR, dev_ies_gff3: Path = DEFAULT_DEV_IES_GFF3,
    sizing_json: Path = DEFAULT_SIZING_JSON_PATH, lock_path: Path = DEFAULT_LOCK_PATH, out_json: Path = DEFAULT_OUT_JSON,
) -> dict[str, Any]:
    """Execute the full blinded Stage-1 B0-rep concordance and MILORD denominator audit."""
    t0 = time.monotonic()
    lock = load_paramecium_lock(lock_path)
    scaf_to_comp, _ = load_dev_wgd1_components(sizing_json, lock)
    ies_meta, by_scaf, by_scaf_starts, long_iso = load_dev_ies_reference(dev_ies_gff3, lock)
    all_ies_ids = sorted(ies_meta.keys())
    if len(all_ies_ids) != EXPECTED_DEV_IES_COUNT:
        raise RuntimeError(f"Expected {EXPECTED_DEV_IES_COUNT} DEV IESs, got {len(all_ies_ids)}")
    expected_set, ies_to_comp = set(all_ies_ids), {iid: scaf_to_comp[ies_meta[iid][0]] for iid in all_ies_ids}
    miret_runs, milord_runs, per_run_miret = {}, {}, {}
    for spec in RUN_SPECS:
        acc, rdir = spec["run_accession"], wgs_dir / spec["run_accession"]
        miret_p, cov_p, milord_p = rdir / f"{acc}.MIRET.tab.gz", rdir / f"{acc}.dev_flank_coverage.tsv.gz", rdir / f"{acc}.MILORD.gff3.gz"
        miret_runs[acc] = parse_miret_tab_dev_only(miret_p, lock, expected_ies_ids=expected_set)
        per_run_miret[acc] = summarize_miret_run(spec, miret_runs[acc], miret_p, parse_dev_flank_coverage_dev_only(cov_p, lock, expected_ies_ids=expected_set))
        milord_runs[acc] = parse_milord_gff3_dev_only(milord_p, lock, by_scaf, by_scaf_starts, scaf_to_comp)

    this_file = Path(__file__).resolve()
    payload: dict[str, Any] = {
        "schema_version": "PARAMECIUM_EXPB_STAGE1_B0REP_AND_DENOMINATORS_v1", "generated_utc": datetime.now(timezone.utc).isoformat(),
        "track": "paramecium_exp_b", "stage": "STAGE1_ORDER1_BLINDED_B0REP_AND_DENOMINATORS",
        "blinding_attestation": {
            "sequence_10_3bp_scoring_performed": False, "fasta_files_read": 0, "phase_vs_retention_computed": False,
            "vault_final_sealed": True, "vault_final_records_read": 0, "lock_manifest_sha256": lock["manifest_sha256"],
        },
        "runtime_execution_audit": {
            "script_path": str(this_file.relative_to(REPO_ROOT)), "script_sha256": sha256_file(this_file),
            "git_head_short_readonly": _git_head_short(), "python_version": sys.version.split()[0],
            "python_optimize_flag": sys.flags.optimize, "ast_assert_count_measured": _count_ast_asserts(this_file),
            "omp_num_threads_env": os.environ.get("OMP_NUM_THREADS", ""), "elapsed_sec": round(time.monotonic() - t0, 3),
            "peak_rss_mb_measured": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2),
            "dev_ies_reference_sha256": sha256_file(dev_ies_gff3), "sizing_json_sha256": sha256_file(sizing_json),
        },
        "per_run_miret_summary": per_run_miret,
        "b0_rep_concordance": compute_b0rep_concordance(all_ies_ids, miret_runs, ies_to_comp, long_iso),
        "icop_related_pathway_summary": compute_icop_summary(all_ies_ids, miret_runs),
        "milord_boundary_choice_denominator_audit": compute_milord_denominator_audit(milord_runs, ies_to_comp),
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = out_json.with_name(out_json.name + ".tmp")
    tmp_out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_out, out_json)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Blinded Stage-1 B0-rep concordance & MILORD denominator audit.")
    for name, dflt in (("--wgs-dir", DEFAULT_WGS_DIR), ("--dev-ies-gff3", DEFAULT_DEV_IES_GFF3), ("--sizing-json", DEFAULT_SIZING_JSON_PATH), ("--lock-path", DEFAULT_LOCK_PATH), ("--out-json", DEFAULT_OUT_JSON)):
        ap.add_argument(name, type=Path, default=dflt)
    args = ap.parse_args(argv)
    res = run_stage1_b0rep_audit(args.wgs_dir, args.dev_ies_gff3, args.sizing_json, args.lock_path, args.out_json)
    t10 = res["b0_rep_concordance"]["concordance_by_tier"]["primary_total_ge_10_all4"]
    od = res["b0_rep_concordance"]["between_replicate_overdispersion"]
    mf = res["milord_boundary_choice_denominator_audit"]["milord_boundary_choice_feasibility"]
    print(
        f"Wrote {args.out_json} ({res['runtime_execution_audit']['elapsed_sec']}s) | n_ge10={t10['n_ies']} | "
        f"dIRS_r={t10['delta_irs_rep1_vs_rep2']['pearson_r']} rho={t10['delta_irs_rep1_vs_rep2']['spearman_rho']} | "
        f"phi_ISWI1(raw/adj)={od['within_iswi1_kd']['phi_rep_pearson_raw']}/{od['within_iswi1_kd']['phi_rep_after_global_logit_shift']} "
        f"phi_ND7(raw/adj)={od['within_nd7_kd']['phi_rep_pearson_raw']}/{od['within_nd7_kd']['phi_rep_after_global_logit_shift']} | "
        f"MILORD={mf['flag']} (rep_loci_ge2={mf['observed_iswi1_replicated_nontrivial_ge2_loci']}, neff={mf['observed_iswi1_replicated_nontrivial_ge2_kish_neff']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
