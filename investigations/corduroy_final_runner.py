#!/usr/bin/env python3
"""Unified Pre-Registered Runner for Corduroy (`DEV_FULL`, `VAL_DEV_ADDENDUM`, `VAULT_FINAL`).

STRICT SPLIT GUARD:
- Very first statement in `main()` calls `enforce_corduroy_split_lock(lock_split, caller_path=Path(__file__))`.
- All `.npz` and `.tsv.gz` reads route through `guarded_np_load` / `guarded_gzip_open`.
- Every parser loop checks `chrom_allowed(c, chrom_set, lock_split)` as its VERY FIRST statement.
- Implements Pass 23 Pre-Registrations (Option 1, Steers 77-79):
  * `docs/CORDUROY_VAL_DEV_ADDENDUM_PREREGISTRATION.md` (`--mode VAL_DEV_ADDENDUM`: EP3b + DLD-1 EP5a vs 7-mer TxCtrl + non-gating descriptive EP5b)
  * `docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md` (`--mode VAULT_FINAL` / `--mode DEV_FULL`: lean EP1-EP5a + non-gating descriptive EP5b)
"""
from __future__ import annotations

import argparse
import csv
import gc
import gzip
import json
import sys
import time
import zlib
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.signal.windows import dpss
from scipy.stats import chi2, f as f_dist, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import is_vault_final
from data_loaders import FastChainLiftOverSplit, _canon_mut_key
from investigations.corduroy_guard import (
    enforce_corduroy_split_lock,
    guarded_gzip_open,
    guarded_np_load,
)
from investigations.corduroy_valdev_runner import (
    CHIP_DIR,
    GTF_PATH,
    STAGE2B_CACHE,
    STAGED_DIR,
    TMPL_PATH,
    _dersimonian_laird,
    _outer_phi_15_65,
    _proj_and_se_on_ref_angle,
    _read_vmhwm_gb,
    circular_shift_compartments,
    compute_global_donor_tau2_dl,
)
from investigations.stage_corduroy_final_assets import (
    K_TWINS_CACHE,
    VAULT_CACHE,
    MMRD_SIGS,
    _build_lut_with_sbs17b_meta,
    _dyad_tag,
    _proseq_cache_dir_for_split,
    _split_tag,
    chrom_allowed,
    load_hg19_seqs_for_split,
    load_hg38_seqs_for_split,
    split_chroms_tuple,
    verify_vault_chem_dyads_sha256,
)

DATA_DIR = REPO_ROOT / "data"
RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"


def _load_staged_tsv_split(
    path: Path,
    split: str,
    target_chroms: tuple[str, ...],
    caller: Path,
) -> dict[str, np.ndarray]:
    target_set = set(target_chroms)
    by_c: dict[str, list[int]] = {c: [] for c in target_chroms}
    with guarded_gzip_open(path, split, mode="rt", caller_path=caller, encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in target_chroms}


def _load_encode_summits_split(path: Path, target_chroms: tuple[str, ...], split: str) -> dict[str, np.ndarray]:
    target_set = set(target_chroms)
    by_c: dict[str, list[int]] = {c: [] for c in target_chroms}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]) + int(p[9]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in target_chroms}


def _load_gencode_gb_masks_only(
    split: str,
    target_chroms: tuple[str, ...],
    win501: dict[str, np.ndarray],
) -> dict[int, dict[str, np.ndarray]]:
    """Load ONLY strand-specific elongating gb_masks (`+1`, `-1`) to keep peak RAM minimal."""
    target_set = set(target_chroms)
    gb_masks = {
        1: {c: np.zeros(win501[c].size, dtype=bool) for c in target_chroms},
        -1: {c: np.zeros(win501[c].size, dtype=bool) for c in target_chroms},
    }
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[2] != "transcript":
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            pos = s0 if st > 0 else e0
            lo = max(s0 + 500, pos + 1000) if st > 0 else (s0 + 500)
            hi = (e0 - 500) if st > 0 else min(e0 - 500, pos - 1000)
            if hi >= lo:
                lo_c = max(252, lo)
                hi_c = min(len(gb_masks[st][c]) - 253, hi)
                if hi_c >= lo_c:
                    gb_masks[st][c][lo_c : hi_c + 1] = True
    for st in (1, -1):
        for c in target_chroms:
            gb_masks[st][c] &= win501[c]
    return gb_masks


def _load_gencode_ep3b_ep4_masks(
    split: str,
    target_chroms: tuple[str, ...],
    seq_lens: dict[str, int],
) -> tuple[dict[str, set[int]], dict[str, set[int]], dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Load TSS/exon 10kb bins and base-level tx/exon masks (AFTER `hg38_seqs` is freed)."""
    target_set = set(target_chroms)
    tss_bins: dict[str, set[int]] = {c: set() for c in target_chroms}
    exon_bins: dict[str, set[int]] = {c: set() for c in target_chroms}
    tx_masks = {c: np.zeros(seq_lens[c], dtype=bool) for c in target_chroms}
    ex_masks = {c: np.zeros(seq_lens[c], dtype=bool) for c in target_chroms}

    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            s_c = max(0, s0)
            e_c = min(seq_lens[c], e0 + 1)
            if feat == "transcript":
                if e_c > s_c:
                    tx_masks[c][s_c:e_c] = True
                pos = s0 if st > 0 else e0
                blk = pos // 10_000
                tss_bins[c].add(blk)
                tss_bins[c].add(max(0, blk - 1))
                tss_bins[c].add(blk + 1)
            else:
                if e_c > s_c:
                    ex_masks[c][s_c:e_c] = True
                for b in range(s0 // 10_000, e0 // 10_000 + 1):
                    exon_bins[c].add(b)
    return tss_bins, exon_bins, tx_masks, ex_masks


def _reconstruct_sbs17b_donor_meta(
    split: str,
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win147_ok: dict[str, np.ndarray],
    cached_p: dict[str, np.ndarray],
    cached_g: dict[str, np.ndarray],
) -> tuple[dict[int, str], dict[int, float], dict[int, np.ndarray]]:
    """Reconstruct donor_id_map, mean P(SBS17b), and T[T>G]N counts on DEV/VAL_DEV with exact array parity check."""
    target_set = set(target_chroms)
    hg19_seqs = load_hg19_seqs_for_split(split, target_chroms)
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split=split)
    c_list = fast_lo.chrom_list
    pcawg_lut, nonp_lut, pcawg_p17b, nonp_p17b, aliquot_to_sp = _build_lut_with_sbs17b_meta()

    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    raw_p = {c: [] for c in c_list}
    raw_d = {c: [] for c in c_list}
    raw_r = {c: [] for c in c_list}
    raw_p17 = {c: [] for c in c_list}
    raw_sub = {c: [] for c in c_list}

    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = (
            hdr.index("Reference_Allele"),
            hdr.index("Tumor_Seq_Allele2"),
            hdr.index("Tumor_Sample_Barcode"),
            hdr.index("ref_context"),
        )
        for line in fh:
            p = line.split("\t")
            c = p[ic] if p[ic].startswith("chr") else ("chr" + p[ic])
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[ivt] != "SNP":
                continue
            sp = aliquot_to_sp.get(p[it])
            if sp is None:
                continue
            ctx = p[iref]
            if len(ctx) < 12:
                continue
            key = _canon_mut_key(ctx[9:12], p[ir], p[ia])
            if key is None:
                continue
            arms = pcawg_lut.get((sp, key[0], key[1]))
            if arms is None:
                continue
            pos0 = int(p[ip]) - 1
            did = _did("P:" + sp)
            if "SBS17b" in arms:
                raw_p[c].append(pos0)
                raw_d[c].append(did)
                raw_r[c].append(ord(p[ir].upper()))
                raw_p17[c].append(pcawg_p17b[(sp, key[0], key[1])])
                raw_sub[c].append({"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4)

    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if not chrom_allowed(c, target_set, split):  # VERY FIRST GUARD
                continue
            if p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            pos0 = int(p[6]) - 1
            s19 = hg19_seqs[c]
            if pos0 < 1 or pos0 >= len(s19) - 1:
                continue
            key = _canon_mut_key(s19[pos0 - 1 : pos0 + 2], p[8], p[9])
            if key is None:
                continue
            arms = nonp_lut.get((p[1], key[0], key[1]))
            if arms is None:
                continue
            did = _did("N:" + p[1])
            if "SBS17b" in arms:
                raw_p[c].append(pos0)
                raw_d[c].append(did)
                raw_r[c].append(ord(p[8].upper()))
                raw_p17[c].append(nonp_p17b[(p[1], key[0], key[1])])
                raw_sub[c].append({"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4)

    del hg19_seqs
    gc.collect()

    by_c = {tc: ([], [], [], []) for tc in c_list}
    for c in c_list:
        if not chrom_allowed(c, target_set, split) or not raw_p[c]:
            continue
        pos19 = np.asarray(raw_p[c], dtype=np.int64)
        dids = np.asarray(raw_d[c], dtype=np.int32)
        rbs = np.asarray(raw_r[c], dtype=np.uint8)
        p17 = np.asarray(raw_p17[c], dtype=np.float64)
        subc = np.asarray(raw_sub[c], dtype=np.int8)
        ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
        if not np.any(ok):
            continue
        q_ci, q_pos, dids, rbs, p17, subc = q_ci[ok], q_pos[ok], dids[ok], rbs[ok], p17[ok], subc[ok]
        for ti, tc in enumerate(c_list):
            if not chrom_allowed(tc, target_set, split):  # VERY FIRST GUARD
                continue
            m_t = q_ci == ti
            if not np.any(m_t):
                continue
            tp, td, tr, tp17, ts = q_pos[m_t], dids[m_t], rbs[m_t], p17[m_t], subc[m_t]
            s38 = hg38_seqs[tc]
            w38 = win147_ok[tc]
            inb = (tp >= 80) & (tp < len(s38) - 80)
            tp, td, tr, tp17, ts = tp[inb], td[inb], tr[inb], tp17[inb], ts[inb]
            if tp.size == 0:
                continue
            vm = w38[tp]
            tp, td, tr, tp17, ts = tp[vm], td[vm], tr[vm], tp17[vm], ts[vm]
            if tp.size == 0:
                continue
            s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
            ref_ok = s_bytes[tp] == tr
            tp, td, tp17, ts = tp[ref_ok], td[ref_ok], tp17[ref_ok], ts[ref_ok]
            if tp.size:
                by_c[tc][0].append(tp)
                by_c[tc][1].append(td)
                by_c[tc][2].append(tp17)
                by_c[tc][3].append(ts)

    donor_p17_sum: dict[int, float] = defaultdict(float)
    donor_n: dict[int, int] = defaultdict(int)
    donor_sub_counts: dict[int, np.ndarray] = defaultdict(lambda: np.zeros(5, dtype=np.int64))
    for tc in c_list:
        if not by_c[tc][0]:
            rec_p = np.empty(0, dtype=np.int64)
            rec_d = np.empty(0, dtype=np.int32)
            rec_p17 = np.empty(0, dtype=np.float64)
            rec_s = np.empty(0, dtype=np.int8)
        else:
            tp = np.concatenate(by_c[tc][0])
            td = np.concatenate(by_c[tc][1])
            tp17 = np.concatenate(by_c[tc][2])
            ts = np.concatenate(by_c[tc][3])
            order = np.lexsort((tp, td))
            tp, td, tp17, ts = tp[order], td[order], tp17[order], ts[order]
            keep = np.zeros(tp.size, dtype=np.bool_)
            last_d = -1
            last_p = -10**9
            for idx_k in range(tp.size):
                dc = int(td[idx_k])
                pc = int(tp[idx_k])
                if dc != last_d or (pc - last_p) >= 200:
                    keep[idx_k] = True
                    last_d = dc
                    last_p = pc
            tp, td, tp17, ts = tp[keep], td[keep], tp17[keep], ts[keep]
            po = np.argsort(tp)
            rec_p, rec_d, rec_p17, rec_s = tp[po], td[po], tp17[po], ts[po]
        if not np.array_equal(rec_p, cached_p[tc]) or not np.array_equal(rec_d, cached_g[tc]):
            raise RuntimeError(f"SBS17b donor reconstruction parity mismatch on {tc}")
        for dv_id, pv, sv in zip(rec_d.tolist(), rec_p17.tolist(), rec_s.tolist()):
            donor_n[dv_id] += 1
            donor_p17_sum[dv_id] += pv
            donor_sub_counts[dv_id][sv] += 1

    id_to_label = {idx_v: lbl for lbl, idx_v in donor_id_map.items()}
    mean_p17_by_did = {dv: donor_p17_sum[dv] / donor_n[dv] for dv in donor_n}
    return id_to_label, mean_p17_by_did, donor_sub_counts


def _load_donor_metadata_harmonized() -> dict[str, dict]:
    """Load sample-level PCAWG/nonPCAWG metadata with harmonized -AdenoCa -> -AdenoCA cancer types."""
    meta: dict[str, dict] = {}
    pcawg_sheet: dict[str, dict] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp = row["icgc_specimen_id"].strip()
            pcawg_sheet[sp] = {
                "dcc_project_code": row.get("dcc_project_code", "NA"),
                "specimen_type": row.get("dcc_specimen_type", "NA"),
                "wgs_exclusion": row.get("donor_wgs_exclusion_white_gray", "NA"),
            }

    def _extract(row: dict, cohort: str) -> tuple[str, dict]:
        sid = row["Sample Names"].strip()
        key = ("P:" if cohort == "PCAWG" else "N:") + sid
        sig_cols = [c for c in row if c.startswith("SBS")]
        tot = sum(float(row[c]) for c in sig_cols)
        s17b = float(row.get("SBS17b", 0.0))
        s17a = float(row.get("SBS17a", 0.0))
        s18 = float(row.get("SBS18", 0.0))
        raw_ct = row.get("Cancer Types", "NA").strip()
        canon_ct = raw_ct.replace("-AdenoCa", "-AdenoCA")
        return key, {
            "cohort": cohort,
            "is_pcawg": 1.0 if cohort == "PCAWG" else 0.0,
            "cancer_type": canon_ct,
            "accuracy": float(row.get("Accuracy", "nan")),
            "sbs17b_frac": float(s17b / tot) if tot > 0 else 0.0,
            "sbs17a_ratio": float(s17a / (s17a + s17b)) if (s17a + s17b) > 0 else 0.0,
            "sbs18_frac": float(s18 / tot) if tot > 0 else 0.0,
        }

    with open(DATA_DIR / "shared" / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv", "r", newline="") as fh:
        for row in csv.DictReader(fh):
            k, d = _extract(row, "PCAWG")
            meta[k] = d
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        for row in csv.DictReader(fh):
            k, d = _extract(row, "nonPCAWG")
            if k not in meta:
                meta[k] = d
    return meta


def _re_meta_fit(y: np.ndarray, vi: np.ndarray, X: np.ndarray, tau2_null: float) -> dict:
    k, p = X.shape
    v = np.maximum(vi, 1e-18)
    w_fe = 1.0 / v
    Xw_fe = X * w_fe[:, None]
    XtWX_fe = X.T @ Xw_fe
    beta_fe = np.linalg.solve(XtWX_fe, Xw_fe.T @ y)
    r_fe = y - X @ beta_fe
    q_fe = float(np.sum(w_fe * (r_fe ** 2)))
    df_resid = max(1, k - p)
    XtWX_inv = np.linalg.inv(XtWX_fe)
    h_mat = (Xw_fe @ XtWX_inv) * Xw_fe
    c_den = max(float(np.sum(w_fe) - np.sum(h_mat)), 1e-18)
    tau2_res = max(0.0, (q_fe - df_resid) / c_den)

    w_re = 1.0 / (v + tau2_res)
    Xw_re = X * w_re[:, None]
    cov_re = np.linalg.inv(X.T @ Xw_re)
    beta_re = cov_re @ (Xw_re.T @ y)
    se_re = np.sqrt(np.maximum(np.diag(cov_re), 1e-18))
    if p > 1:
        b_s = beta_re[1:]
        c_s = cov_re[1:, 1:]
        qm = float(b_s.T @ np.linalg.solve(c_s, b_s))
        p_wald = float(chi2.sf(qm, p - 1))
        p_f = float(f_dist.sf(qm / (p - 1), p - 1, df_resid))
    else:
        qm, p_wald, p_f = 0.0, 1.0, 1.0
    r2_het = max(0.0, 1.0 - tau2_res / tau2_null) if tau2_null > 0 else 0.0
    i2_res = max(0.0, 100.0 * (q_fe - df_resid) / max(q_fe, 1e-18)) if q_fe > df_resid else 0.0
    return {
        "k": int(k),
        "p_params": int(p),
        "df_model": int(p - 1),
        "df_resid": int(df_resid),
        "tau2_resid": float(tau2_res),
        "r2_het": float(r2_het),
        "i2_resid_pct": float(i2_res),
        "qm_wald_chi2": float(qm),
        "p_wald": float(p_wald),
        "p_f": float(p_f),
        "beta": beta_re.tolist(),
        "se": se_re.tolist(),
    }


def _rank_drop_collinear(X_cols: list[np.ndarray], names: list[str]) -> tuple[np.ndarray, list[str]]:
    n = X_cols[0].size
    kept = [np.ones(n, dtype=np.float64)]
    kept_names = ["intercept"]
    for col, nm in zip(X_cols, names):
        c = np.asarray(col, dtype=np.float64)
        sd = float(np.std(c))
        if sd <= 1e-12:
            continue
        cz = (c - float(np.mean(c))) / sd
        cand = np.column_stack(kept + [cz])
        if np.linalg.matrix_rank(cand) > len(kept):
            kept.append(cz)
            kept_names.append(nm)
    return np.column_stack(kept), kept_names


def evaluate_ep3_and_ep3b(
    idx: corduroy.TranslationalIndex,
    s17_p: dict[str, np.ndarray],
    s17_g: dict[str, np.ndarray],
    id_to_label: dict[int, str],
    mean_p17_by_did: dict[int, float],
    donor_sub_counts: dict[int, np.ndarray],
    gc_by_blk_arr: dict[str, np.ndarray],
    tx_masks: dict[str, np.ndarray],
    ex_masks: dict[str, np.ndarray],
    tss_bins: dict[str, set[int]],
    ctcf_bins: dict[str, set[int]],
    gse29_dyads: dict[str, np.ndarray],
    chroms: tuple[str, ...],
    include_ep3: bool = True,
) -> tuple[dict | None, dict]:
    """Run EP3 (when `include_ep3=True`) and EP3b (A1 -> A2 -> B nested confound attribution)."""
    ep3_dec = idx.decompose(
        s17_p, groups_by_c=s17_g,
        mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, donor_n_perm=(999 if include_ep3 else 0),
        include_macro_blocks=False, seed=42,
    )
    ref_phi = float(ep3_dec["rot_cancellation"]["coh_phi_deg"])
    ep3_res: dict | None = None
    if include_ep3:
        ds = ep3_dec["donor_summary"]
        ep3_dl = compute_global_donor_tau2_dl(idx, s17_p, s17_g, ref_phi, chroms, n_boot=1000, seed=20262003)
        ep3_pass = bool(ds["p_donor_het"] <= 0.01 and ep3_dl["tau2_dl_ci95"][0] > 0.0)
        ep3_res = {
            "pass": ep3_pass,
            "n_matched": ep3_dec["n_matched_pairs"],
            "donor_summary": ds,
            "global_tau2_dl": ep3_dl,
        }

    # EP3b covariates on s17_p
    hotspot_bins: dict[str, set[int]] = {}
    mut_blk_gc, mut_in_tx, mut_in_ex, mut_in_tss, mut_in_ctcf, mut_on_dyad, mut_in_hot = {}, {}, {}, {}, {}, {}, {}
    for c in chroms:
        pa = s17_p[c]
        kb = pa // 1000
        u_kb, cnt_kb = np.unique(kb, return_counts=True)
        hotspot_bins[c] = set(u_kb[cnt_kb >= 4].tolist())
        blks = pa // 10_000
        mut_blk_gc[c] = gc_by_blk_arr[c][np.minimum(blks, gc_by_blk_arr[c].size - 1)]
        mut_in_tx[c] = tx_masks[c][pa]
        mut_in_ex[c] = ex_masks[c][pa]
        mut_in_tss[c] = np.fromiter(((int(b) in tss_bins[c]) for b in blks), dtype=bool, count=pa.size)
        mut_in_ctcf[c] = np.fromiter(((int(b) in ctcf_bins[c]) for b in blks), dtype=bool, count=pa.size)
        mut_in_hot[c] = np.fromiter(((int(p // 1000) in hotspot_bins[c]) for p in pa), dtype=bool, count=pa.size)
        dy = gse29_dyads[c]
        if dy.size == 0 or pa.size == 0:
            mut_on_dyad[c] = np.zeros(pa.size, dtype=bool)
        else:
            ii = np.searchsorted(dy, pa)
            d1 = np.where(ii < dy.size, np.abs(dy[np.minimum(ii, dy.size - 1)] - pa), 10**9)
            d0 = np.where(ii > 0, np.abs(pa - dy[np.maximum(ii - 1, 0)]), 10**9)
            mut_on_dyad[c] = np.minimum(d1, d0) <= 73

    sample_meta = _load_donor_metadata_harmonized()
    donor_ids = sorted({int(d) for c in chroms for d in np.unique(s17_g[c]).tolist() if d >= 0})
    valid_rows: list[dict] = []
    for dv_id in donor_ids:
        dp = {c: s17_p[c][s17_g[c] == dv_id] for c in chroms}
        dd = idx.decompose(dp, mask_radius=6, thin_bp=200, k_twins=8, n_perm=49, n_perm_spatial=49, include_macro_blocks=True, seed=42)
        mu_i, se_i, n_m = _proj_and_se_on_ref_angle(dd, ref_phi)
        if mu_i is None or se_i is None:
            continue
        n_raw = 0
        s_gc = 0.0
        n_tx = n_ex = n_tss = n_ctcf = n_dyad = n_hot = 0
        for c in chroms:
            m = s17_g[c] == dv_id
            if not np.any(m):
                continue
            n_raw += int(np.sum(m))
            s_gc += float(np.sum(mut_blk_gc[c][m]))
            n_tx += int(np.sum(mut_in_tx[c][m]))
            n_ex += int(np.sum(mut_in_ex[c][m]))
            n_tss += int(np.sum(mut_in_tss[c][m]))
            n_ctcf += int(np.sum(mut_in_ctcf[c][m]))
            n_dyad += int(np.sum(mut_on_dyad[c][m]))
            n_hot += int(np.sum(mut_in_hot[c][m]))
        lbl = id_to_label[dv_id]
        sm = sample_meta[lbl]
        sc = donor_sub_counts[dv_id]
        sc_tot = max(1, int(sc.sum()))
        valid_rows.append({
            "did": int(dv_id),
            "c_rot_proj": float(mu_i),
            "se": float(se_i),
            "vi": float(se_i ** 2),
            "log10_n_matched_split": float(np.log10(max(1, n_m))),
            "mean_posterior": float(mean_p17_by_did[dv_id]),
            "mean_block_gc": float(s_gc / max(1, n_raw)),
            "frac_genebody": float(n_tx / max(1, n_raw)),
            "frac_exonic": float(n_ex / max(1, n_raw)),
            "frac_near_tss": float(n_tss / max(1, n_raw)),
            "frac_ctcf": float(n_ctcf / max(1, n_raw)),
            "frac_on_chem_dyad": float(n_dyad / max(1, n_raw)),
            "frac_hotspot_1kb": float(n_hot / max(1, n_raw)),
            "trinuc_CTT_frac": float(sc[0] / sc_tot),
            **sm,
        })

    y = np.array([r["c_rot_proj"] for r in valid_rows], dtype=np.float64)
    se_arr = np.array([r["se"] for r in valid_rows], dtype=np.float64)
    vi_arr = se_arr ** 2
    tau2_null, i2_null, p_dl_null = _dersimonian_laird(y, se_arr)

    rng = np.random.default_rng(20262201)
    n_perm = 1000

    def _inc_test(X_base: np.ndarray, X_full: np.ndarray, fit_b: dict, fit_f: dict) -> tuple[float, int, float, float]:
        idx_add = np.arange(X_base.shape[1], X_full.shape[1])
        if idx_add.size == 0:
            return 0.0, 0, 1.0, 1.0
        w_f = 1.0 / (vi_arr + fit_f["tau2_resid"])
        cov_f = np.linalg.inv(X_full.T @ (X_full * w_f[:, None]))
        b_add = np.array(fit_f["beta"], dtype=np.float64)[idx_add]
        qm_add = float(b_add.T @ np.linalg.solve(cov_f[np.ix_(idx_add, idx_add)], b_add))
        p_w = float(chi2.sf(qm_add, idx_add.size))
        X_add_raw = X_full[:, idx_add]
        w_b = 1.0 / (vi_arr + fit_b["tau2_resid"])
        Xbw = X_base * w_b[:, None]
        X_add_res = X_add_raw - X_base @ np.linalg.solve(X_base.T @ Xbw, Xbw.T @ X_add_raw)
        cnt_ge = 0
        for _ in range(n_perm):
            Xp = np.column_stack([X_base, X_add_res[rng.permutation(y.size), :]])
            fp = _re_meta_fit(y, vi_arr, Xp, tau2_null)
            wp = 1.0 / (vi_arr + fp["tau2_resid"])
            cp = np.linalg.inv(Xp.T @ (Xp * wp[:, None]))
            bp = np.array(fp["beta"], dtype=np.float64)[idx_add]
            qp = float(bp.T @ np.linalg.solve(cp[np.ix_(idx_add, idx_add)], bp))
            if qp >= qm_add - 1e-12:
                cnt_ge += 1
        return qm_add, int(idx_add.size), p_w, float((cnt_ge + 1) / (n_perm + 1))

    tech_pure = ["is_pcawg", "sbs17b_frac", "mean_posterior", "accuracy", "log10_n_matched_split"]
    comp_names = ["mean_block_gc", "frac_genebody", "frac_exonic", "frac_near_tss", "frac_on_chem_dyad", "frac_hotspot_1kb", "trinuc_CTT_frac"]
    tech_names = tech_pure + comp_names

    X_A1, names_A1 = _rank_drop_collinear([np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_pure], tech_pure)
    fit_A1 = _re_meta_fit(y, vi_arr, X_A1, tau2_null)
    p_perm_A1 = float((sum(
        _re_meta_fit(y, vi_arr, np.column_stack([X_A1[:, :1], X_A1[rng.permutation(y.size), 1:]]), tau2_null)["qm_wald_chi2"] >= fit_A1["qm_wald_chi2"] - 1e-12
        for _ in range(n_perm)
    ) + 1) / (n_perm + 1))

    X_A2, names_A2 = _rank_drop_collinear([np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_names], tech_names)
    fit_A2 = _re_meta_fit(y, vi_arr, X_A2, tau2_null)
    p_perm_A2 = float((sum(
        _re_meta_fit(y, vi_arr, np.column_stack([X_A2[:, :1], X_A2[rng.permutation(y.size), 1:]]), tau2_null)["qm_wald_chi2"] >= fit_A2["qm_wald_chi2"] - 1e-12
        for _ in range(n_perm)
    ) + 1) / (n_perm + 1))
    qm_comp, df_comp, p_comp_w, p_comp_p = _inc_test(X_A1, X_A2, fit_A1, fit_A2)

    ct_counts: dict[str, int] = defaultdict(int)
    for r in valid_rows:
        ct_counts[r["cancer_type"]] += 1
    major_cts = sorted([ct for ct, cnt in ct_counts.items() if cnt >= 5 and ct != "Eso-AdenoCA"])
    bio_cols = [np.array([1.0 if r["cancer_type"] == ct else 0.0 for r in valid_rows], dtype=np.float64) for ct in major_cts]
    bio_names = [f"ct_{ct}" for ct in major_cts]
    bio_cols.append(np.array([1.0 if (r["cancer_type"] != "Eso-AdenoCA" and r["cancer_type"] not in major_cts) else 0.0 for r in valid_rows], dtype=np.float64))
    bio_names.append("ct_Other_rare")
    for bn in ("sbs17a_ratio", "sbs18_frac"):
        bio_cols.append(np.array([r[bn] for r in valid_rows], dtype=np.float64))
        bio_names.append(bn)
    _, names_bio_only = _rank_drop_collinear(bio_cols, bio_names)
    bio_raw = [bio_cols[bio_names.index(nm)] for nm in names_bio_only[1:]]
    X_B, names_B = _rank_drop_collinear(
        [np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_names] + bio_raw,
        tech_names + names_bio_only[1:],
    )
    fit_B = _re_meta_fit(y, vi_arr, X_B, tau2_null)
    qm_bio, df_bio, p_bio_w, p_bio_p = _inc_test(X_A2, X_B, fit_A2, fit_B)

    ep3b_pass = bool(fit_A2["r2_het"] >= 0.40 and p_perm_A2 <= 0.01)
    ep3b_res = {
        "pass": ep3b_pass,
        "k_donors_valid_dl": len(valid_rows),
        "tau2_dl_null": float(tau2_null),
        "i2_dl_pct": float(i2_null),
        "model_A1_pure_tech_purity": {
            **{k: v for k, v in fit_A1.items() if k not in ("beta", "se")},
            "p_perm_1000": p_perm_A1,
            "features": names_A1,
        },
        "model_A2_tech_plus_comp": {
            **{k: v for k, v in fit_A2.items() if k not in ("beta", "se")},
            "p_perm_1000": p_perm_A2,
            "delta_r2_het_above_A1": float(fit_A2["r2_het"] - fit_A1["r2_het"]),
            "added_comp_df": df_comp,
            "added_comp_qm_wald": qm_comp,
            "added_comp_p_wald": p_comp_w,
            "added_comp_p_perm_1000": p_comp_p,
            "features": names_A2,
        },
        "model_B_tech_comp_plus_biology": {
            **{k: v for k, v in fit_B.items() if k not in ("beta", "se")},
            "delta_r2_het_above_A2": float(fit_B["r2_het"] - fit_A2["r2_het"]),
            "added_block_df": df_bio,
            "added_block_qm_wald": qm_bio,
            "added_block_p_wald": p_bio_w,
            "added_block_p_perm_1000": p_bio_p,
            "features": names_B,
        },
    }
    return ep3_res, ep3b_res


def _hist_around_dyads_fast(
    dyad_by_c_st: dict[str, tuple[np.ndarray, np.ndarray]],
    pos_map: dict[str, np.ndarray],
    str_map: dict[str, np.ndarray],
    chrom_lens: dict[str, int],
    chroms: tuple[str, ...],
    shift_map: dict[str, int] | None = None,
) -> np.ndarray:
    """Vectorized exact histogram of strand-oriented Pol II positions in [-73, +73] around dyads."""
    counts = np.zeros(147, dtype=np.float64)
    for c in chroms:
        dy_u, st_u = dyad_by_c_st[c]
        if dy_u.size == 0:
            continue
        pa, sa = pos_map[c], str_map[c]
        if pa.size == 0:
            continue
        sh = 0 if shift_map is None else shift_map[c]
        if sh != 0:
            dy_use = dy_u + sh
            inb = (dy_use >= 200) & (dy_use < chrom_lens[c] - 200)
            if not np.any(inb):
                continue
            dy_use = dy_use[inb]
            st_use = st_u[inb]
            oi = np.argsort(dy_use)
            dy_use, st_use = dy_use[oi], st_use[oi]
        else:
            dy_use, st_use = dy_u, st_u

        lo = np.searchsorted(pa, dy_use - 73, side="left")
        hi = np.searchsorted(pa, dy_use + 73, side="right")
        cnt_len = hi - lo
        hit = cnt_len > 0
        if not np.any(hit):
            continue
        n_rep = cnt_len[hit]
        tot = int(np.sum(n_rep))
        starts_in_flat = np.cumsum(n_rep) - n_rep
        flat_p_idx = np.repeat(lo[hit], n_rep) + (np.arange(tot) - np.repeat(starts_in_flat, n_rep))
        flat_dpos = np.repeat(dy_use[hit], n_rep)
        flat_dst = np.repeat(st_use[hit], n_rep)
        same = sa[flat_p_idx] == flat_dst
        if not np.any(same):
            continue
        rel = flat_dst[same] * (pa[flat_p_idx[same]] - flat_dpos[same])
        valid = (rel >= -73) & (rel <= 73)
        if np.any(valid):
            counts += np.bincount(rel[valid] + 73, minlength=147)
    return counts


_DNA_LUT = np.full(256, 4, dtype=np.uint8)
_DNA_LUT[ord("A")] = 0
_DNA_LUT[ord("C")] = 1
_DNA_LUT[ord("G")] = 2
_DNA_LUT[ord("T")] = 3

PROSEQ_7MER_SEEDS = {
    "K562_NHS": 20262301,
    "K562_HS30": 20262302,
    "DLD1_Parental_0h": 20262303,
    "DLD1_NELFC_0h": 20262304,
}


def _kmer7_codes_for_seq(seq_bytes_u8: np.ndarray, strand: int) -> tuple[np.ndarray, np.ndarray]:
    """Compute centered strand-oriented 7-mer integer codes (`0..16383`) and valid A/C/G/T mask."""
    n = seq_bytes_u8.size
    k = 7
    h = 3
    valid = np.zeros(n, dtype=bool)
    codes = np.zeros(n, dtype=np.uint16)
    if n < k:
        return codes, valid
    is_n = (seq_bytes_u8 >= 4).astype(np.int32)
    cs_n = np.concatenate((np.zeros(1, dtype=np.int32), np.cumsum(is_n, dtype=np.int32)))
    valid[h : n - h] = (cs_n[k:] - cs_n[:-k]) == 0
    safe = np.where(seq_bytes_u8 < 4, seq_bytes_u8, 0).astype(np.uint16)
    acc = np.zeros(n - k + 1, dtype=np.uint16)
    if strand == 1:
        for j in range(k):
            acc = (acc << 2) | safe[j : n - k + 1 + j]
    else:
        for j in range(k - 1, -1, -1):
            acc = (acc << 2) | (3 - safe[j : n - k + 1 + j])
    codes[h : n - h] = acc
    return codes, valid


def _build_csr_k7(elig_pos: np.ndarray, elig_codes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_states = 16384
    order = np.argsort(elig_codes, kind="mergesort")
    sorted_pos = elig_pos[order].astype(np.int32, copy=False)
    sorted_codes = elig_codes[order]
    counts = np.bincount(sorted_codes, minlength=n_states).astype(np.int64, copy=False)
    starts = np.empty(n_states, dtype=np.int64)
    starts[0] = 0
    starts[1:] = np.cumsum(counts[:-1])
    return sorted_pos, starts, counts


def _sample_k7_positions(
    obs_codes: np.ndarray,
    sorted_pos: np.ndarray,
    starts: np.ndarray,
    counts: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    if obs_codes.size == 0:
        return np.empty(0, dtype=np.int64)
    cnt = counts[obs_codes]
    ok = cnt > 0
    if not np.any(ok):
        return np.empty(0, dtype=np.int64)
    k_ok = obs_codes[ok]
    c_ok = counts[k_ok]
    off = np.floor(rng.random(k_ok.size) * c_ok).astype(np.int64)
    res = sorted_pos[starts[k_ok] + off].astype(np.int64)
    res.sort()
    return res


def _score_hist_vs_expected(obs_c: np.ndarray, exp_c: np.ndarray, s1_ctx: tuple) -> dict:
    taper, t_arr, f_on, e_on, e_sb, e_f0 = s1_ctx
    obs_tot = max(1.0, float(obs_c.sum()))
    exp_tot = max(1.0, float(exp_c.sum()))
    scale = exp_tot / obs_tot
    r_d = (obs_c / np.maximum(exp_c, 1e-9)) * scale
    sig = r_d - 1.0
    det = sig - np.polyval(np.polyfit(t_arr, sig, 2), t_arr)
    w = taper * det
    son = np.abs(w @ e_on) ** 2
    ssb = np.abs(w @ e_sb) ** 2
    max_on = float(np.max(son))
    max_sb = float(np.max(ssb))
    p_star = float(1.0 / f_on[int(np.argmax(son))])
    r_nb = float(max_on / max_sb) if max_sb > 0 else 0.0
    phi = float(np.rad2deg(np.angle(np.conj(complex(w @ e_f0)))))
    return {
        "norm_r_s1_max_on": max_on,
        "norm_r_s1_max_sb": max_sb,
        "norm_r_s1_r_nb": r_nb,
        "norm_r_p_star_bp": p_star,
        "norm_r_phi_rate_deg": phi,
        "n_obs_in_dyad_window": int(round(obs_tot)),
        "entry_m73_m1_rel_rate": float(obs_c[:73].sum() / max(1e-9, exp_c[:73].sum()) * scale),
        "dyad_0_rel_rate": float(obs_c[73] / max(1e-9, exp_c[73]) * scale),
        "exit_p1_p73_rel_rate": float(obs_c[74:].sum() / max(1e-9, exp_c[74:].sum()) * scale),
        "r_d_147": [round(float(x), 4) for x in r_d],
    }


def _prepare_proseq_7mer_controls_and_descriptive_overlay(
    hg38_seqs: dict[str, str],
    gb_masks: dict[int, dict[str, np.ndarray]],
    gse29_dyads: dict[str, np.ndarray],
    all_4_el: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]],
    ep5a_lib_names: tuple[str, ...],
    chroms: tuple[str, ...],
    seq_lens: dict[str, int],
) -> tuple[
    dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]],
    dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]],
    dict[str, dict],
]:
    """Generate strand-oriented 7-mer gene-body TxCtrl draws & non-gating exact E_7mer(d) overlay."""
    all_libs = tuple(all_4_el.keys())
    ep5a_set = set(ep5a_lib_names)
    ctrl1: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {lb: ({}, {}) for lb in ep5a_lib_names}
    ctrl2: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {lb: ({}, {}) for lb in ep5a_lib_names}

    n_p7 = 20
    exp_7mer_exact = {lb: np.zeros(147, dtype=np.float64) for lb in all_libs}
    hist_pseudo7 = {lb: np.zeros((n_p7, 147), dtype=np.float64) for lb in all_libs}
    match_stats = {lb: {"n_raw": 0, "n_in_gb": 0, "n_7mer_ok": 0} for lb in all_libs}

    dyad_by_c_st: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c in chroms:
        dy = gse29_dyads[c]
        p_in = gb_masks[1][c][dy]
        m_in = gb_masks[-1][c][dy]
        ok = p_in ^ m_in
        dyad_by_c_st[c] = (dy[ok], np.where(p_in[ok], 1, -1).astype(np.int8))

    d_grid = np.arange(-73, 74, dtype=np.int64)[None, :]
    for c in chroms:
        sb = np.frombuffer(hg38_seqs[c].encode("ascii"), dtype=np.uint8)
        b = _DNA_LUT[sb]
        del sb
        dy_c, dst_c = dyad_by_c_st[c]
        c_off = zlib.crc32(c.encode("ascii")) % 100000
        rng_c = {lb: np.random.default_rng(PROSEQ_7MER_SEEDS[lb] + c_off) for lb in all_libs}

        acc1_p, acc1_s = {lb: [] for lb in ep5a_lib_names}, {lb: [] for lb in ep5a_lib_names}
        acc2_p, acc2_s = {lb: [] for lb in ep5a_lib_names}, {lb: [] for lb in ep5a_lib_names}

        for s_val in (1, -1):
            k7, v7 = _kmer7_codes_for_seq(b, s_val)
            elig_mask = gb_masks[s_val][c] & v7
            elig_pos = np.flatnonzero(elig_mask).astype(np.int32)
            if elig_pos.size == 0:
                del k7, v7, elig_mask
                continue
            sp7, st7, cnt7 = _build_csr_k7(elig_pos, k7[elig_pos])
            dy_s = np.sort(dy_c[dst_c == s_val])
            one_dy = {c: (dy_s, np.full(dy_s.size, s_val, dtype=np.int8))}

            for lb in all_libs:
                pa = all_4_el[lb][0][c]
                sa = all_4_el[lb][1][c]
                pa_s = pa[sa == s_val]
                match_stats[lb]["n_raw"] += int(pa_s.size)
                if pa_s.size == 0:
                    continue
                pa_s = pa_s[elig_mask[pa_s]]
                match_stats[lb]["n_in_gb"] += int(pa_s.size)
                if pa_s.size == 0:
                    continue
                obs_k7 = k7[pa_s]
                match_stats[lb]["n_7mer_ok"] += int(np.sum(cnt7[obs_k7] > 0))

                n_obs7 = np.bincount(obs_k7, minlength=16384).astype(np.float64)
                w7 = np.where(cnt7 > 0, n_obs7 / np.maximum(cnt7, 1), 0.0)
                if dy_s.size > 0:
                    for b0 in range(0, dy_s.size, 25000):
                        sub_dy = dy_s[b0 : b0 + 25000]
                        pgrid = sub_dy[:, None] + s_val * d_grid
                        mvalid = elig_mask[pgrid]
                        exp_7mer_exact[lb] += np.sum(np.where(mvalid, w7[k7[pgrid]], 0.0), axis=0)

                if lb in ep5a_set:
                    r7_1 = _sample_k7_positions(obs_k7, sp7, st7, cnt7, rng_c[lb])
                    r7_2 = _sample_k7_positions(obs_k7, sp7, st7, cnt7, rng_c[lb])
                    acc1_p[lb].append(r7_1)
                    acc1_s[lb].append(np.full(r7_1.size, s_val, dtype=np.int8))
                    acc2_p[lb].append(r7_2)
                    acc2_s[lb].append(np.full(r7_2.size, s_val, dtype=np.int8))

                if dy_s.size > 0:
                    for di in range(n_p7):
                        dp = _sample_k7_positions(obs_k7, sp7, st7, cnt7, rng_c[lb])
                        hist_pseudo7[lb][di] += _hist_around_dyads_fast(
                            one_dy, {c: dp}, {c: np.full(dp.size, s_val, dtype=np.int8)}, seq_lens, (c,)
                        )
            del k7, v7, elig_mask, elig_pos, sp7, st7, cnt7
            gc.collect()

        for lb in ep5a_lib_names:
            for dst_d, tmp_p, tmp_s in ((ctrl1[lb], acc1_p[lb], acc1_s[lb]), (ctrl2[lb], acc2_p[lb], acc2_s[lb])):
                if tmp_p:
                    pa_c = np.concatenate(tmp_p)
                    sa_c = np.concatenate(tmp_s)
                    oi = np.lexsort((sa_c, pa_c))
                    dst_d[0][c], dst_d[1][c] = pa_c[oi], sa_c[oi]
                else:
                    dst_d[0][c] = np.empty(0, dtype=np.int64)
                    dst_d[1][c] = np.empty(0, dtype=np.int8)
        del b
        gc.collect()

    taper = dpss(147, 1.0, Kmax=1)[0]
    t_arr = np.arange(-73, 74, dtype=np.float64)
    f_on = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
    f_sb = np.concatenate([np.linspace(1.0 / 9.0, 1.0 / 7.5, 25), np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)])
    s1_ctx = (
        taper,
        t_arr,
        f_on,
        np.exp(-2j * np.pi * np.outer(t_arr, f_on)),
        np.exp(-2j * np.pi * np.outer(t_arr, f_sb)),
        np.exp(-2j * np.pi * t_arr / 10.3),
    )

    desc_5b: dict[str, dict] = {}
    n_unamb = int(sum(v[0].size for v in dyad_by_c_st.values()))
    for lb in all_libs:
        pd_a, sd_a = all_4_el[lb]
        obs_c = _hist_around_dyads_fast(dyad_by_c_st, pd_a, sd_a, seq_lens, chroms)
        obs_s = _score_hist_vs_expected(obs_c, exp_7mer_exact[lb], s1_ctx)
        p7_scores = [_score_hist_vs_expected(hist_pseudo7[lb][di], exp_7mer_exact[lb], s1_ctx) for di in range(n_p7)]
        n_p7_hit = sum(1 for d in p7_scores if d["norm_r_s1_r_nb"] >= 2.0 and (10.0 <= d["norm_r_p_star_bp"] <= 10.6))
        p_emp_mon = float((sum(1 for d in p7_scores if d["norm_r_s1_max_on"] >= obs_s["norm_r_s1_max_on"] - 1e-12) + 1) / (n_p7 + 1))
        p_emp_rnb = float((sum(1 for d in p7_scores if d["norm_r_s1_r_nb"] >= obs_s["norm_r_s1_r_nb"] - 1e-12) + 1) / (n_p7 + 1))
        desc_5b[lb] = {
            "n_unambiguous_genebody_dyads": n_unamb,
            "match_stats": match_stats[lb],
            **obs_s,
            "p_emp_vs_20_pseudo7_max_on": p_emp_mon,
            "p_emp_vs_20_pseudo7_r_nb": p_emp_rnb,
            "oracle_20_pseudo7_vs_7mer_exact": {
                "n_pass_rnb2_period": int(n_p7_hit),
                "median_r_nb": float(np.median([d["norm_r_s1_r_nb"] for d in p7_scores])),
                "max_r_nb": float(np.max([d["norm_r_s1_r_nb"] for d in p7_scores])),
                "median_max_on": float(np.median([d["norm_r_s1_max_on"] for d in p7_scores])),
                "max_max_on": float(np.max([d["norm_r_s1_max_on"] for d in p7_scores])),
            },
        }
    return ctrl1, ctrl2, desc_5b


def _evaluate_ep5a_arm(
    idx: corduroy.TranslationalIndex,
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    tx_p: dict[str, np.ndarray],
    tx_s: dict[str, np.ndarray],
    tx2_p: dict[str, np.ndarray],
    tx2_s: dict[str, np.ndarray],
    pa_p: dict[str, np.ndarray],
    pa_s: dict[str, np.ndarray],
    tmpl: list[float],
    chroms: tuple[str, ...],
) -> dict:
    sc_real = idx.scan(pd_a, strands_by_c=sd_a, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    sc_flip = idx.scan(pd_a, strands_by_c={c: (-sd_a[c]).astype(np.int8) for c in chroms}, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    sc_ctrl = idx.scan(tx_p, strands_by_c=tx_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    cmp_tx = idx.compare_pair(pd_a, tx_p, strands_a=sd_a, strands_b=tx_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    cmp_tx2 = idx.compare_pair(pd_a, tx2_p, strands_a=sd_a, strands_b=tx2_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    cmp_oracle = idx.compare_pair(tx_p, tx2_p, strands_a=tx_s, strands_b=tx2_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    sc_paused = idx.scan(pa_p, strands_by_c=pa_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)

    q1_r = sc_real["q1"]
    d_tx = cmp_tx["p_coh_cmf_diff"]
    pass_5a = bool(
        q1_r["p_coh_core_minus_flank"]["estimate"] > 0.0
        and q1_r["p_coh_core_minus_flank"]["p_two_sided"] <= 0.01
        and q1_r["coh_on_minus_sb_core"]["estimate"] > 0.0
        and q1_r["coh_on_minus_sb_core"]["p_two_sided"] <= 0.01
        and d_tx["estimate"] > 0.0
        and d_tx["ci95"][0] > 0.0
        and d_tx["p_two_sided"] <= 0.01
    )
    return {
        "pass": pass_5a,
        "control_type": "strand_oriented_7mer_genebody_txctrl",
        "n_matched_real": int(sc_real["n_matched_pairs"]),
        "n_matched_tx_ctrl": int(sc_ctrl["n_matched_pairs"]),
        "q1_p_coh_cmf": q1_r["p_coh_core_minus_flank"],
        "q1_coh_on_minus_sb": q1_r["coh_on_minus_sb_core"],
        "phi_outer_15_65_deg": _outer_phi_15_65(sc_real),
        "phi_outer_15_65_flipped_deg": _outer_phi_15_65(sc_flip),
        "tx_ctrl_7mer_q1_p_coh_cmf": sc_ctrl["q1"]["p_coh_core_minus_flank"],
        "real_minus_7mer_tx_ctrl_compare_pair": d_tx,
        "real_minus_7mer_rep2_compare_pair": cmp_tx2["p_coh_cmf_diff"],
        "oracle_7mer1_minus_7mer2_compare_pair": cmp_oracle["p_coh_cmf_diff"],
        "paused_negative_control": {
            "n_matched": int(sc_paused["n_matched_pairs"]),
            "q1_p_coh_cmf": sc_paused["q1"]["p_coh_core_minus_flank"],
            "phi_outer_15_65_deg": _outer_phi_15_65(sc_paused),
        },
    }


def _proximal_vs_distal_descriptive(
    idx: corduroy.TranslationalIndex,
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    gse29_dyads: dict[str, np.ndarray],
    tmpl: list[float],
    chroms: tuple[str, ...],
) -> dict:
    prox_p, prox_s, dist_p, dist_s = {}, {}, {}, {}
    for c in chroms:
        pa, sa, dy = pd_a[c], sd_a[c], gse29_dyads[c]
        if pa.size == 0 or dy.size == 0:
            prox_p[c], prox_s[c] = np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int8)
            dist_p[c], dist_s[c] = pa, sa
            continue
        ii = np.searchsorted(dy, pa)
        d1 = np.where(ii < dy.size, np.abs(dy[np.minimum(ii, dy.size - 1)] - pa), 10**9)
        d0 = np.where(ii > 0, np.abs(pa - dy[np.maximum(ii - 1, 0)]), 10**9)
        d_min = np.minimum(d1, d0)
        mp = d_min <= 73
        md = d_min > 150
        prox_p[c], prox_s[c] = pa[mp], sa[mp]
        dist_p[c], dist_s[c] = pa[md], sa[md]
    sc_p = idx.scan(prox_p, strands_by_c=prox_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    sc_d = idx.scan(dist_p, strands_by_c=dist_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    cmp_pd = idx.compare_pair(prox_p, dist_p, strands_a=prox_s, strands_b=dist_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    return {
        "proximal_n_matched": int(sc_p["n_matched_pairs"]),
        "distal_n_matched": int(sc_d["n_matched_pairs"]),
        "proximal_p_coh": sc_p["q1"]["p_coh_core_minus_flank"],
        "distal_p_coh": sc_d["q1"]["p_coh_core_minus_flank"],
        "proximal_minus_distal_diff": cmp_pd["p_coh_cmf_diff"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Unified pre-registered Corduroy runner (DEV_FULL, VAL_DEV_ADDENDUM, VAULT_FINAL).")
    parser.add_argument("--mode", default="DEV_FULL", choices=["DEV_FULL", "VAL_DEV_ADDENDUM", "VAULT_FINAL"])
    parser.add_argument(
        "--dev-scratch-dir",
        default=None,
        help="DEV-only scratch root staged from raw inputs via stage_corduroy_final_assets.py --dev-scratch-dir (Steer 78b).",
    )
    args = parser.parse_args()

    lock_split = "DEV" if args.mode == "DEV_FULL" else ("VAL_DEV" if args.mode == "VAL_DEV_ADDENDUM" else "VAULT_FINAL")
    caller = Path(__file__)
    # VERY FIRST STATEMENT: hard split/vault lock & caller verification
    lock_info = enforce_corduroy_split_lock(lock_split, caller_path=caller)
    if args.dev_scratch_dir is not None and args.mode != "DEV_FULL":
        raise PermissionError("REFUSED: --dev-scratch-dir is only permitted when --mode DEV_FULL")

    t0 = time.time()
    chroms = split_chroms_tuple(lock_split)
    chrom_set = set(chroms)

    scratch_root = Path(args.dev_scratch_dir) if args.dev_scratch_dir is not None else None
    print(f"[corduroy_final_runner] mode={args.mode} split={lock_split} ({len(chroms)} chroms)", flush=True)
    if scratch_root is not None:
        print(f"  [DEV raw scratch mode] root={scratch_root}", flush=True)
    if "_provenance" in lock_info:
        print(f"  Provenance: {json.dumps(lock_info['_provenance'])}", flush=True)

    cdir = (scratch_root / "cache") if scratch_root is not None else (VAULT_CACHE if lock_split == "VAULT_FINAL" else K_TWINS_CACHE)
    pc_dir = (scratch_root / "cache") if scratch_root is not None else _proseq_cache_dir_for_split(lock_split)
    stag = _split_tag(lock_split)
    dtag = _dyad_tag(lock_split)

    hg38_seqs = load_hg38_seqs_for_split(lock_split, chroms)
    seq_lens = {c: len(hg38_seqs[c]) for c in chroms}

    z_masks = guarded_np_load(cdir / f"hg38_{stag}_masks.npz", lock_split, caller_path=caller)
    win147_ok = {c: z_masks[f"win_{c}"] for c in chroms}
    del z_masks
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}

    gc_by_blk: dict[tuple[str, int], float] = {}
    gc_by_blk_arr: dict[str, np.ndarray] = {}
    for c in chroms:
        sb = hg38_seqs[c].encode("ascii")
        nb = len(sb) // 10_000
        arr = np.full(nb + 1, 0.41, dtype=np.float64)
        for bi in range(nb):
            b0 = bi * 10_000
            sl = sb[b0 : b0 + 10_000]
            gcv = float(sl.count(b"G") + sl.count(b"C")) / 10_000.0
            gc_by_blk[(c, b0)] = gcv
            arr[bi] = gcv
        gc_by_blk_arr[c] = arr
        del sb

    # Load SBS17b cache + donor metadata BEFORE deleting hg38_seqs
    s17_legacy = cdir / f"track1_{lock_split.lower()}_win147.npz"
    s17_new = cdir / f"track1_sbs17b_{stag}_win147.npz"
    s17_path = s17_legacy if (scratch_root is None and lock_split in ("DEV", "VAL_DEV") and s17_legacy.exists()) else s17_new
    z_s17 = guarded_np_load(s17_path, lock_split, caller_path=caller)
    s17_p = {c: z_s17[f"SBS17b__{c}__p"] for c in chroms}
    s17_g = {c: z_s17[f"SBS17b__{c}__d"] for c in chroms}
    if "donor_labels" in z_s17.files:
        sbs17b_meta_branch = "donor_labels_cache"
        labels_arr = z_s17["donor_labels"].tolist()
        id_to_label = {i: lbl for i, lbl in enumerate(labels_arr)}
        mean_p17_by_did = {}
        donor_sub_counts = defaultdict(lambda: np.zeros(5, dtype=np.int64))
        d_n = defaultdict(int)
        d_p17 = defaultdict(float)
        for c in chroms:
            for dv, pv, sv in zip(s17_g[c].tolist(), z_s17[f"SBS17b__{c}__p17"].tolist(), z_s17[f"SBS17b__{c}__subc"].tolist()):
                d_n[dv] += 1
                d_p17[dv] += pv
                donor_sub_counts[dv][sv] += 1
        mean_p17_by_did = {dv: d_p17[dv] / d_n[dv] for dv in d_n}
    else:
        sbs17b_meta_branch = "legacy_reconstructed"
        id_to_label, mean_p17_by_did, donor_sub_counts = _reconstruct_sbs17b_donor_meta(
            lock_split, chroms, hg38_seqs, win147_ok, s17_p, s17_g
        )
    del z_s17, win147_ok
    gc.collect()

    # Load chem dyads + PRO-seq + gene-body masks BEFORE building TranslationalIndex (~saves 4 GB peak RAM)
    chem_path = STAGED_DIR / f"human_gse296340_interphase_{dtag}_dyads_shiftm1.tsv.gz"
    if lock_split == "VAULT_FINAL":
        verify_vault_chem_dyads_sha256(chem_path)
    gse29 = _load_staged_tsv_split(chem_path, lock_split, chroms, caller)
    z_89 = guarded_np_load(pc_dir / f"proseq_gse89230_{stag}.npz", lock_split, caller_path=caller)
    z_144 = guarded_np_load(pc_dir / f"proseq_gse144786_{stag}.npz", lock_split, caller_path=caller)

    pro_5a_specs = {}
    if args.mode in ("DEV_FULL", "VAULT_FINAL"):
        for cond in ("NHS", "HS30"):
            pro_5a_specs[f"K562_{cond}"] = (
                {c: z_89[f"PROseq_{cond}_Elongating__{c}__p"] for c in chroms},
                {c: z_89[f"PROseq_{cond}_Elongating__{c}__s"] for c in chroms},
                {c: z_89[f"PROseq_{cond}_Paused__{c}__p"] for c in chroms},
                {c: z_89[f"PROseq_{cond}_Paused__{c}__s"] for c in chroms},
            )
    for lib in ("DLD1_Parental_0h", "DLD1_NELFC_0h"):
        pro_5a_specs[lib] = (
            {c: z_144[f"{lib}__ge2__el__{c}__p"] for c in chroms},
            {c: z_144[f"{lib}__ge2__el__{c}__s"] for c in chroms},
            {c: z_144[f"{lib}__ge2__pa__{c}__p"] for c in chroms},
            {c: z_144[f"{lib}__ge2__pa__{c}__s"] for c in chroms},
        )
    all_4_el = {
        "K562_NHS": ({c: z_89[f"PROseq_NHS_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_NHS_Elongating__{c}__s"] for c in chroms}),
        "K562_HS30": ({c: z_89[f"PROseq_HS30_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_HS30_Elongating__{c}__s"] for c in chroms}),
        "DLD1_Parental_0h": pro_5a_specs["DLD1_Parental_0h"][:2],
        "DLD1_NELFC_0h": pro_5a_specs["DLD1_NELFC_0h"][:2],
    }
    del z_89, z_144

    gb_masks = _load_gencode_gb_masks_only(lock_split, chroms, win501)
    ctrl_7m_1, ctrl_7m_2, desc_5b_arms = _prepare_proseq_7mer_controls_and_descriptive_overlay(
        hg38_seqs, gb_masks, gse29, all_4_el, tuple(pro_5a_specs.keys()), chroms, seq_lens
    )
    del gb_masks
    gc.collect()

    # Build TranslationalIndex and IMMEDIATELY free hg38_seqs & win501 (~saves 3 GB RAM)
    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs, win501
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    tss_bins, exon_bins, tx_masks, ex_masks = _load_gencode_ep3b_ep4_masks(lock_split, chroms, seq_lens)
    ctcf_peaks = _load_encode_summits_split(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz", chroms, lock_split)
    ctcf_bins = {c: {int(p) // 10_000 for p in ctcf_peaks[c]} for c in chroms}

    results: dict = {}
    if args.mode in ("DEV_FULL", "VAULT_FINAL"):
        z_pw = guarded_np_load(cdir / f"track2_PFV_Cellular_WT_hg38_{stag}.npz", lock_split, caller_path=caller)
        z_pn = guarded_np_load(cdir / f"track2_PFV_InVitro_NakedDNA_hg38_{stag}.npz", lock_split, caller_path=caller)
        pfv_wt = {c: z_pw[c] for c in chroms}
        pfv_nak = {c: z_pn[c] for c in chroms}
        del z_pw, z_pn

        print("\n=== Endpoint 1: PFV_WT - PFV_Naked (mr=6) ===", flush=True)
        ep1_raw = idx.compare_pair(pfv_wt, pfv_nak, template=tmpl, mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        ep1_d = ep1_raw["p_coh_cmf_diff"]
        ep1_pass = bool(ep1_d["estimate"] > 0.0 and ep1_d["ci95"][0] > 0.0 and ep1_d["p_two_sided"] <= 0.01)
        print(f"  EP1 diff={ep1_d['estimate']:+.5f} CI95={ep1_d['ci95']} P={ep1_d['p_two_sided']:.4f} PASS={ep1_pass}", flush=True)
        results["endpoint_1_pfv_wt_minus_naked"] = {
            "pass": ep1_pass, "legacy_rotational_known": True,
            "n_matched_wt": ep1_raw["n_matched_a"], "n_matched_naked": ep1_raw["n_matched_b"], "p_coh_cmf_diff": ep1_d,
        }
        del pfv_wt, pfv_nak

        z_uc = guarded_np_load(cdir / f"track4_UV_CPD_Cellular_GSE119249_{stag}.npz", lock_split, caller_path=caller)
        z_un = guarded_np_load(cdir / f"track4_UV_CPD_NakedDNA_GSE119249_{stag}.npz", lock_split, caller_path=caller)
        uv_cell = {c: z_uc[c] for c in chroms}
        uv_nak = {c: z_un[c] for c in chroms}
        del z_uc, z_un

        print("\n=== Endpoint 2: UV_CPD_Cell - UV_CPD_Naked (mr=1) ===", flush=True)
        ep2_raw = idx.compare_pair(uv_cell, uv_nak, template=tmpl, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        ep2_d = ep2_raw["p_coh_cmf_diff"]
        ep2_pass = bool(ep2_d["estimate"] > 0.0 and ep2_d["ci95"][0] > 0.0 and ep2_d["p_two_sided"] <= 0.01)
        print(f"  EP2 diff={ep2_d['estimate']:+.5f} CI95={ep2_d['ci95']} P={ep2_d['p_two_sided']:.4f} PASS={ep2_pass}", flush=True)
        results["endpoint_2_uv_cpd_cell_minus_naked"] = {
            "pass": ep2_pass, "legacy_rotational_known": True,
            "n_matched_cell": ep2_raw["n_matched_a"], "n_matched_naked": ep2_raw["n_matched_b"], "p_coh_cmf_diff": ep2_d,
        }
        del uv_cell, uv_nak

    include_ep3 = args.mode in ("DEV_FULL", "VAULT_FINAL")
    ep3_hdr = "Endpoint 3 + 3b: SBS17b Donor Heterogeneity & Confound Attribution" if include_ep3 else "Endpoint 3b: SBS17b Between-Donor Confound Attribution"
    print(f"\n=== {ep3_hdr} ===", flush=True)
    ep3_res, ep3b_res = evaluate_ep3_and_ep3b(
        idx, s17_p, s17_g, id_to_label, mean_p17_by_did, donor_sub_counts,
        gc_by_blk_arr, tx_masks, ex_masks, tss_bins, ctcf_bins, gse29, chroms,
        include_ep3=include_ep3,
    )
    del tx_masks, ex_masks, s17_p, s17_g
    gc.collect()
    ep3_msg = (
        f"  EP3 I2={ep3_res['donor_summary']['i2_pct']:.1f}% p_het={ep3_res['donor_summary']['p_donor_het']:.4f} "
        f"tau2_dl={ep3_res['global_tau2_dl']['tau2_dl']:.5f} PASS={ep3_res['pass']} | "
        if ep3_res is not None
        else "  "
    )
    print(
        f"{ep3_msg}"
        f"EP3b A1={ep3b_res['model_A1_pure_tech_purity']['r2_het']:.4f} A2={ep3b_res['model_A2_tech_plus_comp']['r2_het']:.4f} "
        f"B_dR2={ep3b_res['model_B_tech_comp_plus_biology']['delta_r2_het_above_A2']:+.4f} "
        f"(P_add={ep3b_res['model_B_tech_comp_plus_biology']['added_block_p_perm_1000']:.4f}) PASS={ep3b_res['pass']}",
        flush=True,
    )
    if ep3_res is not None:
        results["endpoint_3_sbs17b_donor_het"] = ep3_res
    results["endpoint_3b_sbs17b_confound_attribution"] = ep3b_res

    if args.mode in ("DEV_FULL", "VAULT_FINAL"):
        print("\n=== Endpoint 4: GSE296340 Chem - GSE36979 MNase Compartment Contrast (mr=1) ===", flush=True)
        mnase_path = (
            (scratch_root / "staged" / f"human_gse36979_mnase_{dtag}_dyads.tsv.gz")
            if scratch_root is not None
            else (STAGED_DIR / f"human_gse36979_mnase_{dtag}_dyads.tsv.gz")
        )
        gse36 = _load_staged_tsv_split(mnase_path, lock_split, chroms, caller)
        dec_chem = idx.decompose(gse29, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
        dec_mnase = idx.decompose(gse36, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
        ep4_comp = circular_shift_compartments(dec_chem, dec_mnase, seq_lens, gc_by_blk, tss_bins, exon_bins, ctcf_bins, chroms, n_shifts=999, n_boot_5mb=500, seed=20262004)
        bgc = ep4_comp["block_gc"]
        ep4_pass = bool(bgc["rho_diff_ci95_5mb_boot"][0] > 0.0 and bgc["p_circ_shift_diff"] <= 0.01)
        print(f"  EP4 block_gc diff={bgc['rho_diff_chem_minus_mnase']:+.4f} CI95={bgc['rho_diff_ci95_5mb_boot']} P_shift={bgc['p_circ_shift_diff']:.4f} PASS={ep4_pass}", flush=True)
        results["endpoint_4_chem_minus_mnase_gc"] = {
            "pass": ep4_pass, "n_matched_chem": dec_chem["n_matched_pairs"], "n_matched_mnase": dec_mnase["n_matched_pairs"], "compartments": ep4_comp,
        }
        del gse36

    # Endpoint 5: Confirmatory EP5a (Q1 mr=20 vs 7-mer TxCtrl) + Non-Gating Descriptive Exact E_7mer(d) Companion
    print("\n=== Endpoint 5: PRO-seq Elongating (mr=20 vs 7-mer TxCtrl) & Non-Gating Descriptive Dyad Companion ===", flush=True)
    ep5a_arms = {}
    for arm, (ep, es, pp, ps) in pro_5a_specs.items():
        r5a = _evaluate_ep5a_arm(
            idx, ep, es, ctrl_7m_1[arm][0], ctrl_7m_1[arm][1], ctrl_7m_2[arm][0], ctrl_7m_2[arm][1], pp, ps, tmpl, chroms
        )
        d_tx = r5a["real_minus_7mer_tx_ctrl_compare_pair"]
        d_or = r5a["oracle_7mer1_minus_7mer2_compare_pair"]
        print(
            f"  EP5a {arm}: diff_7merCtrl={d_tx['estimate']:+.5f} CI95={d_tx['ci95']} P={d_tx['p_two_sided']:.4f} "
            f"| oracle={d_or['estimate']:+.5f} (P={d_or['p_two_sided']:.3f}) "
            f"| Paused_p={r5a['paused_negative_control']['q1_p_coh_cmf']['p_two_sided']:.3f} PASS={r5a['pass']}",
            flush=True,
        )
        ep5a_arms[arm] = r5a

    for arm, (ep, es) in all_4_el.items():
        pd_desc = _proximal_vs_distal_descriptive(idx, ep, es, gse29, tmpl, chroms)
        desc_5b_arms[arm]["proximal_vs_distal_descriptive"] = pd_desc
        d5b = desc_5b_arms[arm]
        print(
            f"  EP5b(desc,non-gating) {arm}: R_nb={d5b['norm_r_s1_r_nb']:.2f} max_on={d5b['norm_r_s1_max_on']:.5f} "
            f"P*={d5b['norm_r_p_star_bp']:.2f} p_emp_mon={d5b['p_emp_vs_20_pseudo7_max_on']:.3f} "
            f"20p7_pass={d5b['oracle_20_pseudo7_vs_7mer_exact']['n_pass_rnb2_period']}/20 "
            f"| prox-dist={pd_desc['proximal_minus_distal_diff']['estimate']:+.5f} (P={pd_desc['proximal_minus_distal_diff']['p_two_sided']:.3f})",
            flush=True,
        )

    results["endpoint_5_proseq"] = {
        "pass": all(v["pass"] for v in ep5a_arms.values()),
        "endpoint_5a_mapfree": {
            "pass": all(v["pass"] for v in ep5a_arms.values()),
            "control": "strand_oriented_7mer_genebody_txctrl",
            "arms": ep5a_arms,
        },
        "endpoint_5b_descriptive_non_gating": {
            "gating": False,
            "note": "Non-gating descriptive companion using exact analytical E_7mer(d) (Option 1 after Pass 22 Steer 77); NOT a pass/fail endpoint.",
            "arms": desc_5b_arms,
        },
    }

    out_names = {
        "DEV_FULL": "corduroy_final_dev_benchmark.json",
        "VAL_DEV_ADDENDUM": "corduroy_endpoints_val_dev_addendum.json",
        "VAULT_FINAL": "corduroy_endpoints_vault_final.json",
    }
    out_path = (scratch_root / "corduroy_dev_from_raw_benchmark.json") if scratch_root is not None else (RES_DIR / out_names[args.mode])
    payload = {
        "meta": {
            "mode": args.mode,
            "split": lock_split,
            "chroms": list(chroms),
            "dev_scratch_dir": str(scratch_root) if scratch_root is not None else None,
            "sbs17b_meta_branch": sbs17b_meta_branch,
            "provenance": lock_info.get("_provenance", {"mode": lock_info.get("mode", "DEV_ONLY")}),
            "elapsed_sec": time.time() - t0,
            "peak_vmhwm_gb": _read_vmhwm_gb(),
        },
        **results,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n[COMPLETE] Wrote {out_path} in {payload['meta']['elapsed_sec']:.1f}s (VmHWM={payload['meta']['peak_vmhwm_gb']:.2f} GB)", flush=True)


if __name__ == "__main__":
    main()
