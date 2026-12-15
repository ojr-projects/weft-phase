#!/usr/bin/env python3
"""Path B Follow-Up 1 (DEV Only): SBS17b Donor-Heterogeneity Covariate Attribution.

Tests whether between-donor SBS17b rotational phase heterogeneity (tau^2_DL = 0.02863 on DEV)
is explained by technical/compositional confounds (Model A) or biological tumor covariates
above those confounds (Model B). Strictly DEV chromosomes only; VAL_DEV and VAULT_FINAL
remain sealed and untouched.
"""
from __future__ import annotations

import csv
import gc
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2, f as f_dist, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import DEV_CHROMS, is_held_out, is_vault_final
from data_loaders import (
    MMRD_SIGS,
    SINGLE_SIGS,
    TRACK1_ARMS,
    FastChainLiftOverSplit,
    _canon_mut_key,
    load_hg19_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
)
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_gzip_open
from investigations.corduroy_valdev_runner import (
    CHIP_DIR,
    GTF_PATH,
    STAGED_DIR,
    TMPL_PATH,
    _dersimonian_laird,
    _load_encode_summits_split,
    _load_gencode_features_and_genebody,
    _load_staged_tsv_split,
    _proj_and_se_on_ref_angle,
)

DATA_DIR = REPO_ROOT / "data"
RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"
OUT_JSON = RES_DIR / "pass22_sbs17b_covariates_dev.json"
DEV_BENCH_JSON = RES_DIR / "corduroy_endpoints_dev_benchmark.json"


def _build_lut_with_sbs17b_meta():
    """Exact mirror of data_loaders._build_signature_lookups() plus per-(sample, mut, tri) P(SBS17b)."""
    aliquot_to_sp: dict[str, str] = {}
    sp_to_proj: dict[str, str] = {}
    pcawg_all_ids: set[str] = set()
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aliquot_to_sp[row["aliquot_id"]] = row["icgc_specimen_id"]
            sp_to_proj[row["icgc_specimen_id"]] = row.get("dcc_project_code", "?")
            for v in row.values():
                if v:
                    pcawg_all_ids.add(v.strip())

    pcawg_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    pcawg_p17b: dict[tuple[str, str, str], float] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        sigs = header[4:]
        s_idx = {s: i for i, s in enumerate(sigs)}
        i7a, i7b = s_idx["SBS7a"], s_idx["SBS7b"]
        i17b = s_idx["SBS17b"]
        mmrd_idx = [s_idx[s] for s in MMRD_SIGS if s in s_idx]
        for row in r:
            sp = row[0]
            pcawg_all_ids.add(sp)
            vals = np.array([float(x) for x in row[4:]], dtype=np.float64)
            best_i = int(np.argmax(vals))
            best_s = sigs[best_i]
            best_p = float(vals[best_i])
            hits = []
            if best_p >= 0.70:
                if best_s == "SBS4":
                    if sp_to_proj.get(sp, "").startswith("LI") or sp_to_proj.get(sp, "") == "LIRI-JP":
                        hits.append("SBS4_LiverICGC")
                elif best_s in SINGLE_SIGS:
                    hits.append(best_s)
            if float(vals[i7a] + vals[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                hits.append("SBS7a+7b")
            if float(vals[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                hits.append("MMRd_pool")
            if hits:
                k = (sp, row[2], row[3])
                pcawg_lut[k] = tuple(hits)
                if "SBS17b" in hits:
                    pcawg_p17b[k] = float(vals[i17b])

    with open(DATA_DIR / "shared" / "nonpcawg" / "sigProfiler_SBS_signatures_2019_05_22.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        h_sig = next(r)
        mat_sigs = h_sig[2:]
        W_dict = {(row[0], row[1]): np.array([float(x) for x in row[2:]], dtype=np.float64) for row in r}

    nonp_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    nonp_p17b: dict[tuple[str, str, str], float] = {}
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        r = csv.DictReader(fh)
        common_sigs = [s for s in mat_sigs if s in (r.fieldnames or [])]
        mat_idx = [mat_sigs.index(s) for s in common_sigs]
        W_sub = {k: v[mat_idx] for k, v in W_dict.items()}
        cs_idx = {s: i for i, s in enumerate(common_sigs)}
        i7a, i7b = cs_idx["SBS7a"], cs_idx["SBS7b"]
        i17b = cs_idx["SBS17b"]
        mmrd_idx = [cs_idx[s] for s in MMRD_SIGS if s in cs_idx]
        for row in r:
            samp = row["Sample Names"]
            if samp in pcawg_all_ids:
                continue
            ct = row.get("Cancer Types", "")
            e = np.array([float(row[s]) for s in common_sigs], dtype=np.float64)
            if e.sum() <= 0:
                continue
            for ctx_key, w_vec in W_sub.items():
                num = e * w_vec
                tot = float(num.sum())
                if tot <= 0.0:
                    continue
                probs = num / tot
                best_i = int(np.argmax(probs))
                best_s = common_sigs[best_i]
                best_p = float(probs[best_i])
                hits = []
                if best_p >= 0.70:
                    if best_s == "SBS4":
                        if "Lung" in ct:
                            hits.append("SBS4_LungNonPCAWG")
                    elif best_s in SINGLE_SIGS:
                        hits.append(best_s)
                if float(probs[i7a] + probs[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                    hits.append("SBS7a+7b")
                if float(probs[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                    hits.append("MMRd_pool")
                if hits:
                    k = (samp, ctx_key[0], ctx_key[1])
                    nonp_lut[k] = tuple(hits)
                    if "SBS17b" in hits:
                        nonp_p17b[k] = float(probs[i17b])

    return pcawg_lut, nonp_lut, pcawg_p17b, nonp_p17b, aliquot_to_sp


def reconstruct_sbs17b_donor_map_and_mut_meta(
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    cached_p: dict[str, np.ndarray],
    cached_g: dict[str, np.ndarray],
) -> tuple[dict[int, str], dict[int, float], dict[int, np.ndarray], dict[int, np.ndarray]]:
    """Replay data_loaders.load_track1_somatic() DEV traversal, assert exact array parity, return per-donor mut meta."""
    chroms = tuple(sorted(DEV_CHROMS["human"]))
    target = set(chroms)
    hg19_seqs = load_hg19_split("DEV")
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="DEV")
    c_list = fast_lo.chrom_list
    assert tuple(c_list) == chroms, f"Chrom list mismatch: {c_list} vs {chroms}"

    pcawg_lut, nonp_lut, pcawg_p17b, nonp_p17b, aliquot_to_sp = _build_lut_with_sbs17b_meta()
    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    raw_s17b_pos: dict[str, list[int]] = {c: [] for c in c_list}
    raw_s17b_did: dict[str, list[int]] = {c: [] for c in c_list}
    raw_s17b_rbs: dict[str, list[int]] = {c: [] for c in c_list}
    raw_s17b_p17: dict[str, list[float]] = {c: [] for c in c_list}
    raw_s17b_ctt: dict[str, list[int]] = {c: [] for c in c_list}

    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = hdr.index("Reference_Allele"), hdr.index("Tumor_Seq_Allele2"), hdr.index("Tumor_Sample_Barcode"), hdr.index("ref_context")
        for line in fh:
            p = line.split("\t")
            c = p[ic] if p[ic].startswith("chr") else ("chr" + p[ic])
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=False):  # VERY FIRST GUARD
                continue
            if c not in target or p[ivt] != "SNP":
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
                raw_s17b_pos[c].append(pos0)
                raw_s17b_did[c].append(did)
                raw_s17b_rbs[c].append(ord(p[ir].upper()))
                raw_s17b_p17[c].append(pcawg_p17b[(sp, key[0], key[1])])
                # Encode T[T>G]N subtype: 0=CTT, 1=TTT, 2=ATT, 3=GTT, 4=other
                sub_code = {"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4
                raw_s17b_ctt[c].append(sub_code)

    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=False):  # VERY FIRST GUARD
                continue
            if c not in target or p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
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
                raw_s17b_pos[c].append(pos0)
                raw_s17b_did[c].append(did)
                raw_s17b_rbs[c].append(ord(p[8].upper()))
                raw_s17b_p17[c].append(nonp_p17b[(p[1], key[0], key[1])])
                sub_code = {"CTT": 0, "TTT": 1, "ATT": 2, "GTT": 3}.get(key[1], 4) if key[0] == "T>G" else 4
                raw_s17b_ctt[c].append(sub_code)

    del hg19_seqs
    gc.collect()

    by_c = {tc: ([], [], [], []) for tc in c_list}
    for c in c_list:
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        if not raw_s17b_pos[c]:
            continue
        pos19 = np.asarray(raw_s17b_pos[c], dtype=np.int64)
        dids = np.asarray(raw_s17b_did[c], dtype=np.int32)
        rbs = np.asarray(raw_s17b_rbs[c], dtype=np.uint8)
        p17 = np.asarray(raw_s17b_p17[c], dtype=np.float64)
        subc = np.asarray(raw_s17b_ctt[c], dtype=np.int8)
        ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
        if not np.any(ok):
            continue
        q_ci, q_pos, dids, rbs, p17, subc = q_ci[ok], q_pos[ok], dids[ok], rbs[ok], p17[ok], subc[ok]
        for ti, tc in enumerate(c_list):
            m_t = q_ci == ti
            if not np.any(m_t):
                continue
            tp, td, tr, tp17, ts = q_pos[m_t], dids[m_t], rbs[m_t], p17[m_t], subc[m_t]
            s38 = hg38_seqs[tc]
            w38 = win_ok[tc]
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
            raise RuntimeError(
                f"Donor reconstruction parity check FAILED on {tc}: "
                f"len rec=({rec_p.size},{rec_d.size}) vs cached=({cached_p[tc].size},{cached_g[tc].size})"
            )
        for dv_id, pv, sv in zip(rec_d.tolist(), rec_p17.tolist(), rec_s.tolist()):
            donor_n[dv_id] += 1
            donor_p17_sum[dv_id] += pv
            donor_sub_counts[dv_id][sv] += 1

    id_to_label = {idx_v: lbl for lbl, idx_v in donor_id_map.items()}
    mean_p17_by_did = {dv: donor_p17_sum[dv] / donor_n[dv] for dv in donor_n}
    return id_to_label, mean_p17_by_did, donor_sub_counts, donor_n


def _load_donor_metadata() -> dict[str, dict]:
    """Load sample-level metadata for both PCAWG ('P:<sp>') and nonPCAWG ('N:<samp>')."""
    meta: dict[str, dict] = {}
    pcawg_sheet: dict[str, dict] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp = row["icgc_specimen_id"].strip()
            pcawg_sheet[sp] = {
                "dcc_project_code": row.get("dcc_project_code", "NA"),
                "specimen_type": row.get("dcc_specimen_type", "NA"),
                "wgs_exclusion": row.get("donor_wgs_exclusion_white_gray", "NA"),
                "icgc_donor_id": row.get("icgc_donor_id", "NA"),
            }

    def _extract_row(row: dict, cohort: str) -> tuple[str, dict]:
        sid = row["Sample Names"].strip()
        key = ("P:" if cohort == "PCAWG" else "N:") + sid
        sig_cols = [c for c in row if c.startswith("SBS")]
        tot = sum(float(row[c]) for c in sig_cols)
        s17b = float(row.get("SBS17b", 0.0))
        s17a = float(row.get("SBS17a", 0.0))
        s18 = float(row.get("SBS18", 0.0))
        s5_40 = float(row.get("SBS5", 0.0)) + float(row.get("SBS40", 0.0))
        s28 = float(row.get("SBS28", 0.0))
        mmrd = sum(float(row.get(s, 0.0)) for s in MMRD_SIGS)
        pole = float(row.get("SBS10a", 0.0)) + float(row.get("SBS10b", 0.0))
        raw_ct = row.get("Cancer Types", "NA").strip()
        canon_ct = raw_ct.replace("-AdenoCa", "-AdenoCA")
        d = {
            "cohort": cohort,
            "is_pcawg": 1.0 if cohort == "PCAWG" else 0.0,
            "cancer_type": canon_ct,
            "cancer_type_raw": raw_ct,
            "accuracy": float(row.get("Accuracy", "nan")),
            "total_snvs": float(tot),
            "sbs17b_total": float(s17b),
            "sbs17a_total": float(s17a),
            "sbs17b_frac": float(s17b / tot) if tot > 0 else 0.0,
            "sbs17a_ratio": float(s17a / (s17a + s17b)) if (s17a + s17b) > 0 else 0.0,
            "sbs18_frac": float(s18 / tot) if tot > 0 else 0.0,
            "sbs5_40_frac": float(s5_40 / tot) if tot > 0 else 0.0,
            "sbs28_pos": 1.0 if s28 > 0 else 0.0,
            "mmrd_pos": 1.0 if mmrd > 0 else 0.0,
            "pole_pos": 1.0 if pole > 0 else 0.0,
        }
        if cohort == "PCAWG":
            ps = pcawg_sheet.get(sid, {})
            d["dcc_project_code"] = ps.get("dcc_project_code", "NA")
            st = ps.get("specimen_type", "NA")
            d["specimen_type"] = st
            d["is_metastatic"] = 1.0 if "Metastatic" in st else (0.0 if "Primary" in st else np.nan)
            d["wgs_exclusion"] = ps.get("wgs_exclusion", "NA")
            d["is_graylist"] = 1.0 if "Gray" in d["wgs_exclusion"] else 0.0
        else:
            d["dcc_project_code"] = "nonPCAWG"
            d["specimen_type"] = "NA"
            d["is_metastatic"] = np.nan
            d["wgs_exclusion"] = "NA"
            d["is_graylist"] = np.nan
        return key, d

    with open(DATA_DIR / "shared" / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv", "r", newline="") as fh:
        for row in csv.DictReader(fh):
            k, d = _extract_row(row, "PCAWG")
            meta[k] = d
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        for row in csv.DictReader(fh):
            k, d = _extract_row(row, "nonPCAWG")
            if k not in meta:
                meta[k] = d
    return meta


def _load_exon_and_tx_masks(chroms: tuple[str, ...], seq_lens: dict[str, int]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    target = set(chroms)
    tx_m = {c: np.zeros(seq_lens[c], dtype=bool) for c in chroms}
    ex_m = {c: np.zeros(seq_lens[c], dtype=bool) for c in chroms}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if is_vault_final("human", c) or c not in target:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0 = max(0, int(p[3]) - 1)
            e0 = min(seq_lens[c], int(p[4]))
            if e0 <= s0:
                continue
            if feat == "transcript":
                tx_m[c][s0:e0] = True
            else:
                ex_m[c][s0:e0] = True
    return tx_m, ex_m


def _re_meta_fit(y: np.ndarray, vi: np.ndarray, X: np.ndarray, tau2_null: float) -> dict:
    """DerSimonian-Laird mixed-effects meta-regression with exact FE->RE two-step tau^2_DL."""
    k, p = X.shape
    v = np.maximum(vi, 1e-18)
    w_fe = 1.0 / v
    Xw_fe = X * w_fe[:, None]
    XtWX_fe = X.T @ Xw_fe
    beta_fe = np.linalg.solve(XtWX_fe, Xw_fe.T @ y)
    r_fe = y - X @ beta_fe
    q_fe = float(np.sum(w_fe * (r_fe ** 2)))
    df_resid = max(1, k - p)
    # DL generalization C = tr(W_fe - W_fe X (XtWX_fe)^{-1} Xt W_fe)
    XtWX_inv = np.linalg.inv(XtWX_fe)
    h_mat = (Xw_fe @ XtWX_inv) * Xw_fe  # row sums give diag(W X (XtWX)^{-1} Xt W)
    c_den = max(float(np.sum(w_fe) - np.sum(h_mat)), 1e-18)
    tau2_res = max(0.0, (q_fe - df_resid) / c_den)

    w_re = 1.0 / (v + tau2_res)
    Xw_re = X * w_re[:, None]
    XtWX_re = X.T @ Xw_re
    cov_re = np.linalg.inv(XtWX_re)
    beta_re = cov_re @ (Xw_re.T @ y)
    se_re = np.sqrt(np.maximum(np.diag(cov_re), 1e-18))
    r_re = y - X @ beta_re
    q_re = float(np.sum(w_re * (r_re ** 2)))

    # Slope Wald chi2 excluding intercept (col 0)
    if p > 1:
        b_s = beta_re[1:]
        c_s = cov_re[1:, 1:]
        qm = float(b_s.T @ np.linalg.solve(c_s, b_s))
        p_wald = float(chi2.sf(qm, p - 1))
        # Knapp-Hartung style F
        f_stat = qm / (p - 1)
        p_f = float(f_dist.sf(f_stat, p - 1, df_resid))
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
        "q_fe_resid": float(q_fe),
        "q_re_resid": float(q_re),
        "qm_wald_chi2": float(qm),
        "p_wald": float(p_wald),
        "p_f": float(p_f),
        "beta": beta_re.tolist(),
        "se": se_re.tolist(),
    }


def _rank_drop_collinear(X_cols: list[np.ndarray], names: list[str]) -> tuple[np.ndarray, list[str]]:
    """Build intercept + linearly independent standardized feature columns."""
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


def main() -> None:
    lock_info = enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))
    t0 = time.time()
    chroms = tuple(sorted(DEV_CHROMS["human"]))
    print(f"[run_pass22_sbs17b_covariates_dev] split=DEV ({len(chroms)} chroms)", flush=True)

    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    seq_lens = {c: len(hg38_seqs[c]) for c in chroms}
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    s17_p, s17_g = t1_all["SBS17b"]
    del t1_all

    print("  Reconstructing exact donor_id_map and verifying 100% parity...", flush=True)
    id_to_label, mean_p17_by_did, donor_sub_counts, donor_n_dev = reconstruct_sbs17b_donor_map_and_mut_meta(
        hg38_seqs, win147_ok, s17_p, s17_g
    )
    del win147_ok
    gc.collect()
    print(f"  Parity PASSED: {len(donor_n_dev)} SBS17b DEV donors mapped.", flush=True)

    # 10-kb block GC + genomic annotations
    gc_by_blk: dict[str, np.ndarray] = {}
    for c in chroms:
        sb = hg38_seqs[c].encode("ascii")
        nb = len(sb) // 10_000 + 1
        arr = np.full(nb, 0.41, dtype=np.float64)
        for bi in range(len(sb) // 10_000):
            sl = sb[bi * 10_000 : (bi + 1) * 10_000]
            arr[bi] = float(sl.count(b"G") + sl.count(b"C")) / 10_000.0
        gc_by_blk[c] = arr
        del sb

    tss_bins, _exon_bins, _gb_masks = _load_gencode_features_and_genebody(chroms, win501)
    del _gb_masks, _exon_bins
    tx_masks, ex_masks = _load_exon_and_tx_masks(chroms, seq_lens)
    ctcf_peaks = _load_encode_summits_split(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz", chroms)
    ctcf_bins = {c: {int(p) // 10_000 for p in ctcf_peaks[c]} for c in chroms}
    gse29_dyads = _load_staged_tsv_split(
        STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz",
        "DEV", chroms, Path(__file__),
    )

    # Cohort-wide 1-kb SBS17b hotspot counts (d >= 4 on DEV)
    hotspot_bins: dict[str, set[int]] = {}
    for c in chroms:
        kb = s17_p[c] // 1000
        u_kb, cnt_kb = np.unique(kb, return_counts=True)
        hotspot_bins[c] = set(u_kb[cnt_kb >= 4].tolist())

    # Precompute genomic covariate booleans per DEV SBS17b mutation
    mut_blk_gc: dict[str, np.ndarray] = {}
    mut_in_tx: dict[str, np.ndarray] = {}
    mut_in_ex: dict[str, np.ndarray] = {}
    mut_in_tss: dict[str, np.ndarray] = {}
    mut_in_ctcf: dict[str, np.ndarray] = {}
    mut_on_dyad: dict[str, np.ndarray] = {}
    mut_in_hot: dict[str, np.ndarray] = {}
    for c in chroms:
        pa = s17_p[c]
        blks = pa // 10_000
        mut_blk_gc[c] = gc_by_blk[c][blks]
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

    del tx_masks, ex_masks, tss_bins, ctcf_bins, gse29_dyads, hotspot_bins
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    print("  Computing global & per-donor DEV rotational phase projections...", flush=True)
    ep3_dec = idx.decompose(
        s17_p, groups_by_c=s17_g,
        mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, donor_n_perm=999,
        include_macro_blocks=False, seed=42,
    )
    ref_phi = float(ep3_dec["rot_cancellation"]["coh_phi_deg"])
    ds_global = ep3_dec["donor_summary"]

    sample_meta = _load_donor_metadata()
    donor_ids = sorted({int(d) for c in chroms for d in np.unique(s17_g[c]).tolist() if d >= 0})

    valid_rows: list[dict] = []
    for dv_id in donor_ids:
        dp = {c: s17_p[c][s17_g[c] == dv_id] for c in chroms}
        dd = idx.decompose(
            dp, mask_radius=6, thin_bp=200, k_twins=8,
            n_perm=49, n_perm_spatial=49, include_macro_blocks=True, seed=42,
        )
        mu_i, se_i, n_m = _proj_and_se_on_ref_angle(dd, ref_phi)
        if mu_i is None or se_i is None:
            continue

        # Aggregate genomic covariates on this donor's DEV SBS17b sites
        n_raw = 0
        s_gc = 0.0
        n_tx = n_ex = n_tss = n_ctcf = n_dyad = n_hot = 0
        for c in chroms:
            m = s17_g[c] == dv_id
            if not np.any(m):
                continue
            k_c = int(np.sum(m))
            n_raw += k_c
            s_gc += float(np.sum(mut_blk_gc[c][m]))
            n_tx += int(np.sum(mut_in_tx[c][m]))
            n_ex += int(np.sum(mut_in_ex[c][m]))
            n_tss += int(np.sum(mut_in_tss[c][m]))
            n_ctcf += int(np.sum(mut_in_ctcf[c][m]))
            n_dyad += int(np.sum(mut_on_dyad[c][m]))
            n_hot += int(np.sum(mut_in_hot[c][m]))

        lbl = id_to_label[dv_id]
        sm = sample_meta.get(lbl)
        if sm is None:
            raise KeyError(f"Missing sample metadata for donor {dv_id}={lbl!r}")
        sc = donor_sub_counts[dv_id]
        sc_tot = max(1, int(sc.sum()))
        row = {
            "did": int(dv_id),
            "donor_label": lbl,
            "c_rot_proj": float(mu_i),
            "se": float(se_i),
            "vi": float(se_i ** 2),
            "n_matched": int(n_m),
            "n_macro_blocks": int(len(dd["macro_blocks"])),
            "n_dev_thinned": int(n_raw),
            "matched_frac": float(n_m / max(1, n_raw)),
            "log10_n_matched_dev": float(np.log10(max(1, n_m))),
            "log10_sbs17b_total": float(np.log10(max(1.0, sm["sbs17b_total"]))),
            "mean_posterior": float(mean_p17_by_did[dv_id]),
            "mean_block_gc": float(s_gc / max(1, n_raw)),
            "frac_genebody": float(n_tx / max(1, n_raw)),
            "frac_exonic": float(n_ex / max(1, n_raw)),
            "frac_near_tss": float(n_tss / max(1, n_raw)),
            "frac_ctcf": float(n_ctcf / max(1, n_raw)),
            "frac_on_chem_dyad": float(n_dyad / max(1, n_raw)),
            "frac_hotspot_1kb": float(n_hot / max(1, n_raw)),
            "trinuc_CTT_frac": float(sc[0] / sc_tot),
            "trinuc_TTT_frac": float(sc[1] / sc_tot),
            "trinuc_ATT_frac": float(sc[2] / sc_tot),
            "trinuc_GTT_frac": float(sc[3] / sc_tot),
            "is_upper_gi": 1.0 if sm["cancer_type"] in ("Eso-AdenoCA", "Stomach-AdenoCA") else 0.0,
            **sm,
        }
        valid_rows.append(row)

    y = np.array([r["c_rot_proj"] for r in valid_rows], dtype=np.float64)
    se_arr = np.array([r["se"] for r in valid_rows], dtype=np.float64)
    vi_arr = se_arr ** 2
    tau2_null, i2_null, p_dl_null = _dersimonian_laird(y, se_arr)
    w_re_null = 1.0 / (vi_arr + tau2_null)
    mu_re_null = float(np.sum(w_re_null * y) / np.sum(w_re_null))
    print(
        f"  DL benchmark check: k={len(valid_rows)}, tau2_DL={tau2_null:.5f}, I2={i2_null:.2f}%, mu_re={mu_re_null:+.5f}",
        flush=True,
    )

    # Cross-check against frozen DEV benchmark
    bench_tau2 = None
    if DEV_BENCH_JSON.exists():
        b_ep3 = json.loads(DEV_BENCH_JSON.read_text(encoding="utf-8"))["endpoint_3_sbs17b_donor_het"]["global_tau2_dl"]
        bench_tau2 = float(b_ep3["tau2_dl"])
        if abs(tau2_null - bench_tau2) > 1e-6:
            raise RuntimeError(f"tau2_DL mismatch vs DEV benchmark: {tau2_null} vs {bench_tau2}")

    rng = np.random.default_rng(20262201)
    n_perm = 1000

    # Univariate meta-regression + Spearman + 1,000-rep permutation test
    uni_feats = [
        ("is_pcawg", "technical", "PCAWG (1) vs nonPCAWG (0)"),
        ("sbs17b_frac", "technical", "SBS17b fraction of sample SNVs"),
        ("mean_posterior", "technical", "Mean P(SBS17b | sample, ctx)"),
        ("accuracy", "technical", "SigProfiler reconstruction accuracy"),
        ("log10_sbs17b_total", "technical", "log10 genome-wide SBS17b count"),
        ("log10_n_matched_dev", "technical", "log10 DEV matched pairs"),
        ("matched_frac", "technical", "1:8 twin matched fraction on DEV"),
        ("mean_block_gc", "compositional", "Mean 10-kb block GC at DEV SBS17b sites"),
        ("frac_genebody", "compositional", "Fraction in protein-coding gene bodies"),
        ("frac_exonic", "compositional", "Fraction in exons"),
        ("frac_near_tss", "compositional", "Fraction near TSS bins"),
        ("frac_ctcf", "compositional", "Fraction near CTCF bins"),
        ("frac_on_chem_dyad", "compositional", "Fraction within +/-73 bp of HeLa GSE296340 dyads"),
        ("frac_hotspot_1kb", "compositional", "Fraction in cohort DEV 1-kb hotspots (>=4 muts)"),
        ("trinuc_CTT_frac", "compositional", "C[T>G]T fraction among DEV SBS17b"),
        ("trinuc_TTT_frac", "compositional", "T[T>G]T fraction among DEV SBS17b"),
        ("is_upper_gi", "biological", "Upper-GI adenocarcinoma (Eso-AdenoCA + Stomach-AdenoCA)"),
        ("sbs17a_ratio", "biological", "SBS17a / (SBS17a + SBS17b)"),
        ("sbs18_frac", "biological", "SBS18 (ROS/8-oxoG) fraction of SNVs"),
        ("sbs5_40_frac", "biological", "SBS5+SBS40 clock-like fraction of SNVs"),
        ("sbs28_pos", "biological", "SBS28 co-occurrence (>0)"),
        ("mmrd_pos", "biological", "MMRd signature co-occurrence (>0)"),
        ("pole_pos", "biological", "POLE signature co-occurrence (>0)"),
    ]

    univariate = []
    for fname, grp, desc in uni_feats:
        x = np.array([r[fname] for r in valid_rows], dtype=np.float64)
        mask = np.isfinite(x)
        yk, vk, xk = y[mask], vi_arr[mask], x[mask]
        t2_sub, _, _ = _dersimonian_laird(yk, se_arr[mask])
        sdx = float(np.std(xk))
        if sdx <= 1e-12 or yk.size < 10:
            continue
        xz = (xk - float(np.mean(xk))) / sdx
        X1 = np.column_stack([np.ones(xk.size), xz])
        fit1 = _re_meta_fit(yk, vk, X1, t2_sub)
        rho_s, p_sp = spearmanr(xk, yk)
        # Permutation test on outcome residuals (y_k - mu_null or y_k weighted invariance via y_k permutation? Wait: heteroscedastic vi -> fit against permuted xk!)
        qm_obs = fit1["qm_wald_chi2"]
        cnt_ge = 0
        for _ in range(n_perm):
            xp = rng.permutation(xz)
            f_p = _re_meta_fit(yk, vk, np.column_stack([np.ones(xk.size), xp]), t2_sub)
            if f_p["qm_wald_chi2"] >= qm_obs - 1e-12:
                cnt_ge += 1
        p_perm = float((cnt_ge + 1) / (n_perm + 1))
        univariate.append({
            "feature": fname,
            "group": grp,
            "description": desc,
            "n_donors": int(yk.size),
            "slope_per_1sd": float(fit1["beta"][1]),
            "se": float(fit1["se"][1]),
            "tau2_resid": float(fit1["tau2_resid"]),
            "r2_het": float(fit1["r2_het"]),
            "qm_wald_chi2": float(qm_obs),
            "p_wald": float(fit1["p_wald"]),
            "p_perm_1000": p_perm,
            "spearman_rho": float(rho_s),
            "spearman_p": float(p_sp),
        })

    # Nested Models: A1 (Pure Tech/Purity) -> A2 (+ Compartment/Subtypes) -> B (+ Harmonized Tumor Biology)
    def _incremental_block_test(
        X_base: np.ndarray,
        X_full: np.ndarray,
        fit_base: dict,
        fit_full: dict,
    ) -> tuple[float, int, float, float]:
        idx_add = np.arange(X_base.shape[1], X_full.shape[1])
        if idx_add.size == 0:
            return 0.0, 0, 1.0, 1.0
        w_f = 1.0 / (vi_arr + fit_full["tau2_resid"])
        cov_f = np.linalg.inv(X_full.T @ (X_full * w_f[:, None]))
        b_add = np.array(fit_full["beta"], dtype=np.float64)[idx_add]
        qm_add = float(b_add.T @ np.linalg.solve(cov_f[np.ix_(idx_add, idx_add)], b_add))
        p_add_w = float(chi2.sf(qm_add, idx_add.size))
        X_add_raw = X_full[:, idx_add]
        w_b = 1.0 / (vi_arr + fit_base["tau2_resid"])
        Xbw = X_base * w_b[:, None]
        H_proj = np.linalg.solve(X_base.T @ Xbw, Xbw.T @ X_add_raw)
        X_add_res = X_add_raw - X_base @ H_proj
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
        return qm_add, int(idx_add.size), p_add_w, float((cnt_ge + 1) / (n_perm + 1))

    tech_pure_names = ["is_pcawg", "sbs17b_frac", "mean_posterior", "accuracy", "log10_n_matched_dev"]
    comp_names = [
        "mean_block_gc", "frac_genebody", "frac_exonic", "frac_near_tss",
        "frac_on_chem_dyad", "frac_hotspot_1kb", "trinuc_CTT_frac",
    ]
    tech_names = tech_pure_names + comp_names

    X_A1, names_A1 = _rank_drop_collinear(
        [np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_pure_names],
        tech_pure_names,
    )
    fit_A1 = _re_meta_fit(y, vi_arr, X_A1, tau2_null)
    qm_A1_ge = 0
    for _ in range(n_perm):
        Xp1 = X_A1.copy()
        Xp1[:, 1:] = Xp1[rng.permutation(y.size), 1:]
        if _re_meta_fit(y, vi_arr, Xp1, tau2_null)["qm_wald_chi2"] >= fit_A1["qm_wald_chi2"] - 1e-12:
            qm_A1_ge += 1
    p_perm_A1 = float((qm_A1_ge + 1) / (n_perm + 1))

    X_A, names_A = _rank_drop_collinear(
        [np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_names],
        tech_names,
    )
    fit_A = _re_meta_fit(y, vi_arr, X_A, tau2_null)
    qm_A_perm_ge = 0
    for _ in range(n_perm):
        Xp = X_A.copy()
        Xp[:, 1:] = Xp[rng.permutation(y.size), 1:]
        if _re_meta_fit(y, vi_arr, Xp, tau2_null)["qm_wald_chi2"] >= fit_A["qm_wald_chi2"] - 1e-12:
            qm_A_perm_ge += 1
    p_perm_A = float((qm_A_perm_ge + 1) / (n_perm + 1))
    qm_comp_above_A1, df_comp_add, p_comp_wald, p_comp_perm = _incremental_block_test(X_A1, X_A, fit_A1, fit_A)

    # Build harmonized tissue indicators (>=5 donors per cancer_type)
    ct_counts: dict[str, int] = defaultdict(int)
    for r in valid_rows:
        ct_counts[r["cancer_type"]] += 1
    major_cts = sorted([ct for ct, cnt in ct_counts.items() if cnt >= 5 and ct != "Eso-AdenoCA"])
    bio_cols: list[np.ndarray] = []
    bio_names: list[str] = []
    for ct in major_cts:
        bio_cols.append(np.array([1.0 if r["cancer_type"] == ct else 0.0 for r in valid_rows], dtype=np.float64))
        bio_names.append(f"ct_{ct}")
    bio_cols.append(np.array([1.0 if (r["cancer_type"] != "Eso-AdenoCA" and r["cancer_type"] not in major_cts) else 0.0 for r in valid_rows], dtype=np.float64))
    bio_names.append("ct_Other_rare")
    for bn in ("sbs17a_ratio", "sbs18_frac"):
        bio_cols.append(np.array([r[bn] for r in valid_rows], dtype=np.float64))
        bio_names.append(bn)

    _, names_bio_only = _rank_drop_collinear(bio_cols, bio_names)
    bio_only_raw = [bio_cols[bio_names.index(nm)] for nm in names_bio_only[1:]]
    X_B_ord, names_B_ord = _rank_drop_collinear(
        [np.array([r[nm] for r in valid_rows], dtype=np.float64) for nm in tech_names] + bio_only_raw,
        tech_names + names_bio_only[1:],
    )
    fit_B = _re_meta_fit(y, vi_arr, X_B_ord, tau2_null)
    qm_add, df_bio_add, p_add_wald, p_add_perm = _incremental_block_test(X_A, X_B_ord, fit_A, fit_B)

    # PCAWG-only sub-analysis (metastatic vs primary + graylist)
    pc_rows = [r for r in valid_rows if r["cohort"] == "PCAWG" and np.isfinite(r["is_metastatic"])]
    n_met = int(sum(1 for r in pc_rows if r["is_metastatic"] > 0.5))
    n_pri = int(sum(1 for r in pc_rows if r["is_metastatic"] < 0.5))
    if len(pc_rows) >= 5 and n_met >= 2 and n_pri >= 2:
        y_pc = np.array([r["c_rot_proj"] for r in pc_rows], dtype=np.float64)
        v_pc = np.array([r["vi"] for r in pc_rows], dtype=np.float64)
        t2_pc, _, _ = _dersimonian_laird(y_pc, np.sqrt(v_pc))
        X_pc_met = np.column_stack([np.ones(len(pc_rows)), np.array([r["is_metastatic"] for r in pc_rows])])
        fit_pc_met = _re_meta_fit(y_pc, v_pc, X_pc_met, t2_pc)
        pc_met_summary = {
            "n_donors": len(pc_rows),
            "n_metastatic": n_met,
            "n_primary": n_pri,
            "tau2_null_pcawg_prim_met": float(t2_pc),
            "slope_metastatic_minus_primary": float(fit_pc_met["beta"][1]),
            "se": float(fit_pc_met["se"][1]),
            "p_wald": float(fit_pc_met["p_wald"]),
            "r2_het": float(fit_pc_met["r2_het"]),
        }
    else:
        pc_met_summary = {
            "n_donors": len(pc_rows),
            "n_metastatic": n_met,
            "n_primary": n_pri,
            "status": "SKIPPED_INSUFFICIENT_METASTATIC",
        }

    # Per-tissue breakdown table (all tissues with >=3 donors, plus remaining pooled as Other)
    by_ct: dict[str, list[dict]] = defaultdict(list)
    for r in valid_rows:
        by_ct[r["cancer_type"]].append(r)
    tissue_table = []
    for ct, rows_ct in sorted(by_ct.items(), key=lambda kv: -len(kv[1])):
        yi = np.array([r["c_rot_proj"] for r in rows_ct], dtype=np.float64)
        sei = np.array([r["se"] for r in rows_ct], dtype=np.float64)
        if len(rows_ct) >= 2:
            t2_ct, i2_ct, pq_ct = _dersimonian_laird(yi, sei)
        else:
            t2_ct, i2_ct, pq_ct = 0.0, 0.0, 1.0
        w_ct = 1.0 / (sei ** 2 + t2_ct)
        w_tot = float(np.sum(w_ct))
        mu_ct = float(np.sum(w_ct * yi) / w_tot)
        se_ct = float(np.sqrt(1.0 / w_tot))
        tissue_table.append({
            "cancer_type": ct,
            "n_donors": int(len(rows_ct)),
            "n_pcawg": int(sum(1 for r in rows_ct if r["cohort"] == "PCAWG")),
            "n_nonpcawg": int(sum(1 for r in rows_ct if r["cohort"] == "nonPCAWG")),
            "re_mean_c_rot": mu_ct,
            "re_se": se_ct,
            "within_tissue_tau2_dl": float(t2_ct),
            "within_tissue_i2_pct": float(i2_ct),
            "within_tissue_p_q": float(pq_ct),
            "mean_sbs17b_frac": float(np.mean([r["sbs17b_frac"] for r in rows_ct])),
            "mean_sbs17a_ratio": float(np.mean([r["sbs17a_ratio"] for r in rows_ct])),
            "mean_block_gc": float(np.mean([r["mean_block_gc"] for r in rows_ct])),
            "mean_frac_hotspot_1kb": float(np.mean([r["frac_hotspot_1kb"] for r in rows_ct])),
            "mean_frac_on_chem_dyad": float(np.mean([r["frac_on_chem_dyad"] for r in rows_ct])),
            "median_n_matched": int(np.median([r["n_matched"] for r in rows_ct])),
        })

    out = {
        "meta": {
            "split": "DEV",
            "chroms": list(chroms),
            "provenance": {"mode": lock_info.get("mode", "DEV_ONLY")},
            "elapsed_sec": time.time() - t0,
        },
        "global_dev_baseline": {
            "ref_phi_deg": ref_phi,
            "donor_summary": ds_global,
            "k_donors_valid_dl": len(valid_rows),
            "tau2_dl_null": float(tau2_null),
            "tau2_dl_benchmark": bench_tau2,
            "i2_dl_pct": float(i2_null),
            "p_dl_chi2": float(p_dl_null),
            "re_mean_c_rot": float(mu_re_null),
        },
        "univariate_meta_regressions": sorted(univariate, key=lambda d: -d["r2_het"]),
        "nested_models": {
            "model_A1_pure_tech_purity": {
                "features": names_A1,
                **{k: v for k, v in fit_A1.items() if k not in ("beta", "se")},
                "delta_tau2": float(tau2_null - fit_A1["tau2_resid"]),
                "p_perm_1000": p_perm_A1,
                "coefficients": [
                    {"name": nm, "beta": b, "se": s, "z": b / s}
                    for nm, b, s in zip(names_A1, fit_A1["beta"], fit_A1["se"])
                ],
            },
            "model_A2_tech_plus_comp": {
                "features": names_A,
                **{k: v for k, v in fit_A.items() if k not in ("beta", "se")},
                "delta_tau2": float(tau2_null - fit_A["tau2_resid"]),
                "delta_r2_het_above_A1": float(fit_A["r2_het"] - fit_A1["r2_het"]),
                "added_comp_qm_wald": qm_comp_above_A1,
                "added_comp_df": df_comp_add,
                "added_comp_p_wald": p_comp_wald,
                "added_comp_p_perm_1000": p_comp_perm,
                "p_perm_1000": p_perm_A,
                "coefficients": [
                    {"name": nm, "beta": b, "se": s, "z": b / s}
                    for nm, b, s in zip(names_A, fit_A["beta"], fit_A["se"])
                ],
            },
            "model_B_tech_comp_plus_biology": {
                "features": names_B_ord,
                "added_biological_features": names_B_ord[X_A.shape[1]:],
                **{k: v for k, v in fit_B.items() if k not in ("beta", "se")},
                "delta_r2_het_above_A2": float(fit_B["r2_het"] - fit_A["r2_het"]),
                "delta_tau2_above_A2": float(fit_A["tau2_resid"] - fit_B["tau2_resid"]),
                "added_block_qm_wald": qm_add,
                "added_block_df": df_bio_add,
                "added_block_p_wald": p_add_wald,
                "added_block_p_perm_1000": p_add_perm,
                "coefficients": [
                    {"name": nm, "beta": b, "se": s, "z": b / s}
                    for nm, b, s in zip(names_B_ord, fit_B["beta"], fit_B["se"])
                ],
            },
            "pcawg_metastatic_vs_primary": pc_met_summary,
        },
        "tissue_breakdown": tissue_table,
    }
    RES_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n=== MODEL A1 (Pure Tech) vs A2 (+ Comp/Subtypes) vs B (+ Harmonized Biology) ===", flush=True)
    print(f"  Null tau2_DL = {tau2_null:.5f} (I2={i2_null:.2f}%, k={len(valid_rows)})", flush=True)
    print(f"  Model A1 (PureTech, p={fit_A1['df_model']}): tau2_res={fit_A1['tau2_resid']:.5f}, R2_het={fit_A1['r2_het']:.4f}, P_wald={fit_A1['p_wald']:.3e}, P_perm={p_perm_A1:.4f}", flush=True)
    print(f"  Model A2 (+Comp, df+={df_comp_add}): tau2_res={fit_A['tau2_resid']:.5f}, R2_het={fit_A['r2_het']:.4f}, dR2={fit_A['r2_het']-fit_A1['r2_het']:+.4f}, P_add_perm={p_comp_perm:.4f}", flush=True)
    print(f"  Model B (+Biology, df+={df_bio_add}): tau2_res={fit_B['tau2_resid']:.5f}, R2_het={fit_B['r2_het']:.4f}, dR2={fit_B['r2_het']-fit_A['r2_het']:+.4f}, P_add_wald={p_add_wald:.3e}, P_add_perm={p_add_perm:.4f}", flush=True)
    print(f"[COMPLETE] Wrote {OUT_JSON} in {out['meta']['elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
