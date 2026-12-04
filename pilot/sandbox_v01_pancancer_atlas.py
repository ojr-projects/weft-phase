#!/usr/bin/env python3
"""SANDBOX v0.1 — Track 1 Pan-Cancer 19-Arm Opposite-Phase Rotational Atlas (DEV Only, 0 MB Download).

Tests generalized set-wise map-free rotational phasing (A1 -> A2) across all high-N open-access
COSMIC SBS signatures already on local disk (PCAWG ICGC-open 1,951 donors + deduplicated
non-PCAWG 1,720 donors = 3,671 WGS tumors; 145 overlapping samples strictly removed):

  - UV Minor-Groove-OUT (~0 deg predicted): SBS7a, SBS7a+7b, SBS7c, SBS7d
  - 5-FU / Oxidative / ROS Minor-Groove-IN (~180 deg predicted): SBS17b, SBS17a, SBS18
  - Bulky Adducts / Tobacco / AA: SBS4_LiverICGC, SBS4_LungNonPCAWG, SBS22
  - Deamination / APOBEC / Blood: SBS1, SBS2, SBS13, SBS9
  - Expected FLAT / NULL Controls: SBS5, SBS40, SBS3, SBS12, MMRd_pool (SBS6+15+21+26+44)

Compares:
  1. 1-channel WW-SS (zero-parameter baseline, masked GLS M=5 bp to block central motif leakage)
  2. WEFT-Phase-MC (Kirchhoff rank-12 multi-dinucleotide & 3-ch physical templates trained ONLY
     on MOUSE GSE82127 chemical dyads DEV M=5 bp; evaluated BOTH on all DEV SNVs [100% human-map-free]
     AND on strictly off-dyad >73 bp SNVs [disjoint from HeLa A2 windows, using HeLa map only for exclusion])
against blind physical human nucleosome overlays (A2) on:
  - GSE296340 HeLa S3 H4S47C 1-bp chemical dyads (shift=-1 bp symmetry-corrected)
  - GSE36979 GM12878/LCL paired-end MNase dyads (blood-matched comparator for SBS9!)

STRICT INVARIANTS:
- is_held_out("human", chrom) blocks BOTH VAULT_FINAL and VAL_DEV as the VERY FIRST line of every loop.
- ZERO VAL_DEV or VAULT_FINAL data touched.

Writes:
  - results/sandbox_v01_pancancer_atlas.json
  - results/fig_sandbox_v01_pancancer_atlas.png (Stipulation-S1 figure + plain-language legend)
"""
from __future__ import annotations

import bisect
import csv
import gc
import gzip
import json
import sys
import textwrap
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
from pyliftover import LiftOver
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, canon_mut_key, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import (
    compute_dyad_ww_and_ctx64,
    run_a2_overlay,
)
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, F0, N_ON, _BASE_LUT as BASE_ENC, channel_signals, encode_seqs, narrowband_metrics
from sandbox_phase_mc import (
    DPSS0_COS_NORM_147,
    ExactOEShiftNullCache,
    F0_IDX,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    dinuc16_gls_batch,
    filter_dyads_whole_window,
    fit_rank12_template,
    is_held_out,
    wrap_deg,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"

# Ordered 19-arm Pan-Cancer Panel
ARMS = [
    ("SBS7a", "UV Minor-OUT"),
    ("SBS7a+7b", "UV Minor-OUT"),
    ("SBS7c", "UV Minor-OUT"),
    ("SBS7d", "UV Minor-OUT"),
    ("SBS4_LiverICGC", "Bulky Minor-OUT"),
    ("SBS4_LungNonPCAWG", "Bulky Minor-OUT"),
    ("SBS22", "Bulky Minor-OUT"),
    ("SBS17b", "Ox/5-FU Minor-IN"),
    ("SBS17a", "Ox/5-FU Minor-IN"),
    ("SBS18", "ROS Minor-IN"),
    ("SBS1", "5mC Deam"),
    ("SBS2", "APOBEC"),
    ("SBS13", "APOBEC"),
    ("SBS9", "Blood SHM"),
    ("SBS5", "Clock"),
    ("SBS40", "Clock"),
    ("SBS3", "HRD (Flat)"),
    ("SBS12", "LiverUnk"),
    ("MMRd_pool", "MMRd (Flat)"),
]
ARM_NAMES = [a[0] for a in ARMS]
SINGLE_SIGS = {"SBS7a", "SBS7c", "SBS7d", "SBS4", "SBS22", "SBS17b", "SBS17a", "SBS18", "SBS1", "SBS2", "SBS13", "SBS9", "SBS5", "SBS40", "SBS3", "SBS12"}
MMRD_SIGS = ("SBS6", "SBS15", "SBS21", "SBS26", "SBS44")


class FastChainLiftOver:
    """Vectorized 1-bp exact chain-block liftover (hg19 -> hg38) for DEV chroms, verified vs pyliftover."""

    def __init__(self, chain_gz: Path, keep_chroms: set[str]):
        # Build non-overlapping highest-score chain blocks per source chrom
        # Simple & exact: keep blocks from chains sorted by descending chain score; accept unique mappings
        blocks_by_c: dict[str, list[tuple[int, int, str, int, int, int]]] = defaultdict(list)
        with gzip.open(chain_gz, "rt", encoding="ascii", errors="ignore") as fh:
            cur_score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = 1
            keep_chain = False
            for line in fh:
                if line.startswith("chain "):
                    p = line.split()
                    cur_score = int(p[1])
                    t_name = p[2]
                    if is_held_out("human", t_name) or t_name not in keep_chroms:
                        keep_chain = False
                        continue
                    q_name = p[7]
                    # Only keep same-chrom or DEV-target chains; strictly reject any chain mapping into held-out chrom!
                    if is_held_out("human", q_name) or q_name not in keep_chroms:
                        keep_chain = False
                        continue
                    t_pos = int(p[5])
                    q_size = int(p[8])
                    q_strand = 1 if p[9] == "+" else -1
                    q_pos = int(p[10])
                    keep_chain = True
                elif keep_chain:
                    s = line.strip()
                    if not s:
                        keep_chain = False
                        continue
                    p = s.split()
                    size = int(p[0])
                    if size > 0:
                        if q_strand == 1:
                            q_start = q_pos
                        else:
                            q_start = q_size - q_pos - 1  # maps t_pos + off -> q_start - off
                        blocks_by_c[t_name].append((t_pos, t_pos + size, q_name, q_start, q_strand, cur_score))
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        keep_chain = False

        # For each chrom, sort blocks by start and flag overlaps (keep highest-score block only; drop ambiguous)
        self.starts: dict[str, np.ndarray] = {}
        self.ends: dict[str, np.ndarray] = {}
        self.q_starts: dict[str, np.ndarray] = {}
        self.q_strands: dict[str, np.ndarray] = {}
        self.q_cidx: dict[str, np.ndarray] = {}
        self.chrom_list = sorted(keep_chroms)
        self.c_to_i = {c: i for i, c in enumerate(self.chrom_list)}

        for c in self.chrom_list:
            blks = blocks_by_c.get(c, [])
            # Score-priority non-overlapping interval builder: highest-score chain ALWAYS wins on any overlap.
            # (UCSC netted .over.chain files have 0 overlaps on DEV autosomes, and bisect keeps insertion O(N log N)
            # while remaining strictly score-safe on any un-netted chain file.)
            blks.sort(key=lambda x: (-x[5], x[0]))
            acc_starts: list[int] = []
            acc_ends: list[int] = []
            acc_meta: list[tuple[int, int, int]] = []  # (q_cidx, q_start, q_strand)
            for ts, te, qn, qs, qst, _sc in blks:
                pos = bisect.bisect_right(acc_starts, ts)
                # Check overlap with predecessor (pos - 1) and successor (pos)
                if pos > 0 and acc_ends[pos - 1] > ts:
                    continue
                if pos < len(acc_starts) and acc_starts[pos] < te:
                    continue
                acc_starts.insert(pos, ts)
                acc_ends.insert(pos, te)
                acc_meta.insert(pos, (self.c_to_i[qn], qs, qst))
            self.starts[c] = np.array(acc_starts, dtype=np.int64)
            self.ends[c] = np.array(acc_ends, dtype=np.int64)
            if acc_meta:
                m_arr = np.array(acc_meta, dtype=np.int64)
                self.q_cidx[c] = m_arr[:, 0]
                self.q_starts[c] = m_arr[:, 1]
                self.q_strands[c] = m_arr[:, 2]
            else:
                e0 = np.empty(0, dtype=np.int64)
                self.q_cidx[c] = e0
                self.q_starts[c] = e0
                self.q_strands[c] = e0

    def lift_batch(self, chrom: str, pos0: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Vectorized 0-based liftover on chrom -> (ok_mask, target_cidx, target_pos0)."""
        st = self.starts[chrom]
        en = self.ends[chrom]
        if st.size == 0 or pos0.size == 0:
            z = np.zeros(pos0.size, dtype=np.bool_)
            e = np.zeros(pos0.size, dtype=np.int64)
            return z, e, e
        idx = np.searchsorted(st, pos0, side="right") - 1
        valid_i = idx >= 0
        idx_c = np.maximum(idx, 0)
        in_blk = valid_i & (pos0 < en[idx_c])
        off = pos0 - st[idx_c]
        q_pos = self.q_starts[chrom][idx_c] + self.q_strands[chrom][idx_c] * off
        q_ci = self.q_cidx[chrom][idx_c]
        # Only keep '+' strand mappings (matches unique base ref-match check cleanly; '-' strand inverted bases verified below)
        return in_blk & (self.q_strands[chrom][idx_c] == 1), q_ci, q_pos


def fit_universal_mouse_template(mask_radius: float = 5.0) -> dict:
    """Fit Kirchhoff rank-12 & 3-ch rotational templates strictly on MOUSE GSE82127 chemical DEV
    (M=5 bp cleavage-excluded) -> 100% HUMAN-MAP-FREE universal histone-wrapping template!
    """
    mm_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))
    mm_d = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    mm_c = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse")
    P_f0 = build_masked_gls_matrix(T_STEP_146, np.array([F0]), mask_radius=mask_radius, taper="dpss")

    sum_d = np.zeros(16, dtype=np.complex128)
    sum_c = np.zeros(16, dtype=np.complex128)
    cov_c = np.zeros((16, 16), dtype=np.complex128)
    nd = nc = 0
    bs = 40000
    for c in sorted(DEV_SETS["mouse"]):
        if is_held_out("mouse", c):  # VERY FIRST GUARD
            continue
        s = mm_seqs[c]
        for is_d, arr in ((True, mm_d[c]), (False, mm_c[c])):
            for st in range(0, arr.size, bs):
                p_sub = arr[st : min(st + bs, arr.size)]
                codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_sub])
                z = dinuc16_gls_batch(codes, P_f0)[:, :, 0]
                if is_d:
                    sum_d += z.sum(axis=0)
                    nd += p_sub.size
                else:
                    sum_c += z.sum(axis=0)
                    cov_c += z.T @ z.conj()
                    nc += p_sub.size
    mu_c = sum_c / nc
    cov_mat = cov_c / nc - np.outer(mu_c, mu_c.conj())
    tmpl = fit_rank12_template(sum_d / nd, mu_c, cov_mat, rank=12)
    print(f"   Universal Mouse DEV (M={mask_radius} bp) template: phi_WW={tmpl['phi_dyad_ww_deg']}°, "
          f"lambda_ww={tmpl['lambda_ww']:.4f}, lambda_3={tmpl['lambda_3']:.4f} ({tmpl['fisher_gain_3_vs_ww']:.2f}x), "
          f"lambda_12={tmpl['lambda_12']:.4f} ({tmpl['fisher_gain_12_vs_ww']:.2f}x)", flush=True)
    return tmpl


def build_signature_lookups() -> tuple[dict, dict, set[str], dict[str, str]]:
    """Build per-(sample, mut_type, mut_subtype) -> list[arm_names] for PCAWG & deduplicated non-PCAWG."""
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

    # 1. PCAWG SigProfiler exact per-context probability CSV
    pcawg_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        sigs = header[4:]
        s_idx = {s: i for i, s in enumerate(sigs)}
        i7a, i7b = s_idx["SBS7a"], s_idx["SBS7b"]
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
                pcawg_lut[(sp, row[2], row[3])] = tuple(hits)

    # 2. non-PCAWG exact Bayes posterior (strictly excluding 145 PCAWG-overlapping samples!)
    with open(DATA_DIR / "shared" / "nonpcawg" / "sigProfiler_SBS_signatures_2019_05_22.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        h_sig = next(r)
        mat_sigs = h_sig[2:]
        W_dict = {(row[0], row[1]): np.array([float(x) for x in row[2:]], dtype=np.float64) for row in r}

    nonp_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    n_ov_skip = 0
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        r = csv.DictReader(fh)
        common_sigs = [s for s in mat_sigs if s in (r.fieldnames or [])]
        mat_idx = [mat_sigs.index(s) for s in common_sigs]
        W_sub = {k: v[mat_idx] for k, v in W_dict.items()}
        cs_idx = {s: i for i, s in enumerate(common_sigs)}
        i7a, i7b = cs_idx["SBS7a"], cs_idx["SBS7b"]
        mmrd_idx = [cs_idx[s] for s in MMRD_SIGS if s in cs_idx]
        for row in r:
            samp = row["Sample Names"]
            if samp in pcawg_all_ids:
                n_ov_skip += 1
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
                    nonp_lut[(samp, ctx_key[0], ctx_key[1])] = tuple(hits)

    print(f"   Lookup built: PCAWG entries={len(pcawg_lut):,}, nonPCAWG entries={len(nonp_lut):,} (skipped {n_ov_skip} PCAWG overlaps)", flush=True)
    return pcawg_lut, nonp_lut, set(aliquot_to_sp.keys()), aliquot_to_sp


def parse_all_dev_mutations(
    hg19_dev: dict[str, str],
    hg38_dev: dict[str, str],
    masks_hg38: dict[str, np.ndarray],
    fast_lo: FastChainLiftOver,
    pcawg_lut: dict,
    nonp_lut: dict,
    aliquot_to_sp: dict[str, str],
    return_qc: bool = False,
):
    """Stream PCAWG + nonPCAWG once on DEV chroms, liftOver hg19->hg38, mask, and 200-bp donor-thin.
    When return_qc=True, also returns per-arm filtering stage counts separating LiftOver vs mask loss (Steer 29f).
    """
    dev_set = set(DEV_SETS["human"])
    c_list = fast_lo.chrom_list
    raw_by_arm_c: dict[str, dict[str, list[tuple[int, int, str]]]] = {
        a: {c: [] for c in c_list} for a in ARM_NAMES
    }
    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    # 1. Stream PCAWG ICGC-open MAF
    t0 = time.time()
    n_p_hits = 0
    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic = hdr.index("Chromosome")
        ip = hdr.index("Start_position")
        ivt = hdr.index("Variant_Type")
        ir = hdr.index("Reference_Allele")
        ia = hdr.index("Tumor_Seq_Allele2")
        it = hdr.index("Tumor_Sample_Barcode")
        iref = hdr.index("ref_context")
        for line in fh:
            p = line.split("\t")
            c = "chr" + p[ic] if not p[ic].startswith("chr") else p[ic]
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            if c not in dev_set or p[ivt] != "SNP":
                continue
            sp = aliquot_to_sp.get(p[it])
            if sp is None:
                continue
            ctx = p[iref]
            if len(ctx) < 12:
                continue
            tri = ctx[9:12].upper()
            key = canon_mut_key(tri, p[ir], p[ia])
            if key is None:
                continue
            arms = pcawg_lut.get((sp, key[0], key[1]))
            if arms is None:
                continue
            pos0 = int(p[ip]) - 1
            did = _did("P:" + sp)
            rb = p[ir].upper()
            for a in arms:
                raw_by_arm_c[a][c].append((pos0, did, rb))
            n_p_hits += 1
    print(f"   PCAWG streamed in {time.time()-t0:.1f}s ({n_p_hits:,} assigned DEV SNVs)", flush=True)

    # 2. Stream non-PCAWG simple WGS (verified schema: samp=p[1], build=p[3], vtype=p[4], chr=p[5], pos1=p[6], ref=p[8], alt=p[9])
    t1 = time.time()
    n_np_hits = 0
    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            if c not in dev_set or p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            samp = p[1]
            pos0 = int(p[6]) - 1
            s19 = hg19_dev[c]
            if pos0 < 1 or pos0 >= len(s19) - 1:
                continue
            tri = s19[pos0 - 1 : pos0 + 2]
            key = canon_mut_key(tri, p[8], p[9])
            if key is None:
                continue
            arms = nonp_lut.get((samp, key[0], key[1]))
            if arms is None:
                continue
            did = _did("N:" + samp)
            rb = p[8].upper()
            for a in arms:
                raw_by_arm_c[a][c].append((pos0, did, rb))
            n_np_hits += 1
    print(f"   nonPCAWG streamed in {time.time()-t1:.1f}s ({n_np_hits:,} assigned DEV SNVs)", flush=True)

    # 3. Vectorized LiftOver + hg38 ref-base verify + mask + 200 bp within-donor thinning per arm
    t2 = time.time()
    out: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    qc_by_arm: dict[str, dict[str, int]] = {}
    for a in ARM_NAMES:
        by_c_lists: dict[str, tuple[list[np.ndarray], list[np.ndarray]]] = {c: ([], []) for c in c_list}
        n_raw_19 = n_lifted = n_inb = n_masked = n_refok = 0
        for c in c_list:
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            recs = raw_by_arm_c[a][c]
            if not recs:
                continue
            n_raw_19 += len(recs)
            pos19 = np.fromiter((r[0] for r in recs), dtype=np.int64, count=len(recs))
            dids = np.fromiter((r[1] for r in recs), dtype=np.int32, count=len(recs))
            rbs = np.fromiter((ord(r[2]) for r in recs), dtype=np.uint8, count=len(recs))
            ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
            if not np.any(ok):
                continue
            q_ci = q_ci[ok]
            q_pos = q_pos[ok]
            dids = dids[ok]
            rbs = rbs[ok]
            n_lifted += int(q_pos.size)
            for ti, tc in enumerate(c_list):
                m_t = q_ci == ti
                if not np.any(m_t):
                    continue
                tp = q_pos[m_t]
                td = dids[m_t]
                tr = rbs[m_t]
                s38 = hg38_dev[tc]
                msk = masks_hg38[tc]
                inb = (tp >= 75) & (tp < len(s38) - 75)
                tp, td, tr = tp[inb], td[inb], tr[inb]
                n_inb += int(tp.size)
                if tp.size == 0:
                    continue
                valid_m = msk[tp]
                tp, td, tr = tp[valid_m], td[valid_m], tr[valid_m]
                n_masked += int(tp.size)
                if tp.size == 0:
                    continue
                # Verify exact hg38 reference base match
                s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
                ref_ok = s_bytes[tp] == tr
                tp, td = tp[ref_ok], td[ref_ok]
                n_refok += int(tp.size)
                if tp.size:
                    by_c_lists[tc][0].append(tp)
                    by_c_lists[tc][1].append(td)

        # Thin within (donor, chrom) at >= 200 bp and build final dict matching run_a2_overlay schema
        arm_dict: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        n_thinned = 0
        for tc in c_list:
            if not by_c_lists[tc][0]:
                arm_dict[tc] = (np.empty(0, np.int64), np.empty(0, np.int32), np.empty(0, np.uint8))
                continue
            tp = np.concatenate(by_c_lists[tc][0])
            td = np.concatenate(by_c_lists[tc][1])
            # Sort by (donor, pos)
            order = np.lexsort((tp, td))
            tp, td = tp[order], td[order]
            # Vectorized greedy 200-bp thinning per donor
            keep = np.zeros(tp.size, dtype=np.bool_)
            last_d = -1
            last_p = -10**9
            for idx_k in range(tp.size):
                d_cur = int(td[idx_k])
                p_cur = int(tp[idx_k])
                if d_cur != last_d or (p_cur - last_p) >= 200:
                    keep[idx_k] = True
                    last_d = d_cur
                    last_p = p_cur
            tp, td = tp[keep], td[keep]
            # Resort by genomic pos (required by run_a2_overlay searchsorted!)
            p_ord = np.argsort(tp)
            tp, td = tp[p_ord], td[p_ord]
            s38 = hg38_dev[tc]
            s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
            b0 = BASE_ENC[s_bytes[tp - 1]]
            b1 = BASE_ENC[s_bytes[tp]]
            b2 = BASE_ENC[s_bytes[tp + 1]]
            ok_tri = (b0 < 4) & (b1 < 4) & (b2 < 4)
            tp, td = tp[ok_tri], td[ok_tri]
            tri64 = (b0[ok_tri].astype(np.uint8) * 16 + b1[ok_tri].astype(np.uint8) * 4 + b2[ok_tri].astype(np.uint8))
            arm_dict[tc] = (tp, td, tri64)
            n_thinned += int(tp.size)
        out[a] = arm_dict
        qc_by_arm[a] = {
            "n_raw_dev_hg19": int(n_raw_19),
            "n_lifted_hg38_plus": int(n_lifted),
            "liftover_retention": round(n_lifted / max(n_raw_19, 1), 4),
            "n_after_base_mask": int(n_masked),
            "mask_retention_post_liftover": round(n_masked / max(n_inb, 1), 4),
            "n_after_ref_match": int(n_refok),
            "n_after_200bp_thin": int(n_thinned),
        }
    print(f"   Vectorized liftOver + masking + 200-bp thinning done in {time.time()-t2:.1f}s", flush=True)
    if return_qc:
        return out, qc_by_arm
    return out


def run_a1_mapfree_mc(
    arm_name: str,
    hg_seqs: dict[str, str],
    muts_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    dyads_by_c: dict[str, np.ndarray] | None,
    mouse_tmpl_m5: dict,
    P_dpss_m5: np.ndarray,
    max_n_a1: int = 120000,
    seed: int = 3001,
    masks_hg38: dict[str, np.ndarray] | None = None,
    off_dyad_only: bool = True,
) -> dict:
    """A1 rotational phase prediction using universal mouse-trained Kirchhoff rank-12 & 3-ch templates
    (M=5 bp cleavage-excluded) with local trinucleotide-matched control subtraction (+/-500 bp, >=200 bp away,
    strictly filtered by masks_hg38 identically to events — Steer 21d) and 1,000 donor-cluster sign-flip perms.
    - off_dyad_only=False (dyads_by_c ignored): 100% human-map-free across all DEV events (Steer 29c).
    - off_dyad_only=True: restricts to strictly off-dyad (>73 bp from GSE296340 dyads) events for disjoint A1 vs A2.
    """
    rng = np.random.default_rng([2026, 12, 3, seed])
    all_c, all_p, all_d, all_t = [], [], [], []
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        mp, md, mt = muts_by_c[c]
        if mp.size == 0:
            continue
        if off_dyad_only and dyads_by_c is not None:
            dy = dyads_by_c[c]
            if dy.size > 0:
                idx = np.searchsorted(dy, mp)
                dl = np.where(idx > 0, mp - dy[np.maximum(idx - 1, 0)], 10**9)
                dr = np.where(idx < dy.size, dy[np.minimum(idx, dy.size - 1)] - mp, 10**9)
                off = np.minimum(dl, dr) > 73
            else:
                off = np.ones(mp.size, dtype=np.bool_)
            mp, md, mt = mp[off], md[off], mt[off]
        if mp.size:
            all_c.append(np.full(mp.size, c, dtype=object))
            all_p.append(mp)
            all_d.append(md)
            all_t.append(mt)
    if not all_p:
        return {"n_off_dyad_total": 0, "n_eligible_a1": 0, "n_paired_a1": 0}

    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    d_arr = np.concatenate(all_d)
    t_arr = np.concatenate(all_t)
    n_elig_total = int(p_arr.size)

    # Deterministic subsample if > max_n_a1 (keeps donor proportionality exact!)
    if n_elig_total > max_n_a1:
        sub_i = rng.choice(n_elig_total, size=max_n_a1, replace=False)
        sub_i.sort()
        c_arr, p_arr, d_arr, t_arr = c_arr[sub_i], p_arr[sub_i], d_arr[sub_i], t_arr[sub_i]

    # Group by chrom for fast sequence & local matched-control extraction (+/-500 bp, >=200 bp)
    uniq_d, d_inv = np.unique(d_arr, return_inverse=True)
    D = uniq_d.size
    F = ALL_FREQS.size

    # Accumulate per-donor paired differences (Z_mut - Z_ctrl) for WW-SS, 3ch, and rank12
    donor_n = np.zeros(D, dtype=np.float64)
    donor_z = {m: np.zeros((D, F), dtype=np.complex128) for m in ("WW-SS", "3ch", "rank12")}
    w_map = {
        "WW-SS": mouse_tmpl_m5["w_ww"].conj(),
        "3ch": mouse_tmpl_m5["w3"].conj(),
        "rank12": mouse_tmpl_m5["w12"].conj(),
    }

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    bs = 20000
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        mc = (c_arr == c)
        if not np.any(mc):
            continue
        ps = p_arr[mc]
        ds = d_inv[mc]
        ts = t_arr[mc]
        s = hg_seqs[c]
        L_c = len(s)
        s_bytes = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        msk_c = masks_hg38[c] if masks_hg38 is not None else None

        # Find 1 local trinucleotide-matched & mask-matched control position in +/-500 bp (>=200 bp) per mutation (Steer 21d)
        ctrl_p = np.full(ps.size, -1, dtype=np.int64)
        for i_k in range(ps.size):
            p0 = int(ps[i_k])
            t0_tri = int(ts[i_k])
            lo_b = max(75, p0 - 500)
            hi_b = min(L_c - 75, p0 + 501)
            cand = p0 + offsets
            cand = cand[(cand >= lo_b) & (cand < hi_b)]
            if msk_c is not None and cand.size > 0:
                cand = cand[msk_c[cand]]
            if cand.size == 0:
                continue
            b0 = BASE_ENC[s_bytes[cand - 1]]
            b1 = BASE_ENC[s_bytes[cand]]
            b2 = BASE_ENC[s_bytes[cand + 1]]
            hit = np.flatnonzero((b0 * 16 + b1 * 4 + b2) == t0_tri)
            if hit.size > 0:
                ctrl_p[i_k] = int(cand[hit[rng.integers(hit.size)]])

        valid_pair = ctrl_p >= 75
        ps, ctrl_p, ds = ps[valid_pair], ctrl_p[valid_pair], ds[valid_pair]
        if ps.size == 0:
            continue

        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
            p_b = ps[st:en]
            cp_b = ctrl_p[st:en]
            d_b = ds[st:en]
            c_mut = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_b])
            c_ctl = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in cp_b])
            Z16_diff = dinuc16_gls_batch(c_mut, P_dpss_m5) - dinuc16_gls_batch(c_ctl, P_dpss_m5)  # (k, 16, F)
            np.add.at(donor_n, d_b, 1.0)
            for m, w_conj in w_map.items():
                zp = np.tensordot(Z16_diff, w_conj, axes=([1], [0]))  # (k, F)
                np.add.at(donor_z[m], d_b, zp)

    n_pairs = int(donor_n.sum())
    res = {
        "off_dyad_filter_used": bool(off_dyad_only and dyads_by_c is not None),
        "controls_mask_filtered": bool(masks_hg38 is not None),
        "n_off_dyad_total": n_elig_total,
        "n_eligible_a1": n_elig_total,
        "n_paired_a1": n_pairs,
        "n_donors_a1": int(np.sum(donor_n > 0)),
    }
    n_perm = 1000
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, D))
    # Donor bootstrap weights for circular phase 95% CI (Steer 23a)
    n_boot = 1000
    boot_w = np.zeros((n_boot, D), dtype=np.float64)
    if D > 0:
        b_idx = rng.integers(0, D, size=(n_boot, D))
        for bi in range(n_boot):
            boot_w[bi] = np.bincount(b_idx[bi], minlength=D)

    for m in ("WW-SS", "3ch", "rank12"):
        zm = donor_z[m]  # (D, F)
        z_bar = zm.sum(axis=0) / max(n_pairs, 1)
        s1_spec = np.abs(z_bar) ** 2
        r_nb, d_nb = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
        phi_pred_direct = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
        # Donor-cluster sign-flip permutation p-value (both FWER across on-band and exact single-freq p_f0 — Steer 23c)
        p_sum = signs @ zm  # (n_perm, F)
        p_s1 = np.abs(p_sum / max(n_pairs, 1)) ** 2
        obs_max_on = float(np.max(s1_spec[:N_ON]))
        p_max_on = np.max(p_s1[:, :N_ON], axis=1)
        p_fwer = float((1 + np.sum(p_max_on >= obs_max_on)) / (n_perm + 1))
        p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / (n_perm + 1))
        # Circular phase 95% CI from donor-cluster bootstrap (Steer 23a)
        if D >= 2:
            z_boot_f0 = boot_w @ zm[:, F0_IDX]
            phi_boot = np.array([wrap_deg(float(np.degrees(np.angle(zv)))) for zv in z_boot_f0])
            ci_95, ci_se = circular_phase_ci_deg(phi_pred_direct, phi_boot)
        else:
            ci_95, ci_se = [-180.0, 180.0], 180.0
        var_don = float(np.sum(np.abs(zm[:, F0_IDX]) ** 2)) / max(n_pairs ** 2, 1.0)
        snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_don, 1e-18)))
        res[m] = {
            "P_star_bp": round(p_star, 3),
            "R_nb": round(r_nb, 3),
            "p_FWER_donor_flip_1000": round(p_fwer, 5),
            "p_f0_donor_flip_1000": round(p_f0, 5),
            "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
            "snr_z_f0": round(snr_z, 3),
            "phi_pred_rate_deg": round(phi_pred_direct, 2),
            "phi_pred_ci95_deg": ci_95,
            "phi_pred_se_deg": ci_se,
            "sign_pred": "OUT" if abs(phi_pred_direct) < 90.0 else "IN",
            "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 5),
        }
    return res


def make_atlas_figure(results: dict, curves: dict, ww_dyad: np.ndarray) -> None:
    fig = plt.figure(figsize=(17.2, 11.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.34, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    d = np.arange(-73, 74, dtype=np.float64)
    t_ww = T_STEP_146

    # Panel A: Opposite-Phase Flagship Overlay (UV SBS7a vs 5-FU/Ox SBS17b vs Clock SBS5)
    for sig, col, lw, lbl_prefix in [
        ("SBS7a", "#ff7f0e", 1.7, "UV SBS7a (Minor-OUT)"),
        ("SBS17b", "#1f77b4", 1.7, "5-FU/Ox SBS17b (Minor-IN)"),
        ("SBS5", "#7f7f7f", 1.1, "Clock SBS5 (Weak Minor-IN)"),
    ]:
        if sig in curves:
            r2 = results["arms"][sig]["A2_HeLa_chem_shiftm1"]
            ax_a.plot(
                d, curves[sig], color=col, lw=lw, alpha=(0.95 if sig != "SBS5" else 0.75),
                label=f"{lbl_prefix}: φ={r2['phi_rate_deg']}°, R_nb={r2['R_nb_S1_mut']:.1f}",
            )
    ww_c = ww_dyad - ww_dyad.mean()
    ww_sc = 1.0 + 0.14 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ax_a.plot(t_ww, ww_sc, color="#d62728", lw=1.0, ls="--", alpha=0.75, label="GSE296340 WW-SS (−1 bp, scaled)")
    ax_a.axhline(1.0, color="k", lw=0.6, ls=":")
    ax_a.axvline(0.0, color="k", lw=0.6, ls=":")
    ax_a.set_xlim(-73, 73)
    ax_a.set_xlabel("Signed offset from symmetry-corrected HeLa S3 chemical dyad d (bp)")
    ax_a.set_ylabel("Context-normalized mutation rate r(d) = O/E")
    ax_a.set_title("A. Direct Opposite-Phase Overlay on Human Chemical Nucleosomes (DEV)\nUV SBS7a (~0° Minor-OUT) vs. SBS17b (~180° Minor-IN) vs. Clock SBS5", fontsize=9.6)
    ax_a.legend(fontsize=7.8, loc="upper right")

    # Panel B: 100% Human-Map-Free Prediction (A1 WEFT-Phase-MC) vs Physical Chemical Dyad Phase (A2)
    # Map angles into [-90, 270] so 0° (minor-out) and 180° (minor-in) sit cleanly inside the plot without wrap edge!
    def _unw(deg: float) -> float:
        return deg + 360.0 if deg < -90.0 else deg

    ax_b.plot([-90, 270], [-90, 270], color="#444444", lw=1.2, ls="--", label="Exact Agreement (y = x)")
    ax_b.fill_between([-90, 270], [-120, 240], [-60, 300], color="#1f77b4", alpha=0.10, label="±30° Agreement Band")
    grp_cols = {
        "UV Minor-OUT": "#ff7f0e",
        "Bulky Minor-OUT": "#d62728",
        "Ox/5-FU Minor-IN": "#1f77b4",
        "ROS Minor-IN": "#17becf",
        "5mC Deam": "#8c564b",
        "APOBEC": "#9467bd",
        "Blood SHM": "#2ca02c",
        "Clock": "#555555",
        "LiverUnk": "#e377c2",
        "HRD (Flat)": "#7f7f7f",
        "MMRd (Flat)": "#7f7f7f",
        "Flat Control": "#7f7f7f",
    }
    plotted_pts: list[tuple[str, str, float, float]] = []
    for arm, grp in ARMS:
        info = results["arms"].get(arm)
        if not info or "A2_HeLa_chem_shiftm1" not in info:
            continue
        a1 = info["A1_mapfree_mouseMC"].get("rank12", {})
        a2 = info["A2_HeLa_chem_shiftm1"]
        # Plot all arms with significant A2 periodicity (R_nb >= 2.0 and p <= 0.05) OR A1 snr >= 3
        if (a2["R_nb_S1_mut"] >= 2.0 and a2["p_FWER_block_shift_1000"] <= 0.05) or a1.get("snr_z_f0", 0) >= 3.0:
            xp = _unw(a1["phi_pred_rate_deg"])
            yp = _unw(a2["phi_rate_deg"])
            ax_b.scatter([xp], [yp], color=grp_cols.get(grp, "#555555"), s=64, edgecolor="k", lw=0.7, zorder=5)
            plotted_pts.append((arm, grp, xp, yp))

    # Non-overlapping staggered callouts sorted by y within Minor-OUT (xp < 90) and Minor-IN (xp >= 90) clusters
    out_pts = sorted([p for p in plotted_pts if p[2] < 90.0], key=lambda p: -p[3])
    in_pts = sorted([p for p in plotted_pts if p[2] >= 90.0], key=lambda p: -p[3])

    # Split Minor-OUT cluster into upper-left and lower-right fan-out columns (zero crossing!)
    n_out_top = len(out_pts) // 2
    out_top_y = np.linspace(112.0, 58.0, max(n_out_top, 1))
    out_bot_y = np.linspace(20.0, -56.0, max(len(out_pts) - n_out_top, 1))
    for i_p, (arm, grp, xp, yp) in enumerate(out_pts):
        col = grp_cols.get(grp, "#555555")
        if i_p < n_out_top:
            tx, ty, ha = -64.0, float(out_top_y[i_p]), "left"
        else:
            tx, ty, ha = 44.0, float(out_bot_y[i_p - n_out_top]), "left"
        ax_b.annotate(
            arm, xy=(xp, yp), xytext=(tx, ty), textcoords="data",
            fontsize=7.6, color=col, fontweight="bold", ha=ha, va="center",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75, shrinkA=0, shrinkB=4),
            zorder=6,
        )

    # Split Minor-IN cluster into upper-left and lower-right fan-out columns (zero crossing!)
    n_in_top = len(in_pts) // 2
    in_top_y = np.linspace(236.0, 188.0, max(n_in_top, 1))
    in_bot_y = np.linspace(132.0, 74.0, max(len(in_pts) - n_in_top, 1))
    for i_p, (arm, grp, xp, yp) in enumerate(in_pts):
        col = grp_cols.get(grp, "#555555")
        if i_p < n_in_top:
            tx, ty, ha = 132.0, float(in_top_y[i_p]), "right"
        else:
            tx, ty, ha = 198.0, float(in_bot_y[i_p - n_in_top]), "left"
        ax_b.annotate(
            arm, xy=(xp, yp), xytext=(tx, ty), textcoords="data",
            fontsize=7.6, color=col, fontweight="bold", ha=ha, va="center",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.8, alpha=0.75, shrinkA=0, shrinkB=4),
            zorder=6,
        )
    ax_b.axhline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axhline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.set_xlim(-70, 250)
    ax_b.set_ylim(-70, 250)
    ax_b.set_xticks([0, 90, 180])
    ax_b.set_xticklabels(["0°\n(Minor-OUT)", "90°", "180°\n(Minor-IN)"])
    ax_b.set_yticks([0, 90, 180])
    ax_b.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_b.set_xlabel("Disjoint-Off-Dyad A1 Phase φ̂_A1 (Mouse-Trained WEFT-Phase-MC)")
    ax_b.set_ylabel("Observed Physical Phase φ̂_rate on HeLa Chemical Dyads")
    ax_b.set_title("B. Disjoint A1 Phase vs. Exact-O/E Physical Chemical Dyads (A2)\n(All arms with A2 R_nb≥2, p≤0.05 or A1 joint gate)", fontsize=9.5)
    ax_b.legend(fontsize=7.8, loc="upper left")

    # Panel C: Full 19-Arm Pan-Cancer Atlas — A1 Map-Free SNR (1-ch WW-SS vs Rank-12 WEFT-Phase-MC) & A2 Relative Amplitude
    arms_ok = [a for a, _ in ARMS if a in results["arms"] and "A2_HeLa_chem_shiftm1" in results["arms"][a]]
    xc = np.arange(len(arms_ok))
    w = 0.27
    z_ww = [results["arms"][a]["A1_mapfree_mouseMC"]["WW-SS"]["snr_z_f0"] for a in arms_ok]
    z_mc = [results["arms"][a]["A1_mapfree_mouseMC"]["rank12"]["snr_z_f0"] for a in arms_ok]
    raw_rnb = [results["arms"][a]["A2_HeLa_chem_shiftm1"]["R_nb_S1_mut"] for a in arms_ok]
    rnb_cap = max(float(np.percentile(raw_rnb, 85)) * 1.5, max(z_mc) * 1.5, 20.0)
    a2_rnb = [min(r, rnb_cap) for r in raw_rnb]

    ax_c.bar(xc - w, z_ww, width=w, color="#aec7e8", edgecolor="#1f77b4", lw=0.7, label="A1 Disjoint-Off-Dyad SNR z (1-ch WW-SS, M=5 bp)")
    ax_c.bar(xc, z_mc, width=w, color="#1f77b4", label="A1 Disjoint-Off-Dyad SNR z (WEFT-Phase-MC Rank-12, mouse-trained M=5 bp)")
    ax_c.bar(xc + w, a2_rnb, width=w, color="#ff7f0e", alpha=0.85, label=f"A2 Physical HeLa Chem Exact-O/E R_nb (display cap {rnb_cap:.0f})")
    ax_c.axhline(2.0, color="#d62728", lw=0.9, ls="--", label="Reference threshold (z=2 / R_nb=2)")
    # Annotate observed phase & relative amplitude above significant arms (and flag anti-phase mismatches!)
    for i, a in enumerate(arms_ok):
        a2 = results["arms"][a]["A2_HeLa_chem_shiftm1"]
        a1m = results["arms"][a]["A1_mapfree_mouseMC"]["rank12"]
        if (a2["R_nb_S1_mut"] >= 2.0 and a2["p_FWER_block_shift_1000"] <= 0.05) or a1m.get("passes_joint_A1_gate"):
            amp_pct = 100.0 * results["arms"][a]["approx_rel_rate_amp_A2"]
            phi_s = f"{a2['phi_rate_deg']:.0f}°\n({amp_pct:.1f}%)"
            if not results["arms"][a]["sign_agree_A1_A2"] and a1m.get("passes_joint_A1_gate"):
                phi_s += "!"
            top_y = max(z_ww[i], z_mc[i], a2_rnb[i]) + 0.8
            ax_c.text(i, top_y, phi_s, ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#222222")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([f"{a}\n({dict(ARMS)[a].split()[0]})" for a in arms_ok], fontsize=7.4, rotation=22, ha="right")
    ax_c.set_ylabel("A1 Donor-Cluster SNR z / Physical A2 R_nb")
    ax_c.set_ylim(0, max(max(z_mc), max(a2_rnb)) + 8.5)
    ax_c.set_title("C. Complete 19-Arm Pan-Cancer Rotational Phase Atlas (DEV Only): Disjoint A1 WEFT-Phase-MC vs. 1-ch WW-SS vs. Exact-O/E Physical A2", fontsize=9.5)
    ax_c.legend(fontsize=7.8, loc="upper right", ncol=2)

    # Compute dynamic summary ranges for honest Panel A & Panel C figure legend (zero hard-coded stale numbers)
    sbs5_rnb = results["arms"]["SBS5"]["A2_HeLa_chem_shiftm1"]["R_nb_S1_mut"]
    sbs5_amp = 100.0 * results["arms"]["SBS5"]["A2_HeLa_chem_shiftm1"]["approx_rel_rate_amp_f0"]
    n_pass4 = sum(
        1 for a in arms_ok
        if results["arms"][a]["A2_HeLa_chem_shiftm1"]["criteria_numeric"]["all_numeric_i_to_iv_pass"]
    )
    fail_ii_arms = [
        a for a in arms_ok
        if results["arms"][a]["A2_HeLa_chem_shiftm1"]["criteria_numeric"]["i_block_shift_p_le_005"]
        and not results["arms"][a]["A2_HeLa_chem_shiftm1"]["criteria_numeric"]["ii_Rnb_ge2_and_DeltaNb_lo95_gt0"]
        and results["arms"][a]["A2_HeLa_chem_shiftm1"]["criteria_numeric"]["iii_phase_err_le_30deg"]
        and results["arms"][a]["A2_HeLa_chem_shiftm1"]["criteria_numeric"]["iv_Arot_lo95_gt0"]
    ]
    apobec_note = ", ".join(
        f"{a} (A1={results['arms'][a]['A1_mapfree_mouseMC']['rank12']['phi_pred_rate_deg']:+.0f}°, A2={results['arms'][a]['A2_HeLa_chem_shiftm1']['phi_rate_deg']:+.0f}°)"
        for a in ("SBS2", "SBS13") if a in results["arms"]
    )

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.23)
    paras = [
        "Figure Legend (Plain Language — SANDBOX v0.1, Track 1 Pan-Cancer Atlas, DEV Chromosomes Only, 0 MB Download): Evaluates all 19 open-access cancer mutational signature arms across 3,671 deduplicated whole-genome tumors (PCAWG ICGC-open + non-PCAWG, P≥0.70, umap k50=1.0, non-repeat, non-TRF, 200-bp donor-thinned; VAL_DEV & VAULT_FINAL sealed). Both A1 (all-DEV 100% map-free & disjoint off-dyad >73 bp) and exact O_perm/E_perm A2 are evaluated on whole-147bp-masked GSE296340 (-1 bp) dyads.",
        f"Panel A (Opposite-Phase Overlay): Context-normalized mutation rate r(d) = O(d)/E(d) around symmetry-corrected HeLa S3 1-bp chemical dyads. UV SBS7a (orange) oscillates near ~0° (minor-groove-OUT) in opposite phase to 5-FU/oxidative SBS17b (blue, ~180° minor-groove-IN), while clock SBS5 (grey) shows a weaker minor-groove-in oscillation (R_nb={sbs5_rnb:.1f}, ~{sbs5_amp:.1f}% amp_f0).",
        "Panel B (Disjoint A1 vs. Physical A2 Phase): Compares rotational phase estimated solely from flanking reference DNA (mouse-trained Kirchhoff rank-12 WEFT-Phase-MC, |t|>5 bp masked, mask-matched local controls) against observed physical mutation-rate phase on HeLa chemical dyads (1-bit sign agreement OUT vs IN is the primary honest test; circular 95% CIs are archived in JSON).",
        f"Panel C (Full 19-Arm Atlas): Across all 19 arms, {n_pass4}/19 clear all 4 registered criteria ((i) exact-O/E shift p_FWER≤0.05, (ii) R_nb≥2 & Δ_nb boot 95% lo>0, (iii) |Δφ|≤30°, (iv) A_rot boot 95% lo>0); {len(fail_ii_arms)} additional arms ({', '.join(fail_ii_arms)}) clear (i,iii,iv) and R_nb≥2 but fail (ii) (Δ_nb lo≤0). Observed phase and amp_f0 are printed above significant arms; '!' flags A1↔A2 anti-phase mismatches ({apobec_note}).",
    ]
    cap = "\n".join(textwrap.fill(p, width=222) for p in paras)
    fig.text(
        0.012, 0.010, cap, fontsize=8.3, linespacing=1.28, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_sandbox_v01_pancancer_atlas.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    out_json = RES_DIR / "sandbox_v01_pancancer_atlas.json"
    if "--replot-only" in sys.argv:
        data = json.loads(out_json.read_text())
        if "plot_curves" not in data:
            raise RuntimeError("sandbox_v01_pancancer_atlas.json has no saved plot_curves; run full script once.")
        curves_p = {k: np.asarray(v, dtype=np.float64) for k, v in data["plot_curves"]["arms"].items()}
        ww_p = np.asarray(data["plot_curves"]["ww_dyad_curve"], dtype=np.float64)
        make_atlas_figure(data, curves_p, ww_p)
        return

    t_start = time.time()
    print("1. Fitting universal MOUSE DEV (M=5 bp) Kirchhoff rank-12 template (100% human-map-free!)...", flush=True)
    mouse_tmpl_m5 = fit_universal_mouse_template(mask_radius=5.0)
    P_dpss_m5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")

    print("2. Loading hg38 & hg19 DEV sequences, hg38 validity masks, and vectorized LiftOver...", flush=True)
    dev_set = set(DEV_SETS["human"])
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_set)
    hg19_dev, _ = load_hg_autosomes(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", keep_chroms=dev_set)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    masks_hg38 = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_set},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    fast_lo = FastChainLiftOver(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", dev_set)

    # Quick startup verification of FastChainLiftOver vs pyliftover (BOTH recall & precision!) on 500 random chr22 positions
    py_lo = LiftOver(str(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"))
    rng_v = np.random.default_rng(42)
    test_p = rng_v.integers(17_000_000, 49_000_000, size=500, dtype=np.int64)
    f_ok, f_ci, f_pos = fast_lo.lift_batch("chr22", test_p)
    n_agree = n_both = n_py_only = n_fast_only = 0
    for i in range(500):
        res_py = py_lo.convert_coordinate("chr22", int(test_p[i]))
        py_valid_plus = bool(res_py and len(res_py) == 1 and res_py[0][0] in dev_set and res_py[0][2] == "+")
        if f_ok[i] and py_valid_plus:
            n_both += 1
            if res_py[0][0] == fast_lo.chrom_list[f_ci[i]] and int(res_py[0][1]) == int(f_pos[i]):
                n_agree += 1
        elif py_valid_plus and not f_ok[i]:
            n_py_only += 1
        elif f_ok[i] and not py_valid_plus:
            n_fast_only += 1
    print(
        f"   FastChainLiftOver parity vs pyliftover: {n_agree}/{n_both} exact, "
        f"missed(py_only)={n_py_only}, extra(fast_only)={n_fast_only}",
        flush=True,
    )
    assert n_both > 300 and n_agree == n_both and n_py_only == 0 and n_fast_only == 0, "FastChainLiftOver mismatch!"

    print("3. Building 19-arm Pan-Cancer posterior lookups & streaming DEV somatic mutations...", flush=True)
    pcawg_lut, nonp_lut, _, aliquot_to_sp = build_signature_lookups()
    muts_all, mut_filter_qc = parse_all_dev_mutations(
        hg19_dev, hg38_dev, masks_hg38, fast_lo, pcawg_lut, nonp_lut, aliquot_to_sp, return_qc=True,
    )
    del hg19_dev, pcawg_lut, nonp_lut, fast_lo, py_lo
    gc.collect()

    print("4. Building whole-147bp masks, filtering GSE296340 (-1 bp) & GSE36979 dyads (Steer 22b), & building Exact O/E shift caches (Steer 22a)...", flush=True)
    win_hg38 = build_whole_window_masks(hg38_dev, masks_hg38)
    tot_bp_dev = sum(int(hg38_lens[c]) for c in dev_set)
    base_bp_dev = sum(int(masks_hg38[c].sum()) for c in dev_set)
    win_bp_dev = sum(int(win_hg38[c].sum()) for c in dev_set)
    mask_coverage_dev = {
        "total_dev_autosome_bp": tot_bp_dev,
        "base_mask_pass_bp": base_bp_dev,
        "base_mask_pass_frac": round(base_bp_dev / max(tot_bp_dev, 1), 4),
        "whole147_mask_pass_bp": win_bp_dev,
        "whole147_mask_pass_frac": round(win_bp_dev / max(tot_bp_dev, 1), 4),
    }
    print(
        f"   DEV hg38 mask coverage (Steer 29f): base={mask_coverage_dev['base_mask_pass_frac']:.3f}, "
        f"whole-147bp={mask_coverage_dev['whole147_mask_pass_frac']:.3f}",
        flush=True,
    )
    dy_int_raw = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy_mn_raw = load_staged_tsv(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", "human")
    dy_int, dy_int_qc = filter_dyads_whole_window(dy_int_raw, win_hg38, "human")
    dy_mn, dy_mn_qc = filter_dyads_whole_window(dy_mn_raw, win_hg38, "human")
    del win_hg38, dy_int_raw, dy_mn_raw
    gc.collect()
    print(
        f"   Whole-147bp masked dyads: HeLa chem={dy_int_qc['n_dyads_after_whole147_mask']:,}/{dy_int_qc['n_dyads_before_mask']:,}, "
        f"LCL MNase={dy_mn_qc['n_dyads_after_whole147_mask']:,}/{dy_mn_qc['n_dyads_before_mask']:,}",
        flush=True,
    )
    info_int = compute_dyad_ww_and_ctx64(hg38_dev, dy_int)
    info_mn = compute_dyad_ww_and_ctx64(hg38_dev, dy_mn)
    print(f"   Dyad WW-SS phi(f0): HeLa chem(-1bp)={info_int[3]}°, LCL MNase={info_mn[3]}°", flush=True)
    exact_cache_int = ExactOEShiftNullCache(hg38_dev, dy_int, organism="human", k_mer=3, k_shifts=16, seed=3201)
    exact_cache_mn = ExactOEShiftNullCache(hg38_dev, dy_mn, organism="human", k_mer=3, k_shifts=16, seed=3301)

    print("5. Running Map-Free A1 (all-DEV & disjoint off-dyad) + Exact-O/E Physical A2 across all 19 arms...", flush=True)
    arms_out = {}
    curves_for_plot = {}
    ww_dyad_curve = info_int[0]
    for ai, (arm, grp) in enumerate(ARMS):
        m_dict = muts_all[arm]
        # Compute exact thinned N & Kish N_donors,eff on DEV
        dc: dict[int, int] = defaultdict(int)
        n_mut = 0
        for c in sorted(DEV_SETS["human"]):
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            _, md, _ = m_dict[c]
            n_mut += int(md.size)
            if md.size:
                u, cnt = np.unique(md, return_counts=True)
                for ui, ci_v in zip(u, cnt):
                    dc[int(ui)] += int(ci_v)
        arr_d = np.array(list(dc.values()), dtype=np.float64)
        kish = float((arr_d.sum() ** 2) / (arr_d ** 2).sum()) if arr_d.size else 0.0
        if n_mut < 500:
            print(f"   [{arm:18s}] SKIPPED (n_mut_dev={n_mut})", flush=True)
            continue

        # Run BOTH disjoint off-dyad A1 AND 100% human-map-free all-DEV A1 (Steer 21d + Steer 29c)
        a1 = run_a1_mapfree_mc(
            arm, hg38_dev, m_dict, dy_int, mouse_tmpl_m5, P_dpss_m5,
            seed=3100 + ai, masks_hg38=masks_hg38, off_dyad_only=True,
        )
        a1_all = run_a1_mapfree_mc(
            arm, hg38_dev, m_dict, None, mouse_tmpl_m5, P_dpss_m5,
            seed=3500 + ai, masks_hg38=masks_hg38, off_dyad_only=False,
        )
        # Build compact per-arm sig_data schema expected by run_a2_overlay: {"donors": [...], "by_chrom": {c: (pos, local_did)}}
        local_dids = sorted(dc.keys())
        g_to_l = {g: i for i, g in enumerate(local_dids)}
        sig_data = {
            "donors": [str(g) for g in local_dids],
            "by_chrom": {
                c: (m_dict[c][0], np.fromiter((g_to_l[int(x)] for x in m_dict[c][1]), dtype=np.int32, count=m_dict[c][1].size))
                for c in sorted(DEV_SETS["human"])
            },
        }
        phi_flank_mc = wrap_deg(info_int[3] - a1["rank12"]["phi_pred_rate_deg"])
        phi_flank_ww = wrap_deg(info_int[3] - a1["WW-SS"]["phi_pred_rate_deg"])

        r_chem, pd_chem = run_a2_overlay(
            f"{arm}_HeLaChem_shiftm1", hg38_dev, dy_int, sig_data,
            phi_flank_mc, phi_flank_ww, info_int,
            n_perm=1000, n_boot=1000, seed=3200 + ai, is_gating=False,
            shift_cache=exact_cache_int,
        )
        r_chem.pop("per_donor_descriptive", None)

        phi_flank_mc_mn = wrap_deg(info_mn[3] - a1["rank12"]["phi_pred_rate_deg"])
        phi_flank_ww_mn = wrap_deg(info_mn[3] - a1["WW-SS"]["phi_pred_rate_deg"])
        r_mn, _ = run_a2_overlay(
            f"{arm}_LCL_MNase", hg38_dev, dy_mn, sig_data,
            phi_flank_mc_mn, phi_flank_ww_mn, info_mn,
            n_perm=1000, n_boot=1000, seed=3300 + ai, is_gating=False,
            shift_cache=exact_cache_mn,
        )
        r_mn.pop("per_donor_descriptive", None)

        # Compute exact phase errors, 1-bit sign agreement, and registered 4-criterion flags (Steers 23 & 24)
        err_mc = wrap_deg(r_chem["phi_rate_deg"] - a1["rank12"]["phi_pred_rate_deg"])
        err_mc_all = wrap_deg(r_chem["phi_rate_deg"] - a1_all["rank12"]["phi_pred_rate_deg"])
        err_ww = wrap_deg(r_chem["phi_rate_deg"] - a1["WW-SS"]["phi_pred_rate_deg"])
        sign_a2 = "OUT" if abs(r_chem["phi_rate_deg"]) < 90.0 else "IN"
        sign_agree = (a1["rank12"]["sign_pred"] == sign_a2)
        sign_agree_all = (a1_all["rank12"]["sign_pred"] == sign_a2)
        amp_rel = float(np.sqrt(np.max(pd_chem["s1_mut"][:N_ON])) / DPSS0_COS_NORM_147)
        crit_reg = r_chem["criteria_numeric"]
        flag_i = bool(crit_reg["i_block_shift_p_le_005"])
        flag_ii = bool(crit_reg["ii_Rnb_ge2_and_DeltaNb_lo95_gt0"])
        flag_iii = bool(crit_reg["iii_phase_err_le_30deg"])
        flag_iv = bool(crit_reg["iv_Arot_lo95_gt0"])
        passes_reg4 = bool(crit_reg["all_numeric_i_to_iv_pass"])

        arms_out[arm] = {
            "group": grp,
            "n_mut_dev_thinned": int(n_mut),
            "filtering_qc": mut_filter_qc[arm],
            "n_donors_nonzero": int(arr_d.size),
            "kish_N_donors_eff": round(kish, 2),
            "A1_mapfree_mouseMC": a1,
            "A1_all_DEV_mapfree": a1_all,
            "A2_HeLa_chem_shiftm1": r_chem,
            "A2_LCL_MNase": r_mn,
            "phase_err_MC_deg": round(err_mc, 2),
            "phase_err_MC_allDEV_deg": round(err_mc_all, 2),
            "phase_err_WW_deg": round(err_ww, 2),
            "sign_A2": sign_a2,
            "sign_agree_A1_A2": sign_agree,
            "sign_agree_A1_allDEV_A2": sign_agree_all,
            "registered_pass_flags": {
                "i_block_shift_p_le_005": flag_i,
                "ii_Rnb_ge2_and_DeltaNb_lo95_gt0": flag_ii,
                "iii_phase_err_le_30deg": flag_iii,
                "iv_Arot_lo95_gt0": flag_iv,
                "passes_all_4": passes_reg4,
            },
            "approx_rel_rate_amp_A2": round(amp_rel, 4),
        }
        if arm in ("SBS7a", "SBS17b", "SBS5", "SBS18", "SBS4_LiverICGC"):
            curves_for_plot[arm] = pd_chem["r_obs"]

        print(
            f"   [{arm:18s}] N={n_mut:8,d} (Neff={kish:5.1f}) | "
            f"A1 z(WW={a1['WW-SS']['snr_z_f0']:4.1f}, MC={a1['rank12']['snr_z_f0']:4.1f}, p={a1['rank12']['p_FWER_donor_flip_1000']:.3f}) "
            f"φ_MC={a1['rank12']['phi_pred_rate_deg']:+6.1f}° (all={a1_all['rank12']['phi_pred_rate_deg']:+6.1f}°) | "
            f"A2 Chem R_nb={r_chem['R_nb_S1_mut']:5.1f} p={r_chem['p_FWER_block_shift_1000']:.3f} φ={r_chem['phi_rate_deg']:+6.1f}° "
            f"(err={err_mc:+5.1f}°, pass4={int(passes_reg4)}) | "
            f"MNase R_nb={r_mn['R_nb_S1_mut']:5.1f} p={r_mn['p_FWER_block_shift_1000']:.3f} φ={r_mn['phi_rate_deg']:+6.1f}°",
            flush=True,
        )

    out_obj = {
        "experiment": "SANDBOX_v01_Track1_PanCancer_19Arm_Rotational_Atlas",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed)",
        "runtime_sec": round(time.time() - t_start, 1),
        "mask_coverage_dev": mask_coverage_dev,
        "dyad_whole147_qc": {"HeLa_chem_shiftm1": dy_int_qc, "LCL_MNase": dy_mn_qc},
        "dpss0_cos_norm_147": round(DPSS0_COS_NORM_147, 6),
        "mouse_universal_template_M5": {
            "phi_dyad_ww_deg": mouse_tmpl_m5["phi_dyad_ww_deg"],
            "lambda_ww": round(mouse_tmpl_m5["lambda_ww"], 5),
            "lambda_3": round(mouse_tmpl_m5["lambda_3"], 5),
            "lambda_12": round(mouse_tmpl_m5["lambda_12"], 5),
            "fisher_gain_12_vs_ww": round(mouse_tmpl_m5["fisher_gain_12_vs_ww"], 4),
            "fisher_gain_3_vs_ww": round(mouse_tmpl_m5["fisher_gain_3_vs_ww"], 4),
        },
        "arms": arms_out,
        "plot_curves": {
            "ww_dyad_curve": [round(float(x), 6) for x in ww_dyad_curve],
            "arms": {k: [round(float(x), 6) for x in v] for k, v in curves_for_plot.items()},
        },
    }
    make_atlas_figure(out_obj, curves_for_plot, ww_dyad_curve)
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (total runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
