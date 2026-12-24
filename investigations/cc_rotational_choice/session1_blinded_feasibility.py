"""Astra Gate G1 v2 — Streaming (< 12 GB RAM), CC-Independent UV Lock, Pair-Centered Hygiene & Oracles.

Addresses Pass 26 Steers 85, 86, and 87 strictly on the 11 human DEV autosomes (including chr22):
  - Lock & SHA256-pinned `human_chrom_splits.tsv` enforced at startup (`astra_guard.enforce_astra_lock`).
  - Line-level mixed-stream chromosome boundary rejects non-DEV rows before parsing remaining fields.
  - Chromosome-wise streaming keeps peak RSS strictly < 12 GB (target ~2-4 GB).
  - Strictly CC-independent UV donor selection (non-CC TC->TT burden, rate & share; cross-tabulated vs SBS7).
  - Full PCAWG donor/aliquot/project reconciliation (MELA-AU vs SKCM-US) & all-DEV Jaccard deduplication.
  - Symmetric pair-centered ±2 bp neighbour exclusion ([p0-2, p0+4)) alongside mut-centered sensitivity flag.
  - Non-CDS, non-recurrent (locus_recurrence == 1) primary cohort + PCAWG callability parity check.
  - Calibrated FWL-adjusted two-way CGM null with donor × 6-mer + shared 10 kb block heterogeneity.
  - Preserves Pass 26 Oracle-Fail #2 verbatim AND runs prospective Oracle-Fail #2b ablation.
  - Writes cryptographic `astra_dev_cache_manifest.json` (`allow_pickle=False`, zero object arrays).
"""
from __future__ import annotations

import array
import csv
import gc
import gzip
import json
import resource
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from pyliftover import LiftOver

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import astra_guard as ag
from dsp_cc import (
    DEV_CHROMS,
    MOTIF_ACCA,
    MOTIF_ACCG,
    MOTIF_GCCA,
    assert_dev_only,
    build_chrom_motif_index,
    build_covariate_design,
    build_win148_mask_single_chrom,
    compute_raw_comp4,
    compute_simple_dinuc_periodicity,
    compute_spatial_acf,
    extract_oriented_148,
    mh_twoway_hotelling,
    norm_chrom,
    project_events_with_twins,
    residualize_within_strata,
    sample_local_twins,
)
from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0,
    F0_IDX,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    greedy_thin_positions,
    load_mouse_templates,
    proj_gls_batch,
    wrap_deg,
)

PCAWG_DIR = Path("/home/oliver/data/weft_shared/pcawg")
NONPCAWG_DIR = Path("/home/oliver/data/weft_shared/nonpcawg")
HG19_FA = PCAWG_DIR / "hg19.fa.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
UMAP_BED = REPO_ROOT / "data/ref/hg38_k50.umap.bed.gz"
RMSK_TXT = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
TRF_TXT = REPO_ROOT / "data/ref/hg38_simpleRepeat.txt.gz"
CHAIN_19_38 = REPO_ROOT / "data/ref/hg19ToHg38.over.chain.gz"
GENCODE_GTF = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")

CACHE_DIR = Path(__file__).resolve().parent / "cache_dev"
MANIFEST_PATH = CACHE_DIR / "astra_dev_cache_manifest.json"
OUT_FEAS = REPO_ROOT / "results/cc_choice_dev_feasibility.json"
OUT_ORACLES = REPO_ROOT / "results/cc_choice_dev_oracles.json"

CHROM_TO_I = {c: i for i, c in enumerate(DEV_CHROMS)}
BASE_TO_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
CODE_DNP_CCTT = 20
CODE_DNP_GGAA = 21
CODE_OTHER = 99

# CC-independent UV-rich donor lock thresholds (evaluated strictly on DEV non-CC SNVs!)
MIN_DEV_NONCC_TC_CT = 250
MIN_NONCC_TC_CT_OVER_TC_CN = 0.50
MIN_NONCC_TC_CT_OVER_ALL_CN = 0.25


def _rss_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)


def _encode_call(ref: str, alt: str, vt: str, keep_dnp: bool) -> int:
    if vt == "SNP" and len(ref) == 1 and len(alt) == 1:
        rc = BASE_TO_CODE.get(ref)
        ac = BASE_TO_CODE.get(alt)
        if rc is not None and ac is not None:
            return 1 + rc * 4 + ac
    elif keep_dnp and vt == "DNP" and len(ref) == 2 and len(alt) == 2:
        if ref == "CC" and alt == "TT":
            return CODE_DNP_CCTT
        if ref == "GG" and alt == "AA":
            return CODE_DNP_GGAA
    return CODE_OTHER


def _new_buf():
    return (array.array("I"), array.array("I"), array.array("B"))


def _norm_id(s: str) -> str:
    return "".join(ch for ch in s.upper() if ch.isalnum())


def _load_single_chrom_fasta(fasta_path: Path, target_chrom: str) -> np.ndarray:
    """Stream FASTA and decode ONLY `target_chrom` (strictly DEV-checked)."""
    assert_dev_only(target_chrom)
    t_norm = norm_chrom(target_chrom)
    buf: list[str] = []
    found = False
    with gzip.open(fasta_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if found:
                    break
                hdr_c = norm_chrom(line[1:].strip().split()[0])
                if hdr_c == t_norm:
                    found = True
                continue
            if found:
                buf.append(line.strip())
    if not found:
        raise ValueError(f"Chromosome {t_norm} not found in {fasta_path}")
    return BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()


def _build_single_chrom_gencode(target_chrom: str, chrom_len: int) -> tuple[np.ndarray, np.ndarray]:
    """Single-chrom `is_cds` (bool) and `gene_strand` (uint8: 0=none, 1='+', 2='-', 3=both)."""
    assert_dev_only(target_chrom)
    t_norm = norm_chrom(target_chrom)
    is_cds = np.zeros(chrom_len, dtype=bool)
    g_mask = np.zeros(chrom_len, dtype=np.uint8)
    with gzip.open(GENCODE_GTF, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            ch = ag.extract_dev_chrom_from_line(line, 0)
            if ch != t_norm:
                continue
            parts = line.split("\t", 8)
            if len(parts) < 7:
                continue
            feat = parts[2]
            if feat == "CDS":
                st = max(0, int(parts[3]) - 1)
                en = min(chrom_len, int(parts[4]))
                if en > st:
                    is_cds[st:en] = True
            elif feat == "gene":
                st = max(0, int(parts[3]) - 1)
                en = min(chrom_len, int(parts[4]))
                if en > st:
                    bit = np.uint8(1) if parts[6] == "+" else (np.uint8(2) if parts[6] == "-" else np.uint8(0))
                    if bit:
                        g_mask[st:en] |= bit
    return is_cds, g_mask


def _load_metadata_and_reconcile() -> tuple[dict, dict, dict, dict, dict]:
    """Load PCAWG sample sheet & descriptive SBS7 tables (NOT used to select UV donors!)."""
    aliquot_to_info: dict[str, tuple[str, str, str]] = {}
    spec_to_info: dict[str, tuple[str, str, str]] = {}
    with open(PCAWG_DIR / "pcawg_sample_sheet.tsv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            proj = r["dcc_project_code"]
            if proj in ("MELA-AU", "SKCM-US") or "MELA" in proj or "SKCM" in proj:
                info = (r["icgc_donor_id"], proj, r.get("donor_wgs_exclusion_white_gray", ""))
                aliquot_to_info[r["aliquot_id"]] = info
                spec_to_info[r["icgc_specimen_id"]] = info

    pcawg_sbs7: dict[str, dict] = {}
    pcawg_sig_by_proj = Counter()
    with open(PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["Cancer Types"] != "Skin-Melanoma":
                continue
            sp = r["Sample Names"]
            s7 = sum(float(r[k]) for k in ("SBS7a", "SBS7b", "SBS7c", "SBS7d"))
            tot = sum(float(v) for k, v in r.items() if k.startswith("SBS") and v)
            did, proj, wg = spec_to_info.get(sp, (sp, "UNKNOWN", ""))
            pcawg_sig_by_proj[proj] += 1
            if s7 >= 1000.0 and tot > 0 and s7 / tot >= 0.50:
                pcawg_sig_by_proj[f"{proj}_sbs7_uv"] += 1
            prev = pcawg_sbs7.get(did)
            if prev is None or s7 > prev["sbs7"]:
                pcawg_sbs7[did] = {"specimen": sp, "proj": proj, "wg": wg, "sbs7": s7, "sbs7_frac": (s7 / tot) if tot else 0.0}

    np_sbs7: dict[str, dict] = {}
    np_sig_counts = Counter()
    with open(NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            ct = r["Cancer Types"]
            if ct == "Eye-Melanoma":
                np_sig_counts["eye_melanoma"] += 1
                continue
            if ct != "Skin-Melanoma":
                continue
            np_sig_counts["skin_melanoma"] += 1
            sn = r["Sample Names"]
            s7 = sum(float(r[k]) for k in ("SBS7a", "SBS7b", "SBS7c", "SBS7d"))
            tot = sum(float(v) for k, v in r.items() if k.startswith("SBS") and v)
            np_sbs7[sn] = {"sbs7": s7, "sbs7_frac": (s7 / tot) if tot else 0.0}

    meta = {
        "pcawg_sig_by_project": dict(pcawg_sig_by_proj),
        "nonpcawg_sig_counts": dict(np_sig_counts),
        "note": "SBS7 metadata is descriptive only; donor inclusion uses strictly CC-independent DEV non-CC TC->TT metrics.",
    }
    return aliquot_to_info, pcawg_sbs7, np_sbs7, spec_to_info, meta


def _parse_all_melanoma_dev_calls(aliquot_to_info: dict) -> tuple[dict, dict, dict, dict, dict]:
    """Stream PCAWG & non-PCAWG mixed files with line-level DEV exclusion BEFORE full parsing."""
    raw_p: dict[str, dict[str, tuple]] = defaultdict(lambda: defaultdict(_new_buf))
    raw_n: dict[str, dict[str, tuple]] = defaultdict(lambda: defaultdict(_new_buf))
    callability_p: dict[str, dict[str, tuple]] = defaultdict(lambda: defaultdict(lambda: (array.array("I"), array.array("H"), array.array("H"), array.array("B"))))
    p_proj_seen = Counter()
    p_donor_projs: dict[str, set[str]] = defaultdict(set)
    p_donor_wg: dict[str, set[str]] = defaultdict(set)
    stats_c = Counter()

    # 1. PCAWG MAF
    maf_path = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    n_p_skip = 0
    with gzip.open(maf_path, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        i_chr, i_st, i_en = ix["Chromosome"], ix["Start_position"], ix["End_position"]
        i_vt, i_ref, i_alt = ix["Variant_Type"], ix["Reference_Allele"], ix["Tumor_Seq_Allele2"]
        i_tsb, i_proj, i_did = ix["Tumor_Sample_Barcode"], ix["Project_Code"], ix["Donor_ID"]
        i_nc, i_ta, i_tr = ix["i_NumCallers"], ix["t_alt_count"], ix["t_ref_count"]
        for line in fh:
            chrom = ag.extract_dev_chrom_from_line(line, i_chr)
            if chrom is None:
                n_p_skip += 1
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[i_proj] != "Skin-Melanoma":
                continue
            info = aliquot_to_info.get(parts[i_tsb])
            if info is not None:
                did, dcc_proj, wg = info
            else:
                did, dcc_proj, wg = parts[i_did], "UNMAPPED", ""
            p_proj_seen[dcc_proj] += 1
            p_donor_projs[did].add(dcc_proj)
            if wg:
                p_donor_wg[did].add(wg)
            st1, en1 = int(parts[i_st]), int(parts[i_en])
            vt = parts[i_vt].upper()
            ref, alt = parts[i_ref].upper(), parts[i_alt].upper()
            st0, en0 = (st1, st1) if vt == "INS" else (st1 - 1, en1)
            code = _encode_call(ref, alt, vt, keep_dnp=True)
            sts, ens, cds = raw_p[did][chrom]
            sts.append(st0)
            ens.append(max(st0 + 1, en0))
            cds.append(code)
            stats_c[f"pcawg_raw_{vt}"] += 1
            if code in (8, 9):  # C->T or G->A SNP: store callability metadata
                c_st, c_ta, c_tr, c_nc = callability_p[did][chrom]
                c_st.append(st0)
                c_ta.append(min(65535, int(parts[i_ta]) if parts[i_ta].isdigit() else 0))
                c_tr.append(min(65535, int(parts[i_tr]) if parts[i_tr].isdigit() else 0))
                c_nc.append(min(255, int(parts[i_nc]) if parts[i_nc].isdigit() else 0))

    # 2. non-PCAWG WGS_Other
    np_path = NONPCAWG_DIR / "WGS_Other.20180413.simple.gz"
    n_n_skip = 0
    with gzip.open(np_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            chrom = ag.extract_dev_chrom_from_line(line, 5)
            if chrom is None:
                n_n_skip += 1
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            if parts[0] == "Eye-Melanoma":
                stats_c["nonpcawg_eye_melanoma_rows_skipped"] += 1
                continue
            if parts[0] != "Skin-Melanoma":
                continue
            if parts[3] != "GRCh37":
                stats_c["nonpcawg_non_grch37_skipped"] += 1
                continue
            sn = parts[1]
            vt = parts[4].upper()
            st1, en1 = int(parts[6]), int(parts[7])
            ref, alt = parts[8].upper(), parts[9].upper()
            st0, en0 = (st1, st1) if vt == "INS" else (st1 - 1, en1)
            code = _encode_call(ref, alt, vt, keep_dnp=False)
            sts, ens, cds = raw_n[sn][chrom]
            sts.append(st0)
            ens.append(max(st0 + 1, en0))
            cds.append(code)
            stats_c[f"nonpcawg_raw_{vt}"] += 1

    reconcile = {
        "pcawg_maf_non_dev_rows_skipped": n_p_skip,
        "nonpcawg_non_dev_rows_skipped": n_n_skip,
        "pcawg_maf_donors_total": len(raw_p),
        "pcawg_maf_donors_by_dcc_project": dict(Counter(tuple(sorted(v))[0] for v in p_donor_projs.values())),
        "pcawg_maf_donors_by_wg_flag": dict(Counter(tuple(sorted(v))[0] if v else "NONE" for v in p_donor_wg.values())),
        "pcawg_maf_rows_by_dcc_project": dict(p_proj_seen),
        "nonpcawg_skin_melanoma_samples_total": len(raw_n),
        "raw_counts": dict(stats_c),
    }
    return raw_p, raw_n, callability_p, reconcile, {"pcawg_maf": maf_path, "nonpcawg": np_path}


def _dedup_all_dev_donors(raw_p: dict, raw_n: dict, thresh: float = 0.05) -> tuple[set[str], set[str], dict]:
    """Full within-PCAWG, PCAWG-vs-nonPCAWG, and within-nonPCAWG dedup using ALL 11 DEV chroms."""
    def _sketch(raw_dict: dict, label: str) -> tuple[dict[str, set[int]], dict[str, int], list[str]]:
        sk: dict[str, set[int]] = {}
        tot_snps: dict[str, int] = {}
        no_chr22: list[str] = []
        for did, cmap in raw_dict.items():
            if "chr22" not in cmap or len(cmap["chr22"][0]) == 0:
                no_chr22.append(did)
            s = set()
            n_tot = 0
            for ch, (sts, _, cds) in cmap.items():
                ci = CHROM_TO_I[ch]
                st_a = np.frombuffer(sts, dtype=np.uint32)
                cd_a = np.frombuffer(cds, dtype=np.uint8)
                is_s = (cd_a >= 1) & (cd_a <= 16)
                ps = st_a[is_s].astype(np.uint64)
                cs = (cd_a[is_s] - 1).astype(np.uint64)
                n_tot += int(ps.size)
                # Deterministic 1-in-8 genomic sketch across ALL 11 DEV chroms (zero chr22 blind spot!)
                keep = (ps & 7) == 0
                if np.any(keep):
                    keys = (np.uint64(ci) << 36) | (ps[keep] << 4) | cs[keep]
                    s.update(keys.tolist())
            sk[did] = s
            tot_snps[did] = n_tot
        return sk, tot_snps, sorted(no_chr22)

    p_sk, p_tot, p_no22 = _sketch(raw_p, "PCAWG")
    n_sk, n_tot, n_no22 = _sketch(raw_n, "nonPCAWG")
    dropped_p: set[str] = set()
    dropped_n: set[str] = set()
    matches: list[dict] = []

    # 1. Normalized ID collision check
    norm_p = {_norm_id(d): d for d in p_sk}
    for nd in sorted(n_sk):
        if _norm_id(nd) in norm_p:
            matches.append({"kind": "norm_id_collision", "np": nd, "pcawg": norm_p[_norm_id(nd)]})

    # 2. Within-PCAWG pairwise Jaccard
    p_ord = sorted(p_sk.keys(), key=lambda k: (-p_tot[k], k))
    p_kept: list[str] = []
    for did in p_ord:
        sd = p_sk[did]
        dup = False
        for kid in p_kept:
            sk = p_sk[kid]
            if not sd or not sk:
                continue
            inter = len(sd & sk)
            if inter and (inter / len(sd | sk)) > thresh:
                dropped_p.add(did)
                matches.append({"kind": "pcawg_vs_pcawg", "drop": did, "keep": kid, "jaccard": round(inter / len(sd | sk), 4)})
                dup = True
                break
        if not dup:
            p_kept.append(did)

    # 3. non-PCAWG vs kept PCAWG (keep PCAWG consensus)
    for nid in sorted(n_sk.keys()):
        ns = n_sk[nid]
        if not ns:
            continue
        for pid in p_kept:
            ps = p_sk[pid]
            if not ps:
                continue
            inter = len(ns & ps)
            if inter and (inter / len(ns | ps)) > thresh:
                dropped_n.add(nid)
                matches.append({"kind": "np_vs_pcawg", "drop": nid, "keep": pid, "jaccard": round(inter / len(ns | ps), 4)})
                break

    # 4. Within-non-PCAWG pairwise Jaccard
    n_ord = sorted([k for k in n_sk if k not in dropped_n], key=lambda k: (-n_tot[k], k))
    n_kept: list[str] = []
    for nid in n_ord:
        ns = n_sk[nid]
        dup = False
        for kid in n_kept:
            ks = n_sk[kid]
            if not ns or not ks:
                continue
            inter = len(ns & ks)
            if inter and (inter / len(ns | ks)) > thresh:
                dropped_n.add(nid)
                matches.append({"kind": "np_vs_np", "drop": nid, "keep": kid, "jaccard": round(inter / len(ns | ks), 4)})
                dup = True
                break
        if not dup:
            n_kept.append(nid)

    report = {
        "sketch_rule": "1-in-8 deterministic pos&7==0 across ALL 11 DEV chroms, Jaccard > 0.05",
        "pcawg_missing_chr22": p_no22,
        "nonpcawg_missing_chr22": n_no22,
        "dropped_pcawg": sorted(dropped_p),
        "dropped_nonpcawg": sorted(dropped_n),
        "n_matches": len(matches),
        "matches": matches,
    }
    return dropped_p, dropped_n, report


def _compute_cc_independent_uv_lock(raw_p: dict, raw_n: dict, pcawg_sbs7: dict, np_sbs7: dict) -> tuple[dict, dict, dict]:
    """Compute strictly CC-independent UV burden by streaming hg19 ONE chromosome at a time."""
    counts_p = defaultdict(lambda: [0, 0, 0, 0])  # [tc_ct, tc_cn, all_noncc_cn, all_noncc_snv]
    counts_n = defaultdict(lambda: [0, 0, 0, 0])

    for ch in DEV_CHROMS:
        sb = _load_single_chrom_fasta(HG19_FA, ch)
        L = sb.size
        for raw_d, dest in ((raw_p, counts_p), (raw_n, counts_n)):
            for did, cmap in raw_d.items():
                buf = cmap.get(ch)
                if buf is None or len(buf[0]) == 0:
                    continue
                st_a = np.frombuffer(buf[0], dtype=np.uint32).astype(np.int64)
                cd_a = np.frombuffer(buf[2], dtype=np.uint8)
                is_snp = (cd_a >= 1) & (cd_a <= 16) & (st_a >= 2) & (st_a + 2 < L)
                if not np.any(is_snp):
                    continue
                ps = st_a[is_snp]
                cm = cd_a[is_snp] - 1
                rc, ac = cm >> 2, cm & 3
                ref_ok = (sb[ps] == rc) & (rc != ac)
                if not np.any(ref_ok):
                    continue
                ps, rc, ac = ps[ref_ok], rc[ref_ok], ac[ref_ok]
                up_p, dn_p = sb[ps - 1], sb[ps + 1]
                # Exclude ANY SNP in a CC or GG dinucleotide on either strand!
                in_cc_or_gg = (
                    ((rc == 1) & ((up_p == 1) | (dn_p == 1)))
                    | ((rc == 2) & ((up_p == 2) | (dn_p == 2)))
                    | ((rc != 1) & (rc != 2) & (((up_p == 1) & (dn_p == 1)) | ((up_p == 2) & (dn_p == 2))))
                )
                non_cc = ~in_cc_or_gg
                d_cnt = dest[did]
                d_cnt[3] += int(np.sum(non_cc))

                c_sel = non_cc & (rc == 1)
                if np.any(c_sel):
                    pc, acc = ps[c_sel], ac[c_sel]
                    d_cnt[2] += pc.size
                    tc = (sb[pc - 1] == 3)
                    d_cnt[1] += int(np.sum(tc))
                    d_cnt[0] += int(np.sum(tc & (acc == 3)))

                g_sel = non_cc & (rc == 2)
                if np.any(g_sel):
                    pg, acg = ps[g_sel], ac[g_sel]
                    d_cnt[2] += pg.size
                    tc = (sb[pg + 1] == 0)
                    d_cnt[1] += int(np.sum(tc))
                    d_cnt[0] += int(np.sum(tc & (acg == 0)))
        del sb
        gc.collect()

    def _lock(cnt_map: dict, sbs_map: dict) -> tuple[dict[str, dict], dict]:
        kept: dict[str, dict] = {}
        xtab = Counter()
        for did, (tc_ct, tc_cn, all_cn, all_snv) in cnt_map.items():
            r_tc = (tc_ct / tc_cn) if tc_cn > 0 else 0.0
            r_all = (tc_ct / all_snv) if all_snv > 0 else 0.0
            uv_cc_ind = (
                tc_ct >= MIN_DEV_NONCC_TC_CT
                and r_tc >= MIN_NONCC_TC_CT_OVER_TC_CN
                and r_all >= MIN_NONCC_TC_CT_OVER_ALL_CN
            )
            sm = sbs_map.get(did, {})
            sbs_uv = (sm.get("sbs7", 0.0) >= 1000.0 and sm.get("sbs7_frac", 0.0) >= 0.50)
            xtab[f"ccind_{int(uv_cc_ind)}_sbs7_{int(sbs_uv)}"] += 1
            if uv_cc_ind:
                kept[did] = {
                    "n_noncc_tc_ct": int(tc_ct),
                    "n_noncc_tc_cn": int(tc_cn),
                    "n_noncc_all_snv": int(all_snv),
                    "tc_ct_over_tc_cn": round(r_tc, 4),
                    "tc_ct_over_all_noncc_snv": round(r_all, 4),
                    "sbs7_desc": round(float(sm.get("sbs7", 0.0)), 1),
                    "sbs7_frac_desc": round(float(sm.get("sbs7_frac", 0.0)), 4),
                }
        return kept, dict(xtab)

    kp, xp = _lock(counts_p, pcawg_sbs7)
    kn, xn = _lock(counts_n, np_sbs7)
    report = {
        "criterion": {
            "min_dev_noncc_tc_ct": MIN_DEV_NONCC_TC_CT,
            "min_tc_ct_over_tc_cn": MIN_NONCC_TC_CT_OVER_TC_CN,
            "min_tc_ct_over_all_noncc_snv": MIN_NONCC_TC_CT_OVER_ALL_CN,
            "excludes_all_cc_and_gg_contexts": True,
        },
        "pcawg_kept": len(kp),
        "pcawg_crosstab_vs_sbs7": xp,
        "nonpcawg_kept": len(kn),
        "nonpcawg_crosstab_vs_sbs7": xn,
    }
    return kp, kn, report


def _classify_snv_hg19(seq_b: np.ndarray, pos: int, ref_code: int, alt_code: int) -> tuple[int, int, int, int] | None:
    if pos < 3 or pos + 3 >= seq_b.size:
        return None
    if ref_code == 1 and alt_code == 3:
        bm1, b0, b1, b2 = seq_b[pos - 1], seq_b[pos], seq_b[pos + 1], seq_b[pos + 2]
        if b0 == 1 and b1 == 1:
            if bm1 == 0 and b2 == 0:
                return (MOTIF_ACCA, 0, pos, 0)
            if bm1 == 2 and b2 == 0:
                return (MOTIF_GCCA, 0, pos, 0)
            if bm1 == 0 and b2 == 2:
                return (MOTIF_ACCG, 0, pos, 0)
        bm2, bm1, b0, b1 = seq_b[pos - 2], seq_b[pos - 1], seq_b[pos], seq_b[pos + 1]
        if bm1 == 1 and b0 == 1:
            if bm2 == 0 and b1 == 0:
                return (MOTIF_ACCA, 0, pos - 1, 1)
            if bm2 == 2 and b1 == 0:
                return (MOTIF_GCCA, 0, pos - 1, 1)
            if bm2 == 0 and b1 == 2:
                return (MOTIF_ACCG, 0, pos - 1, 1)
    elif ref_code == 2 and alt_code == 0:
        bm1, b0, b1, b2 = seq_b[pos - 1], seq_b[pos], seq_b[pos + 1], seq_b[pos + 2]
        if b0 == 2 and b1 == 2:
            if bm1 == 3 and b2 == 3:
                return (MOTIF_ACCA, 1, pos, 1)
            if bm1 == 3 and b2 == 1:
                return (MOTIF_GCCA, 1, pos, 1)
            if bm1 == 1 and b2 == 3:
                return (MOTIF_ACCG, 1, pos, 1)
        bm2, bm1, b0, b1 = seq_b[pos - 2], seq_b[pos - 1], seq_b[pos], seq_b[pos + 1]
        if bm1 == 2 and b0 == 2:
            if bm2 == 3 and b1 == 3:
                return (MOTIF_ACCA, 1, pos - 1, 0)
            if bm2 == 3 and b1 == 1:
                return (MOTIF_GCCA, 1, pos - 1, 0)
            if bm2 == 1 and b1 == 3:
                return (MOTIF_ACCG, 1, pos - 1, 0)
    return None


def _run_synthetic_strand_unit_check() -> dict:
    rng = np.random.default_rng(7)
    tmpl = load_mouse_templates()[6]
    P_m = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss")
    w_conj = tmpl["w12"].conj()
    results = {}
    t_base = np.arange(148, dtype=np.float64) - 73.5
    for target_phi_deg in (0.0, 90.0, -90.0, 180.0):
        phi_rad = np.radians(target_phi_deg)
        n = 4000
        p_s = 0.5 + 0.15 * np.cos(2.0 * np.pi * F0 * t_base + phi_rad)
        is_s = rng.random((n, 148)) < p_s[None, :]
        wins = np.where(is_s, rng.choice([1, 2], size=(n, 148)), rng.choice([0, 3], size=(n, 148))).astype(np.uint8)
        wins[:, 72:76] = [0, 1, 1, 0]
        strands = rng.integers(0, 2, size=n, dtype=np.uint8)
        stored = wins.copy()
        neg = strands == 1
        stored[neg] = 3 - wins[neg, ::-1]
        re_ori = stored.copy()
        re_ori[neg] = 3 - stored[neg, ::-1]
        z_ori = proj_gls_batch(re_ori, P_m, [w_conj])[0][:, F0_IDX]
        z_unori = proj_gls_batch(stored, P_m, [w_conj])[0][:, F0_IDX]
        phi_ori = float(np.degrees(np.arctan2(z_ori.mean().imag, z_ori.mean().real)))
        err = abs(((phi_ori - target_phi_deg + 180.0) % 360.0) - 180.0)
        results[f"phi_{int(target_phi_deg)}"] = {
            "recovered_phi_deg": round(phi_ori, 2),
            "phase_err_deg": round(err, 2),
            "amp_oriented": round(float(abs(z_ori.mean())), 5),
            "amp_unoriented": round(float(abs(z_unori.mean())), 5),
        }
    ok = (
        all(v["phase_err_deg"] < 8.0 for v in results.values())
        and results["phi_90"]["amp_unoriented"] < 0.25 * results["phi_90"]["amp_oriented"]
    )
    return {"pass": bool(ok), "cases": results}


def _stream_extract_and_project(
    raw_p: dict,
    raw_n: dict,
    callability_p: dict,
    uv_p: dict,
    uv_n: dict,
    donor_id_map: dict[str, int],
    lo: LiftOver,
) -> tuple[dict, dict, dict, dict, dict]:
    """Pass 3: Stream ONE chrom at a time across hg19/hg38/masks/GENCODE/projection (< 4 GB RSS)."""
    rcca_parts = defaultdict(list)
    accg_parts = defaultdict(list)
    tand_parts = defaultdict(list)
    qc = Counter()
    band_ke: dict[tuple[int, int], list[np.ndarray]] = defaultdict(list)
    callability_stats = {0: [], 1: []}  # y -> list of (t_alt, t_ref, num_callers) for PCAWG

    for ch in DEV_CHROMS:
        assert_dev_only(ch)
        ci = CHROM_TO_I[ch]
        print(f"    [chr {ch}] Loading single-chrom hg19/hg38/masks/GENCODE (RSS={_rss_gb():.2f}G)...", flush=True)
        sb19 = _load_single_chrom_fasta(HG19_FA, ch)
        sb38 = _load_single_chrom_fasta(HG38_FA, ch)
        w148 = build_win148_mask_single_chrom(ch, sb38, UMAP_BED, RMSK_TXT, TRF_TXT)
        is_cds, g_mask = _build_single_chrom_gencode(ch, sb38.size)
        motif_idx_c = build_chrom_motif_index(sb38, w148)

        ch_rcca_rows: list[tuple] = []
        ch_accg_rows: list[tuple] = []
        ch_tand_rows: list[tuple] = []

        for cohort_label, cohort_int, raw_d, uv_map in (
            ("PCAWG", 0, raw_p, uv_p),
            ("nonPCAWG", 1, raw_n, uv_n),
        ):
            for d_name in sorted(uv_map.keys()):
                buf = raw_d.get(d_name, {}).get(ch)
                if buf is None or len(buf[0]) == 0:
                    continue
                did = donor_id_map.setdefault(f"{cohort_label}:{d_name}", len(donor_id_map))
                st_a = np.frombuffer(buf[0], dtype=np.uint32).astype(np.int64)
                en_a = np.frombuffer(buf[1], dtype=np.uint32).astype(np.int64)
                cd_a = np.frombuffer(buf[2], dtype=np.uint8)
                ord_i = np.lexsort((en_a, st_a))
                st_a, en_a, cd_a = st_a[ord_i], en_a[ord_i], cd_a[ord_i]
                n_r = st_a.size

                # Build callability lookup for PCAWG SNPs on this chrom
                cab_map = {}
                if cohort_int == 0:
                    cb = callability_p.get(d_name, {}).get(ch)
                    if cb is not None:
                        c_st = np.frombuffer(cb[0], dtype=np.uint32)
                        c_ta = np.frombuffer(cb[1], dtype=np.uint16)
                        c_tr = np.frombuffer(cb[2], dtype=np.uint16)
                        c_nc = np.frombuffer(cb[3], dtype=np.uint8)
                        for j in range(c_st.size):
                            cab_map[int(c_st[j])] = (int(c_ta[j]), int(c_tr[j]), int(c_nc[j]))

                # Fast neighbor interval checks
                pref_max_end = np.maximum.accumulate(en_a)
                suf_min_start = np.minimum.accumulate(st_a[::-1])[::-1]

                # Diagnostic split CC->TT SNP pair count
                if n_r > 1:
                    cp = (cd_a[:-1] == 8) & (cd_a[1:] == 8) & (st_a[1:] == st_a[:-1] + 1)
                    gp = (cd_a[:-1] == 9) & (cd_a[1:] == 9) & (st_a[1:] == st_a[:-1] + 1)
                    qc[f"{cohort_label}_split_cc_tt_pairs"] += int(np.sum(cp | gp))

                # Mut-centered ±2 bp mask (legacy sensitivity flag)
                nbr_l = np.zeros(n_r, dtype=bool)
                nbr_l[1:] = pref_max_end[:-1] > (st_a[1:] - 2)
                nbr_r = np.zeros(n_r, dtype=bool)
                nbr_r[:-1] = st_a[1:] < (en_a[:-1] + 2)
                mut_has_nbr = nbr_l | nbr_r

                cand_idx = np.nonzero((cd_a == 8) | (cd_a == 9))[0]
                d_rcca, d_accg, d_tand = [], [], []
                for i in cand_idx.tolist():
                    st0 = int(st_a[i])
                    if st0 < 3 or st0 + 3 >= sb19.size:
                        continue
                    cm = int(cd_a[i]) - 1
                    rc_c, ac_c = cm >> 2, cm & 3
                    if sb19[st0] != rc_c:
                        qc[f"{cohort_label}_hg19_ref_mismatch"] += 1
                        continue
                    cls = _classify_snv_hg19(sb19, st0, rc_c, ac_c)
                    if cls is None:
                        continue
                    motif, strand, p0_19, y = cls
                    # PAIR-CENTERED ±2 bp exclusion (`Steer 86`): checks [p0_19 - 2, p0_19 + 4)
                    # symmetrically around the CC pair (excluding self at index i!).
                    pair_lo = p0_19 - 2
                    pair_hi = p0_19 + 4
                    pair_has_nbr = False
                    if i > 0 and pref_max_end[i - 1] > pair_lo:
                        pair_has_nbr = True
                    if not pair_has_nbr and i + 1 < n_r and suf_min_start[i + 1] < pair_hi:
                        pair_has_nbr = True
                    if pair_has_nbr:
                        qc[f"{cohort_label}_excl_pair_centered_2bp"] += 1
                        continue
                    mut_nbr_flag = int(bool(mut_has_nbr[i]))

                    h0 = lo.convert_coordinate(ch, p0_19)
                    h1 = lo.convert_coordinate(ch, p0_19 + 1)
                    if not h0 or not h1 or len(h0) != 1 or len(h1) != 1:
                        qc[f"{cohort_label}_liftover_fail"] += 1
                        continue
                    c0, x0, s0, _ = h0[0]
                    c1, x1, s1, _ = h1[0]
                    if c0 != ch or c1 != ch or s0 != "+" or s1 != "+" or x1 != x0 + 1:
                        qc[f"{cohort_label}_liftover_fail"] += 1
                        continue
                    if x0 < 80 or x0 >= sb38.size - 80 or not w148[x0]:
                        qc[f"{cohort_label}_masked_win148"] += 1
                        continue
                    c4 = sb38[x0 - 1 : x0 + 3]
                    ok4 = (
                        (motif == MOTIF_ACCA and strand == 0 and c4[0] == 0 and c4[1] == 1 and c4[2] == 1 and c4[3] == 0)
                        or (motif == MOTIF_ACCA and strand == 1 and c4[0] == 3 and c4[1] == 2 and c4[2] == 2 and c4[3] == 3)
                        or (motif == MOTIF_GCCA and strand == 0 and c4[0] == 2 and c4[1] == 1 and c4[2] == 1 and c4[3] == 0)
                        or (motif == MOTIF_GCCA and strand == 1 and c4[0] == 3 and c4[1] == 2 and c4[2] == 2 and c4[3] == 1)
                        or (motif == MOTIF_ACCG and strand == 0 and c4[0] == 0 and c4[1] == 1 and c4[2] == 1 and c4[3] == 2)
                        or (motif == MOTIF_ACCG and strand == 1 and c4[0] == 1 and c4[1] == 2 and c4[2] == 2 and c4[3] == 3)
                    )
                    if not ok4:
                        qc[f"{cohort_label}_hg38_4mer_mismatch"] += 1
                        continue

                    if motif in (MOTIF_ACCA, MOTIF_GCCA):
                        d_rcca.append((x0, strand, motif, y, mut_nbr_flag))
                        if cohort_int == 0:
                            d_tand.append((x0, strand, motif, y, 0))
                            if st0 in cab_map:
                                callability_stats[y].append(cab_map[st0])
                    else:
                        d_accg.append((x0, strand, motif, y, mut_nbr_flag))

                # PCAWG pair-centered DNP CC->TT / GG->AA
                if cohort_int == 0:
                    dnp_idx = np.nonzero((cd_a == CODE_DNP_CCTT) | (cd_a == CODE_DNP_GGAA))[0]
                    for i in dnp_idx.tolist():
                        st0 = int(st_a[i])
                        if st0 < 3 or st0 + 4 >= sb19.size:
                            continue
                        pair_lo, pair_hi = st0 - 2, st0 + 4
                        if (i > 0 and pref_max_end[i - 1] > pair_lo) or (i + 1 < n_r and suf_min_start[i + 1] < pair_hi):
                            continue
                        is_cc = (int(cd_a[i]) == CODE_DNP_CCTT)
                        c4_19 = sb19[st0 - 1 : st0 + 3]
                        motif, strand = -1, -1
                        if is_cc and c4_19[1] == 1 and c4_19[2] == 1:
                            if c4_19[0] == 0 and c4_19[3] == 0:
                                motif, strand = MOTIF_ACCA, 0
                            elif c4_19[0] == 2 and c4_19[3] == 0:
                                motif, strand = MOTIF_GCCA, 0
                        elif (not is_cc) and c4_19[1] == 2 and c4_19[2] == 2:
                            if c4_19[0] == 3 and c4_19[3] == 3:
                                motif, strand = MOTIF_ACCA, 1
                            elif c4_19[0] == 3 and c4_19[3] == 1:
                                motif, strand = MOTIF_GCCA, 1
                        if motif < 0:
                            continue
                        h0 = lo.convert_coordinate(ch, st0)
                        h1 = lo.convert_coordinate(ch, st0 + 1)
                        if not h0 or not h1 or len(h0) != 1 or len(h1) != 1:
                            continue
                        c0, x0, s0, _ = h0[0]
                        c1, x1, s1, _ = h1[0]
                        if c0 != ch or c1 != ch or s0 != "+" or s1 != "+" or x1 != x0 + 1:
                            continue
                        if x0 < 80 or x0 >= sb38.size - 80 or not w148[x0]:
                            continue
                        d_tand.append((x0, strand, motif, 2, 1))
                        qc["pcawg_rcca_dnp_cctt_valid"] += 1

                # Outcome-blind greedy thinning within (donor, chrom) at D_min = 200 bp
                def _thin(lst, dest, is_tand=False):
                    if not lst:
                        return
                    by_p = {}
                    for rw in lst:
                        by_p.setdefault(rw[0], rw)
                    ps = np.array(sorted(by_p.keys()), dtype=np.int64)
                    kp = greedy_thin_positions(ps, min_dist=200, seed=1000 + did * 31 + ci)
                    for p0 in kp.tolist():
                        rw = by_p[p0]
                        strd, mtf, yv, extra = rw[1], rw[2], rw[3], rw[4]
                        cds_f = int(is_cds[p0] or is_cds[p0 + 1])
                        gm = int(g_mask[p0])  # 0=intergenic, 1='+', 2='-', 3=both
                        if gm == 1:
                            tx_s = 1 if strd == 0 else 2
                        elif gm == 2:
                            tx_s = 2 if strd == 0 else 1
                        elif gm == 3:
                            tx_s = 3  # ambiguous overlapping genes separated from intergenic!
                        else:
                            tx_s = 0
                        k8 = sb38[p0 - 3 : p0 + 5] if strd == 0 else (3 - sb38[p0 - 3 : p0 + 5][::-1])
                        six_id = mtf * 16 + int(k8[1]) * 4 + int(k8[6])
                        eight_id = mtf * 256 + int(k8[0]) * 64 + int(k8[1]) * 16 + int(k8[6]) * 4 + int(k8[7])
                        dest.append((ci, p0, strd, mtf, yv, did, cohort_int, cds_f, tx_s, six_id, eight_id, extra))

                _thin(d_rcca, ch_rcca_rows)
                _thin(d_accg, ch_accg_rows)
                if cohort_int == 0:
                    _thin(d_tand, ch_tand_rows, is_tand=True)

        # Compute cross-donor locus recurrence strictly on this chrom (`Steer 86`)
        def _pack_and_project(rows, dest_dict, do_proj=True, do_band=False):
            if not rows:
                return
            arr = {
                "chrom_i": np.array([r[0] for r in rows], dtype=np.int32),
                "p0": np.array([r[1] for r in rows], dtype=np.int64),
                "strand": np.array([r[2] for r in rows], dtype=np.uint8),
                "motif": np.array([r[3] for r in rows], dtype=np.uint8),
                "y": np.array([r[4] for r in rows], dtype=np.uint8),
                "donor_id": np.array([r[5] for r in rows], dtype=np.int32),
                "cohort": np.array([r[6] for r in rows], dtype=np.uint8),
                "is_cds": np.array([r[7] for r in rows], dtype=np.uint8),
                "tx_strand": np.array([r[8] for r in rows], dtype=np.uint8),
                "sixmer_id": np.array([r[9] for r in rows], dtype=np.int32),
                "eightmer_id": np.array([r[10] for r in rows], dtype=np.int32),
                "extra": np.array([r[11] for r in rows], dtype=np.uint8),
                "block_id": np.array([r[0] * 1_000_000 + (r[1] // 10_000) for r in rows], dtype=np.int64),
            }
            # Exact cross-donor recurrence at anchor p0
            _, inv_p, cnt_p = np.unique(arr["p0"], return_inverse=True, return_counts=True)
            arr["locus_recurrence"] = cnt_p[inv_p].astype(np.int32)

            if do_band:
                for d_max in (500, 1500):
                    for m_id in (MOTIF_ACCA, MOTIF_GCCA):
                        sel = arr["motif"] == m_id
                        if np.any(sel):
                            ip, is_ = motif_idx_c[m_id]
                            _, _, ke = sample_local_twins(arr["p0"][sel], arr["strand"][sel], ip, is_, k_twins=8, d_min=200, d_max=d_max, seed=42 + ci)
                            band_ke[(d_max, m_id)].append(ke)

            if do_proj:
                pr = project_events_with_twins(
                    {ch: sb38}, {ch: motif_idx_c}, np.zeros(arr["p0"].size, dtype=np.int32), [ch],
                    arr["p0"], arr["strand"], arr["motif"], mask_radius=6, k_twins=8, d_min=200, d_max=1500, seed=42 + ci * 7,
                )
                wins = extract_oriented_148(sb38, arr["p0"], arr["strand"])
                arr["comp4"] = compute_raw_comp4(wins)
                arr["simple2"] = compute_simple_dinuc_periodicity(wins)
                arr["d_r12_m6"] = pr["d_r12"]
                arr["d_ww_m6"] = pr["d_ww"]
                arr["z_ev_r12_m6"] = pr["z_ev_r12"]
                arr["k_eff_m6"] = pr["k_eff"]
                arr["kept_m6"] = pr["kept"]

            for k, v in arr.items():
                dest_dict[k].append(v)

        _pack_and_project(ch_rcca_rows, rcca_parts, do_proj=True, do_band=True)
        _pack_and_project(ch_accg_rows, accg_parts, do_proj=True, do_band=False)
        _pack_and_project(ch_tand_rows, tand_parts, do_proj=False, do_band=False)

        del sb19, sb38, w148, is_cds, g_mask, motif_idx_c, ch_rcca_rows, ch_accg_rows, ch_tand_rows
        gc.collect()

    rcca = {k: np.concatenate(v) for k, v in rcca_parts.items()}
    accg = {k: np.concatenate(v) for k, v in accg_parts.items()}
    tand = {k: np.concatenate(v) for k, v in tand_parts.items()}
    rcca["mut_centered_nbr"] = rcca.pop("extra")
    accg["mut_centered_nbr"] = accg.pop("extra")
    tand["is_tandem"] = tand.pop("extra")

    band_diag = {}
    for d_max in (500, 1500):
        bd = {}
        for m_id, m_nm in ((MOTIF_ACCA, "ACCA"), (MOTIF_GCCA, "GCCA")):
            ke_all = np.concatenate(band_ke[(d_max, m_id)])
            bd[m_nm] = {
                "n": int(ke_all.size),
                "mean_keff": round(float(np.mean(ke_all)), 3),
                "attrition_keff0_pct": round(100.0 * float(np.mean(ke_all == 0)), 2),
                "keff8_pct": round(100.0 * float(np.mean(ke_all == 8)), 2),
            }
        band_diag[f"band_200_{d_max}"] = bd

    # PCAWG callability parity summary (1st-C vs 2nd-C)
    cab_summary = {}
    for yv, nm in ((0, "1stC"), (1, "2ndC")):
        arr_c = np.array(callability_stats[yv], dtype=np.float64)
        if arr_c.size:
            depth = arr_c[:, 0] + arr_c[:, 1]
            vaf = np.where(depth > 0, arr_c[:, 0] / depth, np.nan)
            cab_summary[nm] = {
                "n": int(arr_c.shape[0]),
                "median_depth": round(float(np.median(depth)), 1),
                "median_vaf": round(float(np.nanmedian(vaf)), 4),
                "median_num_callers": round(float(np.median(arr_c[:, 2])), 1),
            }
    qc["pcawg_callability_parity"] = cab_summary
    return rcca, accg, tand, dict(qc), band_diag


def _run_oracles_and_calibrated_null(rcca: dict, accg: dict) -> dict:
    """Steer 87: Calibrated FWL-adjusted null (donor × 6-mer + shared 10 kb block) + Oracles #1, #2, #2b."""
    prim = rcca["kept_m6"] & (rcca["is_cds"] == 0) & (rcca["locus_recurrence"] == 1)
    x2_r = np.column_stack([rcca["d_r12_m6"][prim, F0_IDX].real, rcca["d_r12_m6"][prim, F0_IDX].imag])
    y_r = rcca["y"][prim]
    d_r = rcca["donor_id"][prim]
    m_r = rcca["motif"][prim]
    b_r = rcca["block_id"][prim]
    c_r = rcca["chrom_i"][prim]
    p_r = rcca["p0"][prim]
    s_r = rcca["strand"][prim]
    six_r = rcca["sixmer_id"][prim]
    tx_r = rcca["tx_strand"][prim]
    coh_r = rcca["cohort"][prim]
    c4_r = rcca["comp4"][prim]
    mu4, sd4 = c4_r.mean(0, keepdims=True), np.where(c4_r.std(0, keepdims=True) > 1e-12, c4_r.std(0, keepdims=True), 1.0)
    z4 = (c4_r - mu4) / sd4
    comp12 = np.hstack([z4, z4 ** 2, z4 ** 3])
    X_cov = build_covariate_design(six_r, tx_r, comp12, cohort_id=coh_r)[:, 1:]
    x2_fwl = residualize_within_strata(x2_r, X_cov, d_r, m_r)

    rng = np.random.default_rng(2026)

    # 1. Calibrated REAL-GENOME NULL with donor × 6-mer heterogeneity + shared 10 kb block random effect!
    #    Tests the ACTUAL FWL-adjusted two-way CGM statistic (`Steer 87`).
    #    Fit empirical baseline log-odds by (donor, motif) + 6-mer offset (no sequence predictor!).
    s_key = d_r.astype(np.int64) * 10 + m_r.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=y_r.astype(np.float64), minlength=u_s.size)
    p_s_emp = np.clip((n2_s + 0.5) / (cnt_s + 1.0), 0.05, 0.95)
    logit_s = np.log(p_s_emp / (1.0 - p_s_emp))[s_inv]

    # Shared 10 kb block Gaussian effect sigma_blk = 0.25 (realistic local hotspot heterogeneity)
    u_b, b_inv = np.unique(b_r, return_inverse=True)
    # 200 draws testing asymptotic CGM calibration + 50 draws checking permutation p-value (100 perms)
    n_null = 200
    rej_fwl_asymp = 0
    rej_fwl_perm = 0
    n_perm_check = 50
    for it in range(n_null):
        u_blk = rng.normal(0.0, 0.25, size=u_b.size)[b_inv]
        p_lat = 1.0 / (1.0 + np.exp(-(logit_s + u_blk)))
        ys = (rng.random(y_r.size) < p_lat).astype(np.uint8)
        res = mh_twoway_hotelling(x2_fwl, ys, d_r, m_r, b_r, n_perm=(99 if it < n_perm_check else 0), seed=5000 + it)
        if res["p_asymp_chi2_2df"] <= 0.05:
            rej_fwl_asymp += 1
        if it < n_perm_check and res["p_perm"] <= 0.05:
            rej_fwl_perm += 1
    fpr_fwl_asymp = rej_fwl_asymp / n_null
    fpr_fwl_perm = rej_fwl_perm / n_perm_check

    # 2. Oracle-Fail #1 (1-bp shifted anchor) — reload 1 chrom at a time to stay < 4 GB RSS!
    tmpl = load_mouse_templates()[6]
    P_m = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss")
    w_conj = tmpl["w12"].conj()
    z_ctrl = rcca["z_ev_r12_m6"][prim, F0_IDX] - rcca["d_r12_m6"][prim, F0_IDX]
    z_sh0 = np.empty(y_r.size, dtype=np.complex128)
    z_sh1 = np.empty(y_r.size, dtype=np.complex128)
    for ci, ch in enumerate(DEV_CHROMS):
        msk = c_r == ci
        if not np.any(msk):
            continue
        sb38 = _load_single_chrom_fasta(HG38_FA, ch)
        pm, sm = p_r[msk], s_r[msk]
        p_y0 = pm
        p_y1 = np.where(sm == 0, pm + 1, pm - 1)
        w0 = extract_oriented_148(sb38, p_y0, sm)
        w1 = extract_oriented_148(sb38, p_y1, sm)
        z_sh0[msk] = proj_gls_batch(w0, P_m, [w_conj])[0][:, F0_IDX] - z_ctrl[msk]
        z_sh1[msk] = proj_gls_batch(w1, P_m, [w_conj])[0][:, F0_IDX] - z_ctrl[msk]
        del sb38
        gc.collect()

    tot_phi = float(wrap_deg(float(np.degrees(np.arctan2(np.mean(rcca["d_r12_m6"][prim, F0_IDX].imag),
                                                         np.mean(rcca["d_r12_m6"][prim, F0_IDX].real))))))
    stratum_rows = [np.nonzero(s_inv == j)[0] for j in range(u_s.size) if 0 < n2_s[j] < cnt_s[j]]
    rej_o1, phis_o1, dphis_o1, amps_o1 = 0, [], [], []
    for _ in range(200):
        yp = y_r.copy()
        for rows in stratum_rows:
            yp[rows] = rng.permutation(yp[rows])
        zb = np.where(yp == 1, z_sh1, z_sh0)
        res = mh_twoway_hotelling(np.column_stack([zb.real, zb.imag]), yp, d_r, m_r, b_r, n_perm=0)
        if res["p_asymp_chi2_2df"] <= 0.05:
            rej_o1 += 1
        phis_o1.append(res["phi_deg"])
        dphis_o1.append(wrap_deg(res["phi_deg"] - tot_phi))
        amps_o1.append(res["amp"])
    fpr_o1 = rej_o1 / 200.0

    # 3. Preserve original Oracle-Fail #2 (twinned ACCA + ACCG, unstratified vs stratified)
    kg = accg["kept_m6"] & (accg["is_cds"] == 0) & (accg["locus_recurrence"] == 1)
    acca_s = m_r == MOTIF_ACCA
    x2_d_mix = np.vstack([
        x2_r[acca_s],
        np.column_stack([accg["d_r12_m6"][kg, F0_IDX].real, accg["d_r12_m6"][kg, F0_IDX].imag]),
    ])
    x2_z_mix = np.vstack([
        np.column_stack([rcca["z_ev_r12_m6"][prim][acca_s, F0_IDX].real, rcca["z_ev_r12_m6"][prim][acca_s, F0_IDX].imag]),
        np.column_stack([accg["z_ev_r12_m6"][kg, F0_IDX].real, accg["z_ev_r12_m6"][kg, F0_IDX].imag]),
    ])
    y_mix = np.concatenate([y_r[acca_s], accg["y"][kg]])
    d_mix = np.concatenate([d_r[acca_s], accg["donor_id"][kg]])
    m_mix = np.concatenate([m_r[acca_s], accg["motif"][kg]])
    b_mix = np.concatenate([b_r[acca_s], accg["block_id"][kg]])
    zero_m = np.zeros_like(m_mix)
    p_acca_bar = float(np.mean(y_r[acca_s]))
    p_accg_bar = float(np.mean(accg["y"][kg]))
    p_vec = np.where(m_mix == MOTIF_ACCG, p_accg_bar, p_acca_bar)

    # Also build prospective Oracle-Fail #2b ablation: broken = un-twinned z_ev + unstratified (donor-only);
    # fixed = 4-mer twinned d_r12 + (donor, motif) stratified + FWL adjusted!
    six_mix = np.concatenate([six_r[acca_s], accg["sixmer_id"][kg]])
    tx_mix = np.concatenate([tx_r[acca_s], accg["tx_strand"][kg]])
    coh_mix = np.concatenate([coh_r[acca_s], accg["cohort"][kg]])
    c4_mix = np.vstack([c4_r[acca_s], accg["comp4"][kg]])
    z4m = (c4_mix - c4_mix.mean(0, keepdims=True)) / np.where(c4_mix.std(0, keepdims=True) > 1e-12, c4_mix.std(0, keepdims=True), 1.0)
    X_cov_mix = build_covariate_design(six_mix, tx_mix, np.hstack([z4m, z4m ** 2, z4m ** 3]), cohort_id=coh_mix)[:, 1:]
    x2_d_mix_fwl = residualize_within_strata(x2_d_mix, X_cov_mix, d_mix, m_mix)

    rej_o2_u = rej_o2_s = rej_o2b_u = rej_o2b_f = 0
    for _ in range(200):
        ys = (rng.random(y_mix.size) < p_vec).astype(np.uint8)
        if mh_twoway_hotelling(x2_d_mix, ys, d_mix, zero_m, b_mix, n_perm=0)["p_asymp_chi2_2df"] <= 0.05:
            rej_o2_u += 1
        if mh_twoway_hotelling(x2_d_mix, ys, d_mix, m_mix, b_mix, n_perm=0)["p_asymp_chi2_2df"] <= 0.05:
            rej_o2_s += 1
        if mh_twoway_hotelling(x2_z_mix, ys, d_mix, zero_m, b_mix, n_perm=0)["p_asymp_chi2_2df"] <= 0.05:
            rej_o2b_u += 1
        if mh_twoway_hotelling(x2_d_mix_fwl, ys, d_mix, m_mix, b_mix, n_perm=0)["p_asymp_chi2_2df"] <= 0.05:
            rej_o2b_f += 1

    return {
        "calibrated_fwl_shared_block_null": {
            "n_draws_asymp": n_null,
            "n_draws_perm": n_perm_check,
            "shared_10kb_block_logit_sd": 0.25,
            "fpr_asymp_cgm": round(fpr_fwl_asymp, 4),
            "fpr_within_stratum_perm": round(fpr_fwl_perm, 4),
            "pass": bool(fpr_fwl_asymp <= 0.065 and fpr_fwl_perm <= 0.08),
        },
        "oracle_fail_1_shifted_1bp_anchor": {
            "n_draws": 200,
            "total_event_phi_deg": round(tot_phi, 2),
            "fpr_broken_anchor": round(fpr_o1, 4),
            "mean_amp_broken": round(float(np.mean(amps_o1)), 5),
            "median_abs_phi_deg": round(float(np.median(np.abs(phis_o1))), 2),
            "median_abs_delta_phi_vs_total_deg": round(float(np.median(np.abs(dphis_o1))), 2),
            "pass_gt_25pct": bool(fpr_o1 > 0.25),
        },
        "oracle_fail_2_original_twinned_unstratified_accg": {
            "note": "Preserved verbatim from Pass 26; 4-mer twin subtraction + 11% ACCG attenuates unstratified bias.",
            "n_draws": 200, "n_acca": int(np.sum(acca_s)), "n_accg": int(np.sum(kg)),
            "marginal_p2_acca": round(p_acca_bar, 4), "marginal_p2_accg": round(p_accg_bar, 4),
            "fpr_unstratified_broken": round(rej_o2_u / 200.0, 4),
            "fpr_motif_stratified_fixed": round(rej_o2_s / 200.0, 4),
            "pass_broken_gt_25pct": bool((rej_o2_u / 200.0) > 0.25),
            "pass_fixed_le_6p5pct": bool((rej_o2_s / 200.0) <= 0.065),
        },
        "oracle_fail_2b_prospective_full_ablation_accg": {
            "note": "Prospective paired ablation (Steer 87): un-twinned unstratified z_ev vs full guarded (4-mer twins + motif-stratified + FWL).",
            "n_draws": 200,
            "mean_z_ev_acca": [round(float(x2_z_mix[m_mix == MOTIF_ACCA, 0].mean()), 5), round(float(x2_z_mix[m_mix == MOTIF_ACCA, 1].mean()), 5)],
            "mean_z_ev_accg": [round(float(x2_z_mix[m_mix == MOTIF_ACCG, 0].mean()), 5), round(float(x2_z_mix[m_mix == MOTIF_ACCG, 1].mean()), 5)],
            "fpr_un_twinned_unstrat_broken": round(rej_o2b_u / 200.0, 4),
            "fpr_full_guarded_fixed": round(rej_o2b_f / 200.0, 4),
            "pass_broken_gt_25pct": bool((rej_o2b_u / 200.0) > 0.25),
            "pass_fixed_le_6p5pct": bool((rej_o2b_f / 200.0) <= 0.065),
        },
    }


def main() -> None:
    t0 = time.time()
    # Steer 85: hard lock & pinned split TSV check BEFORE opening any file
    guard_info = ag.enforce_astra_lock("DEV")
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Lock & pinned splits verified.", flush=True)

    aliquot_to_info, pcawg_sbs7, np_sbs7, _, sig_meta = _load_metadata_and_reconcile()
    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Streaming PCAWG & non-PCAWG DEV calls (line-level guard)...", flush=True)
    raw_p, raw_n, callability_p, reconcile, src_paths = _parse_all_melanoma_dev_calls(aliquot_to_info)
    print(f"    PCAWG MAF donors={len(raw_p)} | non-PCAWG Skin-Melanoma samples={len(raw_n)}", flush=True)

    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Deduplicating across ALL 11 DEV chroms...", flush=True)
    drop_p, drop_n, dedup_rep = _dedup_all_dev_donors(raw_p, raw_n, thresh=0.05)
    for d in drop_p:
        raw_p.pop(d, None)
    for d in drop_n:
        raw_n.pop(d, None)

    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Computing CC-independent UV lock (chrom-wise hg19)...", flush=True)
    uv_p, uv_n, uv_rep = _compute_cc_independent_uv_lock(raw_p, raw_n, pcawg_sbs7, np_sbs7)
    print(f"    UV-locked CC-independent: PCAWG={len(uv_p)} | non-PCAWG={len(uv_n)}", flush=True)

    lo = LiftOver(str(CHAIN_19_38))
    donor_id_map: dict[str, int] = {}
    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Pass 3: single-chrom extract, pair-centered ±2bp, lift, mask, project...", flush=True)
    rcca, accg, tand, extract_qc, band_diag = _stream_extract_and_project(raw_p, raw_n, callability_p, uv_p, uv_n, donor_id_map, lo)
    del raw_p, raw_n, callability_p, lo
    gc.collect()

    # Attach donor UV-purity array aligned to donor_id (pure float64, zero object arrays!)
    rev_donor = [k for k, _ in sorted(donor_id_map.items(), key=lambda x: x[1])]
    d_tc_all = np.zeros(len(rev_donor), dtype=np.float64)
    d_tc_cn = np.zeros(len(rev_donor), dtype=np.float64)
    d_sbs7_f = np.zeros(len(rev_donor), dtype=np.float64)
    for idx_d, key in enumerate(rev_donor):
        coh, dnm = key.split(":", 1)
        info = uv_p[dnm] if coh == "PCAWG" else uv_n[dnm]
        d_tc_all[idx_d] = info["tc_ct_over_all_noncc_snv"]
        d_tc_cn[idx_d] = info["tc_ct_over_tc_cn"]
        d_sbs7_f[idx_d] = info["sbs7_frac_desc"]

    # Embed strict non-pickle provenance metadata inside every NPZ!
    emb_meta = {
        "meta_split": np.array("DEV"),
        "meta_schema_version": np.array(ag.EXPECTED_SCHEMA_VERSION),
        "meta_chrom_names": np.array(list(DEV_CHROMS)),
    }
    rcca_path = CACHE_DIR / "rcca_dev.npz"
    accg_path = CACHE_DIR / "accg_dev.npz"
    tand_path = CACHE_DIR / "pcawg_tandem_dev.npz"
    np.savez_compressed(rcca_path, **rcca, donor_tc_over_all=d_tc_all, donor_tc_over_cn=d_tc_cn, donor_sbs7_frac_desc=d_sbs7_f, **emb_meta)
    np.savez_compressed(accg_path, **accg, **emb_meta)
    np.savez_compressed(tand_path, **tand, **emb_meta)

    print(f"[G1v2 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Running synthetic check & calibrated FWL null / oracles...", flush=True)
    synth = _run_synthetic_strand_unit_check()
    oracles = _run_oracles_and_calibrated_null(rcca, accg)
    oracles["synthetic_strand_orientation_check"] = synth

    # Blinded feasibility metrics on PRIMARY cohort (non-CDS, non-recurrent, matched M=6)
    prim = rcca["kept_m6"] & (rcca["is_cds"] == 0) & (rcca["locus_recurrence"] == 1)
    yk, dk, mk = rcca["y"][prim], rcca["donor_id"][prim], rcca["motif"][prim]
    ck, pk, ke_k = rcca["chrom_i"][prim], rcca["p0"][prim], rcca["k_eff_m6"][prim]
    s_key = dk.astype(np.int64) * 10 + mk.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=yk.astype(np.float64), minlength=u_s.size)
    info_s = (n2_s > 0) & (n2_s < cnt_s)
    w_s = np.where(info_s, (cnt_s - n2_s) * n2_s / cnt_s, 0.0)
    u_d, d_inv = np.unique(dk, return_inverse=True)
    cnt_d = np.bincount(d_inv, minlength=u_d.size).astype(np.float64)
    kish_d = float((cnt_d.sum() ** 2) / np.sum(cnt_d ** 2))
    w_d = np.bincount(np.searchsorted(u_d, u_s // 10), weights=w_s, minlength=u_d.size)
    kish_dw = float((w_d.sum() ** 2) / np.sum(w_d ** 2))

    acf_re = compute_spatial_acf(rcca["d_r12_m6"][prim, F0_IDX].real, ck, pk)
    acf_im = compute_spatial_acf(rcca["d_r12_m6"][prim, F0_IDX].imag, ck, pk)

    n_tot = int(yk.size)
    n_acca = int(np.sum(mk == MOTIF_ACCA))
    attrition_pct = 100.0 * (1.0 - float(np.mean(rcca["kept_m6"])))
    mean_keff = float(np.mean(ke_k))
    peak_rss = round(_rss_gb(), 2)

    checks = {
        "peak_rss_lt_12gb": peak_rss < 12.0,
        "n_primary_ge_5000": n_tot >= 5000,
        "n_acca_primary_ge_5000": n_acca >= 5000,
        "kish_donors_ge_15": kish_d >= 15.0,
        "twin_attrition_lt_5pct": attrition_pct < 5.0,
        "mean_keff_ge_5": mean_keff >= 5.0,
        "synth_strand_pass": bool(synth["pass"]),
        "calibrated_fwl_null_pass": bool(oracles["calibrated_fwl_shared_block_null"]["pass"]),
        "oracle1_shift_gt_25pct": bool(oracles["oracle_fail_1_shifted_1bp_anchor"]["pass_gt_25pct"]),
        "oracle2_orig_twinned_gt_25pct": bool(oracles["oracle_fail_2_original_twinned_unstratified_accg"]["pass_broken_gt_25pct"]),
        "oracle2_orig_strat_le_6p5pct": bool(oracles["oracle_fail_2_original_twinned_unstratified_accg"]["pass_fixed_le_6p5pct"]),
        "oracle2b_ablation_broken_gt_25pct": bool(oracles["oracle_fail_2b_prospective_full_ablation_accg"]["pass_broken_gt_25pct"]),
        "oracle2b_ablation_fixed_le_6p5pct": bool(oracles["oracle_fail_2b_prospective_full_ablation_accg"]["pass_fixed_le_6p5pct"]),
    }
    strict_orig_pass = all(v for k, v in checks.items() if not k.startswith("oracle2b"))
    v2_amended_pass = all(v for k, v in checks.items() if k != "oracle2_orig_twinned_gt_25pct")

    src_records = [
        {"role": "pcawg_maf", "path": str(src_paths["pcawg_maf"]), "size_bytes": int(src_paths["pcawg_maf"].stat().st_size), "non_dev_rows_skipped": reconcile["pcawg_maf_non_dev_rows_skipped"]},
        {"role": "nonpcawg_wgs_other", "path": str(src_paths["nonpcawg"]), "size_bytes": int(src_paths["nonpcawg"].stat().st_size), "non_dev_rows_skipped": reconcile["nonpcawg_non_dev_rows_skipped"]},
        {"role": "hg19_fa", "path": str(HG19_FA), "size_bytes": int(HG19_FA.stat().st_size)},
        {"role": "hg38_fa", "path": str(HG38_FA), "size_bytes": int(HG38_FA.stat().st_size)},
        {"role": "umap_k50", "path": str(UMAP_BED), "sha256": ag.sha256_file(UMAP_BED)},
        {"role": "hg38_rmsk", "path": str(RMSK_TXT), "sha256": ag.sha256_file(RMSK_TXT)},
        {"role": "hg38_trf", "path": str(TRF_TXT), "sha256": ag.sha256_file(TRF_TXT)},
        {"role": "chain_19_38", "path": str(CHAIN_19_38), "sha256": ag.sha256_file(CHAIN_19_38)},
        {"role": "gencode_v46", "path": str(GENCODE_GTF), "sha256": ag.sha256_file(GENCODE_GTF)},
    ]
    ag.write_astra_cache_manifest(
        MANIFEST_PATH,
        guard_info,
        cache_files={"rcca": rcca_path, "accg": accg_path, "pcawg_tandem": tand_path},
        script_paths={"astra_guard": Path(__file__).parent / "astra_guard.py", "dsp_cc": Path(__file__).parent / "dsp_cc.py", "session1": Path(__file__)},
        source_records=src_records,
        gate_g1_strict_original_pass=strict_orig_pass,
        gate_g1_v2_amended_pass=v2_amended_pass,
        extra_meta={"n_donors": len(rev_donor), "peak_rss_gb": peak_rss},
    )

    feas = {
        "gate": "G1_V2_BLINDED_FEASIBILITY",
        "split_scope": "11 DEV autosomes including chr22 (human_chrom_splits.tsv verified)",
        "guard_info": guard_info,
        "signature_meta_descriptive": sig_meta,
        "pcawg_and_nonpcawg_reconciliation": reconcile,
        "dedup_all_dev": dedup_rep,
        "cc_independent_uv_lock": uv_rep,
        "extract_qc": extract_qc,
        "band_attrition_comparison": band_diag,
        "rcca_counts": {
            "n_before_matching": int(rcca["p0"].size),
            "n_matched_all": int(np.sum(rcca["kept_m6"])),
            "n_cds_matched": int(np.sum(rcca["kept_m6"] & (rcca["is_cds"] == 1))),
            "n_recurrent_gt1_matched": int(np.sum(rcca["kept_m6"] & (rcca["locus_recurrence"] > 1))),
            "n_primary_noncds_nonrec": n_tot,
            "n_primary_acca": n_acca,
            "n_primary_gcca": int(np.sum(mk == MOTIF_GCCA)),
            "n_primary_1stC": int(np.sum(yk == 0)),
            "n_primary_2ndC": int(np.sum(yk == 1)),
            "p_2ndC_primary": round(float(np.mean(yk)), 4),
            "n_primary_pcawg": int(np.sum(rcca["cohort"][prim] == 0)),
            "n_primary_nonpcawg": int(np.sum(rcca["cohort"][prim] == 1)),
            "n_primary_donors": int(u_d.size),
            "kish_donors_count": round(kish_d, 2),
            "kish_donors_weight": round(kish_dw, 2),
            "n_strata_total": int(u_s.size),
            "n_strata_informative": int(np.sum(info_s)),
            "mean_k_eff": round(mean_keff, 3),
            "attrition_pct": round(attrition_pct, 2),
            "sum_w": round(float(np.sum(w_s)), 2),
        },
        "spatial_acf_sequence_score": {"d_r12_re_f0": acf_re, "d_r12_im_f0": acf_im},
        "gate_g1_checks": checks,
        "gate_g1_strict_original_pass": bool(strict_orig_pass),
        "gate_g1_v2_amended_pass": bool(v2_amended_pass),
        "peak_rss_gb": peak_rss,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    oracles["gate_g1_checks"] = checks
    oracles["gate_g1_strict_original_pass"] = bool(strict_orig_pass)
    oracles["gate_g1_v2_amended_pass"] = bool(v2_amended_pass)

    OUT_FEAS.write_text(json.dumps(feas, indent=2), encoding="utf-8")
    OUT_ORACLES.write_text(json.dumps(oracles, indent=2), encoding="utf-8")

    print("\n=== GATE G1 v2 SUMMARY ===", flush=True)
    print(json.dumps({
        "peak_rss_gb": peak_rss, "elapsed_sec": feas["elapsed_sec"],
        "n_primary": n_tot, "n_donors": int(u_d.size), "kish_w": round(kish_dw, 2),
        "strict_orig_pass": strict_orig_pass, "v2_amended_pass": v2_amended_pass,
        "fwl_null": oracles["calibrated_fwl_shared_block_null"],
        "o2_orig": (oracles["oracle_fail_2_original_twinned_unstratified_accg"]["fpr_unstratified_broken"],
                    oracles["oracle_fail_2_original_twinned_unstratified_accg"]["fpr_motif_stratified_fixed"]),
        "o2b_ablation": (oracles["oracle_fail_2b_prospective_full_ablation_accg"]["fpr_un_twinned_unstrat_broken"],
                         oracles["oracle_fail_2b_prospective_full_ablation_accg"]["fpr_full_guarded_fixed"]),
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
