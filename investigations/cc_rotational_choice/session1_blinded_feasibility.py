"""Astra Gate G1 — Blinded DEV Feasibility, Hygiene, Twin Matching & Oracle Suite.

Memory-light streaming design (< 5.5 GB peak RAM on 11 human DEV autosomes):
  - Raw variant calls packed into 9-byte `array('I')`/`array('B')` buffers per (donor, chrom).
  - `win148_ok`, `is_cds`, `gene_strand` packed into one `uint8` bitmask per DEV chrom.
  - `PCAWG` extracted and freed before parsing `nonPCAWG`.
  - Strictly human DEV autosomes only (`chr1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 22`).
  - NEVER reads VAL_DEV or VAULT_FINAL chromosomes; NEVER computes outcome-vs-spectral
    associations on real unpermuted Y labels (strictly blinded feasibility + null/oracle checks).

Outputs:
  - `investigations/cc_rotational_choice/cache_dev/rcca_dev.npz` (untracked cache)
  - `investigations/cc_rotational_choice/cache_dev/accg_dev.npz` (untracked cache)
  - `investigations/cc_rotational_choice/cache_dev/pcawg_tandem_dev.npz` (untracked cache)
  - `results/cc_choice_dev_feasibility.json`
  - `results/cc_choice_dev_oracles.json`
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

from dsp_cc import (
    DEV_CHROMS,
    DEV_CHROMS_SET,
    MOTIF_ACCA,
    MOTIF_ACCG,
    MOTIF_GCCA,
    VAL_DEV_CHROMS_SET,
    VAULT_FINAL_CHROMS_SET,
    assert_dev_only,
    build_chrom_motif_index,
    build_win148_masks,
    compute_composition_features,
    compute_simple_dinuc_periodicity,
    compute_spatial_acf,
    extract_oriented_148,
    load_fasta_encoded,
    mh_twoway_hotelling,
    project_events_with_twins,
    sample_local_twins,
)
from weft_phase.dsp import (
    ALL_FREQS,
    F0,
    F0_IDX,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    greedy_thin_positions,
    load_mouse_templates,
    proj_gls_batch,
)

# Local cached read-only paths (0 MB download)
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
OUT_FEAS = REPO_ROOT / "results/cc_choice_dev_feasibility.json"
OUT_ORACLES = REPO_ROOT / "results/cc_choice_dev_oracles.json"

CHROM_TO_I = {c: i for i, c in enumerate(DEV_CHROMS)}
BASE_TO_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}

# Compact raw call encoding (`array('B')`):
#   1..16: SNP with code = 1 + ref_code * 4 + alt_code
#   20: PCAWG DNP CC->TT
#   21: PCAWG DNP GG->AA
#   99: other variant (indel/MNV/complex) retained strictly for ±2 bp proximity filtering
CODE_DNP_CCTT = 20
CODE_DNP_GGAA = 21
CODE_OTHER = 99

# Packed hg38 annotation bitmask (`uint8` per base):
BIT_WIN148 = np.uint8(1)
BIT_CDS = np.uint8(2)
BIT_GPLUS = np.uint8(4)
BIT_GMINUS = np.uint8(8)


def _rss_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)


def _is_dev_chrom_fast(raw: str) -> str | None:
    c = raw.strip()
    if not c.startswith("chr"):
        c = "chr" + c
    if c in VAULT_FINAL_CHROMS_SET or c in VAL_DEV_CHROMS_SET or c not in DEV_CHROMS_SET:
        return None
    return c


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


def _load_uv_signatures() -> tuple[dict[str, dict], dict[str, dict], dict[str, str], dict]:
    """Load UV-rich donor lock strictly from SBS7 signatures (independent of CC motif outcomes)."""
    aliquot_to_donor: dict[str, str] = {}
    spec_to_donor: dict[str, str] = {}
    donor_excl_flag: dict[str, str] = {}
    with open(PCAWG_DIR / "pcawg_sample_sheet.tsv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            proj = r["dcc_project_code"]
            if proj != "Skin-Melanoma" and "MELA" not in proj and "SKCM" not in proj:
                continue
            aliquot_to_donor[r["aliquot_id"]] = r["icgc_donor_id"]
            spec_to_donor[r["icgc_specimen_id"]] = r["icgc_donor_id"]
            donor_excl_flag[r["icgc_donor_id"]] = r.get("donor_wgs_exclusion_white_gray", "")

    pcawg_uv_donors: dict[str, dict] = {}
    pcawg_excl = Counter()
    with open(PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["Cancer Types"] != "Skin-Melanoma":
                continue
            sp = r["Sample Names"]
            s7 = sum(float(r[k]) for k in ("SBS7a", "SBS7b", "SBS7c", "SBS7d"))
            tot = sum(float(v) for k, v in r.items() if k.startswith("SBS") and v)
            frac = (s7 / tot) if tot > 0 else 0.0
            did = spec_to_donor.get(sp, sp)
            if s7 >= 1000.0 and frac >= 0.50:
                prev = pcawg_uv_donors.get(did)
                if prev is None or s7 > prev["sbs7"]:
                    pcawg_uv_donors[did] = {
                        "specimen": sp, "sbs7": s7, "sbs_tot": tot,
                        "sbs7_frac": frac, "wg_flag": donor_excl_flag.get(did, ""),
                    }
            else:
                pcawg_excl["sbs7_below_thresh"] += 1

    np_uv_samples: dict[str, dict] = {}
    np_excl = Counter()
    with open(NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            ctype = r["Cancer Types"]
            if ctype == "Eye-Melanoma":
                np_excl["eye_melanoma_excluded"] += 1
                continue
            if ctype != "Skin-Melanoma":
                continue
            sn = r["Sample Names"]
            s7 = sum(float(r[k]) for k in ("SBS7a", "SBS7b", "SBS7c", "SBS7d"))
            tot = sum(float(v) for k, v in r.items() if k.startswith("SBS") and v)
            frac = (s7 / tot) if tot > 0 else 0.0
            if s7 >= 1000.0 and frac >= 0.50:
                np_uv_samples[sn] = {"sample": sn, "sbs7": s7, "sbs_tot": tot, "sbs7_frac": frac}
            elif s7 == 0.0:
                np_excl["skin_melanoma_sbs7_zero"] += 1
            else:
                np_excl["skin_melanoma_sbs7_low"] += 1

    wg_counts = Counter(v["wg_flag"] for v in pcawg_uv_donors.values())
    meta = {
        "pcawg_uv_donors_sig": len(pcawg_uv_donors),
        "pcawg_uv_white_gray": dict(wg_counts),
        "pcawg_excluded": dict(pcawg_excl),
        "nonpcawg_uv_samples_sig": len(np_uv_samples),
        "nonpcawg_excluded": dict(np_excl),
    }
    return pcawg_uv_donors, np_uv_samples, aliquot_to_donor, meta


def _parse_pcawg_dev_calls(aliquot_to_donor: dict[str, str], pcawg_uv_donors: dict[str, dict]) -> tuple[dict, dict, dict]:
    raw_by_dc: dict[str, dict[str, tuple]] = defaultdict(lambda: defaultdict(_new_buf))
    chr22_snvs: dict[str, set[int]] = defaultdict(set)
    stats_c = Counter()

    maf_path = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_path, "rt", encoding="ascii", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {h: i for i, h in enumerate(header)}
        i_chr, i_st, i_en = idx["Chromosome"], idx["Start_position"], idx["End_position"]
        i_vt, i_ref, i_alt = idx["Variant_Type"], idx["Reference_Allele"], idx["Tumor_Seq_Allele2"]
        i_tsb, i_proj, i_did = idx["Tumor_Sample_Barcode"], idx["Project_Code"], idx["Donor_ID"]

        for line in fh:
            parts = line.rstrip("\n").split("\t")
            # FIRST-LINE VAULT_FINAL / VAL_DEV EXCLUSION GUARD
            chrom = _is_dev_chrom_fast(parts[i_chr])
            if chrom is None:
                continue
            if parts[i_proj] != "Skin-Melanoma":
                continue
            did = aliquot_to_donor.get(parts[i_tsb], parts[i_did])
            if did not in pcawg_uv_donors:
                continue
            st1 = int(parts[i_st])
            en1 = int(parts[i_en])
            vt = parts[i_vt].upper()
            ref = parts[i_ref].upper()
            alt = parts[i_alt].upper()
            if vt == "INS":
                st0, en0 = st1, st1
            else:
                st0, en0 = st1 - 1, en1
            code = _encode_call(ref, alt, vt, keep_dnp=True)
            sts, ens, cds = raw_by_dc[did][chrom]
            sts.append(st0)
            ens.append(max(st0 + 1, en0))
            cds.append(code)
            stats_c[f"raw_{vt}"] += 1
            if chrom == "chr22" and 1 <= code <= 16:
                chr22_snvs[did].add((st0 << 4) | (code - 1))

    return raw_by_dc, chr22_snvs, dict(stats_c)


def _parse_nonpcawg_dev_calls(np_uv_samples: dict[str, dict]) -> tuple[dict, dict, dict]:
    raw_by_dc: dict[str, dict[str, tuple]] = defaultdict(lambda: defaultdict(_new_buf))
    chr22_snvs: dict[str, set[int]] = defaultdict(set)
    stats_c = Counter()

    p = NONPCAWG_DIR / "WGS_Other.20180413.simple.gz"
    with gzip.open(p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            # FIRST-LINE VAULT_FINAL / VAL_DEV EXCLUSION GUARD
            chrom = _is_dev_chrom_fast(parts[5])
            if chrom is None:
                continue
            if parts[0] != "Skin-Melanoma":
                continue
            sn = parts[1]
            if sn not in np_uv_samples:
                continue
            if parts[3] != "GRCh37":
                stats_c["skipped_non_grch37"] += 1
                continue
            vt = parts[4].upper()
            st1 = int(parts[6])
            en1 = int(parts[7])
            ref = parts[8].upper()
            alt = parts[9].upper()
            if vt == "INS":
                st0, en0 = st1, st1
            else:
                st0, en0 = st1 - 1, en1
            code = _encode_call(ref, alt, vt, keep_dnp=False)
            sts, ens, cds = raw_by_dc[sn][chrom]
            sts.append(st0)
            ens.append(max(st0 + 1, en0))
            cds.append(code)
            stats_c[f"raw_{vt}"] += 1
            if chrom == "chr22" and 1 <= code <= 16:
                chr22_snvs[sn].add((st0 << 4) | (code - 1))

    return raw_by_dc, chr22_snvs, dict(stats_c)


def _dedup_donors_by_jaccard(
    pcawg_chr22: dict[str, set[int]],
    np_chr22: dict[str, set[int]],
    thresh: float = 0.05,
) -> tuple[set[str], list[dict]]:
    dropped_np: set[str] = set()
    matches: list[dict] = []
    p_ids = sorted(pcawg_chr22.keys())
    n_ids = sorted(np_chr22.keys())

    for nid in n_ids:
        ns = np_chr22[nid]
        if not ns:
            continue
        for pid in p_ids:
            ps = pcawg_chr22[pid]
            if not ps:
                continue
            inter = len(ns & ps)
            if inter == 0:
                continue
            jac = inter / len(ns | ps)
            if jac > thresh:
                dropped_np.add(nid)
                matches.append({"kind": "np_vs_pcawg", "drop": nid, "keep": pid, "jaccard": round(jac, 4), "inter": inter})
                break

    surv_np = sorted([nid for nid in n_ids if nid not in dropped_np], key=lambda k: (-len(np_chr22[k]), k))
    kept_np: list[str] = []
    for nid in surv_np:
        ns = np_chr22[nid]
        dup = False
        for kid in kept_np:
            ks = np_chr22[kid]
            if not ns or not ks:
                continue
            inter = len(ns & ks)
            if inter == 0:
                continue
            jac = inter / len(ns | ks)
            if jac > thresh:
                dropped_np.add(nid)
                matches.append({"kind": "np_vs_np", "drop": nid, "keep": kid, "jaccard": round(jac, 4), "inter": inter})
                dup = True
                break
        if not dup:
            kept_np.append(nid)

    return dropped_np, matches


def _build_packed_hg38_annot(hg38_seqs: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Pack `win148_ok`, `is_cds`, `gene+`, `gene-` into one `uint8` array per DEV chrom (~1.5 GB)."""
    win148_ok = build_win148_masks(hg38_seqs, UMAP_BED, RMSK_TXT, TRF_TXT)
    annot: dict[str, np.ndarray] = {}
    for c in DEV_CHROMS:
        annot[c] = win148_ok[c].astype(np.uint8)
    del win148_ok
    gc.collect()

    with gzip.open(GENCODE_GTF, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            # FIRST-LINE VAULT_FINAL / VAL_DEV EXCLUSION GUARD
            chrom = _is_dev_chrom_fast(parts[0])
            if chrom is None:
                continue
            feat = parts[2]
            if feat == "CDS":
                st = max(0, int(parts[3]) - 1)
                en = min(annot[chrom].size, int(parts[4]))
                if en > st:
                    annot[chrom][st:en] |= BIT_CDS
            elif feat == "gene":
                st = max(0, int(parts[3]) - 1)
                en = min(annot[chrom].size, int(parts[4]))
                if en > st:
                    bit = BIT_GPLUS if parts[6] == "+" else (BIT_GMINUS if parts[6] == "-" else np.uint8(0))
                    if bit:
                        annot[chrom][st:en] |= bit
    return annot


def _classify_snv_hg19(seq_b: np.ndarray, pos: int, ref_code: int, alt_code: int) -> tuple[int, int, int, int] | None:
    L = seq_b.size
    if pos < 3 or pos + 3 >= L:
        return None
    if ref_code == 1 and alt_code == 3:  # C->T (+)
        b_m1, b_0, b_1, b_2 = seq_b[pos - 1], seq_b[pos], seq_b[pos + 1], seq_b[pos + 2]
        if b_0 == 1 and b_1 == 1:
            if b_m1 == 0 and b_2 == 0:
                return (MOTIF_ACCA, 0, pos, 0)
            if b_m1 == 2 and b_2 == 0:
                return (MOTIF_GCCA, 0, pos, 0)
            if b_m1 == 0 and b_2 == 2:
                return (MOTIF_ACCG, 0, pos, 0)
        b_m2, b_m1, b_0, b_1 = seq_b[pos - 2], seq_b[pos - 1], seq_b[pos], seq_b[pos + 1]
        if b_m1 == 1 and b_0 == 1:
            if b_m2 == 0 and b_1 == 0:
                return (MOTIF_ACCA, 0, pos - 1, 1)
            if b_m2 == 2 and b_1 == 0:
                return (MOTIF_GCCA, 0, pos - 1, 1)
            if b_m2 == 0 and b_1 == 2:
                return (MOTIF_ACCG, 0, pos - 1, 1)
    elif ref_code == 2 and alt_code == 0:  # G->A (-)
        b_m1, b_0, b_1, b_2 = seq_b[pos - 1], seq_b[pos], seq_b[pos + 1], seq_b[pos + 2]
        if b_0 == 2 and b_1 == 2:
            if b_m1 == 3 and b_2 == 3:
                return (MOTIF_ACCA, 1, pos, 1)
            if b_m1 == 3 and b_2 == 1:
                return (MOTIF_GCCA, 1, pos, 1)
            if b_m1 == 1 and b_2 == 3:
                return (MOTIF_ACCG, 1, pos, 1)
        b_m2, b_m1, b_0, b_1 = seq_b[pos - 2], seq_b[pos - 1], seq_b[pos], seq_b[pos + 1]
        if b_m1 == 2 and b_0 == 2:
            if b_m2 == 3 and b_1 == 3:
                return (MOTIF_ACCA, 1, pos - 1, 0)
            if b_m2 == 3 and b_1 == 1:
                return (MOTIF_GCCA, 1, pos - 1, 0)
            if b_m2 == 1 and b_1 == 3:
                return (MOTIF_ACCG, 1, pos - 1, 0)
    return None


def _extract_and_filter_events(
    raw_by_dc: dict,
    cohort_label: str,
    cohort_int: int,
    donor_id_map: dict[str, int],
    hg19_seqs: dict[str, np.ndarray],
    hg38_seqs: dict[str, np.ndarray],
    annot38: dict[str, np.ndarray],
    lo: LiftOver,
    uv_tc_thresh: float = 0.50,
) -> tuple[list[dict], list[dict], list[dict], dict]:
    qc = Counter()
    tc_excluded_donors: list[dict] = []
    rcca_rows: list[dict] = []
    accg_rows: list[dict] = []
    tandem_rows: list[dict] = []

    for d_name in sorted(raw_by_dc.keys()):
        d_chroms = raw_by_dc[d_name]
        # Independent non-CC TC->TT check (vectorized over compact arrays!)
        n_tc_ct = 0
        n_tc_cn = 0
        n_all_cn = 0
        for chrom, (sts, ens, cds) in d_chroms.items():
            assert_dev_only(chrom)
            sb = hg19_seqs[chrom]
            L = sb.size
            st_a = np.frombuffer(sts, dtype=np.uint32).astype(np.int64)
            cd_a = np.frombuffer(cds, dtype=np.uint8)
            is_snp = (cd_a >= 1) & (cd_a <= 16) & (st_a >= 2) & (st_a + 2 < L)
            if not np.any(is_snp):
                continue
            ps = st_a[is_snp]
            cm = cd_a[is_snp] - 1
            rc = cm >> 2
            ac = cm & 3
            ref_ok = (sb[ps] == rc) & (rc != ac)

            c_sel = ref_ok & (rc == 1)
            if np.any(c_sel):
                pc, acc = ps[c_sel], ac[c_sel]
                not_cc = (sb[pc + 1] != 1)
                n_all_cn += int(np.sum(not_cc))
                tc_sel = not_cc & (sb[pc - 1] == 3)
                n_tc_cn += int(np.sum(tc_sel))
                n_tc_ct += int(np.sum(tc_sel & (acc == 3)))

            g_sel = ref_ok & (rc == 2)
            if np.any(g_sel):
                pg, acg = ps[g_sel], ac[g_sel]
                not_cc = (sb[pg - 1] != 2)
                n_all_cn += int(np.sum(not_cc))
                tc_sel = not_cc & (sb[pg + 1] == 0)
                n_tc_cn += int(np.sum(tc_sel))
                n_tc_ct += int(np.sum(tc_sel & (acg == 0)))

        tc_share = (n_tc_ct / n_tc_cn) if n_tc_cn > 0 else 0.0
        if tc_share < uv_tc_thresh:
            tc_excluded_donors.append({
                "donor": d_name, "cohort": cohort_label,
                "n_tc_ct": n_tc_ct, "n_tc_cn": n_tc_cn,
                "tc_ct_over_tc_cn": round(tc_share, 4),
                "tc_ct_over_all_cn": round((n_tc_ct / n_all_cn) if n_all_cn > 0 else 0.0, 4),
            })
            qc["donors_failed_tc_check"] += 1
            continue
        qc["donors_passed_uv_lock"] += 1

        did = donor_id_map.setdefault(f"{cohort_label}:{d_name}", len(donor_id_map))

        for chrom in sorted(d_chroms.keys()):
            assert_dev_only(chrom)
            sts, ens, cds = d_chroms[chrom]
            st_a = np.frombuffer(sts, dtype=np.uint32).astype(np.int64)
            en_a = np.frombuffer(ens, dtype=np.uint32).astype(np.int64)
            cd_a = np.frombuffer(cds, dtype=np.uint8)
            if st_a.size == 0:
                continue
            ord_i = np.lexsort((en_a, st_a))
            st_a = st_a[ord_i]
            en_a = en_a[ord_i]
            cd_a = cd_a[ord_i]
            n_r = st_a.size

            # Vectorized ±2 bp proximity mask over ALL sorted raw calls
            pref_max_end = np.maximum.accumulate(en_a)
            nbr_left = np.zeros(n_r, dtype=bool)
            nbr_left[1:] = pref_max_end[:-1] > (st_a[1:] - 2)
            nbr_right = np.zeros(n_r, dtype=bool)
            nbr_right[:-1] = st_a[1:] < (en_a[:-1] + 2)
            has_nbr = nbr_left | nbr_right

            # Diagnostic count of adjacent 1 bp split CC->TT / GG->AA SNP pairs
            if n_r > 1:
                c_pair = (cd_a[:-1] == 8) & (cd_a[1:] == 8) & (st_a[1:] == st_a[:-1] + 1)  # 1 + 1*4 + 3 = 8
                g_pair = (cd_a[:-1] == 9) & (cd_a[1:] == 9) & (st_a[1:] == st_a[:-1] + 1)  # 1 + 2*4 + 0 = 9
                qc["split_cc_tt_snp_pairs_detected"] += int(np.sum(c_pair | g_pair))

            # Candidate SNPs of interest: C->T (code 8) and G->A (code 9)
            cand_snp = (cd_a == 8) | (cd_a == 9)
            qc["snps_excluded_near_other_call_2bp"] += int(np.sum(cand_snp & has_nbr))
            iso_snp_idx = np.nonzero(cand_snp & (~has_nbr))[0]

            sb19 = hg19_seqs[chrom]
            sb38 = hg38_seqs[chrom]
            an38 = annot38[chrom]
            ci = CHROM_TO_I[chrom]

            d_rcca_raw: list[tuple[int, int, int, int, int]] = []
            d_accg_raw: list[tuple[int, int, int, int]] = []
            d_tand_raw: list[tuple[int, int, int, int, int]] = []

            for i in iso_snp_idx.tolist():
                st0 = int(st_a[i])
                if st0 < 3 or st0 + 3 >= sb19.size:
                    continue
                cm = int(cd_a[i]) - 1
                rc_c = cm >> 2
                ac_c = cm & 3
                if sb19[st0] != rc_c:
                    qc["hg19_ref_mismatch"] += 1
                    continue
                cls = _classify_snv_hg19(sb19, st0, rc_c, ac_c)
                if cls is None:
                    continue
                motif, strand, p0_19, y = cls
                qc["rcca_or_accg_snv_hg19"] += 1

                h0 = lo.convert_coordinate(chrom, p0_19)
                h1 = lo.convert_coordinate(chrom, p0_19 + 1)
                if not h0 or not h1 or len(h0) != 1 or len(h1) != 1:
                    qc["liftover_fail"] += 1
                    continue
                c0, x0, s0, _ = h0[0]
                c1, x1, s1, _ = h1[0]
                if c0 != chrom or c1 != chrom or s0 != "+" or s1 != "+" or x1 != x0 + 1:
                    qc["liftover_fail"] += 1
                    continue
                if x0 < 80 or x0 >= sb38.size - 80:
                    qc["oob_hg38"] += 1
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
                    qc["hg38_4mer_mismatch"] += 1
                    continue
                if not (an38[x0] & BIT_WIN148):
                    qc["masked_out_win148"] += 1
                    continue

                if motif in (MOTIF_ACCA, MOTIF_GCCA):
                    d_rcca_raw.append((x0, strand, motif, y, 0))
                    if cohort_int == 0:
                        d_tand_raw.append((x0, strand, motif, y, 0))
                else:
                    d_accg_raw.append((x0, strand, motif, y))

            # Clean PCAWG CC->TT / GG->AA DNPs
            if cohort_int == 0:
                dnp_idx = np.nonzero(((cd_a == CODE_DNP_CCTT) | (cd_a == CODE_DNP_GGAA)) & (~has_nbr))[0]
                for i in dnp_idx.tolist():
                    st0 = int(st_a[i])
                    if st0 < 3 or st0 + 4 >= sb19.size:
                        continue
                    is_cc = (int(cd_a[i]) == CODE_DNP_CCTT)
                    c4_19 = sb19[st0 - 1 : st0 + 3]
                    motif = -1
                    strand = -1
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
                    h0 = lo.convert_coordinate(chrom, st0)
                    h1 = lo.convert_coordinate(chrom, st0 + 1)
                    if not h0 or not h1 or len(h0) != 1 or len(h1) != 1:
                        continue
                    c0, x0, s0, _ = h0[0]
                    c1, x1, s1, _ = h1[0]
                    if c0 != chrom or c1 != chrom or s0 != "+" or s1 != "+" or x1 != x0 + 1:
                        continue
                    if x0 < 80 or x0 >= sb38.size - 80 or not (an38[x0] & BIT_WIN148):
                        continue
                    c4 = sb38[x0 - 1 : x0 + 3]
                    if (
                        (motif == MOTIF_ACCA and strand == 0 and c4[0] == 0 and c4[1] == 1 and c4[2] == 1 and c4[3] == 0)
                        or (motif == MOTIF_ACCA and strand == 1 and c4[0] == 3 and c4[1] == 2 and c4[2] == 2 and c4[3] == 3)
                        or (motif == MOTIF_GCCA and strand == 0 and c4[0] == 2 and c4[1] == 1 and c4[2] == 1 and c4[3] == 0)
                        or (motif == MOTIF_GCCA and strand == 1 and c4[0] == 3 and c4[1] == 2 and c4[2] == 2 and c4[3] == 1)
                    ):
                        d_tand_raw.append((x0, strand, motif, 2, 1))
                        qc["pcawg_rcca_dnp_cctt_valid"] += 1

            def _thin_and_append(raw_list, dest_list, is_tand=False):
                if not raw_list:
                    return
                by_p: dict[int, tuple] = {}
                for row in raw_list:
                    by_p.setdefault(row[0], row)
                ps = np.array(sorted(by_p.keys()), dtype=np.int64)
                kept_p = greedy_thin_positions(ps, min_dist=200, seed=1000 + did * 31 + ci)
                for p0 in kept_p.tolist():
                    row = by_p[p0]
                    strand, motif, yv = row[1], row[2], row[3]
                    a0 = int(an38[p0])
                    a1 = int(an38[p0 + 1])
                    cds_flag = int(bool((a0 | a1) & int(BIT_CDS)))
                    gp = bool(a0 & int(BIT_GPLUS))
                    gm = bool(a0 & int(BIT_GMINUS))
                    if gp and not gm:
                        tx_s = 1 if strand == 0 else 2
                    elif gm and not gp:
                        tx_s = 2 if strand == 0 else 1
                    else:
                        tx_s = 0
                    if strand == 0:
                        k6 = sb38[p0 - 2 : p0 + 4]
                    else:
                        k6 = 3 - sb38[p0 - 2 : p0 + 4][::-1]
                    sixmer_id = motif * 16 + int(k6[0]) * 4 + int(k6[5])
                    rec = {
                        "chrom_i": ci, "p0": p0, "strand": strand, "motif": motif, "y": yv,
                        "donor_id": did, "cohort": cohort_int, "is_cds": cds_flag,
                        "tx_strand": tx_s, "sixmer_id": sixmer_id,
                    }
                    if is_tand:
                        rec["is_tandem"] = row[4]
                    dest_list.append(rec)

            _thin_and_append(d_rcca_raw, rcca_rows, is_tand=False)
            _thin_and_append(d_accg_raw, accg_rows, is_tand=False)
            if cohort_int == 0:
                _thin_and_append(d_tand_raw, tandem_rows, is_tand=True)

    qc["n_rcca_thinned"] = len(rcca_rows)
    qc["n_accg_thinned"] = len(accg_rows)
    qc["n_pcawg_tandem_table"] = len(tandem_rows)
    qc["tc_excluded_donors"] = tc_excluded_donors
    return rcca_rows, accg_rows, tandem_rows, dict(qc)


def _rows_to_arrays(rows: list[dict]) -> dict[str, np.ndarray]:
    if not rows:
        return {}
    return {
        "chrom_i": np.array([r["chrom_i"] for r in rows], dtype=np.int32),
        "p0": np.array([r["p0"] for r in rows], dtype=np.int64),
        "strand": np.array([r["strand"] for r in rows], dtype=np.uint8),
        "motif": np.array([r["motif"] for r in rows], dtype=np.uint8),
        "y": np.array([r["y"] for r in rows], dtype=np.uint8),
        "donor_id": np.array([r["donor_id"] for r in rows], dtype=np.int32),
        "cohort": np.array([r["cohort"] for r in rows], dtype=np.uint8),
        "is_cds": np.array([r["is_cds"] for r in rows], dtype=np.uint8),
        "tx_strand": np.array([r["tx_strand"] for r in rows], dtype=np.uint8),
        "sixmer_id": np.array([r["sixmer_id"] for r in rows], dtype=np.int32),
        "block_id": np.array([r["chrom_i"] * 1_000_000 + (r["p0"] // 10_000) for r in rows], dtype=np.int64),
        **({"is_tandem": np.array([r["is_tandem"] for r in rows], dtype=np.uint8)} if "is_tandem" in rows[0] else {}),
    }


def _extract_comp_and_simple(arrs: dict[str, np.ndarray], hg38_seqs: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    n = arrs["p0"].size
    comp12 = np.zeros((n, 12), dtype=np.float64)
    simple2 = np.zeros((n, 2), dtype=np.float64)
    all_wins = np.empty((n, 148), dtype=np.uint8)
    for ci, cname in enumerate(DEV_CHROMS):
        m = arrs["chrom_i"] == ci
        if not np.any(m):
            continue
        all_wins[m] = extract_oriented_148(hg38_seqs[cname], arrs["p0"][m], arrs["strand"][m])
    comp12[:] = compute_composition_features(all_wins)
    simple2[:] = compute_simple_dinuc_periodicity(all_wins)
    return comp12, simple2


def _run_synthetic_strand_unit_check() -> dict:
    """Verify exact strand-oriented +90/-90/0/180 deg recovery across mixed +/- strands."""
    rng = np.random.default_rng(7)
    tmpl = load_mouse_templates()[6]
    P_m = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss")
    w_conj = tmpl["w12"].conj()
    results = {}
    t_base = np.arange(148, dtype=np.float64) - 73.5
    for target_phi_deg in (0.0, 90.0, -90.0, 180.0):
        phi_rad = np.radians(target_phi_deg)
        n = 4000
        # p_s centered on base coords (half-way between dinuc steps); +phi_rad matches atan2(z_bar)
        # under P[keep, fi] = M2[0] - 1j * M2[1] (`weft_phase/analysis.py` line 408 convention).
        p_s = 0.5 + 0.15 * np.cos(2.0 * np.pi * F0 * t_base + phi_rad)
        is_s = rng.random((n, 148)) < p_s[None, :]
        s_bases = rng.choice([1, 2], size=(n, 148)).astype(np.uint8)
        w_bases = rng.choice([0, 3], size=(n, 148)).astype(np.uint8)
        wins = np.where(is_s, s_bases, w_bases).astype(np.uint8)
        wins[:, 72:76] = [0, 1, 1, 0]  # ACCA
        strands = rng.integers(0, 2, size=n, dtype=np.uint8)
        stored = wins.copy()
        neg = strands == 1
        stored[neg] = 3 - wins[neg, ::-1]
        re_ori = stored.copy()
        re_ori[neg] = 3 - stored[neg, ::-1]
        assert np.array_equal(re_ori, wins), "revcomp roundtrip mismatch!"
        z_ori = proj_gls_batch(re_ori, P_m, [w_conj])[0][:, F0_IDX]
        z_unori = proj_gls_batch(stored, P_m, [w_conj])[0][:, F0_IDX]
        phi_ori = float(np.degrees(np.arctan2(z_ori.mean().imag, z_ori.mean().real)))
        amp_ori = float(abs(z_ori.mean()))
        amp_unori = float(abs(z_unori.mean()))
        err = abs(((phi_ori - target_phi_deg + 180.0) % 360.0) - 180.0)
        results[f"phi_{int(target_phi_deg)}"] = {
            "recovered_phi_deg": round(phi_ori, 2),
            "phase_err_deg": round(err, 2),
            "amp_oriented": round(amp_ori, 5),
            "amp_unoriented": round(amp_unori, 5),
        }
    ok = (
        all(v["phase_err_deg"] < 8.0 for v in results.values())
        and results["phi_90"]["amp_unoriented"] < 0.25 * results["phi_90"]["amp_oriented"]
    )
    return {"pass": bool(ok), "cases": results}


def _run_null_and_oracle_suite(
    rcca: dict[str, np.ndarray],
    accg: dict[str, np.ndarray],
    rcca_proj: dict[str, np.ndarray],
    accg_proj: dict[str, np.ndarray],
    hg38_seqs: dict[str, np.ndarray],
) -> dict:
    kept_r = rcca_proj["kept"]
    x2_r = np.column_stack([rcca_proj["d_r12"][kept_r, F0_IDX].real, rcca_proj["d_r12"][kept_r, F0_IDX].imag])
    y_r = rcca["y"][kept_r]
    d_r = rcca["donor_id"][kept_r]
    m_r = rcca["motif"][kept_r]
    b_r = rcca["block_id"][kept_r]
    c_r = rcca["chrom_i"][kept_r]
    p_r = rcca["p0"][kept_r]
    s_r = rcca["strand"][kept_r]

    rng = np.random.default_rng(2026)
    s_key = d_r.astype(np.int64) * 10 + m_r.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = u_s.size
    cnt_s = np.bincount(s_inv, minlength=n_s).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=y_r.astype(np.float64), minlength=n_s)
    info_s = (n2_s > 0) & (n2_s < cnt_s)
    stratum_rows = [np.nonzero(s_inv == j)[0] for j in range(n_s) if info_s[j]]

    # 1. Common-midpoint real-genome null calibration (1,000 draws)
    n_draws = 1000
    rej_mid = 0
    pd_fix_mid = 0
    p_null_vals = np.empty(n_draws, dtype=np.float64)
    for it in range(n_draws):
        yp = y_r.copy()
        for rows in stratum_rows:
            yp[rows] = rng.permutation(yp[rows])
        res = mh_twoway_hotelling(x2_r, yp, d_r, m_r, b_r, n_perm=0)
        p_null_vals[it] = res["p_asymp_chi2_2df"]
        if res["p_asymp_chi2_2df"] <= 0.05:
            rej_mid += 1
        if res["cgm_pd_fixed_obs"]:
            pd_fix_mid += 1
    fpr_mid = rej_mid / n_draws

    # 2. Oracle-Fail #1: Deliberately shifted 1-bp anchor (mutated base lands at idx 73 on BOTH strands!)
    tmpl = load_mouse_templates()[6]
    P_m = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss")
    w_conj = tmpl["w12"].conj()
    z_ctrl_r12 = rcca_proj["z_ev_r12"][kept_r, F0_IDX] - rcca_proj["d_r12"][kept_r, F0_IDX]
    z_sh0 = np.empty(y_r.size, dtype=np.complex128)
    z_sh1 = np.empty(y_r.size, dtype=np.complex128)
    for ci, cname in enumerate(DEV_CHROMS):
        m = c_r == ci
        if not np.any(m):
            continue
        sb = hg38_seqs[cname]
        pm = p_r[m]
        sm = s_r[m]
        # + strand: y=0 -> pm (C1 at idx 73), y=1 -> pm+1 (C2 at idx 73)
        # - strand: y=0 -> pm (revcomp puts G1=pm+1 at idx 73), y=1 -> pm-1 (revcomp puts G2=pm at idx 73)
        p_y0 = pm
        p_y1 = np.where(sm == 0, pm + 1, pm - 1)
        w0 = extract_oriented_148(sb, p_y0, sm)
        w1 = extract_oriented_148(sb, p_y1, sm)
        z_sh0[m] = proj_gls_batch(w0, P_m, [w_conj])[0][:, F0_IDX] - z_ctrl_r12[m]
        z_sh1[m] = proj_gls_batch(w1, P_m, [w_conj])[0][:, F0_IDX] - z_ctrl_r12[m]

    n_o1 = 200
    rej_o1 = 0
    phis_o1 = []
    amps_o1 = []
    for _ in range(n_o1):
        yp = y_r.copy()
        for rows in stratum_rows:
            yp[rows] = rng.permutation(yp[rows])
        zb = np.where(yp == 1, z_sh1, z_sh0)
        xb = np.column_stack([zb.real, zb.imag])
        res = mh_twoway_hotelling(xb, yp, d_r, m_r, b_r, n_perm=0)
        if res["p_asymp_chi2_2df"] <= 0.05:
            rej_o1 += 1
        phis_o1.append(res["phi_deg"])
        amps_o1.append(res["amp"])
    fpr_o1 = rej_o1 / n_o1

    # 3. Oracle-Fail #2: Unstratified ACCA + ACCG (dropping motif stratification under motif-only null)
    kept_g = accg_proj["kept"]
    acca_sel = (m_r == MOTIF_ACCA)
    x2_mix = np.vstack([
        x2_r[acca_sel],
        np.column_stack([accg_proj["d_r12"][kept_g, F0_IDX].real, accg_proj["d_r12"][kept_g, F0_IDX].imag]),
    ])
    y_mix = np.concatenate([y_r[acca_sel], accg["y"][kept_g]])
    d_mix = np.concatenate([d_r[acca_sel], accg["donor_id"][kept_g]])
    m_mix = np.concatenate([m_r[acca_sel], accg["motif"][kept_g]])
    b_mix = np.concatenate([b_r[acca_sel], accg["block_id"][kept_g]])
    zero_m = np.zeros_like(m_mix)

    p_acca_bar = float(np.mean(y_r[acca_sel]))
    p_accg_bar = float(np.mean(accg["y"][kept_g]))
    rej_o2_unstrat = 0
    rej_o2_strat = 0
    n_o2 = 200
    is_accg = (m_mix == MOTIF_ACCG)
    p_vec_o2 = np.where(is_accg, p_accg_bar, p_acca_bar)
    for _ in range(n_o2):
        ys = (rng.random(y_mix.size) < p_vec_o2).astype(np.uint8)
        r_u = mh_twoway_hotelling(x2_mix, ys, d_mix, zero_m, b_mix, n_perm=0)
        r_s = mh_twoway_hotelling(x2_mix, ys, d_mix, m_mix, b_mix, n_perm=0)
        if r_u["p_asymp_chi2_2df"] <= 0.05:
            rej_o2_unstrat += 1
        if r_s["p_asymp_chi2_2df"] <= 0.05:
            rej_o2_strat += 1
    fpr_o2_unstrat = rej_o2_unstrat / n_o2
    fpr_o2_strat = rej_o2_strat / n_o2

    return {
        "common_midpoint_null": {
            "n_draws": n_draws, "alpha": 0.05, "fpr": round(fpr_mid, 4),
            "median_p": round(float(np.median(p_null_vals)), 4),
            "cgm_pd_fixed_count": int(pd_fix_mid),
            "pass": bool(fpr_mid <= 0.065),
        },
        "oracle_fail_1_shifted_1bp_anchor": {
            "n_draws": n_o1, "fpr_broken_anchor": round(fpr_o1, 4),
            "mean_amp_broken": round(float(np.mean(amps_o1)), 5),
            "median_abs_phi_deg": round(float(np.median(np.abs(phis_o1))), 2),
            "pass_gt_25pct": bool(fpr_o1 > 0.25),
        },
        "oracle_fail_2_unstratified_accg": {
            "n_draws": n_o2, "n_acca": int(np.sum(acca_sel)), "n_accg": int(np.sum(kept_g)),
            "marginal_p2_acca": round(p_acca_bar, 4), "marginal_p2_accg": round(p_accg_bar, 4),
            "mean_d_acca": [round(float(np.mean(x2_r[acca_sel, 0])), 5), round(float(np.mean(x2_r[acca_sel, 1])), 5)],
            "mean_d_accg": [round(float(np.mean(accg_proj["d_r12"][kept_g, F0_IDX].real)), 5),
                            round(float(np.mean(accg_proj["d_r12"][kept_g, F0_IDX].imag)), 5)],
            "fpr_unstratified_broken": round(fpr_o2_unstrat, 4),
            "fpr_motif_stratified_fixed": round(fpr_o2_strat, 4),
            "pass_broken_gt_25pct": bool(fpr_o2_unstrat > 0.25),
            "pass_fixed_le_6p5pct": bool(fpr_o2_strat <= 0.065),
        },
    }


def main() -> None:
    t0 = time.time()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Loading UV-rich SBS7 signatures...", flush=True)
    pcawg_uv, np_uv, aliquot_to_donor, sig_meta = _load_uv_signatures()
    print(f"    PCAWG UV donors={len(pcawg_uv)} | non-PCAWG UV samples={len(np_uv)}", flush=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Loading DEV hg19 & hg38 FASTAs + packed annotations...", flush=True)
    hg19_seqs = load_fasta_encoded(HG19_FA, DEV_CHROMS_SET)
    hg38_seqs = load_fasta_encoded(HG38_FA, DEV_CHROMS_SET)
    annot38 = _build_packed_hg38_annot(hg38_seqs)
    lo = LiftOver(str(CHAIN_19_38))
    donor_id_map: dict[str, int] = {}
    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Fastas & packed annotations ready.", flush=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Parsing PCAWG DEV calls (compact 9B/row)...", flush=True)
    p_raw, p_chr22, p_raw_stats = _parse_pcawg_dev_calls(aliquot_to_donor, pcawg_uv)
    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Extracting PCAWG events...", flush=True)
    p_rcca, p_accg, p_tand, p_qc = _extract_and_filter_events(
        p_raw, "PCAWG", 0, donor_id_map, hg19_seqs, hg38_seqs, annot38, lo
    )
    del p_raw
    gc.collect()
    print(f"    PCAWG thinned RCCA={len(p_rcca):,}, ACCG={len(p_accg):,}, tandem={len(p_tand):,}", flush=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Parsing non-PCAWG DEV calls (compact 9B/row)...", flush=True)
    n_raw, n_chr22, n_raw_stats = _parse_nonpcawg_dev_calls(np_uv)
    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Deduplicating via chr22 SNV Jaccard > 0.05...", flush=True)
    dropped_np, dup_matches = _dedup_donors_by_jaccard(p_chr22, n_chr22, thresh=0.05)
    for d in dropped_np:
        n_raw.pop(d, None)
    del p_chr22, n_chr22
    print(f"    Dropped {len(dropped_np)} duplicate non-PCAWG donors; kept {len(n_raw)}", flush=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Extracting non-PCAWG events...", flush=True)
    n_rcca, n_accg, _, n_qc = _extract_and_filter_events(
        n_raw, "nonPCAWG", 1, donor_id_map, hg19_seqs, hg38_seqs, annot38, lo
    )
    del n_raw, hg19_seqs, lo
    gc.collect()

    rcca = _rows_to_arrays(p_rcca + n_rcca)
    accg = _rows_to_arrays(p_accg + n_accg)
    tand = _rows_to_arrays(p_tand)
    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Thinned DEV RCCA={rcca['p0'].size:,} "
          f"(PCAWG={len(p_rcca):,}, nonPCAWG={len(n_rcca):,}), ACCG={accg['p0'].size:,}", flush=True)

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Building per-chrom motif indices...", flush=True)
    motif_idx_by_c = {c: build_chrom_motif_index(hg38_seqs[c], (annot38[c] & BIT_WIN148).astype(bool)) for c in DEV_CHROMS}
    del annot38
    gc.collect()

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Measuring ±[200,500] vs ±[200,1500] twin attrition...", flush=True)
    band_diag = {}
    for d_max in (500, 1500):
        bd = {}
        for m_id, m_name in ((MOTIF_ACCA, "ACCA"), (MOTIF_GCCA, "GCCA")):
            ke_parts = []
            for ci, cname in enumerate(DEV_CHROMS):
                sel = (rcca["chrom_i"] == ci) & (rcca["motif"] == m_id)
                if not np.any(sel):
                    continue
                ip, is_ = motif_idx_by_c[cname][m_id]
                _, _, ke = sample_local_twins(rcca["p0"][sel], rcca["strand"][sel], ip, is_, k_twins=8, d_min=200, d_max=d_max, seed=42 + ci)
                ke_parts.append(ke)
            ke_all = np.concatenate(ke_parts)
            bd[m_name] = {
                "n": int(ke_all.size),
                "mean_keff": round(float(np.mean(ke_all)), 3),
                "attrition_keff0_pct": round(100.0 * float(np.mean(ke_all == 0)), 2),
                "keff8_pct": round(100.0 * float(np.mean(ke_all == 8)), 2),
            }
        band_diag[f"band_200_{d_max}"] = bd

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Projecting RCCA & ACCG (M=6, ±[200,1500])...", flush=True)
    rcca_proj = project_events_with_twins(
        hg38_seqs, motif_idx_by_c, rcca["chrom_i"], list(DEV_CHROMS),
        rcca["p0"], rcca["strand"], rcca["motif"], mask_radius=6, k_twins=8, d_min=200, d_max=1500, seed=42,
    )
    accg_proj = project_events_with_twins(
        hg38_seqs, motif_idx_by_c, accg["chrom_i"], list(DEV_CHROMS),
        accg["p0"], accg["strand"], accg["motif"], mask_radius=6, k_twins=8, d_min=200, d_max=1500, seed=42,
    )

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Computing composition & simple dinuc features...", flush=True)
    rcca_comp12, rcca_simple2 = _extract_comp_and_simple(rcca, hg38_seqs)

    rev_donor = [k for k, _ in sorted(donor_id_map.items(), key=lambda x: x[1])]
    np.savez_compressed(
        CACHE_DIR / "rcca_dev.npz",
        **rcca, comp12=rcca_comp12, simple2=rcca_simple2,
        d_r12_m6=rcca_proj["d_r12"], d_ww_m6=rcca_proj["d_ww"], z_ev_r12_m6=rcca_proj["z_ev_r12"],
        k_eff_m6=rcca_proj["k_eff"], kept_m6=rcca_proj["kept"],
        donor_names=np.array(rev_donor, dtype=object),
    )
    np.savez_compressed(
        CACHE_DIR / "accg_dev.npz",
        **accg, d_r12_m6=accg_proj["d_r12"], k_eff_m6=accg_proj["k_eff"], kept_m6=accg_proj["kept"],
    )
    np.savez_compressed(CACHE_DIR / "pcawg_tandem_dev.npz", **tand)

    kept = rcca_proj["kept"]
    yk, dk, mk = rcca["y"][kept], rcca["donor_id"][kept], rcca["motif"][kept]
    ck, pk, ke_k = rcca["chrom_i"][kept], rcca["p0"][kept], rcca_proj["k_eff"][kept]
    d_re_f0 = rcca_proj["d_r12"][kept, F0_IDX].real
    d_im_f0 = rcca_proj["d_r12"][kept, F0_IDX].imag

    s_key = dk.astype(np.int64) * 10 + mk.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=yk.astype(np.float64), minlength=u_s.size)
    n1_s = cnt_s - n2_s
    info_s = (n1_s > 0) & (n2_s > 0)
    w_s = np.where(info_s, (n1_s * n2_s) / cnt_s, 0.0)
    u_d, d_inv = np.unique(dk, return_inverse=True)
    cnt_d = np.bincount(d_inv, minlength=u_d.size).astype(np.float64)
    kish_d = float((cnt_d.sum() ** 2) / np.sum(cnt_d ** 2))
    s_d_inv = np.searchsorted(u_d, u_s // 10)
    w_d = np.bincount(s_d_inv, weights=w_s, minlength=u_d.size)
    kish_dw = float((w_d.sum() ** 2) / np.sum(w_d ** 2))

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Computing spatial ACF (40-5000 bp)...", flush=True)
    acf_re = compute_spatial_acf(d_re_f0, ck, pk)
    acf_im = compute_spatial_acf(d_im_f0, ck, pk)

    p0 = float(np.mean(yk))
    n_tot = int(yk.size)
    n_acca = int(np.sum(mk == MOTIF_ACCA))
    n_gcca = int(np.sum(mk == MOTIF_GCCA))
    c_18, deff_plan, ncp_80 = 0.185, 1.4, 9.635
    delta_bio_mde = 2.0 * np.sqrt(ncp_80 * p0 * (1.0 - p0) * deff_plan / max(n_tot, 1)) / c_18
    dp_obs_mde = delta_bio_mde / 6.78
    attrition_pct = 100.0 * (1.0 - float(np.mean(kept)))
    mean_keff = float(np.mean(ke_k))

    print(f"[G1 {time.time()-t0:5.1f}s RSS={_rss_gb():.2f}G] Running synthetic check & null/oracle suite...", flush=True)
    synth = _run_synthetic_strand_unit_check()
    oracles = _run_null_and_oracle_suite(rcca, accg, rcca_proj, accg_proj, hg38_seqs)
    oracles["synthetic_strand_orientation_check"] = synth

    g1_checks = {
        "n_pooled_ge_5000": n_tot >= 5000,
        "n_acca_ge_5000": n_acca >= 5000,
        "kish_donors_ge_15": kish_d >= 15.0,
        "twin_attrition_lt_5pct": attrition_pct < 5.0,
        "mean_keff_ge_5": mean_keff >= 5.0,
        "synth_strand_pass": bool(synth["pass"]),
        "null_fpr_le_6p5pct": bool(oracles["common_midpoint_null"]["pass"]),
        "oracle1_shift_gt_25pct": bool(oracles["oracle_fail_1_shifted_1bp_anchor"]["pass_gt_25pct"]),
        "oracle2_unstrat_accg_gt_25pct": bool(oracles["oracle_fail_2_unstratified_accg"]["pass_broken_gt_25pct"]),
        "oracle2_strat_accg_le_6p5pct": bool(oracles["oracle_fail_2_unstratified_accg"]["pass_fixed_le_6p5pct"]),
    }

    feas = {
        "gate": "G1_BLINDED_FEASIBILITY",
        "split_scope": "human_DEV_11_odd_autosomes_ONLY",
        "signature_meta": sig_meta,
        "pcawg_raw_dev_counts": p_raw_stats,
        "nonpcawg_raw_dev_counts": n_raw_stats,
        "dedup_dropped_nonpcawg": len(dropped_np),
        "dedup_matches": dup_matches,
        "pcawg_qc": p_qc,
        "nonpcawg_qc": n_qc,
        "band_attrition_comparison": band_diag,
        "rcca_matched_m6_200_1500": {
            "n_before_matching": int(rcca["p0"].size),
            "n_matched": n_tot,
            "n_acca": n_acca, "n_gcca": n_gcca,
            "n_1stC": int(np.sum(yk == 0)), "n_2ndC": int(np.sum(yk == 1)),
            "p_2ndC": round(p0, 4),
            "n_non_cds": int(np.sum(rcca["is_cds"][kept] == 0)),
            "n_cds": int(np.sum(rcca["is_cds"][kept] == 1)),
            "n_pcawg": int(np.sum(rcca["cohort"][kept] == 0)),
            "n_nonpcawg": int(np.sum(rcca["cohort"][kept] == 1)),
            "n_donors": int(u_d.size),
            "kish_donors_count": round(kish_d, 2),
            "kish_donors_weight": round(kish_dw, 2),
            "n_strata_total": int(u_s.size),
            "n_strata_informative": int(np.sum(info_s)),
            "informative_event_pct": round(100.0 * float(np.sum(info_s[s_inv])) / max(n_tot, 1), 2),
            "mean_k_eff": round(mean_keff, 3),
            "attrition_pct": round(attrition_pct, 2),
            "sum_w": round(float(np.sum(w_s)), 2),
        },
        "power_mde_80pct_2df": {
            "c_1_to_8": c_18, "deff_assumed": deff_plan,
            "mde_delta_bio_pp": round(100.0 * float(delta_bio_mde), 2),
            "mde_dp_half_obs_pp": round(100.0 * float(dp_obs_mde), 2),
        },
        "spatial_acf_sequence_score": {"d_r12_re_f0": acf_re, "d_r12_im_f0": acf_im},
        "gate_g1_checks": g1_checks,
        "gate_g1_pass": all(g1_checks.values()),
        "peak_rss_gb": round(_rss_gb(), 2),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    oracles["gate_g1_checks"] = g1_checks

    OUT_FEAS.write_text(json.dumps(feas, indent=2), encoding="utf-8")
    OUT_ORACLES.write_text(json.dumps(oracles, indent=2), encoding="utf-8")

    print("\n=== GATE G1 SUMMARY ===", flush=True)
    print(json.dumps({
        "n_matched": n_tot, "n_acca": n_acca, "n_gcca": n_gcca, "p_2ndC": round(p0, 4),
        "n_donors": int(u_d.size), "kish_d": round(kish_d, 2), "mean_keff": round(mean_keff, 3),
        "attrition_pct": round(attrition_pct, 2), "mde_bio_pp": feas["power_mde_80pct_2df"]["mde_delta_bio_pp"],
        "peak_rss_gb": feas["peak_rss_gb"], "elapsed_sec": feas["elapsed_sec"],
        "checks": g1_checks, "gate_g1_pass": feas["gate_g1_pass"],
    }, indent=2), flush=True)
    print(f"Synth: {synth['pass']} | Null FPR: {oracles['common_midpoint_null']['fpr']} | "
          f"Oracle1 (1bp shift): {oracles['oracle_fail_1_shifted_1bp_anchor']['fpr_broken_anchor']} | "
          f"Oracle2 (unstrat ACCG): {oracles['oracle_fail_2_unstratified_accg']['fpr_unstratified_broken']} "
          f"(strat: {oracles['oracle_fail_2_unstratified_accg']['fpr_motif_stratified_fixed']})", flush=True)


if __name__ == "__main__":
    main()
