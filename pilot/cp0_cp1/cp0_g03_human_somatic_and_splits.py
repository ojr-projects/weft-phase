#!/usr/bin/env python3
"""CP0 Gate G0.3 (Human Somatic & hg38 Splits):
Computes exact hg38 FASTA split shares, SHA256-hashed chromosome split manifest, and exact DEV-only
post-filter N_mut,thinned, Kish N_donors,eff, and analytical MDE_80% for SBS17b and SBS28
(plus the SBS17b-negative SBS28 contamination-control stratum).

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every mutation parser loop.
- VAL_DEV is also skipped during CP0/CP1 inventory (DEV ONLY).
- ZERO G1/CP1 spectral or phasing statistics are computed here.

Writes:
  - splits/human_chrom_splits.tsv (committed manifest + SHA256)
  - results/cp0_g03_human_somatic.json
  - data/staged/human_dev_somatic.tsv.gz (gitignored staged DEV mutations for CP1)
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from pyliftover import LiftOver

from dsp_core import DEV_SETS, SPLITS, VAL_DEV_SETS, VAULT_FINAL_SETS, is_vault_final

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_g03_human_somatic.json"
MANIFEST_TSV = REPO_ROOT / "splits" / "human_chrom_splits.tsv"
STAGED_TSV = DATA_DIR / "staged" / "human_dev_somatic.tsv.gz"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def canon_mut_key(tri: str, ref: str, alt: str) -> tuple[str, str] | None:
    """Return canonical pyrimidine-context (Mutation Type e.g. 'T>G', Mutation Subtype e.g. 'CTT')."""
    tri = tri.upper()
    ref = ref.upper()
    alt = alt.upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri) or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        return None
    if tri[1] != ref:
        return None
    if ref in ("C", "T"):
        return f"{ref}>{alt}", tri
    return f"{ref.translate(COMP)}>{alt.translate(COMP)}", tri.translate(COMP)[::-1]


def _is_held_out_human(chrom: str) -> bool:
    return is_vault_final("human", chrom) or (chrom in VAL_DEV_SETS["human"])


def load_hg_autosomes(fa_gz: Path, keep_chroms: set[str] | None = None) -> tuple[dict[str, str], dict[str, int]]:
    """Read FASTA autosome lengths (all chroms) and sequences (only keep_chroms, NEVER held-out splits)."""
    seqs: dict[str, list[str]] = {}
    lens: dict[str, int] = {}
    cur = None
    keep_cur = False
    with gzip.open(fa_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                cur = name
                lens[cur] = 0
                # Strict held-out exclusion guard (blocks BOTH VAULT_FINAL and VAL_DEV during DEV/AUDIT 1)
                if _is_held_out_human(name):
                    keep_cur = False
                elif keep_chroms is None or name in keep_chroms:
                    keep_cur = True
                    seqs[cur] = []
                else:
                    keep_cur = False
            elif cur is not None:
                s = line.strip()
                lens[cur] += len(s)
                if keep_cur:
                    seqs[cur].append(s.upper())
    return {k: "".join(v) for k, v in seqs.items()}, lens


def build_chrom_mask_arrays(
    dev_lens: dict[str, int],
    umap_bed_gz: Path,
    rmsk_txt_gz: Path,
    trf_txt_gz: Path | None,
) -> dict[str, np.ndarray]:
    """Return boolean per-bp valid mask (True = umap k50 == 1.0 AND NOT RepeatMasker AND NOT TRF) on DEV chroms."""
    dev_set = DEV_SETS["human"]
    # Start False; mark True inside umap k50 == 1.0 intervals
    masks = {c: np.zeros(dev_lens[c], dtype=np.bool_) for c in dev_set}
    with gzip.open(umap_bed_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            c = parts[0]
            if _is_held_out_human(c) or c not in dev_set:
                continue
            s, e = int(parts[1]), int(parts[2])
            masks[c][max(0, s):min(dev_lens[c], e)] = True

    # Exclude RepeatMasker
    with gzip.open(rmsk_txt_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            c = parts[5]
            if _is_held_out_human(c) or c not in dev_set:
                continue
            s, e = int(parts[6]), int(parts[7])
            masks[c][max(0, s):min(dev_lens[c], e)] = False

    # Exclude UCSC simpleRepeat (TRF)
    if trf_txt_gz is not None and trf_txt_gz.exists():
        with gzip.open(trf_txt_gz, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                c = parts[1]
                if _is_held_out_human(c) or c not in dev_set:
                    continue
                s, e = int(parts[2]), int(parts[3])
                masks[c][max(0, s):min(dev_lens[c], e)] = False
    return masks


def load_pcawg_posterior_lookup(prob_csv: Path) -> tuple[dict[tuple[str, str, str], tuple[str, float, float]], set[str]]:
    """Return lookup (SP_sample, mut_type, mut_subtype) -> (argmax_sig, p_sbs17b, p_sbs28) for relevant samples."""
    lookup: dict[tuple[str, str, str], tuple[str, float, float]] = {}
    samples_kept: set[str] = set()
    with open(prob_csv, "r", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        sig_names = header[4:]
        idx_17b = sig_names.index("SBS17b")
        idx_28 = sig_names.index("SBS28")
        for row in reader:
            p17 = float(row[4 + idx_17b])
            p28 = float(row[4 + idx_28])
            if p17 < 0.70 and p28 < 0.70:
                continue
            vals = [float(x) for x in row[4:]]
            best_i = int(np.argmax(vals))
            best_sig = sig_names[best_i]
            if best_sig in ("SBS17b", "SBS28"):
                lookup[(row[0], row[2], row[3])] = (best_sig, p17, p28)
                samples_kept.add(row[0])
    return lookup, samples_kept


def load_nonpcawg_bayes_lookup(
    exp_csv: Path, sig_mat_csv: Path
) -> tuple[dict[tuple[str, str, str], tuple[str, float, float]], set[str], set[str]]:
    """Compute exact Bayes per-mutation posterior P(S | sample, ctx) = e_S W_{c,S} / sum_k e_k W_{c,k}."""
    # Load COSMIC v3 signature matrix W
    with open(sig_mat_csv, "r", newline="") as fh:
        r = csv.reader(fh)
        h_sig = next(r)
        mat_sigs = h_sig[2:]
        W_dict: dict[tuple[str, str], np.ndarray] = {}
        for row in r:
            W_dict[(row[0], row[1])] = np.array([float(x) for x in row[2:]], dtype=np.float64)

    lookup: dict[tuple[str, str, str], tuple[str, float, float]] = {}
    samples_kept: set[str] = set()
    sbs17b_zero_samples: set[str] = set()
    with open(exp_csv, "r", newline="") as fh:
        r = csv.DictReader(fh)
        common_sigs = [s for s in mat_sigs if s in (r.fieldnames or [])]
        mat_idx = [mat_sigs.index(s) for s in common_sigs]
        W_sub = {k: v[mat_idx] for k, v in W_dict.items()}
        i17 = common_sigs.index("SBS17b")
        i28 = common_sigs.index("SBS28")
        for row in r:
            samp = row["Sample Names"]
            e = np.array([float(row[s]) for s in common_sigs], dtype=np.float64)
            if e[i17] == 0.0:
                sbs17b_zero_samples.add(samp)
            if e[i17] <= 0.0 and e[i28] <= 0.0:
                continue
            for ctx_key, w_vec in W_sub.items():
                num = e * w_vec
                tot = float(num.sum())
                if tot <= 0.0:
                    continue
                p17 = float(num[i17] / tot)
                p28 = float(num[i28] / tot)
                if p17 < 0.70 and p28 < 0.70:
                    continue
                best_i = int(np.argmax(num))
                best_sig = common_sigs[best_i]
                if best_sig in ("SBS17b", "SBS28"):
                    lookup[(samp, ctx_key[0], ctx_key[1])] = (best_sig, p17, p28)
                    samples_kept.add(samp)
    return lookup, samples_kept, sbs17b_zero_samples


def thin_within_donor(events: list[tuple[str, int, str, str, str, str, float, float, bool]], min_dist: int = 200):
    """Thin mutations per (donor, chrom) so consecutive mutations are >= min_dist bp apart."""
    by_dc: dict[tuple[str, str], list] = defaultdict(list)
    for ev in events:
        by_dc[(ev[2], ev[0])].append(ev)  # (donor, chrom)
    kept = []
    for key, lst in by_dc.items():
        lst.sort(key=lambda x: x[1])
        last_p = -10**9
        for ev in lst:
            if ev[1] - last_p >= min_dist:
                kept.append(ev)
                last_p = ev[1]
    return kept


def summarize_sig(events: list, n_raw_dev: int, n_lo_ok: int, n_masked: int) -> dict:
    donor_counts: dict[str, int] = defaultdict(int)
    for ev in events:
        donor_counts[ev[2]] += 1
    arr = np.array(list(donor_counts.values()), dtype=np.float64)
    n_tot = int(arr.sum())
    kish = float((arr.sum() ** 2) / (arr ** 2).sum()) if arr.size else 0.0
    top3 = float(np.sort(arr)[::-1][:3].sum() / max(n_tot, 1)) if arr.size else 0.0
    # Analytical MDE_80% (Steer 17b: report BOTH ideal iid and realistic on-dyad / donor-clustered MDE):
    # - Idealized mutation-level iid bound (lower bound): 2.80 * sqrt(2 / N_tot)
    # - Realistic on-dyad bound assuming ~40% of thinned mutations fall within +/-73 bp of an A2 dyad:
    #   2.80 * sqrt(2 / (0.40 * N_tot))
    # - Donor-cluster-inflated on-dyad bound multiplying variance by (N_donors / Kish N_donors,eff):
    #   2.80 * sqrt(2 * (N_donors / Kish) / (0.40 * N_tot))
    mde_mut_level = float(2.80 * np.sqrt(2.0 / max(n_tot, 1)))
    mde_on_dyad_40pct = float(2.80 * np.sqrt(2.0 / max(0.40 * n_tot, 1.0)))
    deff_donor = float(arr.size / max(kish, 1.0)) if arr.size else 1.0
    mde_on_dyad_donor_infl = float(2.80 * np.sqrt(2.0 * deff_donor / max(0.40 * n_tot, 1.0)))
    mde_donor_level = float(2.80 / np.sqrt(max(kish, 1.0)))  # in donor-SD units (Cohen's d across donors)
    return {
        "n_dev_assigned_hg19": int(n_raw_dev),
        "n_dev_liftover_refmatch_hg38": int(n_lo_ok),
        "n_dev_umap_rmsk_trf_masked": int(n_masked),
        "n_mut_thinned_200bp": n_tot,
        "n_donors_nonzero": int(arr.size),
        "kish_N_donors_eff": round(kish, 2),
        "top3_donor_share": round(top3, 4),
        "passes_N_mut_5000": bool(n_tot >= 5000),
        "passes_N_donors_eff_15": bool(kish >= 15.0),
        "gating_role_G1A": "GATING" if (n_tot >= 5000 and kish >= 15.0) else "DESCRIPTIVE_PER_DONOR",
        "mde80_rel_rate_amp_iid_all_mut": round(mde_mut_level, 5),
        "mde80_rel_rate_amp_on_dyad_40pct": round(mde_on_dyad_40pct, 5),
        "mde80_rel_rate_amp_on_dyad_donor_clustered": round(mde_on_dyad_donor_infl, 5),
        "mde80_cohen_d_donor_level": round(mde_donor_level, 3),
    }


def main() -> None:
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    hg19_fa = DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz"
    umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
    rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    chain_gz = DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"

    print("1. Measuring exact hg38 autosome lengths & loading DEV sequences...", flush=True)
    dev_set = DEV_SETS["human"]
    hg38_dev_seqs, hg38_lens = load_hg_autosomes(hg38_fa, keep_chroms=set(dev_set))
    autosomes = [f"chr{i}" for i in range(1, 23)]
    tot_auto = sum(hg38_lens[c] for c in autosomes)
    split_bp = {}
    MANIFEST_TSV.parent.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST_TSV, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["organism", "build", "chrom", "length_bp", "split"])
        for split_name in ("DEV", "VAL_DEV", "VAULT_FINAL"):
            bp = 0
            for c in SPLITS["human"][split_name]:
                L = hg38_lens[c]
                bp += L
                w.writerow(["human", "hg38", c, L, split_name])
            split_bp[split_name] = {"bp": bp, "pct": round(100.0 * bp / tot_auto, 2), "n_chroms": len(SPLITS["human"][split_name])}
    manifest_sha = hashlib.sha256(MANIFEST_TSV.read_bytes()).hexdigest()
    print(f"   hg38 split shares: {split_bp} (manifest SHA256={manifest_sha[:16]}...)", flush=True)

    print("2. Building hg38 DEV valid mask (umap k50 == 1.0, minus rmsk & TRF)...", flush=True)
    trf_used = trf_gz.exists() and trf_gz.stat().st_size > 0
    masks = build_chrom_mask_arrays({c: hg38_lens[c] for c in dev_set}, umap_gz, rmsk_gz, trf_gz if trf_used else None)
    valid_bp = sum(int(m.sum()) for m in masks.values())
    dev_bp = split_bp["DEV"]["bp"]
    print(f"   hg38 DEV valid bp: {valid_bp:,} / {dev_bp:,} ({100.0*valid_bp/dev_bp:.2f}%, trf_applied={trf_used})", flush=True)

    print("3. Loading hg19 DEV sequences (for nonPCAWG context) & liftover chain...", flush=True)
    hg19_dev_seqs, _ = load_hg_autosomes(hg19_fa, keep_chroms=set(dev_set))
    lo = LiftOver(str(chain_gz))

    # Map PCAWG aliquot_id -> SP sample id and audit SBS17b=0, SBS28>0 samples (Steer 17i)
    aliquot_to_sp: dict[str, str] = {}
    sp_to_proj: dict[str, str] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            aliquot_to_sp[row["aliquot_id"]] = row["icgc_specimen_id"]
            sp_to_proj[row["icgc_specimen_id"]] = row.get("dcc_project_code", "?")

    pcawg_sbs17b_zero: set[str] = set()
    pcawg_sbs28_pos_sbs17b_zero_projs: list[str] = []
    with open(DATA_DIR / "shared" / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv", "r") as fh:
        for row in csv.DictReader(fh):
            if float(row["SBS17b"]) == 0.0:
                pcawg_sbs17b_zero.add(row["Sample Names"])
                if float(row["SBS28"]) > 0.0:
                    pcawg_sbs28_pos_sbs17b_zero_projs.append(sp_to_proj.get(row["Sample Names"], "?"))

    nonp_sbs28_pos_sbs17b_zero = 0
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r") as fh:
        for row in csv.DictReader(fh):
            if float(row["SBS28"]) > 0.0 and float(row["SBS17b"]) == 0.0:
                nonp_sbs28_pos_sbs17b_zero += 1

    print("4. Loading PCAWG & nonPCAWG per-mutation posterior lookups...", flush=True)
    pcawg_lut, pcawg_samps = load_pcawg_posterior_lookup(DATA_DIR / "shared" / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv")
    nonp_lut, nonp_samps, nonp_sbs17b_zero = load_nonpcawg_bayes_lookup(
        DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv",
        DATA_DIR / "shared" / "nonpcawg" / "sigProfiler_SBS_signatures_2019_05_22.csv",
    )
    print(f"   PCAWG kept samples={len(pcawg_samps)}, nonPCAWG kept samples={len(nonp_samps)}", flush=True)

    # Collect DEV events per signature: (chrom, pos0_hg38, donor_id, cohort, mut_type, mut_sub, p17, p28, is_sbs17b_zero_sample)
    raw_dev = {"SBS17b": 0, "SBS28": 0, "SBS28_clean_sbs17b_neg": 0}
    lo_ok = {"SBS17b": 0, "SBS28": 0, "SBS28_clean_sbs17b_neg": 0}
    masked_ok = {"SBS17b": 0, "SBS28": 0, "SBS28_clean_sbs17b_neg": 0}
    events = {"SBS17b": [], "SBS28": [], "SBS28_clean_sbs17b_neg": []}

    def _process_snv(chrom: str, pos1: int, ref: str, alt: str, tri: str, donor: str, cohort: str, lut_val: tuple[str, float, float], s17_zero: bool):
        sig, p17, p28 = lut_val
        key = canon_mut_key(tri, ref, alt)
        if key is None:
            return
        mtype, msub = key
        raw_dev[sig] += 1
        is_clean28 = (sig == "SBS28" and s17_zero and mtype == "T>G" and msub == "TTT" and p28 >= 0.70 and p17 < 0.05)
        if is_clean28:
            raw_dev["SBS28_clean_sbs17b_neg"] += 1
        # LiftOver hg19 0-based -> hg38 0-based (-minMatch=1.0 exact single-base unique mapping)
        res = lo.convert_coordinate(chrom, pos1 - 1)
        if not res or len(res) != 1:
            return
        c38, p38, strand38, _ = res[0]
        # First-line held-out exclusion on lifted coordinate too (blocks VAULT_FINAL & VAL_DEV)!
        if _is_held_out_human(c38) or c38 not in dev_set:
            return
        if p38 < 0 or p38 >= len(hg38_dev_seqs[c38]):
            return
        ref_exp = ref.translate(COMP) if strand38 == "-" else ref
        if hg38_dev_seqs[c38][p38] != ref_exp:
            return
        lo_ok[sig] += 1
        if is_clean28:
            lo_ok["SBS28_clean_sbs17b_neg"] += 1
        if not masks[c38][p38]:
            return
        masked_ok[sig] += 1
        ev = (c38, int(p38), donor, cohort, mtype, msub, round(p17, 4), round(p28, 4), s17_zero)
        events[sig].append(ev)
        if is_clean28:
            masked_ok["SBS28_clean_sbs17b_neg"] += 1
            events["SBS28_clean_sbs17b_neg"].append(ev)

    print("5. Scanning PCAWG MAF (DEV chroms ONLY; VAULT_FINAL guard first)...", flush=True)
    maf_path = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_path, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_chr = hdr.index("Chromosome")
        i_pos = hdr.index("Start_position")
        i_vt = hdr.index("Variant_Type")
        i_ref = hdr.index("Reference_Allele")
        i_alt = hdr.index("Tumor_Seq_Allele2")
        i_bc = hdr.index("Tumor_Sample_Barcode")
        i_ctx = hdr.index("ref_context")
        for line in fh:
            parts = line.split("\t")
            c_raw = parts[i_chr]
            chrom = c_raw if c_raw.startswith("chr") else f"chr{c_raw}"
            if _is_held_out_human(chrom):  # VERY FIRST STATEMENT (blocks VAULT_FINAL & VAL_DEV)
                continue
            if chrom not in dev_set:
                continue
            if parts[i_vt] != "SNP":
                continue
            sp = aliquot_to_sp.get(parts[i_bc])
            if sp is None or sp not in pcawg_samps:
                continue
            ref, alt = parts[i_ref], parts[i_alt]
            ctx = parts[i_ctx]
            if len(ctx) < 12:
                continue
            mid = len(ctx) // 2
            tri = ctx[mid - 1 : mid + 2]
            ck = canon_mut_key(tri, ref, alt)
            if ck is None:
                continue
            lv = pcawg_lut.get((sp, ck[0], ck[1]))
            if lv is None:
                continue
            _process_snv(chrom, int(parts[i_pos]), ref, alt, tri, f"PCAWG:{sp}", "PCAWG", lv, sp in pcawg_sbs17b_zero)

    print("6. Scanning nonPCAWG WGS_Other (DEV chroms ONLY; VAULT_FINAL guard first)...", flush=True)
    nonp_path = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(nonp_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            c_raw = parts[5]
            chrom = c_raw if c_raw.startswith("chr") else f"chr{c_raw}"
            if _is_held_out_human(chrom):  # VERY FIRST STATEMENT (blocks VAULT_FINAL & VAL_DEV)
                continue
            if chrom not in dev_set:
                continue
            if parts[4] not in ("SNP", "SNV") or parts[3] not in ("GRCh37", "hg19"):
                continue
            samp = parts[1]
            if samp not in nonp_samps:
                continue
            pos1 = int(parts[6])
            ref, alt = parts[8], parts[9]
            seq19 = hg19_dev_seqs.get(chrom)
            if seq19 is None or pos1 < 2 or pos1 >= len(seq19):
                continue
            tri = seq19[pos1 - 2 : pos1 + 1]
            ck = canon_mut_key(tri, ref, alt)
            if ck is None:
                continue
            lv = nonp_lut.get((samp, ck[0], ck[1]))
            if lv is None:
                continue
            _process_snv(chrom, pos1, ref, alt, tri, f"nonPCAWG:{samp}", "nonPCAWG", lv, samp in nonp_sbs17b_zero)

    print("7. Thinning within-donor (>= 200 bp) and writing staged DEV TSV + JSON summary...", flush=True)
    thinned = {k: thin_within_donor(v, min_dist=200) for k, v in events.items()}
    STAGED_TSV.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(STAGED_TSV, "wt", encoding="ascii") as out_fh:
        out_fh.write("sig\tchrom\tpos0_hg38\tdonor\tcohort\tmut_type\tmut_sub\tp_sbs17b\tp_sbs28\tsbs17b_zero_sample\n")
        for sig in ("SBS17b", "SBS28"):
            for ev in thinned[sig]:
                out_fh.write(f"{sig}\t{ev[0]}\t{ev[1]}\t{ev[2]}\t{ev[3]}\t{ev[4]}\t{ev[5]}\t{ev[6]}\t{ev[7]}\t{int(ev[8])}\n")
    staged_sha = hashlib.sha256(STAGED_TSV.read_bytes()).hexdigest()

    summary = {
        "hg38_autosome_split_shares": split_bp,
        "manifest_path": str(MANIFEST_TSV.relative_to(REPO_ROOT)),
        "manifest_sha256": manifest_sha,
        "dev_mask_summary": {
            "trf_applied": trf_used,
            "dev_total_bp": dev_bp,
            "dev_valid_bp": valid_bp,
            "dev_valid_pct": round(100.0 * valid_bp / dev_bp, 2),
        },
        "staged_dev_somatic_sha256": staged_sha,
        "sbs17b_zero_sbs28_pos_exposure_audit": {
            "pcawg_n_samples": len(pcawg_sbs28_pos_sbs17b_zero_projs),
            "pcawg_n_us_controlled": sum(1 for pr in pcawg_sbs28_pos_sbs17b_zero_projs if pr.endswith("-US")),
            "nonpcawg_n_samples": nonp_sbs28_pos_sbs17b_zero,
        },
        "signatures": {
            k: summarize_sig(thinned[k], raw_dev[k], lo_ok[k], masked_ok[k])
            for k in ("SBS17b", "SBS28", "SBS28_clean_sbs17b_neg")
        },
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
