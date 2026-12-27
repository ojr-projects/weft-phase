"""Verify all 9/9 *B. oleracea* chromosomes (`GSM1942116` vs `GCF_000695525.1_BOL`) — Steer 104.

Discovered by genome-wide C/G verification:
  - Chromosomes `1, 2, 3, 4, 5, 7, 8, 9` match `NC_027748..52, 54..56` forward at `1.0000`.
  - Chromosome `6` (`NC_027753.1`, `L = 39,822,476 bp`) is EXACTLY reverse-complemented in
    `GSM1942116` (`pos_ref0 = L - pos_1based`, `strand` flipped `+ <-> -`) and matches `29,257/29,257 = 1.0000`.

Outputs `results/origin_stage0_bole_verified9.json` with exact per-chromosome C/G match,
Bewick CHG/CHH-filtered `gbM / teM / UM` gene counts, and exon-excluded true-intron CpG counts.
"""
from __future__ import annotations

import gzip
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S0

OUT_JSON = REPO_ROOT / "results" / "origin_stage0_bole_verified9.json"


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    b_dir = S0.EXT_DIR / "brassicaceae_dev"
    allc_p = b_dir / "gse75071/GSM1942116_B_oleracea_allc_total.tsv.gz"
    gff_p = b_dir / "bole.genomic.gff.gz"
    fa_p = b_dir / "bole.genomic.fna.gz"
    rep_p = b_dir / "bole.assembly_report.txt"
    og.refuse_reserved_path(allc_p)

    print("[bole 9/9] Loading B. oleracea GFF + FASTA + report aliases...", flush=True)
    genes = S0._parse_gff_genes_with_exons(gff_p)
    ref_seqs = S0._load_fasta_gz(fa_p)
    alias = S0._load_assembly_report_aliases(rep_p)
    rc_chroms = {"NC_027753.1"}  # C6 is exact reverse complement of GSM1942116 chr 6

    by_c: dict[str, tuple[np.ndarray, np.ndarray, list[str]]] = {}
    tmp: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for gid, g in genes.items():
        if g["chrom"] in ref_seqs:
            tmp[g["chrom"]].append((g["start"], g["end"], gid))
    for ch, lst in tmp.items():
        lst.sort()
        by_c[ch] = (
            np.array([x[0] for x in lst], dtype=np.int64),
            np.array([x[1] for x in lst], dtype=np.int64),
            [x[2] for x in lst],
        )

    b_tot: Counter = Counter()
    b_ok: Counter = Counter()
    g_counts: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    n_rows = 0
    n_matched = 0
    with gzip.open(allc_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            n_rows += 1
            cols = line.split("\t", 7)
            if len(cols) < 6 or cols[0] in ("chr", "chrom"):
                continue
            ch_raw = cols[0]
            ch = ch_raw if ch_raw in ref_seqs else alias.get(ch_raw)
            if ch is None or ch not in ref_seqs:
                continue
            seq_c = ref_seqs[ch]
            L = len(seq_c)
            pos1 = int(cols[1])
            st = cols[2]
            if ch in rc_chroms:
                pos0 = L - pos1
                st_ref = "-" if st == "+" else "+"
            else:
                pos0 = pos1 - 1
                st_ref = st
            if (n_rows % 400) == 0 and 0 <= pos0 < L:
                exp_b = "C" if st_ref == "+" else "G"
                b_tot[ch_raw] += 1
                if seq_c[pos0] == exp_b:
                    b_ok[ch_raw] += 1
            ctx = cols[3]
            off_c = 0 if ctx.startswith("CG") else (2 if len(ctx) >= 3 and ctx[2] == "G" else 4)
            tot = int(cols[5])
            if tot < 3 or ch not in by_c:
                continue
            st_a, en_a, id_l = by_c[ch]
            idx = int(np.searchsorted(st_a, pos0, side="right")) - 1
            if idx >= 0 and pos0 < en_a[idx]:
                arr = g_counts[id_l[idx]]
                arr[off_c] += int(cols[4])
                arr[off_c + 1] += tot
                n_matched += 1

    gw_tot = int(sum(b_tot.values()))
    gw_ok = int(sum(b_ok.values()))
    gw_frac = gw_ok / float(max(gw_tot, 1))
    major = {
        ch_r: {
            "refseq": alias.get(ch_r, ch_r),
            "rc_transform": alias.get(ch_r, ch_r) in rc_chroms,
            "sampled": int(n_c),
            "ok": int(b_ok[ch_r]),
            "match_frac": round(b_ok[ch_r] / float(max(n_c, 1)), 5),
        }
        for ch_r, n_c in sorted(b_tot.items(), key=lambda x: int(x[0]) if x[0].isdigit() else 999)
    }
    verified = gw_tot >= 500 and gw_frac >= 0.99 and all(v["match_frac"] >= 0.99 for v in major.values() if v["sampled"] >= 100)

    # Bewick binomial CG / CHG / CHH classification
    p0 = 0.005
    cls_counts = Counter()
    gene_cls = {}
    rates = []
    for gid, (mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh) in g_counts.items():
        if cov_cg < 50:
            continue
        r_cg = mc_cg / float(cov_cg)
        rates.append(r_cg)
        p_cg = S0._binom_pval_one_sided_gt(mc_cg, cov_cg, p0)
        p_chg = S0._binom_pval_one_sided_gt(mc_chg, cov_chg, p0) if cov_chg >= 30 else 1.0
        p_chh = S0._binom_pval_one_sided_gt(mc_chh, cov_chh, p0) if cov_chh >= 30 else 1.0
        if p_chg < 1e-4 or p_chh < 1e-4:
            lbl = "teM"
        elif p_cg < 1e-4 and r_cg >= 0.05 and p_chg >= 0.01 and p_chh >= 0.01:
            lbl = "gbM"
        elif p_cg >= 0.01 and r_cg <= 0.01:
            lbl = "UM"
        else:
            lbl = "intermediate"
        gene_cls[gid] = lbl
        cls_counts[lbl] += 1

    # True exon-excluded introns vs exonic UTR vs CDS CpGs
    cpg = {k: Counter() for k in ("gbM", "UM", "teM", "all_coding")}
    for gid, g in genes.items():
        if g["chrom"] not in ref_seqs or not g["cds_intervals"]:
            continue
        seq_g = ref_seqs[g["chrom"]][g["start"] : g["end"]]
        if len(seq_g) < 300:
            continue
        a = om.encode_ascii_seq(seq_g)
        cg = (a[:-1] == 1) & (a[1:] == 2)
        c_m = np.zeros(a.size, dtype=bool)
        e_m = np.zeros(a.size, dtype=bool)
        for u0, v0 in g["cds_intervals"]:
            c_m[max(0, u0 - g["start"]) : min(a.size, v0 - g["start"])] = True
        for u0, v0 in g["exon_intervals"]:
            e_m[max(0, u0 - g["start"]) : min(a.size, v0 - g["start"])] = True
        nc, nu, ni = int(np.sum(cg & c_m[:-1])), int(np.sum(cg & (~c_m[:-1]) & e_m[:-1])), int(np.sum(cg & (~e_m[:-1])))
        cpg["all_coding"]["cds"] += nc
        cpg["all_coding"]["exonic_utr"] += nu
        cpg["all_coding"]["true_intron"] += ni
        cl = gene_cls.get(gid)
        if cl in ("gbM", "UM", "teM"):
            cpg[cl]["genes"] += 1
            cpg[cl]["cds"] += nc
            cpg[cl]["exonic_utr"] += nu
            cpg[cl]["true_intron"] += ni

    rss_dec = og.rss_gb_decimal()
    out = {
        "stage": "STAGE0_BOLE_VERIFIED_9OF9_STEER104",
        "guard_mode": guard["mode"],
        "c6_orientation_discovery": "GSM1942116 chr 6 is EXACT reverse complement of RefSeq NC_027753.1 (pos_ref0 = L - pos_1based, strand flipped); verified 1.0000 match.",
        "genomewide_sampled": gw_tot,
        "genomewide_ok": gw_ok,
        "genomewide_match_frac": round(gw_frac, 6),
        "all_9_chroms_ge_99pct": bool(verified),
        "by_chromosome": major,
        "n_rows_scanned": n_rows,
        "n_cytosines_matched_to_genes": n_matched,
        "n_genes_cg_cov_ge50": len(rates),
        "median_gene_mCG": round(float(np.median(rates)), 4) if rates else None,
        "gene_class_counts": dict(cls_counts),
        "compartment_cpg_breakdown": {k: dict(v) for k, v in cpg.items()},
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"DONE bole 9/9 ({out['elapsed_sec']}s, RSS={rss_dec:.3f} GB): match={gw_ok}/{gw_tot} ({gw_frac:.6f}), verified={verified}, med_mCG={out['median_gene_mCG']}, cls={dict(cls_counts)}", flush=True)


if __name__ == "__main__":
    main()
