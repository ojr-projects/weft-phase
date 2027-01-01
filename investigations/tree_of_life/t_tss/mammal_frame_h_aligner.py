"""Mammalian RefSeq GFF/EPDnew loader, PRO-seq 5'-end gate, and Frame-H aligner.

Strictly DEV-only via first-line ``SplitGuard.is_dev_chrom`` and
``SplitGuard.is_excluded_locus`` checks in every parser/ortholog loop.
Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import bisect
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.pos_lab_bridge import build_promoter_holes_half_open
from investigations.tree_of_life.t_tss.starts_adapter import (
    TSSCall, _weighted_iqr_5p_to_3p, cds_intervals_to_relative_half_open,
    extract_promoter_sequence, open_text_file, reverse_complement,
)
from investigations.tree_of_life.t_tss.yeast_frame_h_aligner import (
    _affine_nw_block, _find_collinear_anchors,
)

_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_MAP = {a + b + c: _AA[i] for i, (a, b, c) in enumerate((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG")}


@dataclass(frozen=True)
class MammalGene:
    """RefSeq protein-coding gene on a DEV chromosome with 5'-UTR and CDS coordinates."""

    gene_id: str
    symbol: str
    chrom: str
    strand: str
    tx_5p_positions0: tuple[int, ...]
    first_cds_base0: int
    cds_intervals_0: tuple[tuple[int, int], ...]


def load_assembly_report(report_path: str | Path) -> tuple[dict[str, str], dict[str, str]]:
    """Return (alias_to_refseq_nc, refseq_nc_to_ucsc) for assembled chromosomes."""
    safe = check_path_allowed(report_path)
    alias_to_nc, nc_to_ucsc = {}, {}
    with safe.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 10 or ps[1] != "assembled-molecule" or not ps[6].startswith("NC_"):
                continue
            seq_name, mol_num, nc, ucsc = ps[0].strip(), ps[2].strip(), ps[6].strip(), ps[9].strip()
            nc_to_ucsc[nc] = ucsc
            for alias in (nc, seq_name, ucsc, mol_num, f"chr{mol_num}"):
                if alias and alias != "na":
                    alias_to_nc[alias] = nc
    return alias_to_nc, nc_to_ucsc


def load_ucsc_chain_dev(
    chain_path: str | Path, *, dst_species: str, dst_alias_to_nc: Mapping[str, str], guard: SplitGuard
) -> dict[str, tuple[list[int], list[tuple[int, int, str, int, str, int]]]]:
    """Load UCSC liftOver chain keeping ONLY blocks landing on DEV chromosomes."""
    safe = check_path_allowed(chain_path)
    by_c: dict[str, list[tuple[int, int, str, int, str, int]]] = defaultdict(list)
    with gzip.open(safe, "rt", encoding="utf-8") as fh:
        active, sc, tp, qp, qsz, tc, qnc, qst = False, 0, 0, 0, 0, "", "", ""
        for raw in fh:
            if not (ln := raw.strip()) or ln.startswith("#"):
                continue
            if ln.startswith("chain "):
                p = ln.split()
                tc, cand_nc = p[2], dst_alias_to_nc.get(p[7], p[7])
                active = guard.is_dev_chrom(dst_species, cand_nc)
                if active:
                    sc, tp, qsz, qst, qp, qnc = int(p[1]), int(p[5]), int(p[8]), p[9], int(p[10]), cand_nc
            elif active:
                p = ln.split()
                sz = int(p[0])
                if sz > 0:
                    by_c[tc].append((tp, tp + sz, qnc, qp if qst == "+" else (qsz - qp - sz), qst, sc))
                tp, qp, active = (tp + sz + int(p[1]), qp + sz + int(p[2]), True) if len(p) == 3 else (0, 0, False)
    return {ch: ([b[0] for b in blks], blks) for ch, blks in ((c, sorted(v, key=lambda b: (b[0], -b[5]))) for c, v in by_c.items())}


def lift_point_dev(
    chain: Mapping[str, tuple[list[int], list[tuple[int, int, str, int, str, int]]]],
    src_chrom: str, pos0: int, strand: str,
) -> tuple[str, int, str] | None:
    """Lift a single 0-based stranded coordinate to DEV RefSeq NC coordinates."""
    if (ent := chain.get(src_chrom)) is None:
        return None
    starts, blks = ent
    hi, best = bisect.bisect_right(starts, pos0), None
    for i in range(max(0, hi - 64), hi):
        ts, te, qnc, qs, qst, sc = blks[i]
        if ts <= pos0 < te and (best is None or sc > best[0]):
            off = pos0 - ts
            best = (sc, qnc, (qs + off) if qst == "+" else (qs + (te - ts - 1) - off), strand if qst == "+" else ("-" if strand == "+" else "+"))
    return None if best is None else (best[1], best[2], best[3])


def parse_refseq_mammal_genes(gff_path: str | Path, *, species_key: str, guard: SplitGuard) -> list[MammalGene]:
    """Parse DEV-only protein-coding genes with mRNA 5'-ends and merged CDS intervals."""
    safe = check_path_allowed(gff_path)
    gene_meta: dict[str, tuple[str, str, str]] = {}
    tx_to_gene: dict[str, str] = {}
    tx_5p: dict[str, set[int]] = defaultdict(set)
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with open_text_file(safe) as fh:
        for raw in fh:
            if not raw or raw.startswith("#") or len(ps := raw.rstrip("\n").split("\t")) < 9:
                continue
            chrom = ps[0]
            if not guard.is_dev_chrom(species_key, chrom):
                continue
            ftype, strand = ps[2], ps[6]
            if strand not in ("+", "-") or ftype not in ("gene", "mRNA", "CDS"):
                continue
            attrs = {k.strip(): v.strip() for it in ps[8].split(";") if "=" in it for k, v in (it.split("=", 1),)}
            if ftype == "gene":
                if attrs.get("gene_biotype") != "protein_coding":
                    continue
                gid, sym = attrs.get("ID", ""), (attrs.get("gene") or attrs.get("Name") or "").strip()
                if gid and sym:
                    gene_meta[gid] = (sym, chrom, strand)
                    tx_5p[gid].add((int(ps[3]) - 1) if strand == "+" else (int(ps[4]) - 1))
            elif ftype == "mRNA":
                tid, par = attrs.get("ID", ""), attrs.get("Parent", "").split(",")[0]
                if tid and par in gene_meta:
                    tx_to_gene[tid] = par
                    tx_5p[par].add((int(ps[3]) - 1) if strand == "+" else (int(ps[4]) - 1))
            elif ftype == "CDS":
                gid = tx_to_gene.get(attrs.get("Parent", "").split(",")[0], attrs.get("Parent", "").split(",")[0])
                if gid in gene_meta and int(ps[4]) > int(ps[3]) - 1:
                    cds_by_gene[gid].append((int(ps[3]) - 1, int(ps[4])))

    genes: list[MammalGene] = []
    for gid, intervals in sorted(cds_by_gene.items()):
        sym, chrom, strand = gene_meta[gid]
        merged: list[tuple[int, int]] = []
        for s0, e0 in sorted(intervals):
            if merged and s0 <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e0))
            else:
                merged.append((s0, e0))
        first_cds = merged[0][0] if strand == "+" else merged[-1][1] - 1
        if guard.is_excluded_locus(species_key, chrom, first_cds, locus_id=gid, orthogroup_id=sym):
            continue
        genes.append(MammalGene(gid, sym, chrom, strand, tuple(sorted(tx_5p.get(gid, {first_cds}))), first_cds, tuple(merged)))
    return genes


def load_epdnew_tss_dev(
    bed_path: str | Path, *, species_key: str, alias_to_nc: Mapping[str, str],
    guard: SplitGuard, chain: Mapping[str, Any] | None = None,
) -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, int]]:
    """Parse EPDnew 60-bp BED using exact thickStart(+)/thickEnd-1(-) TSS coordinates."""
    safe = check_path_allowed(bed_path)
    counts: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    stats = {"n_total_bed": 0, "n_lifted": 0, "n_dev_kept": 0, "n_excluded_skipped": 0}
    with open_text_file(safe) as fh:
        for raw in fh:
            if not (ln := raw.strip()) or ln.startswith(("#", "track ", "browser ")) or len(ps := ln.split()) < 8:
                continue
            stats["n_total_bed"] += 1
            src_chrom, name, strand = ps[0], ps[3], ps[5]
            if strand not in ("+", "-"):
                continue
            tss0 = int(ps[6]) if strand == "+" else (int(ps[7]) - 1)
            if chain is not None:
                if (lifted := lift_point_dev(chain, src_chrom, tss0, strand)) is None:
                    continue
                nc_chrom, nc_tss, nc_strand = lifted
            else:
                nc_chrom, nc_tss, nc_strand = alias_to_nc.get(src_chrom, src_chrom), tss0, strand
            stats["n_lifted"] += 1
            if not guard.is_dev_chrom(species_key, nc_chrom):
                continue
            if guard.is_excluded_locus(species_key, nc_chrom, nc_tss, locus_id=name, orthogroup_id=name.rsplit("_", 1)[0]):
                stats["n_excluded_skipped"] += 1
                continue
            counts[(nc_chrom, nc_strand)][nc_tss] += 10.0
            stats["n_dev_kept"] += 1
    return {k: dict(v) for k, v in counts.items()}, stats


def call_mammal_tss_clusters(
    ctss_by_cs: Mapping[tuple[str, str], Mapping[int, float]], *,
    genes: Sequence[MammalGene], species_key: str, guard: SplitGuard,
    fasta_seqs: Mapping[str, str] | None = None, half_win: int = 550,
    cluster_half_w: int = 50, min_tags: float = 5.0, max_tx5_up_bp: int = 2000, max_tx5_dn_bp: int = 500,
) -> tuple[list[TSSCall], dict[str, str]]:
    """Cluster 1-bp TSS tags and link to DEV RefSeq protein-coding genes (intron-5'UTR aware)."""
    tmp_pts: dict[tuple[str, str], list[tuple[int, MammalGene]]] = defaultdict(list)
    for g in genes:
        if guard.is_dev_chrom(species_key, g.chrom):
            for p5 in g.tx_5p_positions0:
                tmp_pts[(g.chrom, g.strand)].append((p5, g))
            tmp_pts[(g.chrom, g.strand)].append((g.first_cds_base0, g))
    gene_pts = {cs: ([x[0] for x in lst], lst) for cs, lst in ((k, sorted(v, key=lambda x: x[0])) for k, v in tmp_pts.items())}

    raw_clusters: list[tuple[str, str, int, float, float, float, float]] = []
    for (chrom, strand), pos_map in sorted(ctss_by_cs.items()):
        if not guard.is_dev_chrom(species_key, chrom):
            continue
        rem = {int(p): float(w) for p, w in pos_map.items() if float(w) > 0.0}
        for t_dom in sorted(rem.keys(), key=lambda p: (rem[p], -p if strand == "+" else p), reverse=True):
            if t_dom not in rem:
                continue
            dom_w = rem[t_dom]
            members = [(p, rem.pop(p)) for p in range(t_dom - cluster_half_w, t_dom + cluster_half_w + 1) if p in rem]
            if (tot_w := float(sum(w for _, w in members))) >= min_tags:
                mean_p, iqr = _weighted_iqr_5p_to_3p(members, strand)
                raw_clusters.append((chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr))

    best_by_gene: dict[str, TSSCall] = {}
    gid_to_sym: dict[str, str] = {}
    pad = max(max_tx5_up_bp, max_tx5_dn_bp) + 50
    for chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr in raw_clusters:
        if (ent := gene_pts.get((chrom, strand))) is None:
            continue
        coords, lst = ent
        best_g, best_d = None, None
        for idx in range(bisect.bisect_left(coords, t_dom - pad), bisect.bisect_right(coords, t_dom + pad)):
            p5, g = lst[idx]
            rel = (t_dom - p5) if strand == "+" else (p5 - t_dom)
            if -max_tx5_up_bp <= rel <= max_tx5_dn_bp and (best_d is None or abs(rel) < best_d):
                best_d, best_g = abs(rel), g
        if best_g is None or guard.is_excluded_locus(species_key, chrom, t_dom, locus_id=best_g.gene_id, orthogroup_id=best_g.symbol):
            continue
        pseq = extract_promoter_sequence(fasta_seqs[chrom], t_dom, strand, half_win=half_win) if (fasta_seqs and chrom in fasta_seqs) else None
        if fasta_seqs is not None and pseq is None:
            continue
        utr5 = (best_g.first_cds_base0 - t_dom) if strand == "+" else (t_dom - best_g.first_cds_base0)
        call = TSSCall(best_g.gene_id, chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr, int(utr5), cds_intervals_to_relative_half_open(best_g.cds_intervals_0, t_dom, strand), pseq, True)
        if (prev := best_by_gene.get(best_g.gene_id)) is None or call.total_tags > prev.total_tags:
            best_by_gene[best_g.gene_id], gid_to_sym[best_g.gene_id] = call, best_g.symbol
    return sorted(best_by_gene.values(), key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id)), gid_to_sym


def evaluate_proseq_5p_vs_cage(
    cage_calls: Sequence[TSSCall], proseq_5p_ctss: Mapping[tuple[str, str], Mapping[int, float]], *,
    search_half_w: int = 50, min_proseq_tags: float = 5.0,
) -> dict[str, Any]:
    """Gate 1: Compare short-insert PE PRO-seq 5'-end peaks against CAGE TSS anchors."""
    signed_offsets: list[float] = []
    for call in cage_calls:
        if not (pmap := proseq_5p_ctss.get((call.chrom, call.strand))):
            continue
        local = [(p, w) for p in range(call.tss_pos0 - search_half_w, call.tss_pos0 + search_half_w + 1) if (w := pmap.get(p, 0.0)) > 0.0]
        if float(sum(w for _, w in local)) < min_proseq_tags:
            continue
        t_pro = max(local, key=lambda pw: (pw[1], -pw[0] if call.strand == "+" else pw[0]))[0]
        signed_offsets.append(float(t_pro - call.tss_pos0) if call.strand == "+" else float(call.tss_pos0 - t_pro))
    arr = np.asarray(signed_offsets, dtype=np.float64)
    if arr.size < 5:
        return {"n_cage_anchors": len(cage_calls), "n_shared_promoters": int(arr.size), "median_signed_bias_bp": float("nan"), "mean_signed_bias_bp": float("nan"), "iqr_signed_bp": float("nan"), "q25_signed_bp": float("nan"), "q75_signed_bp": float("nan"), "median_abs_delta_tss_bp": float("nan"), "frac_exact_0bp": 0.0, "frac_within_2bp": 0.0, "frac_within_5bp": 0.0, "proseq_5p_pass": False}
    q25, med, q75 = np.quantile(arr, [0.25, 0.50, 0.75])
    iqr = float(q75 - q25)
    return {
        "n_cage_anchors": len(cage_calls), "n_shared_promoters": int(arr.size),
        "median_signed_bias_bp": float(med), "mean_signed_bias_bp": float(np.mean(arr)),
        "iqr_signed_bp": iqr, "q25_signed_bp": float(q25), "q75_signed_bp": float(q75),
        "median_abs_delta_tss_bp": float(np.median(np.abs(arr))),
        "frac_exact_0bp": float(np.mean(arr == 0.0)), "frac_within_2bp": float(np.mean(np.abs(arr) <= 2.0)),
        "frac_within_5bp": float(np.mean(np.abs(arr) <= 5.0)),
        "proseq_5p_pass": bool(abs(float(med)) <= 2.0 and iqr <= 8.0 and arr.size >= 50),
    }


def _translate_mammal_cds(gene: MammalGene, fasta_seqs: Mapping[str, str]) -> str:
    if (contig := fasta_seqs.get(gene.chrom)) is None:
        return ""
    dna = "".join(contig[s0:e0] for s0, e0 in gene.cds_intervals_0)
    if gene.strand == "-":
        dna = reverse_complement(dna)
    return "".join(_CODON_MAP.get(dna[i : i + 3], "X") for i in range(0, len(dna) - 2, 3))


def match_mammal_1to1_orthologs(
    genes_a: Sequence[MammalGene], genes_b: Sequence[MammalGene],
    fasta_a: Mapping[str, str], fasta_b: Mapping[str, str],
    sp_a: str, sp_b: str, guard: SplitGuard, *, min_kmer_jaccard: float = 0.25,
) -> list[tuple[str, str, str]]:
    """Find 1:1 DEV mammalian orthologs by unique HGNC symbol + peptide 6-mer verification."""
    by_a: dict[str, list[MammalGene]] = defaultdict(list)
    by_b: dict[str, list[MammalGene]] = defaultdict(list)
    for g in genes_a:
        if guard.is_dev_chrom(sp_a, g.chrom) and not guard.is_excluded_locus(sp_a, g.chrom, g.first_cds_base0, locus_id=g.gene_id, orthogroup_id=g.symbol) and not g.symbol.startswith("LOC"):
            by_a[g.symbol.upper()].append(g)
    for g in genes_b:
        if guard.is_dev_chrom(sp_b, g.chrom) and not guard.is_excluded_locus(sp_b, g.chrom, g.first_cds_base0, locus_id=g.gene_id, orthogroup_id=g.symbol) and not g.symbol.startswith("LOC"):
            by_b[g.symbol.upper()].append(g)
    pairs: list[tuple[str, str, str]] = []
    for sym in sorted(set(by_a) & set(by_b)):
        if len(by_a[sym]) != 1 or len(by_b[sym]) != 1:
            continue
        ga, gb = by_a[sym][0], by_b[sym][0]
        aa_a, aa_b = _translate_mammal_cds(ga, fasta_a), _translate_mammal_cds(gb, fasta_b)
        if len(aa_a) < 30 or len(aa_b) < 30:
            continue
        ka = {aa_a[i : i + 6] for i in range(0, len(aa_a) - 5, 2) if "X" not in aa_a[i : i + 6]}
        kb = {aa_b[i : i + 6] for i in range(0, len(aa_b) - 5, 2) if "X" not in aa_b[i : i + 6]}
        if ka and kb and (len(ka & kb) / float(min(len(ka), len(kb)))) >= min_kmer_jaccard:
            pairs.append((sym, ga.gene_id, gb.gene_id))
    return pairs


def _align_mammal_pair_worker(task: tuple[Any, ...]) -> tuple[str, dict[str, Any]] | None:
    og_id, gid_a, gid_b, fa_seq, fb_seq, flank = task
    anchors = _find_collinear_anchors(fa_seq, fb_seq, k=11, max_diag_shift=320) or _find_collinear_anchors(fa_seq, fb_seq, k=9, max_diag_shift=320)
    if len(anchors) < 2:
        return None
    pa, pb, prev_a, prev_b = [], [], 0, 0
    for ax, bx, ln in anchors:
        ga, gb = _affine_nw_block(fa_seq[prev_a:ax], fb_seq[prev_b:bx], max_band=45)
        pa.extend((ga, fa_seq[ax : ax + ln])); pb.extend((gb, fb_seq[bx : bx + ln]))
        prev_a, prev_b = ax + ln, bx + ln
    ta, tb = _affine_nw_block(fa_seq[prev_a:], fb_seq[prev_b:], max_band=45)
    aln_a, aln_b = "".join(pa + [ta]), "".join(pb + [tb])
    n_cols = len(aln_a)
    a2c, b2c = {}, {}
    c2a, c2b = np.full(n_cols, -1, dtype=np.int32), np.full(n_cols, -1, dtype=np.int32)
    ia = ib = 0
    for c in range(n_cols):
        if aln_a[c] != "-":
            a2c[ia], c2a[c], ia = c, ia, ia + 1
        if aln_b[c] != "-":
            b2c[ib], c2b[c], ib = c, ib, ib + 1
    if flank not in a2c or flank not in b2c:
        return None
    c_ta, c_tb = a2c[flank], b2c[flank]
    c_anc = (c_ta + c_tb) // 2
    ident = lambda lo, hi: sum(1 for k in range(max(0, lo), min(n_cols, hi)) if aln_a[k] == aln_b[k] != "-") / float(max(1, min(n_cols, hi) - max(0, lo)))
    up_id, dn_id, co_id = ident(c_anc - 950, c_anc - 550), ident(c_anc + 550, c_anc + 950), ident(c_anc - 150, c_anc + 250)
    if max(up_id, dn_id) < 0.45 or co_id < 0.45:
        return None
    n_ind = sum(1 for k in range(max(0, c_anc - 50), min(n_cols, c_anc + 171)) if aln_a[k] == "-" or aln_b[k] == "-")
    anc_ia, anc_ib = int(c2a[c_anc]), int(c2b[c_anc])
    for d in range(1, 50):
        if anc_ia < 0 and c_anc + d < n_cols and c2a[c_anc + d] >= 0: anc_ia = int(c2a[c_anc + d])
        if anc_ia < 0 and c_anc - d >= 0 and c2a[c_anc - d] >= 0: anc_ia = int(c2a[c_anc - d])
        if anc_ib < 0 and c_anc + d < n_cols and c2b[c_anc + d] >= 0: anc_ib = int(c2b[c_anc + d])
        if anc_ib < 0 and c_anc - d >= 0 and c2b[c_anc - d] >= 0: anc_ib = int(c2b[c_anc - d])
    if anc_ia < 0 or anc_ib < 0:
        return None
    return og_id, {"gid_a": gid_a, "gid_b": gid_b, "c_ta_rel": int(c_ta - c_anc), "c_tb_rel": int(c_tb - c_anc), "delta_tss_bp": int(c_tb - c_ta), "n_indels_core": int(n_ind), "core_identity": float(co_id), "ext_up_identity": float(up_id), "ext_dn_identity": float(dn_id), "shift_a": int(anc_ia - flank), "shift_b": int(anc_ib - flank)}


def _shift_hist(row: np.ndarray, sh: int, w_len: int) -> np.ndarray:
    arr = np.zeros(w_len, dtype=np.float32)
    if abs(sh) < w_len:
        if sh >= 0:
            arr[: w_len - sh] = row[sh:]
        else:
            arr[-sh:] = row[: w_len + sh]
    return arr


def build_mammal_frame_h_pairs(
    pair_name: str, sp_a: str, sp_b: str, orthologs: Sequence[tuple[str, str, str]],
    calls_a: Mapping[str, TSSCall], calls_b: Mapping[str, TSSCall],
    fasta_a: Mapping[str, str], fasta_b: Mapping[str, str],
    hists_a: Mapping[str, tuple[Mapping[str, int], np.ndarray]],
    hists_b: Mapping[str, tuple[Mapping[str, int], np.ndarray]],
    guard: SplitGuard, *, flank_bp: int = 1100, hist_half_win: int = 500, seq_half_win: int = 550, max_workers: int = 6,
) -> dict[str, Any]:
    """Construct Frame-H 1:1 syntenic DEV mammalian promoter pairs and projected tracks."""
    tasks, meta = [], {}
    for og_id, gid_a, gid_b in orthologs:
        ca, cb = calls_a.get(gid_a), calls_b.get(gid_b)
        if ca is None or cb is None or not (guard.is_dev_chrom(sp_a, ca.chrom) and guard.is_dev_chrom(sp_b, cb.chrom)):
            continue
        if guard.is_excluded_locus(sp_a, ca.chrom, ca.tss_pos0, locus_id=gid_a, orthogroup_id=og_id) or guard.is_excluded_locus(sp_b, cb.chrom, cb.tss_pos0, locus_id=gid_b, orthogroup_id=og_id):
            continue
        fa_seq = extract_promoter_sequence(fasta_a[ca.chrom], ca.tss_pos0, ca.strand, half_win=flank_bp)
        fb_seq = extract_promoter_sequence(fasta_b[cb.chrom], cb.tss_pos0, cb.strand, half_win=flank_bp)
        if fa_seq is not None and fb_seq is not None:
            meta[og_id] = (ca, cb); tasks.append((og_id, gid_a, gid_b, fa_seq, fb_seq, flank_bp))

    aligned: list[tuple[str, dict[str, Any]]] = []
    if tasks:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            aligned = [r for r in ex.map(_align_mammal_pair_worker, tasks, chunksize=16) if r is not None]

    w_len, records = 2 * hist_half_win + 1, []
    for og_id, res in aligned:
        ca, cb = meta[og_id]
        anc_a = ca.tss_pos0 + (res["shift_a"] if ca.strand == "+" else -res["shift_a"])
        anc_b = cb.tss_pos0 + (res["shift_b"] if cb.strand == "+" else -res["shift_b"])
        seq_a = extract_promoter_sequence(fasta_a[ca.chrom], anc_a, ca.strand, half_win=seq_half_win)
        seq_b = extract_promoter_sequence(fasta_b[cb.chrom], anc_b, cb.strand, half_win=seq_half_win)
        if seq_a is None or seq_b is None:
            continue
        sh_a, sh_b = float(res["shift_a"]), float(res["shift_b"])
        holes = build_promoter_holes_half_open(
            tss_rel_offsets_bp=(float(res["c_ta_rel"]), float(res["c_tb_rel"])),
            cds_intervals_rel_bp=[(lo - sh_a, hi - sh_a) for lo, hi in ca.cds_intervals_rel_bp] + [(lo - sh_b, hi - sh_b) for lo, hi in cb.cds_intervals_rel_bp],
        )
        records.append({
            "orthogroup_id": og_id, "gene_id_a": ca.gene_id, "gene_id_b": cb.gene_id,
            "chrom_a": ca.chrom, "chrom_b": cb.chrom, "strand_a": ca.strand, "strand_b": cb.strand,
            "anc_pos0_a": int(anc_a), "anc_pos0_b": int(anc_b),
            "c_tss_a_rel": res["c_ta_rel"], "c_tss_b_rel": res["c_tb_rel"], "delta_tss_bp": res["delta_tss_bp"],
            "n_indels_core": res["n_indels_core"], "is_s_indel0": bool(res["n_indels_core"] == 0),
            "is_s_indel_small": bool(res["n_indels_core"] <= 5), "is_h1_stable_tss": bool(abs(res["delta_tss_bp"]) <= 3),
            "core_identity": res["core_identity"], "ext_dn_identity": res["ext_dn_identity"],
            "block_id_100kb": f"{ca.chrom}:{anc_a // 100000}", "seq_a": seq_a, "seq_b": seq_b,
            "union_holes_json": json.dumps([[float(lo), float(hi)] for lo, hi in holes]),
            "proj_a": {hk: _shift_hist(mat[id2r[ca.gene_id]], res["shift_a"], w_len) for hk, (id2r, mat) in hists_a.items()},
            "proj_b": {hk: _shift_hist(mat[id2r[cb.gene_id]], res["shift_b"], w_len) for hk, (id2r, mat) in hists_b.items()},
        })

    n = len(records)
    stats = {
        "n_ortholog_candidates": len(orthologs), "n_with_both_tss": len(tasks), "n_frame_h_aligned": n,
        "n_h1_stable_tss": int(sum(1 for r in records if r["is_h1_stable_tss"])),
        "n_s_indel0": int(sum(1 for r in records if r["is_s_indel0"])),
        "n_s_indel_small": int(sum(1 for r in records if r["is_s_indel_small"])),
        "median_abs_delta_tss_bp": float(np.median([abs(r["delta_tss_bp"]) for r in records])) if n else float("nan"),
        "median_core_identity": float(np.median([r["core_identity"] for r in records])) if n else float("nan"),
    }
    packed: dict[str, Any] = {
        "pair_name": pair_name, "species_a": sp_a, "species_b": sp_b, "stats": stats,
        "offsets_bp": np.arange(-hist_half_win, hist_half_win + 1, dtype=np.int32),
        **{k: np.array([r[k] for r in records], dtype=dt) for k, dt in (
            ("orthogroup_id", str), ("gene_id_a", str), ("gene_id_b", str), ("chrom_a", str), ("chrom_b", str),
            ("strand_a", str), ("strand_b", str), ("anc_pos0_a", np.int64), ("anc_pos0_b", np.int64),
            ("c_tss_a_rel", np.int32), ("c_tss_b_rel", np.int32), ("delta_tss_bp", np.int32), ("n_indels_core", np.int32),
            ("is_s_indel0", bool), ("is_s_indel_small", bool), ("is_h1_stable_tss", bool),
            ("core_identity", np.float32), ("ext_dn_identity", np.float32),
            ("block_id_100kb", str), ("seq_a", str), ("seq_b", str), ("union_holes_json", str),
        )},
    }
    for hk in hists_a:
        packed[f"hist_a_{hk}"] = np.stack([r["proj_a"][hk] for r in records]) if n else np.zeros((0, w_len), dtype=np.float32)
    for hk in hists_b:
        packed[f"hist_b_{hk}"] = np.stack([r["proj_b"][hk] for r in records]) if n else np.zeros((0, w_len), dtype=np.float32)
    return packed


def merge_ctss_maps(maps: Sequence[Mapping[tuple[str, str], Mapping[int, float]]]) -> dict[tuple[str, str], dict[int, float]]:
    """Sum multiple stranded 1-bp CTSS dictionaries."""
    merged: dict[tuple[str, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    for mp in maps:
        for cs, pmap in mp.items():
            for pos, w in pmap.items():
                merged[cs][int(pos)] += float(w)
    return {k: dict(v) for k, v in merged.items()}


def pack_mammal_species_npz(
    calls: Sequence[TSSCall], gid_to_sym: Mapping[str, str], offs: np.ndarray,
    d1: Mapping[str, Any], d2: Mapping[str, Any], pause_counts: np.ndarray,
    cd4_active_mask: np.ndarray, tss_source: str,
) -> dict[str, np.ndarray]:
    """Pack per-species DEV promoter sequences and 2-donor Micro-C tracks (pickle-free)."""
    f32 = lambda a: np.asarray(a, dtype=np.float32)
    return {
        "offsets_bp": offs, "gene_id": np.array([c.gene_id for c in calls], dtype=str),
        "symbol": np.array([gid_to_sym.get(c.gene_id, c.gene_id) for c in calls], dtype=str),
        "chrom": np.array([c.chrom for c in calls], dtype=str), "strand": np.array([c.strand for c in calls], dtype=str),
        "tss_pos0": np.array([c.tss_pos0 for c in calls], dtype=np.int64),
        "total_tags": np.array([c.total_tags for c in calls], dtype=np.float32),
        "iqr_bp": np.array([c.iqr_bp for c in calls], dtype=np.float32),
        "utr5_len_bp": np.array([c.utr5_len_bp for c in calls], dtype=np.int32),
        "promoter_seq": np.array([c.promoter_seq or "" for c in calls], dtype=str),
        "cds_intervals_json": np.array([json.dumps([[lo, hi] for lo, hi in c.cds_intervals_rel_bp]) for c in calls], dtype=str),
        "tss_source": np.array([tss_source], dtype=str), "proseq_pause_counts": f32(pause_counts),
        "is_cd4_active": np.asarray(cd4_active_mask, dtype=bool),
        "microc_mono_h1": f32(d1["mono"]), "microc_mono_h2": f32(d2["mono"]),
        "microc_core_h1": f32(d1["core"]), "microc_core_h2": f32(d2["core"]),
        "microc_cut73_h1": f32(d1["cut73"]), "microc_cut73_h2": f32(d2["cut73"]),
    }
