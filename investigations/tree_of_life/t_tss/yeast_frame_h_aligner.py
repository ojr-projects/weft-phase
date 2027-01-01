"""1:1 syntenic Saccharomyces ortholog discovery and Frame-H promoter aligner.

Strictly DEV-only (enforces ``SplitGuard.is_dev_chrom`` and ``is_excluded_locus``
as the first statement in every loop). Zero AST ``assert`` statements
(``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import itertools
import json
from typing import Any, Mapping, Sequence

import numpy as np

from investigations.tree_of_life.t_tss.ceiling_and_gates import evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard
from investigations.tree_of_life.t_tss.map_adapter import TIER3_CAP
from investigations.tree_of_life.t_tss.pos_lab_bridge import build_promoter_holes_half_open
from investigations.tree_of_life.t_tss.starts_adapter import (
    GeneModel,
    TSSCall,
    _weighted_iqr_5p_to_3p,
    cds_intervals_to_relative_half_open,
    extract_promoter_sequence,
    reverse_complement,
)


def call_tss_clusters_fast(
    ctss_by_chr_strand: Mapping[tuple[str, str], Mapping[int, float]],
    *,
    genes: Sequence[GeneModel],
    fasta_seqs: Mapping[str, str] | None = None,
    half_win: int = 550,
    cluster_half_w: int = 50,
    min_tags: float = 5.0,
    max_utr5_bp: int = 1000,
    max_downstream_into_cds_bp: int = 50,
) -> list[TSSCall]:
    """Exact O(K log K) greedy +/-50 bp dominant-TSS clustering (identical to starts_adapter)."""
    genes_by_cs: dict[tuple[str, str], list[GeneModel]] = defaultdict(list)
    for g in genes:
        genes_by_cs[(g.chrom, g.strand)].append(g)
    raw_clusters: list[tuple[str, str, int, float, float, float, float]] = []
    for (chrom, strand), pos_map in sorted(ctss_by_chr_strand.items()):
        rem = {int(p): float(w) for p, w in pos_map.items() if float(w) > 0.0}
        order = sorted(rem.keys(), key=lambda p: (rem[p], -p if strand == "+" else p), reverse=True)
        for t_dom in order:
            if t_dom not in rem:
                continue
            dom_w = rem[t_dom]
            members = [(p, rem.pop(p)) for p in range(t_dom - cluster_half_w, t_dom + cluster_half_w + 1) if p in rem]
            tot_w = float(sum(w for _, w in members))
            if tot_w >= min_tags:
                mean_p, iqr = _weighted_iqr_5p_to_3p(members, strand)
                raw_clusters.append((chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr))
    best_by_gene: dict[str, TSSCall] = {}
    for chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr in raw_clusters:
        bg, bu = None, None
        for g in genes_by_cs.get((chrom, strand), ()):
            utr5 = (g.first_cds_base0 - t_dom) if strand == "+" else (t_dom - g.first_cds_base0)
            if -max_downstream_into_cds_bp <= utr5 <= max_utr5_bp and (bu is None or abs(utr5) < abs(bu)):
                bu, bg = utr5, g
        if bg is None or bu is None:
            continue
        pseq = extract_promoter_sequence(fasta_seqs[chrom], t_dom, strand, half_win=half_win) if (fasta_seqs and chrom in fasta_seqs) else None
        if fasta_seqs is not None and pseq is None:
            continue
        call = TSSCall(bg.gene_id, chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr, int(bu), cds_intervals_to_relative_half_open(bg.cds_intervals_0, t_dom, strand), pseq, True)
        prev = best_by_gene.get(bg.gene_id)
        if prev is None or call.total_tags > prev.total_tags:
            best_by_gene[bg.gene_id] = call
    return sorted(best_by_gene.values(), key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id))

_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_TABLE = {a + b + c: _AA[i] for i, (a, b, c) in enumerate(itertools.product("TCAG", repeat=3))}


def translate_gene_cds(gene: GeneModel, fasta_seqs: Mapping[str, str]) -> str:
    """Translate a protein-coding GeneModel CDS on a DEV chromosome."""
    contig = fasta_seqs.get(gene.chrom)
    if contig is None:
        return ""
    dna = "".join(contig[s0:e0] for s0, e0 in gene.cds_intervals_0)
    if gene.strand == "-":
        dna = reverse_complement(dna)
    return "".join(_CODON_TABLE.get(dna[i : i + 3], "X") for i in range(0, len(dna) - 2, 3))


def build_species_protein_index(
    species_key: str,
    genes: Sequence[GeneModel],
    fasta_seqs: Mapping[str, str],
    split_guard: SplitGuard,
    *,
    min_aa_len: int = 40,
) -> list[dict[str, Any]]:
    """Translate DEV-only non-excluded genes for reciprocal-best ortholog matching."""
    out: list[dict[str, Any]] = []
    for g in genes:
        if not split_guard.is_dev_chrom(species_key, g.chrom):
            continue
        if split_guard.is_excluded_locus(species_key, g.chrom, g.first_cds_base0, locus_id=g.gene_id):
            continue
        aa = translate_gene_cds(g, fasta_seqs)
        if len(aa) >= min_aa_len:
            out.append({"gene_id": g.gene_id, "aa": aa})
    return out


def match_reciprocal_best_orthologs(
    prots_a: Sequence[Mapping[str, Any]],
    prots_b: Sequence[Mapping[str, Any]],
    *,
    kmer: int = 8,
    step: int = 2,
    min_shared: int = 5,
    min_margin: int = 2,
) -> list[tuple[str, str, int]]:
    """Find 1:1 reciprocal-best peptide orthologs via unique k-mer voting."""
    def _uniq_index(prots: Sequence[Mapping[str, Any]]) -> dict[str, int]:
        km_map: dict[str, list[int]] = defaultdict(list)
        for idx, rec in enumerate(prots):
            aa = rec["aa"]
            seen: set[str] = set()
            for j in range(0, len(aa) - kmer + 1, step):
                km = aa[j : j + kmer]
                if "X" not in km and "*" not in km and km not in seen:
                    seen.add(km)
                    km_map[km].append(idx)
        return {km: idxs[0] for km, idxs in km_map.items() if len(idxs) == 1}

    uniq_a, uniq_b = _uniq_index(prots_a), _uniq_index(prots_b)
    ab_v: dict[int, Counter[int]] = defaultdict(Counter)
    ba_v: dict[int, Counter[int]] = defaultdict(Counter)
    for km, ia in uniq_a.items():
        ib = uniq_b.get(km)
        if ib is not None:
            ab_v[ia][ib] += 1
            ba_v[ib][ia] += 1

    def _top_map(votes: Mapping[int, Counter[int]]) -> dict[int, tuple[int, int]]:
        best: dict[int, tuple[int, int]] = {}
        for k_idx, cnt in votes.items():
            top = cnt.most_common(2)
            if top[0][1] >= min_shared and (len(top) == 1 or top[0][1] - top[1][1] >= min_margin):
                best[k_idx] = (top[0][0], top[0][1])
        return best

    a2b, b2a = _top_map(ab_v), _top_map(ba_v)
    return [
        (str(prots_a[ia]["gene_id"]), str(prots_b[ib]["gene_id"]), int(sc))
        for ia, (ib, sc) in sorted(a2b.items())
        if b2a.get(ib, (-1, 0))[0] == ia
    ]


def _affine_nw_block(seq_a: str, seq_b: str, *, max_band: int = 35) -> tuple[str, str]:
    """Fast pure-Python banded affine-gap Needleman-Wunsch on an inter-anchor block."""
    n, m = len(seq_a), len(seq_b)
    if n == 0:
        return "-" * m, seq_b
    if m == 0:
        return seq_a, "-" * n
    if seq_a == seq_b:
        return seq_a, seq_b

    neg = -10**9
    use_band = max(n, m) > 80
    band = max(max_band, abs(n - m) + 10) if use_band else max(n, m) + 2
    m_row = [neg] * (m + 1)
    ix_row = [neg] * (m + 1)
    iy_row = [neg] * (m + 1)
    tb_m = [bytearray(m + 1) for _ in range(n + 1)]
    tb_ix = [bytearray(m + 1) for _ in range(n + 1)]
    tb_iy = [bytearray(m + 1) for _ in range(n + 1)]

    m_row[0] = 0
    for j in range(1, min(m, band) + 1):
        iy_row[j] = -5 + (j - 1) * -1
        tb_iy[0][j] = 2

    ratio = m / max(n, 1)
    for i in range(1, n + 1):
        ca = seq_a[i - 1]
        center = int(round(i * ratio)) if use_band else 0
        j_lo = max(1, center - band) if use_band else 1
        j_hi = min(m, center + band) if use_band else m
        nm = [neg] * (m + 1)
        nix = [neg] * (m + 1)
        niy = [neg] * (m + 1)
        if i <= band:
            nix[0] = -5 + (i - 1) * -1
            tb_ix[i][0] = 1
        tm_i, tix_i, tiy_i = tb_m[i], tb_ix[i], tb_iy[i]
        for j in range(j_lo, j_hi + 1):
            sc = 2 if ca == seq_b[j - 1] else -3
            v0, v1, v2 = m_row[j - 1], ix_row[j - 1], iy_row[j - 1]
            if v0 >= v1 and v0 >= v2:
                nm[j] = v0 + sc
            elif v1 >= v2:
                nm[j], tm_i[j] = v1 + sc, 1
            else:
                nm[j], tm_i[j] = v2 + sc, 2
            op_x, ex_x = m_row[j] - 5, ix_row[j] - 1
            if op_x >= ex_x:
                nix[j] = op_x
            else:
                nix[j], tix_i[j] = ex_x, 1
            op_y, ex_y = nm[j - 1] - 5, niy[j - 1] - 1
            if op_y >= ex_y:
                niy[j] = op_y
            else:
                niy[j], tiy_i[j] = ex_y, 2
        m_row, ix_row, iy_row = nm, nix, niy

    ends = (m_row[m], ix_row[m], iy_row[m])
    state = 0 if ends[0] >= ends[1] and ends[0] >= ends[2] else (1 if ends[1] >= ends[2] else 2)
    if ends[state] <= neg // 2:
        pad = abs(n - m)
        return (seq_a, seq_b + "-" * pad) if n >= m else (seq_a + "-" * pad, seq_b)

    oa: list[str] = []
    ob: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0 and i > 0 and j > 0:
            state = tb_m[i][j]
            oa.append(seq_a[i - 1]); ob.append(seq_b[j - 1])
            i -= 1; j -= 1
        elif state == 1 and i > 0:
            state = tb_ix[i][j]
            oa.append(seq_a[i - 1]); ob.append("-")
            i -= 1
        elif j > 0:
            state = tb_iy[i][j]
            oa.append("-"); ob.append(seq_b[j - 1])
            j -= 1
        else:
            oa.append(seq_a[i - 1]); ob.append("-")
            i -= 1
    oa.reverse(); ob.reverse()
    return "".join(oa), "".join(ob)


def _find_collinear_anchors(seq_a: str, seq_b: str, *, k: int = 9, max_diag_shift: int = 260) -> list[tuple[int, int, int]]:
    """Find highest-scoring collinear chain of non-overlapping exact k-mer anchors."""
    idx_a: dict[str, list[int]] = defaultdict(list)
    for i in range(len(seq_a) - k + 1):
        km = seq_a[i : i + k]
        if "N" not in km:
            idx_a[km].append(i)
    idx_b: dict[str, list[int]] = defaultdict(list)
    for j in range(len(seq_b) - k + 1):
        km = seq_b[j : j + k]
        if "N" not in km:
            idx_b[km].append(j)

    by_diag: dict[int, list[int]] = defaultdict(list)
    for km, la in idx_a.items():
        lb = idx_b.get(km)
        if lb is None or len(la) > 2 or len(lb) > 2:
            continue
        for i in la:
            for j in lb:
                if abs(i - j) <= max_diag_shift:
                    by_diag[i - j].append(i)
    if not by_diag:
        return []

    blocks: list[tuple[int, int, int]] = []
    for diag, starts in by_diag.items():
        starts.sort()
        cs, ce = starts[0], starts[0] + k
        for s in starts[1:]:
            if s <= ce:
                ce = max(ce, s + k)
            else:
                blocks.append((cs, cs - diag, ce - cs))
                cs, ce = s, s + k
        blocks.append((cs, cs - diag, ce - cs))

    blocks.sort(key=lambda x: (x[0], x[1]))
    dp = [float(b[2]) for b in blocks]
    parent = [-1] * len(blocks)
    for idx, (ai, bi, li) in enumerate(blocks):
        best_sc, best_p = dp[idx], -1
        for prev in range(idx - 1, -1, -1):
            ap, bp, lp = blocks[prev]
            if ai - (ap + lp) > 450:
                break
            if ap + lp <= ai and bp + lp <= bi:
                cand = dp[prev] + li - 0.5 * abs((ai - bi) - (ap - bp))
                if cand > best_sc:
                    best_sc, best_p = cand, prev
        dp[idx], parent[idx] = best_sc, best_p

    cur = max(range(len(dp)), key=dp.__getitem__)
    chain: list[tuple[int, int, int]] = []
    while cur != -1:
        chain.append(blocks[cur])
        cur = parent[cur]
    chain.reverse()
    return chain


def align_anchored_sequences(seq_a: str, seq_b: str) -> tuple[str, str]:
    """K-mer anchored global affine-gap alignment of homologous promoter+CDS regions."""
    chain = _find_collinear_anchors(seq_a, seq_b, k=9)
    if len(chain) < 6:
        chain = _find_collinear_anchors(seq_a, seq_b, k=7)
    oa: list[str] = []
    ob: list[str] = []
    pa = pb = 0
    for ai, bi, ln in chain:
        if ai > pa or bi > pb:
            ga, gb = _affine_nw_block(seq_a[pa:ai], seq_b[pb:bi])
            oa.append(ga); ob.append(gb)
        oa.append(seq_a[ai : ai + ln]); ob.append(seq_b[bi : bi + ln])
        pa, pb = ai + ln, bi + ln
    if pa < len(seq_a) or pb < len(seq_b):
        ga, gb = _affine_nw_block(seq_a[pa:], seq_b[pb:])
        oa.append(ga); ob.append(gb)
    return "".join(oa), "".join(ob)


def _align_worker_job(job: tuple[int, str, str, int, int]) -> tuple[int, tuple[str, str] | None]:
    idx, reg_a, reg_b, _ia, _ib = job
    return idx, align_anchored_sequences(reg_a, reg_b)


def _project_hist(
    hist_row: np.ndarray, hist_half_win: int, tss_idx: int, col_to_idx: np.ndarray, c_anchor: int, out_hw: int = 500
) -> np.ndarray:
    out = np.zeros(2 * out_hw + 1, dtype=np.float32)
    n_cols = col_to_idx.size
    for u in range(-out_hw, out_hw + 1):
        col = c_anchor + u
        if 0 <= col < n_cols:
            s_idx = int(col_to_idx[col])
            if s_idx >= 0:
                src_b = (s_idx - tss_idx) + hist_half_win
                if 0 <= src_b < hist_row.size:
                    out[u + out_hw] = hist_row[src_b]
    return out


def build_frame_h_pair_dataset(
    pair_name: str,
    sp_a: str,
    sp_b: str,
    ortholog_pairs: Sequence[tuple[str, str, str]],
    calls_a: Mapping[str, TSSCall],
    calls_b: Mapping[str, TSSCall],
    genes_a: Mapping[str, GeneModel],
    genes_b: Mapping[str, GeneModel],
    fasta_a: Mapping[str, str],
    fasta_b: Mapping[str, str],
    hists_a: Mapping[str, tuple[Mapping[str, int], np.ndarray]],
    hists_b: Mapping[str, tuple[Mapping[str, int], np.ndarray]],
    split_guard: SplitGuard,
    *,
    constitutive_og_set: frozenset[str] | None = None,
    scer_dev_og_set: frozenset[str] | None = None,
    region_half_w: int = 950,
    seq_half_win: int = 550,
    hist_half_win: int = 500,
    max_workers: int = 6,
) -> dict[str, Any]:
    """Build external flank-anchored Frame-H homologous promoter pairs on DEV chroms."""
    stats = {
        "n_orthologs_input": len(ortholog_pairs), "n_both_tss_present": 0, "n_guard_blocked": 0,
        "n_flank_bounds_skipped": 0, "n_external_anchor_failed": 0, "n_retained_all": 0,
        "n_s_indel0": 0, "n_s_indel_small": 0, "n_h1_stable_tss_le3bp": 0, "n_constitutive_scer_dev": 0,
    }
    prepped: list[tuple[str, str, str, TSSCall, TSSCall, GeneModel, GeneModel, str, str, int, int]] = []
    for og_id, gid_a, gid_b in ortholog_pairs:
        ca, cb = calls_a.get(gid_a), calls_b.get(gid_b)
        ga, gb = genes_a.get(gid_a), genes_b.get(gid_b)
        if ca is None or cb is None or ga is None or gb is None:
            continue
        stats["n_both_tss_present"] += 1
        if (
            not split_guard.is_dev_chrom(sp_a, ca.chrom)
            or not split_guard.is_dev_chrom(sp_b, cb.chrom)
            or split_guard.is_excluded_locus(sp_a, ca.chrom, ca.tss_pos0, locus_id=gid_a, orthogroup_id=og_id)
            or split_guard.is_excluded_locus(sp_b, cb.chrom, cb.tss_pos0, locus_id=gid_b, orthogroup_id=og_id)
        ):
            stats["n_guard_blocked"] += 1
            continue
        atg_a, atg_b = ga.first_cds_base0, gb.first_cds_base0
        reg_a = extract_promoter_sequence(fasta_a[ca.chrom], atg_a, ca.strand, half_win=region_half_w)
        reg_b = extract_promoter_sequence(fasta_b[cb.chrom], atg_b, cb.strand, half_win=region_half_w)
        if reg_a is None or reg_b is None:
            stats["n_flank_bounds_skipped"] += 1
            continue
        idx_a = region_half_w + ((ca.tss_pos0 - atg_a) if ca.strand == "+" else (atg_a - ca.tss_pos0))
        idx_b = region_half_w + ((cb.tss_pos0 - atg_b) if cb.strand == "+" else (atg_b - cb.tss_pos0))
        if not (100 <= idx_a < len(reg_a) - 100 and 100 <= idx_b < len(reg_b) - 100):
            stats["n_flank_bounds_skipped"] += 1
            continue
        prepped.append((og_id, gid_a, gid_b, ca, cb, ga, gb, reg_a, reg_b, idx_a, idx_b))

    jobs = [(i, p[7], p[8], p[9], p[10]) for i, p in enumerate(prepped)]
    alns: list[tuple[str, str] | None] = [None] * len(prepped)
    if max_workers > 1 and len(jobs) >= 20:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            for idx, res in ex.map(_align_worker_job, jobs, chunksize=16):
                alns[idx] = res
    else:
        for idx, res in map(_align_worker_job, jobs):
            alns[idx] = res

    records: list[dict[str, Any]] = []
    for item, aln_pair in zip(prepped, alns):
        if aln_pair is None:
            continue
        og_id, gid_a, gid_b, ca, cb, ga, gb, _ra, _rb, idx_a, idx_b = item
        aln_a, aln_b = aln_pair
        n_cols = len(aln_a)
        col_to_a = np.full(n_cols, -1, dtype=np.int32)
        col_to_b = np.full(n_cols, -1, dtype=np.int32)
        ia = ib = 0
        c_ta = c_tb = -1
        for col in range(n_cols):
            if aln_a[col] != "-":
                col_to_a[col] = ia
                if ia == idx_a:
                    c_ta = col
                ia += 1
            if aln_b[col] != "-":
                col_to_b[col] = ib
                if ib == idx_b:
                    c_tb = col
                ib += 1
        if c_ta < 0 or c_tb < 0:
            stats["n_external_anchor_failed"] += 1
            continue

        delta_tss, c_anchor = int(c_tb - c_ta), int((c_ta + c_tb) // 2)
        up_lo, up_hi = max(0, c_anchor - 750), max(0, c_anchor - 550)
        dn_lo, dn_hi = min(n_cols, c_anchor + 550), min(n_cols, c_anchor + 750)
        up_aln = sum(1 for k in range(up_lo, up_hi) if aln_a[k] != "-" and aln_b[k] != "-")
        dn_aln = sum(1 for k in range(dn_lo, dn_hi) if aln_a[k] != "-" and aln_b[k] != "-")
        dn_mat = sum(1 for k in range(dn_lo, dn_hi) if aln_a[k] == aln_b[k] and aln_a[k] != "-")
        co_lo, co_hi = max(0, c_anchor - 100), min(n_cols, c_anchor + 201)
        n_indels = sum(1 for k in range(co_lo, co_hi) if aln_a[k] == "-" or aln_b[k] == "-")
        co_ident = sum(1 for k in range(co_lo, co_hi) if aln_a[k] == aln_b[k] and aln_a[k] != "-") / max(1, co_hi - co_lo)
        dn_ident = dn_mat / max(1, dn_aln)
        if abs(delta_tss) > 150 or dn_aln / max(1, dn_hi - dn_lo) < 0.50 or dn_ident < 0.55 or up_aln / max(1, up_hi - up_lo) < 0.25 or co_ident < 0.45:
            stats["n_external_anchor_failed"] += 1
            continue

        def _near(cmap: np.ndarray, c0: int) -> int:
            for d in range(20):
                for cc in (c0 + d, c0 - d):
                    if 0 <= cc < cmap.size and cmap[cc] >= 0:
                        return int(cmap[cc])
            return -1

        anc_ia, anc_ib = _near(col_to_a, c_anchor), _near(col_to_b, c_anchor)
        if anc_ia < 0 or anc_ib < 0:
            stats["n_external_anchor_failed"] += 1
            continue
        atg_a, atg_b = ga.first_cds_base0, gb.first_cds_base0
        anc_p0_a = (atg_a + (anc_ia - region_half_w)) if ca.strand == "+" else (atg_a - (anc_ia - region_half_w))
        anc_p0_b = (atg_b + (anc_ib - region_half_w)) if cb.strand == "+" else (atg_b - (anc_ib - region_half_w))
        seq_a = extract_promoter_sequence(fasta_a[ca.chrom], anc_p0_a, ca.strand, half_win=seq_half_win)
        seq_b = extract_promoter_sequence(fasta_b[cb.chrom], anc_p0_b, cb.strand, half_win=seq_half_win)
        if seq_a is None or seq_b is None:
            stats["n_flank_bounds_skipped"] += 1
            continue

        holes = build_promoter_holes_half_open(
            tss_rel_offsets_bp=(float(c_ta - c_anchor), float(c_tb - c_anchor)),
            core_mask_inclusive=(-35, 10),
            cds_intervals_rel_bp=cds_intervals_to_relative_half_open(ga.cds_intervals_0, anc_p0_a, ca.strand)
            + cds_intervals_to_relative_half_open(gb.cds_intervals_0, anc_p0_b, cb.strand),
        )
        proj_a = {
            hk: _project_hist(mat[id_m[gid_a]], hist_half_win, idx_a, col_to_a, c_anchor, hist_half_win)
            if gid_a in id_m else np.zeros(2 * hist_half_win + 1, dtype=np.float32)
            for hk, (id_m, mat) in hists_a.items()
        }
        proj_b = {
            hk: _project_hist(mat[id_m[gid_b]], hist_half_win, idx_b, col_to_b, c_anchor, hist_half_win)
            if gid_b in id_m else np.zeros(2 * hist_half_win + 1, dtype=np.float32)
            for hk, (id_m, mat) in hists_b.items()
        }
        def _phys_map_w(cmap: np.ndarray, anc_i: int) -> np.ndarray:
            arr = np.full(141, -32768, dtype=np.int16)
            for k_u, u in enumerate(range(20, 161)):
                col = c_anchor + u
                if 0 <= col < cmap.size and cmap[col] >= 0:
                    arr[k_u] = np.int16(int(cmap[col]) - anc_i)
            return arr
        c2p_a, c2p_b = _phys_map_w(col_to_a, anc_ia), _phys_map_w(col_to_b, anc_ib)
        u_grid = np.arange(20, 161, dtype=np.int32)
        ind_w = int(np.sum((c2p_a == -32768) | (c2p_b == -32768)))
        lag_a = int(np.max(np.abs(c2p_a[c2p_a != -32768].astype(np.int32) - u_grid[c2p_a != -32768]))) if np.any(c2p_a != -32768) else 999
        lag_b = int(np.max(np.abs(c2p_b[c2p_b != -32768].astype(np.int32) - u_grid[c2p_b != -32768]))) if np.any(c2p_b != -32768) else 999
        max_lag_w = max(lag_a, lag_b)
        is_i0, is_ism, is_h1 = (n_indels == 0), (max_lag_w <= 2), (abs(delta_tss) <= 3)
        cflag = 1 if (constitutive_og_set is not None and og_id in constitutive_og_set) else (0 if (scer_dev_og_set is not None and og_id in scer_dev_og_set) else -1)
        stats["n_retained_all"] += 1; stats["n_s_indel0"] += int(is_i0); stats["n_s_indel_small"] += int(is_ism); stats["n_h1_stable_tss_le3bp"] += int(is_h1); stats["n_constitutive_scer_dev"] += int(cflag == 1)
        records.append({
            "orthogroup_id": og_id, "gene_id_a": gid_a, "gene_id_b": gid_b, "chrom_a": ca.chrom, "chrom_b": cb.chrom,
            "strand_a": ca.strand, "strand_b": cb.strand, "anc_pos0_a": int(anc_p0_a), "anc_pos0_b": int(anc_p0_b),
            "c_tss_a_rel": int(c_ta - c_anchor), "c_tss_b_rel": int(c_tb - c_anchor), "delta_tss_bp": delta_tss,
            "n_indels_core": int(n_indels), "indel_count_20_160": ind_w, "max_indel_lag_20_160": int(max_lag_w),
            "is_s_indel0": is_i0, "is_s_indel_small": is_ism, "is_h1_stable_tss": is_h1,
            "core_identity": float(co_ident), "ext_dn_identity": float(dn_ident), "constitutive_scer_dev": int(cflag),
            "block_id_100kb": f"{ca.chrom}:{anc_p0_a // 100000}", "seq_a": seq_a, "seq_b": seq_b,
            "union_holes_json": json.dumps([[float(lo), float(hi)] for lo, hi in holes]),
            "c2p_a": c2p_a, "c2p_b": c2p_b, "proj_a": proj_a, "proj_b": proj_b,
        })

    w_len, n = 2 * hist_half_win + 1, len(records)
    _schema = (
        ("orthogroup_id", str), ("gene_id_a", str), ("gene_id_b", str), ("chrom_a", str), ("chrom_b", str),
        ("strand_a", str), ("strand_b", str), ("anc_pos0_a", np.int64), ("anc_pos0_b", np.int64),
        ("c_tss_a_rel", np.int32), ("c_tss_b_rel", np.int32), ("delta_tss_bp", np.int32),
        ("n_indels_core", np.int32), ("indel_count_20_160", np.int32), ("max_indel_lag_20_160", np.int32),
        ("is_s_indel0", bool), ("is_s_indel_small", bool), ("is_h1_stable_tss", bool),
        ("core_identity", np.float32), ("ext_dn_identity", np.float32), ("constitutive_scer_dev", np.int8),
        ("block_id_100kb", str), ("seq_a", str), ("seq_b", str), ("union_holes_json", str),
    )
    packed: dict[str, Any] = {
        "pair_name": pair_name, "species_a": sp_a, "species_b": sp_b, "stats": stats,
        "offsets_bp": np.arange(-hist_half_win, hist_half_win + 1, dtype=np.int32),
        **{k: np.array([r[k] for r in records], dtype=dt) for k, dt in _schema},
        "col_to_phys_a_w20_160": np.stack([r["c2p_a"] for r in records]) if n else np.zeros((0, 141), dtype=np.int16),
        "col_to_phys_b_w20_160": np.stack([r["c2p_b"] for r in records]) if n else np.zeros((0, 141), dtype=np.int16),
    }
    for hk in hists_a:
        packed[f"hist_a_{hk}"] = np.stack([r["proj_a"][hk] for r in records]) if n else np.zeros((0, w_len), dtype=np.float32)
    for hk in hists_b:
        packed[f"hist_b_{hk}"] = np.stack([r["proj_b"][hk] for r in records]) if n else np.zeros((0, w_len), dtype=np.float32)
    return packed


def build_all_yeast_frame_h_pairs(
    sp_data: Mapping[str, Mapping[str, Any]],
    hists_by_sp: Mapping[str, Mapping[str, tuple[Mapping[str, int], np.ndarray]]],
    guard: SplitGuard,
    const_scer_gids: frozenset[str],
    all_scer_dev_gids: frozenset[str],
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Build all 5 Saccharomyces Frame-H homologous pair suites (DEV only)."""
    prots = {sp: build_species_protein_index(sp, sp_data[sp]["genes"], sp_data[sp]["fasta"], guard) for sp in sp_data}
    rb_sc_sp = match_reciprocal_best_orthologs(prots["scer_R64"], prots["spar"])
    rb_sp_sm = match_reciprocal_best_orthologs(prots["spar"], prots["smik"])
    rb_sk_su = match_reciprocal_best_orthologs(prots["skud"], prots["suva"])
    rb_sp_su = match_reciprocal_best_orthologs(prots["spar"], prots["suva"])
    rb_sp_sk = match_reciprocal_best_orthologs(prots["spar"], prots["skud"])
    spar_to_scer = {sp_g: sc_g for sc_g, sp_g, _ in rb_sc_sp}
    skud_to_spar = {sk_g: sp_g for sp_g, sk_g, _ in rb_sp_sk}
    og_sp = lambda sp_g: spar_to_scer.get(sp_g, f"OG_SPAR_{sp_g}")

    pair_specs = (
        ("PAIR_YEA_02_PE", "spar", "smik", [(og_sp(a), a, b) for a, b, _ in rb_sp_sm], ("pe_core", "pe_mono"), ("pe_core", "pe_mono")),
        ("PAIR_YEA_02_SE", "spar", "smik", [(og_sp(a), a, b) for a, b, _ in rb_sp_sm], ("se22",), ("se22",)),
        ("PAIR_YEA_03_SKUD_SUVA", "skud", "suva", [(og_sp(skud_to_spar[a]) if a in skud_to_spar else f"OG_SKUD_{a}", a, b) for a, b, _ in rb_sk_su], ("se23",), ("se23",)),
        ("PAIR_YEA_04_SPAR_SUVA", "spar", "suva", [(og_sp(a), a, b) for a, b, _ in rb_sp_su], ("se22",), ("se23", "se22")),
        ("PAIR_YEA_01_SCER_SPAR_HYBRID", "scer_R64", "spar", [(a, a, b) for a, b, _ in rb_sc_sp], ("f1_hyb", "f1_par", "f1_nak"), ("f1_hyb", "f1_par", "f1_nak")),
    )
    pair_npz: dict[str, np.ndarray] = {}
    pair_summaries: dict[str, Any] = {}
    for pname, sa, sb, ogs, ka, kb in pair_specs:
        ds = build_frame_h_pair_dataset(
            pname, sa, sb, ogs,
            sp_data[sa]["calls_map"], sp_data[sb]["calls_map"],
            sp_data[sa]["genes_map"], sp_data[sb]["genes_map"],
            sp_data[sa]["fasta"], sp_data[sb]["fasta"],
            {k: hists_by_sp[sa][k] for k in ka},
            {k: hists_by_sp[sb][k] for k in kb},
            guard, constitutive_og_set=const_scer_gids, scer_dev_og_set=all_scer_dev_gids,
        )
        pair_summaries[pname] = ds["stats"]
        for fk, fv in ds.items():
            if isinstance(fv, np.ndarray):
                pair_npz[f"{pname}__{fk}"] = fv
    return pair_npz, pair_summaries


def evaluate_yeast_ceilings(
    offs: np.ndarray,
    sp_data: Mapping[str, Mapping[str, Any]],
    sp_a: Mapping[str, Any], sp_b: Mapping[str, Any],
    sm_a: Mapping[str, Any], sm_b: Mapping[str, Any],
    sp_22: Mapping[str, Any], sm_22: Mapping[str, Any],
    sk_23: Mapping[str, Any], su_23: Mapping[str, Any], su_22: Mapping[str, Any],
    f1_hyb: Mapping[str, Any], nk_sc: float | None, nk_sp: float | None,
) -> dict[str, Any]:
    """Run blinded Stage-1A ceiling evaluation across all Saccharomyces physical maps."""
    e = evaluate_stage1a_ceiling
    sh = {sp: sp_data[sp]["primary_shifts"] for sp in sp_data}
    return {
        "YEA_SPAR_GSE71929_PE": e(offs, sp_a["mono_sum"], sp_b["mono_sum"], counts_core_half1=sp_a["core_sum"], counts_core_half2=sp_b["core_sum"], tss_rep_shifts_bp=sh["spar"]),
        "YEA_SMIK_GSE71929_PE": e(offs, sm_a["mono_sum"], sm_b["mono_sum"], counts_core_half1=sm_a["core_sum"], counts_core_half2=sm_b["core_sum"], tss_rep_shifts_bp=sh["smik"]),
        "YEA_SPAR_GSE22211_SE": e(offs, sp_22["se_h1"], sp_22["se_h2"], tss_rep_shifts_bp=sh["spar"], assay_tier_cap=TIER3_CAP),
        "YEA_SMIK_GSE22211_SE": e(offs, sm_22["se_h1"], sm_22["se_h2"], tss_rep_shifts_bp=sh["smik"], assay_tier_cap=TIER3_CAP),
        "YEA_SKUD_GSE23577_SE": e(offs, sk_23["se_h1"], sk_23["se_h2"], tss_rep_shifts_bp=sh["skud"], assay_tier_cap=TIER3_CAP),
        "YEA_SUVA_GSE23577_SE": e(offs, su_23["se_h1"], su_23["se_h2"], tss_rep_shifts_bp=sh["suva"], assay_tier_cap=TIER3_CAP),
        "YEA_SUVA_GSE22211_SE": e(offs, su_22["se_h1"], su_22["se_h2"], tss_rep_shifts_bp=sh["suva"], assay_tier_cap=TIER3_CAP),
        "YEA_F1_HYBRID_SCER_CALIB": e(offs, f1_hyb["scer_h1"], f1_hyb["scer_h2"], tss_rep_shifts_bp=sh["scer_R64"], naked_dna_bias_fraction=nk_sc, assay_tier_cap=TIER3_CAP),
        "YEA_F1_HYBRID_SPAR_CALIB": e(offs, f1_hyb["spar_h1"], f1_hyb["spar_h2"], tss_rep_shifts_bp=sh["spar"], naked_dna_bias_fraction=nk_sp, assay_tier_cap=TIER3_CAP),
    }


def save_yeast_staged_npzs(
    staged_dir: Any, offs: np.ndarray, sp_data: Mapping[str, Mapping[str, Any]], pack_fn: Any,
    sp_a: Mapping[str, Any], sp_b: Mapping[str, Any], sm_a: Mapping[str, Any], sm_b: Mapping[str, Any],
    sp_22: Mapping[str, Any], sm_22: Mapping[str, Any], sk_23: Mapping[str, Any],
    su_23: Mapping[str, Any], su_22: Mapping[str, Any],
    f1_hyb: Mapping[str, Any], f1_par: Mapping[str, Any], f1_nak: Mapping[str, Any],
) -> None:
    """Write all per-species yeast DEV NPZs and F1 hybrid calibration NPZ (pickle-free)."""
    f32 = lambda a: np.asarray(a, dtype=np.float32)
    np.savez_compressed(staged_dir / "spar_dev.npz", **pack_fn(sp_data["spar"]["calls"]),
                        pe_core_h1=f32(sp_a["core_sum"]), pe_core_h2=f32(sp_b["core_sum"]),
                        pe_mono_h1=f32(sp_a["mono_sum"]), pe_mono_h2=f32(sp_b["mono_sum"]),
                        se22_h1=f32(sp_22["se_h1"]), se22_h2=f32(sp_22["se_h2"]))
    np.savez_compressed(staged_dir / "smik_dev.npz", **pack_fn(sp_data["smik"]["calls"]),
                        pe_core_h1=f32(sm_a["core_sum"]), pe_core_h2=f32(sm_b["core_sum"]),
                        pe_mono_h1=f32(sm_a["mono_sum"]), pe_mono_h2=f32(sm_b["mono_sum"]),
                        se22_h1=f32(sm_22["se_h1"]), se22_h2=f32(sm_22["se_h2"]))
    np.savez_compressed(staged_dir / "skud_dev.npz", **pack_fn(sp_data["skud"]["calls"]),
                        se23_h1=f32(sk_23["se_h1"]), se23_h2=f32(sk_23["se_h2"]))
    np.savez_compressed(staged_dir / "suva_dev.npz", **pack_fn(sp_data["suva"]["calls"]),
                        se23_h1=f32(su_23["se_h1"]), se23_h2=f32(su_23["se_h2"]),
                        se22_h1=f32(su_22["se_h1"]), se22_h2=f32(su_22["se_h2"]))
    np.savez_compressed(staged_dir / "f1_scer_spar_calib.npz", offsets_bp=offs,
                        scer_gene_id=np.array([c.gene_id for c in sp_data["scer_R64"]["calls"]], dtype=str),
                        spar_gene_id=np.array([c.gene_id for c in sp_data["spar"]["calls"]], dtype=str),
                        hyb_scer_h1=f32(f1_hyb["scer_h1"]), hyb_scer_h2=f32(f1_hyb["scer_h2"]),
                        hyb_spar_h1=f32(f1_hyb["spar_h1"]), hyb_spar_h2=f32(f1_hyb["spar_h2"]),
                        par_scer_sum=f32(f1_par["scer_h1"] + f1_par["scer_h2"]),
                        par_spar_sum=f32(f1_par["spar_h1"] + f1_par["spar_h2"]),
                        nak_scer_sum=f32(f1_nak["scer_h1"] + f1_nak["scer_h2"]),
                        nak_spar_sum=f32(f1_nak["spar_h1"] + f1_nak["spar_h2"]))
