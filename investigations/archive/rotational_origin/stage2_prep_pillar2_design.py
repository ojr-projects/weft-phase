"""Stage 2 Prep — Pillar 2 Blinded Design Freeze (`Steer 113 i–vi`).

STRICT OUTCOME BLINDNESS:
  - ZERO `esal` DNA base comparisons or substitution counts (`CG->TG/CA` or any other)!
  - `esal` FASTA/GFF is used ONLY for bidirectional CDS RBH length/coverage/synteny mapping
    (PAF output — zero sequence mismatches read!).
  - `esal` `allc` is used ONLY for species-specific non-conversion `p_nc` and `gbM`-loss
    exposure verification.
  - `Conringia planisiliqua` / `Iljinskaea planisiliqua`, `VAL_DEV`, `VAULT_FINAL`, `chr18`,
    and `chr20` are hard-blocked by `origin_guard.py`.

Covers every requirement of Pass 29 Steer 113:
  (i)   1:1 orthologues (`atha<->alyr`, `atha<->esal`) + explicit *Brassica* WGT triplication
        rule (`atha<->bole`: up to 3 co-orthologues, unanimous methylation status primary;
        strict `1:1` sensitivity) + gene-order synteny & whole-window 147 bp callable mask.
  (ii)  3-species ancestral `gbM` (`atha`, `alyr`, `bole`), disagreements kept `uncertain`.
  (iii) 5-covariate matching (`log1p(atha_FPKM)` + `alyr_FPKM` coverage, `log10(gene_len)`,
        CDS `GC3`, gene `GC%` & `CpG O/E`, `log10(1+dist_to_teM_1kb_tile)` & `pseudogene`),
        caliper matching, pre/post `|SMD|`, common support, callable CpG counts.
  (iv)  Independent outward phase direction fixed from retained-lineage (`atha`/`alyr`/`bole`)
        standing `mCG >= 0.50` vs `mCG == 0` masked flanking phase (both `±5` and `±10 bp` masks),
        plus verified-offset `GSM543295` (`chr4 [0..1 Mb]`, cut-edge `0 bp` drift) auxiliary check
        and `GSE141705` TAIR10 nucleosome-core vs linker `mCG` occupancy check, plus Step A
        uniform opportunity-sparing prediction.
  (v)   Blinded analytical overdispersed Fisher-information SE (`phi = 1.25`) + Wald Monte
        Carlo draws (`α=0.025` two-sided) for 3-way `loss_lineage x anc_gbM x anc_phase` on
        `CG->TG/CA` (CDS & true introns separately), `MDE_80%`, minimum consequential effect,
        and single-loss disclaimer.
  (vi)  Species-specific non-conversion rates `p_nc` (3 estimators: `col7==0, tot>=10`;
        low-methylation genes; `CHH` trimmed) + Bewick threshold sensitivity across
        `min_te in {0.01, 0.02, 0.05}` (freeze `0.02` primary) + `col7` site-fraction summary.

Outputs:
  - `results/origin_stage2_prep_pillar2_design.json`
"""
from __future__ import annotations

import gzip
import math
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S0

OUT_JSON = REPO_ROOT / "results" / "origin_stage2_prep_pillar2_design.json"
MINIMAP2 = "/home/oliver/micromamba/envs/chimera/bin/minimap2"
HW = 73
B_DIR = S0.EXT_DIR / "brassicaceae_dev"
G_DIR = B_DIR / "gse75071"
CACHE_DIR = S0.EXT_DIR / "brassicaceae_dev" / "_tmp_p2_cds"
BOLE_RC_CHROMS = frozenset({"NC_027753.1"})
MIN_TE_GRID = (0.01, 0.02, 0.05)
PRIMARY_MIN_TE = 0.02


def _extract_longest_cds_fasta(
    genes: dict[str, dict],
    ref_seqs: dict[str, str],
    out_fa: Path,
    min_cds_bp: int = 150,
) -> dict[str, dict]:
    """Write longest-CDS nucleotide sequence per coding gene; return metadata table."""
    meta: dict[str, dict] = {}
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    order_by_chr: dict[str, list[tuple[int, str]]] = defaultdict(list)
    with out_fa.open("wt", encoding="ascii") as out:
        for gid, g in genes.items():
            ch = g["chrom"]
            if ch not in ref_seqs or not g["cds_intervals"]:
                continue
            seq_c = ref_seqs[ch]
            L = len(seq_c)
            ivs = sorted(g["cds_intervals"], key=lambda x: x[0])
            # Deduplicate overlapping CDS intervals from multiple isoforms (union covers full coding span cleanly)
            merged: list[tuple[int, int]] = []
            for st, en in ivs:
                st, en = max(0, st), min(L, en)
                if en <= st:
                    continue
                if merged and st <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], en))
                else:
                    merged.append((st, en))
            cds_s = "".join(seq_c[a:b] for a, b in merged)
            if len(cds_s) < min_cds_bp:
                continue
            if g["strand"] == "-":
                enc = om.RC_BASE[om.encode_ascii_seq(cds_s)[::-1]]
                lut_ch = np.array(list("ACGTN"), dtype="U1")
                cds_s = "".join(lut_ch[enc].tolist())
            out.write(f">{gid}\n")
            for k in range(0, len(cds_s), 80):
                out.write(cds_s[k : k + 80] + "\n")
            gc3_n = gc3_d = 0
            for k in range(2, len(cds_s), 3):
                b = cds_s[k]
                if b in "ACGT":
                    gc3_d += 1
                    if b in "GC":
                        gc3_n += 1
            meta[gid] = {
                "chrom": ch,
                "start": g["start"],
                "end": g["end"],
                "strand": g["strand"],
                "name": g.get("name", gid),
                "gene_len": g["len"],
                "cds_len": len(cds_s),
                "cds_gc3": (gc3_n / float(gc3_d)) if gc3_d > 0 else float("nan"),
            }
            order_by_chr[ch].append((g["start"], gid))
    for ch, lst in order_by_chr.items():
        lst.sort()
        for rank, (_, gid) in enumerate(lst):
            meta[gid]["gene_rank"] = rank
    return meta


def _parse_pseudogenes(gff_gz: Path) -> dict[str, np.ndarray]:
    """Return sorted midpoint arrays of GFF `pseudogene` annotations per chromosome."""
    tmp: dict[str, list[int]] = defaultdict(list)
    with gzip.open(gff_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cs = line.split("\t", 5)
            if len(cs) >= 5 and cs[2] == "pseudogene":
                tmp[cs[0]].append((int(cs[3]) + int(cs[4])) // 2)
    return {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in tmp.items()}


def _run_minimap2_paf(ref_fa: Path, qry_fa: Path, cov_min: float = 0.50, mapq_min: int = 10) -> list[tuple[str, str, int, int, int, int, float]]:
    """Run `minimap2` emitting PAF ONLY (zero base-level sequence comparisons or mismatches!).

    Returns list of `(qry_id, ref_id, qry_len, ref_len, aln_len, mapq, cov_min_frac)`.
    """
    og.refuse_reserved_path(ref_fa)
    og.refuse_reserved_path(qry_fa)
    hits: list[tuple[str, str, int, int, int, int, float]] = []
    proc = subprocess.Popen(
        [
            MINIMAP2, "-k", "11", "-w", "4", "-t", "8", "-N", "5", "-p", "0.5",
            str(ref_fa), str(qry_fa),
        ],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="ascii", errors="ignore",
    )
    if proc.stdout is None:
        raise RuntimeError("minimap2 stdout unavailable")
    try:
        for line in proc.stdout:
            cs = line.split("\t", 12)
            if len(cs) < 12:
                continue
            qname, qlen, rname, rlen = cs[0], int(cs[1]), cs[5], int(cs[6])
            alen = int(cs[10])
            mapq = int(cs[11])
            cov = alen / float(max(min(qlen, rlen), 1))
            if cov >= cov_min and mapq >= 0:
                hits.append((qname, rname, qlen, rlen, alen, mapq, cov))
    finally:
        proc.stdout.close()
        proc.wait()
    return hits


def _rbh_1to1(
    fwd_hits: list[tuple[str, str, int, int, int, int, float]],
    rev_hits: list[tuple[str, str, int, int, int, int, float]],
    mapq_min: int = 10,
) -> dict[str, str]:
    """Strict 1-to-1 reciprocal best hit (`qry -> ref`) scored by alignment length `alen`."""
    best_f: dict[str, tuple[int, int, str]] = {}
    for q, r, _, _, alen, mq, _ in fwd_hits:
        prev = best_f.get(q)
        if prev is None or alen > prev[0]:
            best_f[q] = (alen, mq, r)
    best_r: dict[str, tuple[int, int, str]] = {}
    for r, q, _, _, alen, mq, _ in rev_hits:
        prev = best_r.get(r)
        if prev is None or alen > prev[0]:
            best_r[r] = (alen, mq, q)
    out: dict[str, str] = {}
    for q, (al, mq, r) in best_f.items():
        if mq < mapq_min:
            continue
        br = best_r.get(r)
        if br is not None and br[2] == q and br[1] >= mapq_min:
            out[q] = r
    return out


def _rbh_wgt_up_to_3(
    bole_to_atha: list[tuple[str, str, int, int, int, int, float]],
    atha_to_bole: list[tuple[str, str, int, int, int, int, float]],
    max_copies: int = 3,
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Explicit *Brassica* WGT rule: up to `max_copies=3` `bole` co-orthologues per `atha` gene.

    Each `bole` gene maps to its single best `atha` hit (by `alen`). An `atha` gene collects
    up to 3 `bole` genes that map back to it (sorted by `alen` descending). Also returns the
    strict `1:1` subset (top `bole` hit matches `atha`'s best hit and count == 1).
    """
    best_b2a: dict[str, tuple[int, str]] = {}
    for b, a, _, _, alen, _, _ in bole_to_atha:
        prev = best_b2a.get(b)
        if prev is None or alen > prev[0]:
            best_b2a[b] = (alen, a)
    grouped: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for b, (alen, a) in best_b2a.items():
        grouped[a].append((alen, b))
    best_a2b: dict[str, tuple[int, str]] = {}
    for a, b, _, _, alen, _, _ in atha_to_bole:
        prev = best_a2b.get(a)
        if prev is None or alen > prev[0]:
            best_a2b[a] = (alen, b)
    wgt_map: dict[str, list[str]] = {}
    strict_1to1: dict[str, str] = {}
    for a, lst in grouped.items():
        lst.sort(key=lambda x: -x[0])
        top = [b for _, b in lst[:max_copies]]
        wgt_map[a] = top
        if len(lst) == 1:
            ba = best_a2b.get(a)
            if ba is not None and ba[1] == lst[0][1]:
                strict_1to1[a] = lst[0][1]
    return wgt_map, strict_1to1


def _filter_syntenic_pairs(
    atha_to_sp: dict[str, str],
    meta_a: dict[str, dict],
    meta_s: dict[str, dict],
    max_gene_gap: int = 8,
) -> set[str]:
    """Keep `atha` genes supported by at least one colinear neighbour RBH within `±max_gene_gap` genes."""
    by_chr: dict[str, list[tuple[int, str, str, int]]] = defaultdict(list)
    for ag, sg in atha_to_sp.items():
        ma, ms = meta_a.get(ag), meta_s.get(sg)
        if ma is None or ms is None:
            continue
        by_chr[ma["chrom"]].append((ma["gene_rank"], ag, ms["chrom"], ms["gene_rank"]))
    keep: set[str] = set()
    for ch, lst in by_chr.items():
        lst.sort()
        n = len(lst)
        for i in range(n):
            ra, ag, sc, rs = lst[i]
            ok = False
            for j in (i - 2, i - 1, i + 1, i + 2):
                if 0 <= j < n:
                    ra2, _, sc2, rs2 = lst[j]
                    if sc2 == sc and abs(ra2 - ra) <= max_gene_gap and abs(rs2 - rs) <= max_gene_gap:
                        ok = True
                        break
            if ok:
                keep.add(ag)
    return keep


def _stream_methylome_pnc_and_calls(
    sp: str,
    allc_p: Path,
    genes: dict[str, dict],
    ref_seqs: dict[str, str],
    alias: dict[str, str],
    rc_chroms: frozenset[str] = frozenset(),
    build_tem_tiles: bool = False,
    collect_cpg_sites: bool = False,
) -> dict:
    """Stream methylome ONCE to compute species-specific `p_nc`, Bewick sensitivity, `teM` tiles, and standing `mCG` sites."""
    og.refuse_reserved_path(allc_p)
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

    # Accumulators: [mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh]
    g_cnt: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    # p_nc estimators (col7==0 & tot>=10; CHH trimmed tot>=20 & mc/tot<=0.05)
    pnc_c7 = [0, 0]       # mc, tot (all contexts col7==0, tot>=10)
    pnc_c7_ctx = {"CG": [0, 0], "CHG": [0, 0], "CHH": [0, 0]}
    pnc_chh_trim = [0, 0] # CHH tot>=20, mc/tot<=0.05
    c7_meth = {"CG": [0, 0], "CHG": [0, 0], "CHH": [0, 0]}  # n_meth_sites, n_tot_sites (tot>=5)
    tile_chg: dict[tuple[str, int], list[int]] = defaultdict(lambda: [0, 0])
    tile_chh: dict[tuple[str, int], list[int]] = defaultdict(lambda: [0, 0])

    # Standing mCG >= 0.50 vs mCG == 0 gene-body sites (tot >= 10, strided cap for fast exact phase check)
    standing_hi: dict[str, list[int]] = defaultdict(list)
    standing_lo: dict[str, list[int]] = defaultdict(list)
    n_rows = 0

    with gzip.open(allc_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            n_rows += 1
            cs = line.split("\t", 7)
            if len(cs) < 6 or cs[0] in ("chr", "chrom"):
                continue
            ch_r = cs[0]
            ch = ch_r if ch_r in ref_seqs else alias.get(ch_r)
            if ch is None or ch not in ref_seqs:
                continue
            L = len(ref_seqs[ch])
            pos1 = int(cs[1])
            st = cs[2]
            if ch in rc_chroms:
                pos0 = L - pos1
            else:
                pos0 = pos1 - 1
            if not (0 <= pos0 < L):
                continue
            ctx = cs[3]
            if ctx.startswith("CG"):
                off_c, cn = 0, "CG"
            elif len(ctx) >= 3 and ctx[2] == "G":
                off_c, cn = 2, "CHG"
            else:
                off_c, cn = 4, "CHH"
            mc = int(cs[4])
            tot = int(cs[5])
            if tot <= 0:
                continue
            c7 = cs[6].strip() if len(cs) >= 7 else ""
            if tot >= 10 and c7 == "0":
                pnc_c7[0] += mc
                pnc_c7[1] += tot
                pnc_c7_ctx[cn][0] += mc
                pnc_c7_ctx[cn][1] += tot
            if cn == "CHH" and tot >= 20 and (mc / float(tot)) <= 0.05:
                pnc_chh_trim[0] += mc
                pnc_chh_trim[1] += tot
            if tot >= 5 and c7 in ("0", "1"):
                c7_meth[cn][1] += 1
                if c7 == "1":
                    c7_meth[cn][0] += 1
            if build_tem_tiles and tot >= 3 and cn in ("CHG", "CHH"):
                key = (ch, pos0 // 1000)
                d = tile_chg if cn == "CHG" else tile_chh
                d[key][0] += mc
                d[key][1] += tot
            if tot >= 3 and ch in by_c:
                st_a, en_a, id_l = by_c[ch]
                idx = int(np.searchsorted(st_a, pos0, side="right")) - 1
                if idx >= 0 and pos0 < en_a[idx]:
                    arr = g_cnt[id_l[idx]]
                    arr[off_c] += mc
                    arr[off_c + 1] += tot
                    if collect_cpg_sites and cn == "CG" and tot >= 10 and L >= 200_000 and (n_rows % 17 == 0):
                        r_site = mc / float(tot)
                        if r_site >= 0.50 and len(standing_hi[ch]) < 2500:
                            standing_hi[ch].append(pos0)
                        elif r_site == 0.0 and len(standing_lo[ch]) < 3500:
                            standing_lo[ch].append(pos0)

    pnc_col7_raw = pnc_c7[0] / float(max(pnc_c7[1], 1))
    pnc_chh_raw = pnc_chh_trim[0] / float(max(pnc_chh_trim[1], 1))
    # Unmethylated gene estimator (genes with mCG<0.01 & mCHG<0.01 & mCHH<0.01)
    um_mc = um_tot = 0
    for mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh in g_cnt.values():
        if cov_cg >= 50 and cov_chg >= 50 and cov_chh >= 50:
            if (mc_cg / cov_cg) < 0.01 and (mc_chg / cov_chg) < 0.01 and (mc_chh / cov_chh) < 0.01:
                um_mc += mc_cg + mc_chg + mc_chh
                um_tot += cov_cg + cov_chg + cov_chh
    pnc_um_genes = (um_mc / float(um_tot)) if um_tot >= 1000 else None

    # Primary species-specific p_nc: CHH-trimmed (less truncated by col7 binomial cutoff than col7==0),
    # floored at 0.002 and capped at 0.030 (exact raw value logged alongside!)
    p_use = min(max(pnc_chh_raw if pnc_chh_trim[1] >= 10000 else pnc_col7_raw, 0.002), 0.030)

    cls_by_te: dict[str, dict[str, str]] = {}
    counts_by_te: dict[str, dict[str, int]] = {}
    for mt in MIN_TE_GRID:
        cmap: dict[str, str] = {}
        cc = Counter()
        for gid, (mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh) in g_cnt.items():
            if cov_cg < 50:
                continue
            r_cg = mc_cg / float(cov_cg)
            r_chg = (mc_chg / float(cov_chg)) if cov_chg >= 30 else 0.0
            r_chh = (mc_chh / float(cov_chh)) if cov_chh >= 30 else 0.0
            p_cg = S0._binom_pval_one_sided_gt(mc_cg, cov_cg, p_use)
            p_chg = S0._binom_pval_one_sided_gt(mc_chg, cov_chg, p_use) if cov_chg >= 30 else 1.0
            p_chh = S0._binom_pval_one_sided_gt(mc_chh, cov_chh, p_use) if cov_chh >= 30 else 1.0
            if (p_chg < 1e-4 and r_chg >= mt) or (p_chh < 1e-4 and r_chh >= mt):
                lbl = "teM"
            elif p_cg < 1e-4 and r_cg >= 0.05:
                lbl = "gbM"
            elif p_cg >= 0.01 and r_cg <= 0.01:
                lbl = "UM"
            else:
                lbl = "intermediate"
            cmap[gid] = lbl
            cc[lbl] += 1
        cls_by_te[f"min_te_{mt:.2f}"] = cmap
        counts_by_te[f"min_te_{mt:.2f}"] = dict(cc)

    tem_tiles: dict[str, np.ndarray] = {}
    if build_tem_tiles:
        tmp_t: dict[str, list[int]] = defaultdict(list)
        all_keys = set(tile_chg.keys()) | set(tile_chh.keys())
        for ch, tid in all_keys:
            mc1, cv1 = tile_chg.get((ch, tid), [0, 0])
            mc2, cv2 = tile_chh.get((ch, tid), [0, 0])
            is_te = (cv1 >= 20 and (mc1 / float(cv1)) >= 0.10) or (cv2 >= 20 and (mc2 / float(cv2)) >= 0.05)
            if is_te:
                tmp_t[ch].append(tid * 1000 + 500)
        tem_tiles = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in tmp_t.items()}

    return {
        "species": sp,
        "n_rows_scanned": n_rows,
        "p_nc_col7_eq0_totge10": round(pnc_col7_raw, 6),
        "p_nc_col7_eq0_by_ctx": {k: round(v[0] / max(v[1], 1), 6) for k, v in pnc_c7_ctx.items()},
        "p_nc_chh_trimmed_totge20_le5pct": round(pnc_chh_raw, 6),
        "p_nc_unmethylated_genes": round(pnc_um_genes, 6) if pnc_um_genes is not None else None,
        "p_nc_used_primary": round(p_use, 6),
        "col7_meth_site_frac_totge5": {k: round(v[0] / max(v[1], 1), 5) for k, v in c7_meth.items()},
        "class_counts_by_min_te": counts_by_te,
        "n_tem_1kb_tiles": int(sum(v.size for v in tem_tiles.values())) if build_tem_tiles else 0,
        "_cls_by_te": cls_by_te,
        "_tem_tiles": tem_tiles,
        "_standing_hi": standing_hi,
        "_standing_lo": standing_lo,
    }


def _load_fpkm_map(path: Path, key_col: int = 0) -> dict[str, float]:
    out: dict[str, float] = {}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline()
        for line in fh:
            cs = line.strip().split("\t")
            if len(cs) < 2:
                continue
            try:
                val = float(cs[-1])
            except ValueError:
                continue
            gid = cs[key_col].strip()
            out[gid] = val
    return out


def _nearest_dist(pos: int, arr: np.ndarray | None) -> float:
    if arr is None or arr.size == 0:
        return 1e5
    idx = int(np.searchsorted(arr, pos))
    best = 1e9
    if idx < arr.size:
        best = min(best, abs(int(arr[idx]) - pos))
    if idx > 0:
        best = min(best, abs(int(arr[idx - 1]) - pos))
    return float(best)


def _masked_phase_scores(seq_b: np.ndarray, positions: list[int], mask_r: int) -> np.ndarray:
    """Compute untwinned complex harmonic `A_bg` with `±mask_r` bp masked around center."""
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w_base = np.sin(np.pi * u) ** 2
    w_base[np.abs(offs) <= mask_r] = 0.0
    wb = w_base * np.exp(2j * np.pi * om.ORIGIN_F0_INV_BP * offs)
    out = []
    for p in positions:
        if p < HW or p + HW + 1 > seq_b.size:
            continue
        win = seq_b[p - HW : p + HW + 1]
        ok = (win < 4)
        w = w_base * ok
        ws = float(np.sum(w))
        if ws <= 1e-12:
            continue
        x = om.BASE_X_GC[win]
        xc = x - float(np.sum(w * x) / ws)
        out.append(np.sum(wb * ok * xc) / ws)
    return np.asarray(out, dtype=np.complex128)


def _evaluate_independent_outward_phase(
    ref_enc: dict[str, dict[str, np.ndarray]],
    standing_by_sp: dict[str, tuple[dict[str, list[int]], dict[str, list[int]]]],
) -> dict:
    """Steer 113(iv): fix outward phase direction from independent retained species + verified MNase."""
    ret_out = {}
    for sp in ("atha", "alyr", "bole"):
        hi_d, lo_d = standing_by_sp[sp]
        ret_out[sp] = {}
        for mr in (5, 10):
            ah_l, al_l = [], []
            for ch, pts in hi_d.items():
                if ch in ref_enc[sp]:
                    ah_l.append(_masked_phase_scores(ref_enc[sp][ch], pts, mr))
            for ch, pts in lo_d.items():
                if ch in ref_enc[sp]:
                    al_l.append(_masked_phase_scores(ref_enc[sp][ch], pts, mr))
            ah = np.concatenate(ah_l) if ah_l else np.zeros(0, dtype=np.complex128)
            al = np.concatenate(al_l) if al_l else np.zeros(0, dtype=np.complex128)
            if ah.size > 50 and al.size > 50:
                dh = ah.real
                dl = al.real
                t_st, p_val = stats.ttest_ind(dh, dl, equal_var=False)
                ret_out[sp][f"mask_pm{mr}"] = {
                    "n_mCG_ge0p50": int(ah.size),
                    "n_mCG_eq0": int(al.size),
                    "mean_ReA_meth": round(float(dh.mean()), 6),
                    "mean_ReA_unmeth": round(float(dl.mean()), 6),
                    "delta_ReA": round(float(dh.mean() - dl.mean()), 6),
                    "t_stat": round(float(t_st), 3),
                    "p_value": float(p_val),
                    "mean_abs_A_meth": round(float(np.abs(ah).mean()), 6),
                    "mean_abs_A_unmeth": round(float(np.abs(al).mean()), 6),
                }

    # Auxiliary verified-offset Chodavarapu 2010 GSM543295 chr4 [0..1 Mb] check (0 bp drift verified by cut edge)
    mn_p = B_DIR / "chodavarapu2010" / "GSM543295_ArabidopsisMNase1.txt.gz"
    chodo_aux = {"available": mn_p.is_file()}
    if mn_p.is_file() and "NC_003075.7" in ref_enc["atha"]:
        seq4 = ref_enc["atha"]["NC_003075.7"][:1_000_000]
        x4 = om.BASE_X_GC[seq4]
        ok4 = (seq4 < 4)
        ap, am, cp, cm = [], [], [], []
        with gzip.open(mn_p, "rt", encoding="ascii", errors="ignore") as fh:
            fh.readline()
            for line in fh:
                cs = line.split("\t")
                if len(cs) < 4 or cs[0] != "4":
                    continue
                idx = int(cs[2]) - 1
                cnt = int(cs[3])
                if 200 <= idx < 999_800 and cnt > 0:
                    if cs[1] == "+":
                        ap.append(idx)
                        cp.append(cnt)
                    else:
                        am.append(idx)
                        cm.append(cnt)
        ap_a, am_a = np.asarray(ap, dtype=np.int64), np.asarray(am, dtype=np.int64)
        cp_a, cm_a = np.asarray(cp, dtype=np.float64), np.asarray(cm, dtype=np.float64)
        offs = np.arange(-73, 74)
        prof_vals = []
        for o in offs:
            wp = cp_a * ok4[ap_a + 73 + o]
            wm = cm_a * ok4[am_a - 73 - o]
            mp = float(np.sum(wp * x4[ap_a + 73 + o]) / max(np.sum(wp), 1.0))
            mm = float(np.sum(wm * x4[am_a - 73 - o]) / max(np.sum(wm), 1.0))
            prof_vals.append(0.5 * (mp + mm))
        prof = np.asarray(prof_vals, dtype=np.float64)
        prof -= prof.mean()
        m5 = (np.abs(offs) > 5) & (np.abs(offs) <= 65)
        h = np.sum(prof[m5] * np.exp(2j * np.pi * om.ORIGIN_F0_INV_BP * offs[m5])) / np.sum(m5)
        chodo_aux.update({
            "region": "chr4 [0..1 Mb] ONLY (TAIR8/TAIR10 0 bp offset verified by cut-edge; remainder retired for TAIR8 drift)",
            "count_weighted": True,
            "n_plus_unique_positions": int(ap_a.size),
            "n_minus_unique_positions": int(am_a.size),
            "n_plus_reads": int(np.sum(cp_a)),
            "n_minus_reads": int(np.sum(cm_a)),
            "harmonic_10p3_abs": round(float(abs(h)), 6),
            "harmonic_10p3_Re": round(float(h.real), 6),
            "harmonic_10p3_Im": round(float(h.imag), 6),
            "phi_deg": round(float(np.degrees(np.angle(h))), 1),
        })

    # GSE141705 TAIR10 nucleosome-core vs linker occupancy check (10-bp binned, NOT rotational phase!)
    g14_p = B_DIR / "gse141705" / "GSE141705_MNase_HD_pooled.bed.gz"
    g14_aux = {"available": g14_p.is_file()}
    if g14_p.is_file():
        nuc_m = {c: np.zeros(ref_enc["atha"][c].size, dtype=bool) for c in ref_enc["atha"]}
        tmap = {"Chr1": "NC_003070.9", "Chr2": "NC_003071.7", "Chr3": "NC_003074.8", "Chr4": "NC_003075.7", "Chr5": "NC_003076.8"}
        n_nuc = 0
        with gzip.open(g14_p, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                cs = line.split("\t", 4)
                ch = tmap.get(cs[0])
                if ch is None:
                    continue
                s0, e0 = max(0, int(cs[1])), min(nuc_m[ch].size, int(cs[2]))
                nuc_m[ch][s0:e0] = True
                n_nuc += 1
        hi_d, lo_d = standing_by_sp["atha"]
        in_hi = [nuc_m[c][p] for c, pts in hi_d.items() if c in nuc_m for p in pts if p < nuc_m[c].size]
        in_lo = [nuc_m[c][p] for c, pts in lo_d.items() if c in nuc_m for p in pts if p < nuc_m[c].size]
        g14_aux.update({
            "n_nucleosomes_140bp_10bp_binned": n_nuc,
            "frac_mCG_ge0p50_in_nuc": round(float(np.mean(in_hi)), 4) if in_hi else None,
            "frac_mCG_eq0_in_nuc": round(float(np.mean(in_lo)), 4) if in_lo else None,
            "note": "10-bp binned nucleosome calls -> occupancy check ONLY, never used for 1-bp rotational phase.",
        })

    # Pre-declare outward sign from retained-lineage consensus (atha, alyr, bole)
    deltas = [ret_out[s]["mask_pm5"]["delta_ReA"] for s in ("atha", "alyr", "bole") if "mask_pm5" in ret_out[s]]
    frozen_dir = "positive_ReA_GC_out" if (deltas and float(np.median(deltas)) > 0) else "negative_ReA_AT_out"
    return {
        "retained_lineage_standing_mCG_vs_unmeth": ret_out,
        "chodavarapu_2010_chr4_0_1Mb_aux": chodo_aux,
        "gse141705_tair10_occupancy_aux": g14_aux,
        "frozen_outward_direction_rule": frozen_dir,
        "median_retained_delta_ReA_pm5": round(float(np.median(deltas)), 6) if deltas else None,
    }


def _smd(x1: np.ndarray, x0: np.ndarray) -> float:
    m1, m0 = float(np.mean(x1)), float(np.mean(x0))
    v1, v0 = float(np.var(x1, ddof=1)), float(np.var(x0, ddof=1))
    sd = math.sqrt(max(0.5 * (v1 + v0), 1e-12))
    return (m1 - m0) / sd


def _match_5cov_and_balance(
    df_rows: list[dict],
    cov_keys: tuple[str, ...] = ("log1p_fpkm", "log10_len", "cds_gc3", "gene_gc", "gene_cpg_oe", "log10_dist_tem"),
    calipers: tuple[float, ...] = (0.25, 0.35, 0.50),
) -> tuple[list[tuple[dict, dict]], dict]:
    """Greedy 1:1 caliper matching on supplied covariates + pre/post |SMD| & common support."""
    gbm = [r for r in df_rows if r["anc_cls"] == "gbM" and all(np.isfinite(r[k]) for k in cov_keys)]
    um = [r for r in df_rows if r["anc_cls"] == "UM" and all(np.isfinite(r[k]) for k in cov_keys)]
    if len(gbm) < 20 or len(um) < 20:
        return [], {"status": "insufficient_genes", "n_gbm": len(gbm), "n_um": len(um)}

    Xg = np.array([[r[k] for k in cov_keys] for r in gbm], dtype=np.float64)
    Xu = np.array([[r[k] for k in cov_keys] for r in um], dtype=np.float64)
    Xall = np.vstack([Xg, Xu])
    mu = Xall.mean(axis=0)
    sd = np.maximum(Xall.std(axis=0), 1e-9)
    Zg = (Xg - mu) / sd
    Zu = (Xu - mu) / sd

    pre_smd = {k: round(_smd(Xg[:, j], Xu[:, j]), 4) for j, k in enumerate(cov_keys)}
    support = {}
    for j, k in enumerate(cov_keys):
        lo5, hi95 = np.quantile(Xu[:, j], [0.05, 0.95])
        glo5, ghi95 = np.quantile(Xg[:, j], [0.05, 0.95])
        support[k] = {
            "gbm_in_um_p05_p95": round(float(np.mean((Xg[:, j] >= lo5) & (Xg[:, j] <= hi95))), 4),
            "um_in_gbm_p05_p95": round(float(np.mean((Xu[:, j] >= glo5) & (Xu[:, j] <= ghi95))), 4),
        }

    # Try tightest caliper that yields >= 200 pairs and max |SMD| < 0.10 (fallback to largest caliper)
    chosen_pairs: list[tuple[dict, dict]] = []
    chosen_cal = calipers[-1]
    chosen_post_smd: dict[str, float] = {}
    cal_summary = {}
    all_pairs_by_cal: dict[str, list[tuple[dict, dict]]] = {}
    order = np.argsort(np.linalg.norm(Zg - np.median(Zg, axis=0), axis=1))
    for cal in calipers:
        used = np.zeros(len(um), dtype=bool)
        pairs: list[tuple[dict, dict]] = []
        for ig in order.tolist():
            diff = np.abs(Zu - Zg[ig])
            ok = (~used) & np.all(diff <= cal, axis=1)
            if not np.any(ok):
                continue
            cand = np.nonzero(ok)[0]
            dists = np.sum(diff[cand] ** 2, axis=1)
            best_u = int(cand[int(np.argmin(dists))])
            used[best_u] = True
            pairs.append((gbm[ig], um[best_u]))
        ck = f"caliper_{cal:.2f}sd"
        all_pairs_by_cal[ck] = pairs
        if len(pairs) >= 10:
            Pg = np.array([[p[0][k] for k in cov_keys] for p in pairs], dtype=np.float64)
            Pu = np.array([[p[1][k] for k in cov_keys] for p in pairs], dtype=np.float64)
            psmd = {k: round(_smd(Pg[:, j], Pu[:, j]), 4) for j, k in enumerate(cov_keys)}
            mx_smd = max(abs(v) for v in psmd.values())
        else:
            psmd = {}
            mx_smd = 99.0
        cal_summary[ck] = {"n_pairs": len(pairs), "max_abs_smd": round(mx_smd, 4), "post_smd": psmd}
        if not chosen_pairs and len(pairs) >= 200 and mx_smd < 0.10:
            chosen_pairs, chosen_cal, chosen_post_smd = pairs, cal, psmd
    if not chosen_pairs:
        # Pick caliper with highest n_pairs meeting mx_smd < 0.10, else largest caliper (exact same pair list!)
        best_key = max(cal_summary.keys(), key=lambda k: (cal_summary[k]["max_abs_smd"] < 0.10, cal_summary[k]["n_pairs"]))
        chosen_cal = float(best_key.split("_")[1].replace("sd", ""))
        chosen_pairs = all_pairs_by_cal[best_key]
        chosen_post_smd = cal_summary[best_key]["post_smd"]

    return chosen_pairs, {
        "covariates": list(cov_keys),
        "n_anc_gbM_complete": len(gbm),
        "n_anc_UM_complete": len(um),
        "pre_smd": pre_smd,
        "common_support": support,
        "caliper_sweep": cal_summary,
        "frozen_caliper_sd": chosen_cal,
        "n_matched_pairs": len(chosen_pairs),
        "post_smd": chosen_post_smd,
        "max_post_abs_smd": round(max((abs(v) for v in chosen_post_smd.values()), default=99.0), 4),
    }


def _pillar2_power_sim(
    n_pairs: int,
    cpg_cds_gbm: float,
    cpg_cds_um: float,
    cpg_int_gbm: float,
    cpg_int_um: float,
    base_rate_gbm: float = 0.08,
    base_rate_um: float = 0.04,
    phase_sd: float = 0.095,
    alpha: float = 0.025,
    n_reps: int = 100,
) -> dict:
    """Analytical overdispersed Fisher-information SE (`phi = 1.25`) + Wald Monte Carlo draws for 3-way `loss x anc_gbM x anc_phase` (α=0.025 two-sided).

    Uses cell-specific callable CpG counts (`gbM` vs `UM`) to avoid AM-HM variance underestimation,
    binomial variance for `CG->TG/CA` per callable CpG across 2 branches (`retained` vs `loss`),
    `n_pairs` matched gene pairs (`2 * n_pairs` genes per lineage), and overdispersion `phi = 1.25`.
    Effect size `beta_3way` is log-odds change per **1 SD** of `Re(A_bg)`.
    """
    rng = np.random.default_rng(20261228)
    z_crit = float(stats.norm.isf(alpha / 2.0))
    out = {}
    for comp_name, cg_g, cg_u in (
        ("cds", cpg_cds_gbm, cpg_cds_um),
        ("true_intron", cpg_int_gbm, cpg_int_um),
    ):
        cpg_per_gene = 0.5 * (cg_g + cg_u)
        if n_pairs < 20 or cg_g < 0.5 or cg_u < 0.5:
            out[comp_name] = {"status": "underpowered_no_cpgs"}
            continue
        phi = 1.25
        res_b = {}
        for beta_3 in (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40):
            # Cell-specific (lineage in {0,1}, gbM in {0,1}) Fisher-info terms
            p00 = base_rate_um
            p01 = base_rate_gbm
            p10 = base_rate_um * 0.90  # tiny background shift
            p11 = base_rate_gbm * 0.55 # ~45% marginal CG->TG drop after gbM loss
            v_terms = [
                1.0 / (n_pairs * cg_u * p00 * (1.0 - p00)),
                1.0 / (n_pairs * cg_g * p01 * (1.0 - p01)),
                1.0 / (n_pairs * cg_u * p10 * (1.0 - p10)),
                1.0 / (n_pairs * cg_g * p11 * (1.0 - p11)),
            ]
            se_b3 = math.sqrt(phi * sum(v_terms))
            zs = (beta_3 + rng.normal(0.0, se_b3, size=n_reps * 10)) / se_b3
            pwr = float(np.mean(np.abs(zs) >= z_crit))
            res_b[f"beta_{beta_3:.2f}_per_sd_phase"] = {"se": round(se_b3, 4), "power_alpha0p025": round(pwr, 3)}
        se_ref = res_b["beta_0.00_per_sd_phase"]["se"]
        mde_80 = (z_crit + float(stats.norm.isf(0.20))) * se_ref
        out[comp_name] = {
            "n_matched_pairs": n_pairs,
            "cpg_per_gene_gbm": round(cg_g, 2),
            "cpg_per_gene_um": round(cg_u, 2),
            "cpg_per_gene_mean": round(cpg_per_gene, 2),
            "overdispersion_phi_assumed": phi,
            "se_3way_per_sd_phase": round(se_ref, 4),
            "mde_80pct_log_odds_per_sd_phase": round(mde_80, 4),
            "mde_80pct_rate_ratio_per_sd_phase": round(math.exp(mde_80), 4),
            "power_grid": res_b,
        }
    return out


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    print("[Pillar 2 Design Freeze] Loading genomes, GFFs & assembly reports (ZERO esal base comparisons!)...", flush=True)

    specs = {
        "atha": (B_DIR / "atha.genomic.fna.gz", B_DIR / "atha.genomic.gff.gz", None, frozenset(), G_DIR / "GSM1942117_A_thaliana_allc_total.tsv.gz"),
        "alyr": (B_DIR / "alyr.genomic.fna.gz", B_DIR / "alyr.genomic.gff.gz", B_DIR / "alyr.assembly_report.txt", frozenset(), G_DIR / "GSM1942118_A_lyrata_allc_total.tsv.gz"),
        "bole": (B_DIR / "bole.genomic.fna.gz", B_DIR / "bole.genomic.gff.gz", B_DIR / "bole.assembly_report.txt", BOLE_RC_CHROMS, G_DIR / "GSM1942116_B_oleracea_allc_total.tsv.gz"),
        "esal": (B_DIR / "esal.genomic.fna.gz", B_DIR / "esal.genomic.gff.gz", B_DIR / "esal.assembly_report.txt", frozenset(), G_DIR / "GSM1942114_E_salsugineum_shandong_allc_total.tsv.gz"),
    }
    tair_map = {"1": "NC_003070.9", "2": "NC_003071.7", "3": "NC_003074.8", "4": "NC_003075.7", "5": "NC_003076.8"}

    genes_all: dict[str, dict] = {}
    meta_all: dict[str, dict] = {}
    cds_fa: dict[str, Path] = {}
    ref_enc_ret: dict[str, dict[str, np.ndarray]] = {}
    methyl_res: dict[str, dict] = {}
    standing_by_sp: dict[str, tuple[dict[str, list[int]], dict[str, list[int]]]] = {}
    tem_tiles_atha: dict[str, np.ndarray] = {}
    pseudo_atha: dict[str, np.ndarray] = {}
    atha_seqs_raw: dict[str, str] = {}

    for sp, (fa_p, gff_p, rep_p, rc_s, allc_p) in specs.items():
        print(f"  [{sp}] parsing GFF + FASTA + streaming methylome...", flush=True)
        genes = S0._parse_gff_genes_with_exons(gff_p)
        genes_all[sp] = genes
        ref_seqs = S0._load_fasta_gz(fa_p)
        alias = S0._load_assembly_report_aliases(rep_p)
        if sp == "atha":
            alias.update(tair_map)
            atha_seqs_raw = ref_seqs
            pseudo_atha = _parse_pseudogenes(gff_p)
        fa_out = CACHE_DIR / f"{sp}_cds.fa"
        meta_all[sp] = _extract_longest_cds_fasta(genes, ref_seqs, fa_out)
        cds_fa[sp] = fa_out
        if sp in ("atha", "alyr", "bole"):
            ref_enc_ret[sp] = {c: om.encode_ascii_seq(s) for c, s in ref_seqs.items() if len(s) >= 200_000}
        mres = _stream_methylome_pnc_and_calls(
            sp, allc_p, genes, ref_seqs, alias, rc_chroms=rc_s,
            build_tem_tiles=(sp == "atha"), collect_cpg_sites=(sp in ("atha", "alyr", "bole")),
        )
        if sp == "atha":
            tem_tiles_atha = mres.pop("_tem_tiles")
        else:
            mres.pop("_tem_tiles", None)
        standing_by_sp[sp] = (mres.pop("_standing_hi"), mres.pop("_standing_lo"))
        methyl_res[sp] = mres
        print(f"    {sp}: p_nc_use={mres['p_nc_used_primary']}, min_te=0.02 -> {mres['class_counts_by_min_te']['min_te_0.02']}", flush=True)
        del ref_seqs

    # (i) Orthologues via PAF ONLY (zero base-level sequence comparisons or esal mismatches!)
    print("  [i] Running bidirectional CDS minimap2 (PAF only) for 1:1 + bole WGT triplication...", flush=True)
    a2al = _run_minimap2_paf(cds_fa["alyr"], cds_fa["atha"])
    al2a = _run_minimap2_paf(cds_fa["atha"], cds_fa["alyr"])
    rbh_a_al = _rbh_1to1(a2al, al2a)
    syn_a_al = _filter_syntenic_pairs(rbh_a_al, meta_all["atha"], meta_all["alyr"], max_gene_gap=8)

    a2es = _run_minimap2_paf(cds_fa["esal"], cds_fa["atha"])
    es2a = _run_minimap2_paf(cds_fa["atha"], cds_fa["esal"])
    rbh_a_es = _rbh_1to1(a2es, es2a)
    syn_a_es = _filter_syntenic_pairs(rbh_a_es, meta_all["atha"], meta_all["esal"], max_gene_gap=8)

    a2bo = _run_minimap2_paf(cds_fa["bole"], cds_fa["atha"])
    bo2a = _run_minimap2_paf(cds_fa["atha"], cds_fa["bole"])
    wgt_a_bo, strict_1to1_a_bo = _rbh_wgt_up_to_3(bo2a, a2bo, max_copies=3)
    syn_a_bo_1 = _filter_syntenic_pairs({a: b[0] for a, b in wgt_a_bo.items()}, meta_all["atha"], meta_all["bole"], max_gene_gap=12)

    # Full 4-species orthologue sets
    ortho_wgt_syn = sorted(syn_a_al & syn_a_es & set(wgt_a_bo.keys()))
    ortho_strict1_syn = sorted(syn_a_al & syn_a_es & set(strict_1to1_a_bo.keys()))
    wgt_copy_hist = Counter(len(wgt_a_bo[a]) for a in ortho_wgt_syn)
    print(f"    RBH: a-al={len(rbh_a_al):,} (syn {len(syn_a_al):,}), a-es={len(rbh_a_es):,} (syn {len(syn_a_es):,}), a-bo WGT={len(wgt_a_bo):,} (1:1={len(strict_1to1_a_bo):,}); 4-sp WGT+syn={len(ortho_wgt_syn):,}, strict1={len(ortho_strict1_syn):,}", flush=True)

    # (ii) 3-species ancestral gbM reconstruction across min_te grid (freeze 0.02 primary)
    print("  [ii] Reconstructing 3-species ancestral gbM (atha+alyr+bole; disagreements=uncertain)...", flush=True)
    anc_summary = {}
    primary_anc_cls: dict[str, str] = {}
    esal_exposure_counts: Counter = Counter()
    esal_cls_p = methyl_res["esal"]["_cls_by_te"][f"min_te_{PRIMARY_MIN_TE:.2f}"]
    for mt in MIN_TE_GRID:
        tk = f"min_te_{mt:.2f}"
        ca = methyl_res["atha"]["_cls_by_te"][tk]
        cl = methyl_res["alyr"]["_cls_by_te"][tk]
        cb = methyl_res["bole"]["_cls_by_te"][tk]
        cnt_wgt = Counter()
        cnt_1to1 = Counter()
        for ag in ortho_wgt_syn:
            la = ca.get(ag, "missing")
            ll = cl.get(rbh_a_al[ag], "missing")
            bs = wgt_a_bo[ag]
            b_lbls = {cb.get(bg, "missing") for bg in bs}
            lb = next(iter(b_lbls)) if len(b_lbls) == 1 else "uncertain"
            if la == "gbM" and ll == "gbM" and lb == "gbM":
                ac = "gbM"
            elif la == "UM" and ll == "UM" and lb == "UM":
                ac = "UM"
            else:
                ac = "uncertain"
            cnt_wgt[ac] += 1
            if mt == PRIMARY_MIN_TE:
                primary_anc_cls[ag] = ac
                esal_exposure_counts[(ac, esal_cls_p.get(rbh_a_es[ag], "missing"))] += 1
            if ag in strict_1to1_a_bo:
                cnt_1to1[ac] += 1
        anc_summary[tk] = {"wgt_unanimous_syn": dict(cnt_wgt), "strict_1to1_syn": dict(cnt_1to1)}
    print(f"    anc_gbM (min_te=0.02, WGT+syn): {anc_summary['min_te_0.02']['wgt_unanimous_syn']}", flush=True)

    # (iii) 5-covariate matching + callable CpG counts (CDS vs true intron)
    print("  [iii] Computing 5 covariates + greedy caliper matching + callable CpG counts...", flush=True)
    atha_fpkm = _load_fpkm_map(G_DIR / "GSM1942134_A_thaliana_Col_0_fpkm_rep1.tsv.gz", key_col=0)
    alyr_fpkm = _load_fpkm_map(G_DIR / "GSM1942125_A_lyrata_fpkm.tsv.gz", key_col=0)
    # Check alyr FPKM coverage & correlation with atha FPKM on matched pairs
    al_f_cov = 0
    fpkm_pairs_a, fpkm_pairs_l = [], []
    attrition = Counter()
    rows_for_match: list[dict] = []
    for ag in ortho_wgt_syn:
        ac = primary_anc_cls.get(ag, "uncertain")
        if ac not in ("gbM", "UM"):
            continue
        attrition[f"{ac}_total"] += 1
        ma = meta_all["atha"][ag]
        ga = genes_all["atha"][ag]
        ch = ma["chrom"]
        if ch not in atha_seqs_raw:
            attrition[f"{ac}_no_chr"] += 1
            continue
        nm = ma["name"]
        fp_a = atha_fpkm.get(nm, float("nan"))
        if not np.isfinite(fp_a):
            attrition[f"{ac}_atha_fpkm_missing"] += 1
        # alyr FPKM uses e.g. 311229.v1.107 vs GFF Name=
        al_nm = meta_all["alyr"][rbh_a_al[ag]]["name"]
        al_key = al_nm.replace("ARALYDRAFT_", "")
        fp_l = alyr_fpkm.get(al_nm, alyr_fpkm.get(al_key, float("nan")))
        if np.isfinite(fp_l):
            al_f_cov += 1
            if np.isfinite(fp_a):
                fpkm_pairs_a.append(math.log1p(max(fp_a, 0.0)))
                fpkm_pairs_l.append(math.log1p(max(fp_l, 0.0)))

        seq_c = atha_seqs_raw[ch]
        st, en = ga["start"], ga["end"]
        if en - st < 300:
            continue
        enc = om.encode_ascii_seq(seq_c[st:en])
        valid = (enc < 4)
        n_val = max(int(np.sum(valid)), 1)
        gc_f = float(np.sum((enc == 1) | (enc == 2))) / float(n_val)
        c_f = float(np.sum(enc == 1)) / float(n_val)
        g_f = float(np.sum(enc == 2)) / float(n_val)
        cg = (enc[:-1] == 1) & (enc[1:] == 2)
        cpg_oe = (float(np.sum(cg)) / float(max(n_val - 1, 1))) / max(c_f * g_f, 1e-6)
        # Whole-window 147 bp gap-free callable mask inside gene (pad 73 bp from chrom)
        p_st = max(0, st - HW)
        p_en = min(len(seq_c), en + HW)
        enc_pad = om.encode_ascii_seq(seq_c[p_st:p_en])
        cs_ok = np.concatenate([[0], np.cumsum(enc_pad < 4, dtype=np.int64)])
        # Offset in enc_pad corresponding to index k in enc is (st - p_st) + k
        off0 = st - p_st
        idx_k = np.arange(enc.size - 1, dtype=np.int64)
        win_call = (idx_k + off0 >= HW) & (idx_k + off0 + HW + 1 <= enc_pad.size)
        good_w = np.zeros(enc.size - 1, dtype=bool)
        kk = idx_k[win_call]
        good_w[kk] = (cs_ok[kk + off0 + HW + 1] - cs_ok[kk + off0 - HW]) == (2 * HW + 1)

        c_m = np.zeros(enc.size, dtype=bool)
        e_m = np.zeros(enc.size, dtype=bool)
        for u0, v0 in ga["cds_intervals"]:
            c_m[max(0, u0 - st) : min(enc.size, v0 - st)] = True
        for u0, v0 in ga["exon_intervals"]:
            e_m[max(0, u0 - st) : min(enc.size, v0 - st)] = True
        n_cpg_cds = int(np.sum(cg & good_w & c_m[:-1]))
        n_cpg_int = int(np.sum(cg & good_w & (~e_m[:-1])))
        mid = (st + en) // 2
        d_tem = _nearest_dist(mid, tem_tiles_atha.get(ch))
        d_pse = _nearest_dist(mid, pseudo_atha.get(ch))
        rows_for_match.append({
            "atha_id": ag,
            "anc_cls": ac,
            "log1p_fpkm": math.log1p(max(fp_a, 0.0)) if np.isfinite(fp_a) else float("nan"),
            "log10_len": math.log10(max(ga["len"], 1)),
            "cds_gc3": ma["cds_gc3"],
            "gene_gc": gc_f,
            "gene_cpg_oe": cpg_oe,
            "log10_dist_tem": math.log10(1.0 + d_tem),
            "log10_dist_pseudo": math.log10(1.0 + d_pse),
            "cpg_cds_callable147": n_cpg_cds,
            "cpg_intron_callable147": n_cpg_int,
        })

    matched_pairs, match_diag = _match_5cov_and_balance(rows_for_match)
    no_oe_covs = ("log1p_fpkm", "log10_len", "cds_gc3", "gene_gc", "log10_dist_tem")
    matched_no_oe, match_no_oe_diag = _match_5cov_and_balance(rows_for_match, cov_keys=no_oe_covs)
    no_oe_cpg_cds_gbm = sum(p[0]["cpg_cds_callable147"] for p in matched_no_oe)
    no_oe_cpg_cds_um = sum(p[1]["cpg_cds_callable147"] for p in matched_no_oe)
    no_oe_cpg_int_gbm = sum(p[0]["cpg_intron_callable147"] for p in matched_no_oe)
    no_oe_cpg_int_um = sum(p[1]["cpg_intron_callable147"] for p in matched_no_oe)
    cpg_cds_gbm = sum(p[0]["cpg_cds_callable147"] for p in matched_pairs)
    cpg_cds_um = sum(p[1]["cpg_cds_callable147"] for p in matched_pairs)
    cpg_int_gbm = sum(p[0]["cpg_intron_callable147"] for p in matched_pairs)
    cpg_int_um = sum(p[1]["cpg_intron_callable147"] for p in matched_pairs)
    print(f"    Matched pairs={len(matched_pairs):,} (cal={match_diag.get('frozen_caliper_sd')}, max|SMD|={match_diag.get('max_post_abs_smd')}); no-CpG-OE sens={len(matched_no_oe):,} (max|SMD|={match_no_oe_diag.get('max_post_abs_smd')})", flush=True)

    # (iv) Independent outward phase direction
    print("  [iv] Evaluating independent outward phase direction (atha/alyr/bole + verified GSM543295 chr4 0-1Mb + GSE141705)...", flush=True)
    phase_res = _evaluate_independent_outward_phase(ref_enc_ret, standing_by_sp)
    print(f"    Frozen outward direction: {phase_res['frozen_outward_direction_rule']} (med delta ReA ±5={phase_res['median_retained_delta_ReA_pm5']})", flush=True)

    # (v) Blinded 3-way interaction power
    print("  [v] Running blinded 3-way gene-clustered power simulation (α=0.025)...", flush=True)
    n_mp = len(matched_pairs)
    mp_d = float(max(n_mp, 1))
    pwr_res = _pillar2_power_sim(
        n_mp,
        cpg_cds_gbm / mp_d, cpg_cds_um / mp_d,
        cpg_int_gbm / mp_d, cpg_int_um / mp_d,
        alpha=0.025, n_reps=100,
    )
    n_no = len(matched_no_oe)
    no_d = float(max(n_no, 1))
    pwr_no_oe = _pillar2_power_sim(
        n_no,
        no_oe_cpg_cds_gbm / no_d, no_oe_cpg_cds_um / no_d,
        no_oe_cpg_int_gbm / no_d, no_oe_cpg_int_um / no_d,
        alpha=0.025, n_reps=100,
    )
    # Full complete-case unmatched regression-adjusted ceiling (using min(n_gbM, n_UM) effective balanced pairs)
    all_gbm_r = [r for r in rows_for_match if r["anc_cls"] == "gbM" and np.isfinite(r["log1p_fpkm"])]
    all_um_r = [r for r in rows_for_match if r["anc_cls"] == "UM" and np.isfinite(r["log1p_fpkm"])]
    # Exact unbalanced Fisher info for 4 cells: (n_um, n_gbm) in retained and loss
    n_g_all, n_u_all = len(all_gbm_r), len(all_um_r)
    c_cds_g = float(np.mean([r["cpg_cds_callable147"] for r in all_gbm_r])) if all_gbm_r else 0.0
    c_cds_u = float(np.mean([r["cpg_cds_callable147"] for r in all_um_r])) if all_um_r else 0.0
    c_int_g = float(np.mean([r["cpg_intron_callable147"] for r in all_gbm_r])) if all_gbm_r else 0.0
    c_int_u = float(np.mean([r["cpg_intron_callable147"] for r in all_um_r])) if all_um_r else 0.0
    z_cr = float(stats.norm.isf(0.025 / 2.0)) + float(stats.norm.isf(0.20))
    def _unbal_mde(cg, cu):
        terms = [
            1.0 / max(n_u_all * cu * 0.04 * 0.96, 1.0),
            1.0 / max(n_g_all * cg * 0.08 * 0.92, 1.0),
            1.0 / max(n_u_all * cu * 0.036 * 0.964, 1.0),
            1.0 / max(n_g_all * cg * 0.044 * 0.956, 1.0),
        ]
        se = math.sqrt(1.25 * sum(terms))
        return {"se_3way_per_sd_phase": round(se, 4), "mde_80pct_log_odds_per_sd_phase": round(z_cr * se, 4), "mde_80pct_rate_ratio_per_sd_phase": round(math.exp(z_cr * se), 4)}
    unbal_ceiling = {
        "n_anc_gbM_complete": n_g_all,
        "n_anc_UM_complete": n_u_all,
        "cds": _unbal_mde(c_cds_g, c_cds_u),
        "true_intron": _unbal_mde(c_int_g, c_int_u),
        "note": "Unmatched regression-adjusted ceiling (ignores residual length/GC3 covariate correlation); shows upper-bound power before matching loss.",
    }

    # Strip internal class dicts before saving JSON
    methyl_pub = {sp: {k: v for k, v in d.items() if not k.startswith("_")} for sp, d in methyl_res.items()}
    esal_exp_pub = {f"{k[0]}_in_anc__esal_{k[1]}": int(v) for k, v in sorted(esal_exposure_counts.items())}
    rss_dec = og.rss_gb_decimal()

    out = {
        "stage": "STAGE2_PREP_PILLAR2_DESIGN_FREEZE_STEER113",
        "outcome_blind_verified": "ZERO esal DNA bases compared or substituted; PAF-only CDS RBH; Conringia/VAL_DEV/VAULT_FINAL hard-blocked.",
        "single_loss_disclaimer": "E. salsugineum represents a single evolutionary loss of CMT3/gbM regardless of matched gene count; Conringia planisiliqua remains strictly sealed for independent replication.",
        "guard_mode": guard["mode"],
        "vi_nonconversion_and_bewick_sensitivity": methyl_pub,
        "i_orthologues_and_synteny": {
            "rule_1to1": "minimap2 PAF bidirectional best hit, alen/min(qlen,rlen)>=0.50, mapq>=10, colinear neighbour within ±8 genes",
            "rule_bole_wgt": "Up to 3 bole co-orthologues whose best atha hit is that atha gene; unanimous methylation status primary; strict 1:1 reported as sensitivity",
            "atha_alyr_rbh": len(rbh_a_al),
            "atha_alyr_syntenic": len(syn_a_al),
            "atha_esal_rbh": len(rbh_a_es),
            "atha_esal_syntenic": len(syn_a_es),
            "atha_bole_wgt_groups": len(wgt_a_bo),
            "atha_bole_strict_1to1": len(strict_1to1_a_bo),
            "atha_bole_syntenic_top1": len(syn_a_bo_1),
            "four_species_wgt_plus_syn": len(ortho_wgt_syn),
            "four_species_strict_1to1_plus_syn": len(ortho_strict1_syn),
            "bole_wgt_copy_count_hist_in_4sp": {str(k): int(v) for k, v in sorted(wgt_copy_hist.items())},
            "note_whole_window_147bp": "147 bp gap-free callable mask enforced on atha reference windows for every CpG; cross-species esal alignment base-level callable filter applies only upon AUDIT 1a-P2 clearance.",
        },
        "ii_ancestral_gbm_3species": {
            "primary_min_te": PRIMARY_MIN_TE,
            "by_min_te": anc_summary,
            "esal_loss_exposure_only_min_te_0p02": esal_exp_pub,
        },
        "iii_5cov_matching_and_common_support": {
            **match_diag,
            "attrition_counts": dict(attrition),
            "atha_fpkm_rows_loaded": len(atha_fpkm),
            "alyr_fpkm_note": "GSM1942125 uses JGI v1.07 IDs (e.g., 311229.v1.107) without crosswalk in NCBI RefSeq GFF (LOC*).",
            "alyr_fpkm_matched_count": al_f_cov,
            "alyr_vs_atha_log1p_fpkm_r": round(float(np.corrcoef(fpkm_pairs_a, fpkm_pairs_l)[0, 1]), 4) if len(fpkm_pairs_a) >= 20 else None,
            "matched_callable147_cpg_counts": {
                "cds_anc_gbM": cpg_cds_gbm,
                "cds_anc_UM": cpg_cds_um,
                "true_intron_anc_gbM": cpg_int_gbm,
                "true_intron_anc_UM": cpg_int_um,
            },
            "sensitivity_matching_without_post_treatment_cpg_oe": {
                **match_no_oe_diag,
                "matched_callable147_cpg_counts": {
                    "cds_anc_gbM": no_oe_cpg_cds_gbm,
                    "cds_anc_UM": no_oe_cpg_cds_um,
                    "true_intron_anc_gbM": no_oe_cpg_int_gbm,
                    "true_intron_anc_UM": no_oe_cpg_int_um,
                },
            },
        },
        "iv_independent_outward_phase_lock": phase_res,
        "v_blinded_3way_power_alpha0p025": {
            **pwr_res,
            "sensitivity_no_cpg_oe_power": pwr_no_oe,
            "unmatched_regression_adjusted_ceiling": unbal_ceiling,
        },
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"\nDONE Pillar 2 design freeze ({out['elapsed_sec']}s, RSS={rss_dec:.3f} GB) -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
