"""Pillar 2 Retained-Species Feasibility Test (`--mode freeze` then `--mode run`).

Go/no-go check BEFORE deciding whether to close Pillar 2 (Pass 30, Steers 116-122):
Tests whether a `gbM`-linked `Re(A)` phase effect on `CG -> TG/CA` already exists in
species that KEPT `gbM` (`A. thaliana` and `A. lyrata`, polarized by `B. oleracea`),
large enough for the full Pillar 2 design to detect its loss (~0.26 log-odds / SD).

SEALS (enforced with explicit RuntimeError — zero `assert` statements):
  - ZERO `esal` or `scer` files opened, aligned, or compared anywhere.
  - ZERO `Conringia` / `Iljinskaea` / `VAL_DEV` / `VAULT_FINAL` / `chr18` / `chr20` access.
  - ZERO `bole` branch changes counted, tabulated, or modeled (`bole` is strictly outgroup).
  - `--mode freeze` NEVER correlates real outcomes `y` with phase `z`: simulations draw
    `y*` strictly from phase-blind stratum event counts + phase-blind `NCG` effects.
  - ZERO code edits allowed between the `FREEZE` commit and `--mode run`.

DECISION RULE (frozen verbatim; applied in order A -> B -> C):
  A. Entire gene-bootstrap 95% CI lies inside [-0.26, +0.26] -> CLOSE.
  B. Otherwise, if 95% CI excludes 0 AND 63-period `R_nb = max_on(z^2) / max_side(z^2) >= 2.0`
     (on-band 10.0-10.6 bp; sidebands 7.5-9.0 and 11.5-13.5 bp) -> RECONSIDER.
  C. Anything else -> CLOSE as non-specific or uninformative.

Never describe the sign of `Beta` as "outward" or "histone-facing" (Steer 118).
"""
from __future__ import annotations

import argparse
import gzip
import math
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import optimize, stats

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S0
import stage2_prep_pillar2_design as P2

B_DIR = S0.EXT_DIR / "brassicaceae_dev"
G_DIR = B_DIR / "gse75071"
METH_CACHE = B_DIR / "_cache_p2_retained_meth.npz"
DATA_CACHE = B_DIR / "_cache_p2_retained_data.npz"
TMP_DIR = B_DIR / "_tmp_p2_retained"

FREEZE_V1_JSON = REPO_ROOT / "results" / "origin_p2_retained_feasibility_freeze.json"
FREEZE_JSON = REPO_ROOT / "results" / "origin_p2_retained_feasibility_freeze_v2.json"
REAL_JSON = REPO_ROOT / "results" / "origin_p2_retained_feasibility_real.json"
REAL_FIG = REPO_ROOT / "results" / "fig_origin_p2_retained_feasibility.png"

MINIMAP2 = "/home/oliver/micromamba/envs/chimera/bin/minimap2"
HW = 73
MARGIN_A = 0.26
Z_CRIT = 2.13  # Pass 31 Steer 123: calibrated cutoff for interval (b)
MIN_TE = 0.02
BOLE_RC_CHROMS = frozenset({"NC_027753.1"})
TAIR_MAP = {
    "1": "NC_003070.9", "2": "NC_003071.7", "3": "NC_003074.8",
    "4": "NC_003075.7", "5": "NC_003076.8",
}
FOUR_FOLD_PREFIXES = frozenset({"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"})
BASE_STR = "ACGTN"
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

# Exact 63-period grid matching repo convention
SIDE_LO_FREQS = np.linspace(1.0 / 9.0, 1.0 / 7.5, 25)
ON_FREQS = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
SIDE_HI_FREQS = np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)
GRID_FREQS = np.concatenate([SIDE_LO_FREQS, ON_FREQS, SIDE_HI_FREQS])
F0_IDX_MATCH = int(np.argmin(np.abs(GRID_FREQS - om.ORIGIN_F0_INV_BP)))
# Primary uses exact 1/10.3; 63-period scan evaluates every bin in GRID_FREQS


def _clopper_pearson(k: int, n: int, alpha: float = 0.05) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    lo = 0.0 if k <= 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return [round(lo, 4), round(hi, 4)]


def _parse_gff_canonical_tx(gff_gz: Path) -> tuple[dict[str, dict], dict[str, int]]:
    """Parse coding genes and pick the single canonical longest-CDS transcript per gene."""
    og.refuse_reserved_path(gff_gz)
    genes: dict[str, dict] = {}
    tx_to_gene: dict[str, str] = {}
    cds_by_tx: dict[str, list[tuple[int, int, int]]] = defaultdict(list)

    with gzip.open(gff_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cs = line.split("\t")
            if len(cs) < 9:
                continue
            ch, ft, st, en, strd, ph_s, attr = cs[0], cs[2], int(cs[3]) - 1, int(cs[4]), cs[6], cs[7], cs[8]
            if ft == "gene":
                m_id = re.search(r"ID=([^;\s]+)", attr)
                if m_id:
                    gid = m_id.group(1)
                    genes[gid] = {
                        "chrom": ch, "start": st, "end": en, "strand": strd,
                        "len": en - st, "cds_segs": [], "tx_id": None,
                    }
            elif ft in ("mRNA", "transcript"):
                m_id = re.search(r"ID=([^;\s]+)", attr)
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_id and m_pa:
                    tx_to_gene[m_id.group(1)] = m_pa.group(1).split(",")[0]
            elif ft == "CDS":
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_pa:
                    pa = m_pa.group(1).split(",")[0]
                    ph = int(ph_s) if ph_s.isdigit() else 0
                    cds_by_tx[pa].append((st, en, ph))

    tx_by_gene: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for tx_id, segs in cds_by_tx.items():
        gid = tx_to_gene.get(tx_id, tx_id)
        if gid not in genes:
            continue
        tot_bp = sum(max(0, en - st) for st, en, _ in segs)
        tx_by_gene[gid].append((tot_bp, tx_id))

    out_genes: dict[str, dict] = {}
    order_by_chr: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for gid, lst in tx_by_gene.items():
        # Longest CDS; deterministic ascending tx_id tie-break
        lst.sort(key=lambda x: (-x[0], x[1]))
        cds_len, best_tx = lst[0]
        if cds_len < 150:
            continue
        g = genes[gid]
        segs = cds_by_tx[best_tx]
        segs_ord = sorted(segs, key=lambda x: x[0], reverse=(g["strand"] == "-"))
        g["cds_segs"] = segs_ord
        g["cds_len"] = cds_len
        g["tx_id"] = best_tx
        out_genes[gid] = g
        order_by_chr[g["chrom"]].append((g["start"], gid))

    gene_rank: dict[str, int] = {}
    for ch, lst in order_by_chr.items():
        lst.sort()
        for rk, (_, gid) in enumerate(lst):
            gene_rank[gid] = rk
    return out_genes, gene_rank


def _write_canonical_cds_and_gc3(
    genes: dict[str, dict],
    ref_seqs: dict[str, str],
    out_fa: Path,
) -> dict[str, float]:
    """Write canonical single-transcript CDS FASTA (in frame) and compute exact `cds_gc3`."""
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    gc3_map: dict[str, float] = {}
    lut_ch = np.array(list("ACGTN"), dtype="U1")
    with out_fa.open("wt", encoding="ascii") as out:
        for gid, g in genes.items():
            ch = g["chrom"]
            if ch not in ref_seqs:
                continue
            seq_c = ref_seqs[ch]
            L = len(seq_c)
            parts: list[str] = []
            for idx_s, (st, en, ph) in enumerate(g["cds_segs"]):
                st0, en0 = max(0, st), min(L, en)
                if en0 <= st0:
                    continue
                seg_s = seq_c[st0:en0]
                if g["strand"] == "-":
                    enc = om.RC_BASE[om.encode_ascii_seq(seg_s)[::-1]]
                    seg_s = "".join(lut_ch[enc].tolist())
                if idx_s == 0 and ph in (1, 2):
                    seg_s = seg_s[ph:]
                parts.append(seg_s)
            cds_s = "".join(parts)
            if len(cds_s) < 150:
                continue
            gc3_n = gc3_d = 0
            for k in range(2, len(cds_s), 3):
                b = cds_s[k]
                if b in "ACGT":
                    gc3_d += 1
                    if b in "GC":
                        gc3_n += 1
            gc3_map[gid] = (gc3_n / float(gc3_d)) if gc3_d > 0 else float("nan")
            out.write(f">{gid}\n")
            for k in range(0, len(cds_s), 80):
                out.write(cds_s[k : k + 80] + "\n")
    return gc3_map


def _load_or_build_meth_cache(
    genes_by_sp: dict[str, dict],
    refs_by_sp: dict[str, dict[str, str]],
) -> dict[str, tuple[dict[str, str], float]]:
    """Load or compute Bewick calls (`min_te = 0.02`, species-specific `p_nc`) for `atha, alyr, bole` ONLY."""
    specs = (
        ("atha", G_DIR / "GSM1942117_A_thaliana_allc_total.tsv.gz", None, frozenset()),
        ("alyr", G_DIR / "GSM1942118_A_lyrata_allc_total.tsv.gz", B_DIR / "alyr.assembly_report.txt", frozenset()),
        ("bole", G_DIR / "GSM1942116_B_oleracea_allc_total.tsv.gz", B_DIR / "bole.assembly_report.txt", BOLE_RC_CHROMS),
    )
    og.refuse_reserved_path(METH_CACHE)
    if METH_CACHE.is_file():
        print(f"  [meth] loading cached counts from {METH_CACHE}...", flush=True)
        z = np.load(METH_CACHE, allow_pickle=False)
        out = {}
        for sp, _, _, _ in specs:
            gids = z[f"{sp}_gids"].tolist()
            cnts = z[f"{sp}_cnts"]
            pnc = float(z[f"{sp}_pnc"])
            cmap = {}
            for gid, row in zip(gids, cnts.tolist()):
                mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh = row
                if cov_cg < 50:
                    continue
                r_cg = mc_cg / float(cov_cg)
                r_chg = (mc_chg / float(cov_chg)) if cov_chg >= 30 else 0.0
                r_chh = (mc_chh / float(cov_chh)) if cov_chh >= 30 else 0.0
                p_cg = S0._binom_pval_one_sided_gt(mc_cg, cov_cg, pnc)
                p_chg = S0._binom_pval_one_sided_gt(mc_chg, cov_chg, pnc) if cov_chg >= 30 else 1.0
                p_chh = S0._binom_pval_one_sided_gt(mc_chh, cov_chh, pnc) if cov_chh >= 30 else 1.0
                if (p_chg < 1e-4 and r_chg >= MIN_TE) or (p_chh < 1e-4 and r_chh >= MIN_TE):
                    lbl = "teM"
                elif p_cg < 1e-4 and r_cg >= 0.05:
                    lbl = "gbM"
                elif p_cg >= 0.01 and r_cg <= 0.01:
                    lbl = "UM"
                else:
                    lbl = "intermediate"
                cmap[gid] = lbl
            out[sp] = (cmap, pnc)
            print(f"    {sp}: p_nc={pnc:.6f}, cls={dict(Counter(cmap.values()))}", flush=True)
        return out

    print("  [meth] streaming atha/alyr/bole methylomes once to build external cache...", flush=True)
    save_d: dict[str, np.ndarray] = {}
    out = {}
    for sp, allc_p, rep_p, rc_s in specs:
        og.refuse_reserved_path(allc_p)
        genes = genes_by_sp[sp]
        ref_seqs = refs_by_sp[sp]
        if rep_p is not None:
            og.refuse_reserved_path(rep_p)
        alias = S0._load_assembly_report_aliases(rep_p)
        if sp == "atha":
            alias.update(TAIR_MAP)
        # Re-use full gene spans (matches Pass 30 & Stage 2 prep exactly)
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
        g_cnt: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
        pnc_chh = [0, 0]
        pnc_c7 = [0, 0]
        with gzip.open(allc_p, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if not line:
                    continue
                cs = line.split("\t", 7)
                if len(cs) < 6 or cs[0] in ("chr", "chrom"):
                    continue
                ch_r = cs[0]
                ch = ch_r if ch_r in ref_seqs else alias.get(ch_r)
                if ch is None or ch not in ref_seqs:
                    continue
                L = len(ref_seqs[ch])
                pos1 = int(cs[1])
                pos0 = (L - pos1) if (ch in rc_s) else (pos1 - 1)
                if not (0 <= pos0 < L):
                    continue
                ctx = cs[3]
                if ctx.startswith("CG"):
                    off_c, cn = 0, "CG"
                elif len(ctx) >= 3 and ctx[2] == "G":
                    off_c, cn = 2, "CHG"
                else:
                    off_c, cn = 4, "CHH"
                mc, tot = int(cs[4]), int(cs[5])
                if tot <= 0:
                    continue
                c7 = cs[6].strip() if len(cs) >= 7 else ""
                if tot >= 10 and c7 == "0":
                    pnc_c7[0] += mc
                    pnc_c7[1] += tot
                if cn == "CHH" and tot >= 20 and (mc / float(tot)) <= 0.05:
                    pnc_chh[0] += mc
                    pnc_chh[1] += tot
                if tot >= 3 and ch in by_c:
                    st_a, en_a, id_l = by_c[ch]
                    idx = int(np.searchsorted(st_a, pos0, side="right")) - 1
                    if idx >= 0 and pos0 < en_a[idx]:
                        arr = g_cnt[id_l[idx]]
                        arr[off_c] += mc
                        arr[off_c + 1] += tot
        raw_chh = pnc_chh[0] / float(max(pnc_chh[1], 1))
        raw_c7 = pnc_c7[0] / float(max(pnc_c7[1], 1))
        p_use = min(max(raw_chh if pnc_chh[1] >= 10000 else raw_c7, 0.002), 0.030)
        gids = sorted(g_cnt.keys())
        cnts = np.array([g_cnt[g] for g in gids], dtype=np.int64)
        save_d[f"{sp}_gids"] = np.array(gids, dtype=str)
        save_d[f"{sp}_cnts"] = cnts
        save_d[f"{sp}_pnc"] = np.array(p_use, dtype=np.float64)
        cmap = {}
        for gid, row in zip(gids, cnts.tolist()):
            mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh = row
            if cov_cg < 50:
                continue
            r_cg = mc_cg / float(cov_cg)
            r_chg = (mc_chg / float(cov_chg)) if cov_chg >= 30 else 0.0
            r_chh = (mc_chh / float(cov_chh)) if cov_chh >= 30 else 0.0
            p_cg = S0._binom_pval_one_sided_gt(mc_cg, cov_cg, p_use)
            p_chg = S0._binom_pval_one_sided_gt(mc_chg, cov_chg, p_use) if cov_chg >= 30 else 1.0
            p_chh = S0._binom_pval_one_sided_gt(mc_chh, cov_chh, p_use) if cov_chh >= 30 else 1.0
            if (p_chg < 1e-4 and r_chg >= MIN_TE) or (p_chh < 1e-4 and r_chh >= MIN_TE):
                lbl = "teM"
            elif p_cg < 1e-4 and r_cg >= 0.05:
                lbl = "gbM"
            elif p_cg >= 0.01 and r_cg <= 0.01:
                lbl = "UM"
            else:
                lbl = "intermediate"
            cmap[gid] = lbl
        out[sp] = (cmap, p_use)
        print(f"    {sp}: p_nc={p_use:.6f}, cls={dict(Counter(cmap.values()))}", flush=True)
    np.savez_compressed(METH_CACHE, **save_d)
    return out


def _align_loci_gap_tracked(
    ref_fa: Path,
    qry_fa: Path,
    ref_seqs_by_id: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Align per-orthologue genomic loci (`rname == qname`, forward primary only), tracking gaps & insertions."""
    og.refuse_reserved_path(ref_fa)
    og.refuse_reserved_path(qry_fa)
    out = {k: np.full(v.size, 4, dtype=np.uint8) for k, v in ref_seqs_by_id.items()}
    cov = {k: np.zeros(v.size, dtype=np.uint8) for k, v in ref_seqs_by_id.items()}
    ins = {k: np.zeros(v.size, dtype=bool) for k, v in ref_seqs_by_id.items()}

    proc = subprocess.Popen(
        [
            MINIMAP2, "-a", "--eqx", "--secondary=no", "-Y", "-t", "8",
            "-k", "11", "-w", "4", "-A", "2", "-B", "4", "-O", "4,24", "-E", "2,1",
            "-s", "60", "-m", "40", "-z", "600,200",
            str(ref_fa), str(qry_fa),
        ],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="ascii", errors="ignore",
    )
    if proc.stdout is None:
        raise RuntimeError("minimap2 stdout unavailable")
    try:
        for line in proc.stdout:
            if not line or line[0] == "@":
                continue
            cs = line.split("\t", 11)
            if len(cs) < 10:
                continue
            flag = int(cs[1])
            # Strictly primary forward alignment matching exact same orthologue pair
            if flag & (0x4 | 0x10 | 0x100 | 0x800):
                continue
            qname, rname = cs[0], cs[2]
            if qname != rname or rname not in out or cs[9] == "*":
                continue
            if int(cs[4]) < 10:
                continue
            qb = om.encode_ascii_seq(cs[9])
            rpos = int(cs[3]) - 1
            qpos = 0
            dst, cnt, ins_a = out[rname], cov[rname], ins[rname]
            for m_len_s, op in _CIGAR_RE.findall(cs[5]):
                ln = int(m_len_s)
                if op in ("=", "X", "M"):
                    re_end = min(rpos + ln, dst.size)
                    eff = re_end - rpos
                    if eff > 0 and qpos + eff <= qb.size:
                        dst[rpos:re_end] = qb[qpos : qpos + eff]
                        cnt[rpos:re_end] = np.minimum(cnt[rpos:re_end] + 1, 250)
                    rpos += ln
                    qpos += ln
                elif op == "I":
                    # Hidden insertion sitting strictly between rpos-1 and rpos
                    if 0 <= rpos - 1 < dst.size:
                        ins_a[rpos - 1] = True
                    if 0 <= rpos < dst.size:
                        ins_a[rpos] = True
                    qpos += ln
                elif op == "S":
                    qpos += ln
                elif op in ("D", "N"):
                    rpos += ln
    finally:
        proc.stdout.close()
        proc.wait()

    for k in out:
        out[k][cov[k] > 1] = 4
    return out, ins


def _precompute_basis(mask_r: int, freqs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return `(w_base [147], cos_mat [F, 147])` for real part `Re(A_f)` with `±mask_r` masked."""
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w = np.sin(np.pi * u) ** 2
    w[np.abs(offs) <= mask_r] = 0.0
    w = w / float(np.sum(w))
    cos_m = np.cos(2.0 * np.pi * freqs[:, None] * offs[None, :])
    return w, cos_m


def _build_or_load_data() -> dict:
    """Build (or load external cache of) genes, sites, events, sister-window phases & covariates."""
    og.refuse_reserved_path(DATA_CACHE)
    if DATA_CACHE.is_file():
        print(f"[data] loading external cache {DATA_CACHE}...", flush=True)
        import json
        z = np.load(DATA_CACHE, allow_pickle=False)
        return {
            "meta": json.loads(str(z["meta_json"])),
            "site_gene_idx": z["site_gene_idx"],
            "site_branch": z["site_branch"],       # 0 = atha, 1 = alyr
            "site_event": z["site_event"],         # 0 or 1
            "site_tri": z["site_tri"],             # 0=ACG, 1=CCG, 2=GCG, 3=TCG
            "site_is4d": z["site_is4d"],           # bool
            "site_strand_neg": z["site_strand_neg"],
            "gene_is_gbm": z["gene_is_gbm"],       # 0=UM, 1=gbM
            "gene_cov_raw": z["gene_cov_raw"],     # [G, 4]: log10_len, cds_gc3, log1p_fpkm, gene_gc
            "phase_f0_pm5": z["phase_f0_pm5"],     # standardized Re(A) at exact 1/10.3, ±5 bp
            "phase_f0_pm10": z["phase_f0_pm10"],   # standardized Re(A) at exact 1/10.3, ±10 bp
            "phase_grid_pm5": z["phase_grid_pm5"], # [63, N_sites] standardized
        }

    t0 = time.time()
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    print("[data] Parsing canonical single-transcript GFFs & FASTAs (atha, alyr, bole ONLY; NO esal/scer!)...", flush=True)
    sp_paths = {
        "atha": (B_DIR / "atha.genomic.fna.gz", B_DIR / "atha.genomic.gff.gz"),
        "alyr": (B_DIR / "alyr.genomic.fna.gz", B_DIR / "alyr.genomic.gff.gz"),
        "bole": (B_DIR / "bole.genomic.fna.gz", B_DIR / "bole.genomic.gff.gz"),
    }
    genes_by_sp: dict[str, dict] = {}
    ranks_by_sp: dict[str, dict[str, int]] = {}
    gc3_by_sp: dict[str, dict[str, float]] = {}
    cds_fa: dict[str, Path] = {}
    refs_raw: dict[str, dict[str, str]] = {}

    for sp, (fa_p, gff_p) in sp_paths.items():
        og.refuse_reserved_path(fa_p)
        og.refuse_reserved_path(gff_p)
        gs, rk = _parse_gff_canonical_tx(gff_p)
        genes_by_sp[sp] = gs
        ranks_by_sp[sp] = rk
        refs_raw[sp] = S0._load_fasta_gz(fa_p)
        fa_out = TMP_DIR / f"{sp}_canon_cds.fa"
        gc3_by_sp[sp] = _write_canonical_cds_and_gc3(gs, refs_raw[sp], fa_out)
        cds_fa[sp] = fa_out
        print(f"  {sp}: {len(gc3_by_sp[sp]):,} canonical single-transcript coding genes", flush=True)

    # Load full genes (with exon spans matching Pass 30) strictly for methylation cache if missing
    full_genes_by_sp = {}
    if not METH_CACHE.is_file():
        for sp, (_, gff_p) in sp_paths.items():
            full_genes_by_sp[sp] = S0._parse_gff_genes_with_exons(gff_p)
    meth = _load_or_build_meth_cache(full_genes_by_sp, refs_raw)
    del full_genes_by_sp

    # Orthologues (Plan §4.1: strict 1:1 syntenic atha<->alyr AND strict 1:1 syntenic atha<->bole; NO esal!)
    print("[data] Running PAF-only bidirectional RBH (atha<->alyr, atha<->bole strict 1:1 + synteny)...", flush=True)
    meta_r = {sp: {g: {"chrom": genes_by_sp[sp][g]["chrom"], "gene_rank": ranks_by_sp[sp][g]} for g in gc3_by_sp[sp]} for sp in ("atha", "alyr", "bole")}
    a2al = P2._run_minimap2_paf(cds_fa["alyr"], cds_fa["atha"])
    al2a = P2._run_minimap2_paf(cds_fa["atha"], cds_fa["alyr"])
    rbh_al = P2._rbh_1to1(a2al, al2a)
    syn_al = P2._filter_syntenic_pairs(rbh_al, meta_r["atha"], meta_r["alyr"], max_gene_gap=8)

    a2bo = P2._run_minimap2_paf(cds_fa["bole"], cds_fa["atha"])
    bo2a = P2._run_minimap2_paf(cds_fa["atha"], cds_fa["bole"])
    _, strict_1to1_bo = P2._rbh_wgt_up_to_3(bo2a, a2bo, max_copies=3)
    syn_bo = P2._filter_syntenic_pairs(strict_1to1_bo, meta_r["atha"], meta_r["bole"], max_gene_gap=12)

    ortho_plan = sorted(syn_al & syn_bo)
    ca, cl, cb = meth["atha"][0], meth["alyr"][0], meth["bole"][0]
    anc_genes: list[tuple[str, str]] = []  # (atha_gid, 'gbM' or 'UM')
    anc_cnt = Counter()
    for ag in ortho_plan:
        la = ca.get(ag, "missing")
        ll = cl.get(rbh_al[ag], "missing")
        lb = cb.get(strict_1to1_bo[ag], "missing")
        if la == "gbM" and ll == "gbM" and lb == "gbM":
            anc_genes.append((ag, "gbM"))
            anc_cnt["gbM"] += 1
        elif la == "UM" and ll == "UM" and lb == "UM":
            anc_genes.append((ag, "UM"))
            anc_cnt["UM"] += 1
        else:
            anc_cnt["uncertain"] += 1
    print(f"  Plan §4.1 strict 1:1+syn orthologues={len(ortho_plan):,} -> anc_gbM={anc_cnt['gbM']:,}, anc_UM={anc_cnt['UM']:,}, unc={anc_cnt['uncertain']:,}", flush=True)

    # Steer 116 FPKM fix: look up by locus ID (gene-AT1G01010 -> AT1G01010), fail if < 99% coverage!
    fpkm_p = G_DIR / "GSM1942134_A_thaliana_Col_0_fpkm_rep1.tsv.gz"
    og.refuse_reserved_path(fpkm_p)
    fpkm_map = P2._load_fpkm_map(fpkm_p, key_col=0)
    n_anc = len(anc_genes)
    kept_genes: list[tuple[str, str, float, float, float, float]] = []
    n_fpkm_found = 0
    n_fpkm_miss = 0
    for ag, ac in anc_genes:
        loc_id = ag.replace("gene-", "")
        if loc_id not in fpkm_map or not math.isfinite(fpkm_map[loc_id]):
            n_fpkm_miss += 1
            continue
        n_fpkm_found += 1
        gc3_v = gc3_by_sp["atha"].get(ag, float("nan"))
        if not math.isfinite(gc3_v):
            continue
        ga = genes_by_sp["atha"][ag]
        seq_g = refs_raw["atha"][ga["chrom"]][ga["start"] : ga["end"]]
        enc_g = om.encode_ascii_seq(seq_g)
        ok_g = enc_g < 4
        if int(np.sum(ok_g)) < 100:
            continue
        gene_gc = float(np.sum((enc_g == 1) | (enc_g == 2))) / float(np.sum(ok_g))
        kept_genes.append((
            ag, ac,
            math.log10(max(ga["len"], 1)),
            gc3_v,
            math.log1p(max(fpkm_map[loc_id], 0.0)),
            gene_gc,
        ))
    fpkm_cov = n_fpkm_found / float(max(n_anc, 1))
    print(f"  Steer 116 FPKM locus-ID coverage: {n_fpkm_found:,}/{n_anc:,} = {100.0*fpkm_cov:.3f}% (missing={n_fpkm_miss})", flush=True)
    if fpkm_cov < 0.99:
        raise RuntimeError(f"REFUSED (Steer 116): atha FPKM locus-ID coverage {fpkm_cov:.4f} < 0.99!")

    # Write per-orthologue genomic locus FASTAs (150 bp flank on atha; 300 bp flank on alyr/bole; strand-matched!)
    print(f"[data] Extracting & aligning gap-free 147 bp genomic loci for {len(kept_genes):,} genes...", flush=True)
    a_loc_fa = TMP_DIR / "loci_atha.fa"
    al_loc_fa = TMP_DIR / "loci_alyr.fa"
    bo_loc_fa = TMP_DIR / "loci_bole.fa"
    lut_ch = np.array(list("ACGTN"), dtype="U1")
    atha_loc_enc: dict[str, np.ndarray] = {}
    atha_loc_meta: dict[str, tuple[int, int, str, dict]] = {}  # r_start, r_end, strand, g

    def _slice_rc(seq_c: str, st: int, en: int, flip: bool) -> str:
        s = seq_c[max(0, st) : min(len(seq_c), en)]
        if flip:
            enc = om.RC_BASE[om.encode_ascii_seq(s)[::-1]]
            s = "".join(lut_ch[enc].tolist())
        return s

    with a_loc_fa.open("wt") as f_a, al_loc_fa.open("wt") as f_al, bo_loc_fa.open("wt") as f_bo:
        for ag, ac, *_ in kept_genes:
            ga = genes_by_sp["atha"][ag]
            gal = genes_by_sp["alyr"][rbh_al[ag]]
            gbo = genes_by_sp["bole"][strict_1to1_bo[ag]]
            rs = max(0, ga["start"] - 150)
            re_ = min(len(refs_raw["atha"][ga["chrom"]]), ga["end"] + 150)
            sa = refs_raw["atha"][ga["chrom"]][rs:re_]
            sal = _slice_rc(refs_raw["alyr"][gal["chrom"]], gal["start"] - 300, gal["end"] + 300, gal["strand"] != ga["strand"])
            sbo = _slice_rc(refs_raw["bole"][gbo["chrom"]], gbo["start"] - 300, gbo["end"] + 300, gbo["strand"] != ga["strand"])
            f_a.write(f">{ag}\n{sa}\n")
            f_al.write(f">{ag}\n{sal}\n")
            f_bo.write(f">{ag}\n{sbo}\n")
            atha_loc_enc[ag] = om.encode_ascii_seq(sa)
            atha_loc_meta[ag] = (rs, re_, ga["strand"], ga)

    # Free huge raw FASTAs before minimap2
    del refs_raw
    al_aln, al_ins = _align_loci_gap_tracked(a_loc_fa, al_loc_fa, atha_loc_enc)
    bo_aln, bo_ins = _align_loci_gap_tracked(a_loc_fa, bo_loc_fa, atha_loc_enc)

    # Precompute phase bases
    w5, cos_f0_5 = _precompute_basis(5, np.array([om.ORIGIN_F0_INV_BP]))
    _, cos_grid_5 = _precompute_basis(5, GRID_FREQS)
    w10, cos_f0_10 = _precompute_basis(10, np.array([om.ORIGIN_F0_INV_BP]))

    # Runtime self-check: strand-reversed Re(A) identity on a random window (zero assert!)
    _rng_chk = np.random.default_rng(7)
    _tw = _rng_chk.integers(0, 4, size=147, dtype=np.uint8)
    _tw_rc = om.RC_BASE[_tw[::-1]]
    _x_f = om.BASE_X_GC[_tw]
    _x_r = om.BASE_X_GC[_tw_rc]
    _re_f = float(np.dot(w5 * (_x_f - float(np.dot(w5, _x_f))), cos_f0_5[0]))
    _re_r = float(np.dot(w5 * (_x_r - float(np.dot(w5, _x_r))), cos_f0_5[0]))
    if abs(_re_f - _re_r) >= 1e-12:
        raise RuntimeError(f"Strand-symmetry self-check FAILED: {_re_f} vs {_re_r}")

    # Extract per-mutable-C ancestral CDS CpG rows for `atha` (0) and `alyr` (1) branches
    # NEVER count/tabulate/model `bole` changes!
    state_counts = {
        f"{cls}_{br}": Counter()
        for cls in ("gbM", "UM")
        for br in ("atha", "alyr")
    }
    site_gene_idx: list[int] = []
    site_branch: list[int] = []
    site_event: list[int] = []
    site_tri: list[int] = []
    site_is4d: list[bool] = []
    site_neg: list[bool] = []
    raw_f0_5: list[float] = []
    raw_f0_10: list[float] = []
    raw_grid_5: list[np.ndarray] = []

    def _dinu_str(arr: np.ndarray, p: int) -> str:
        return BASE_STR[int(arr[p])] + BASE_STR[int(arr[p + 1])]

    def _sister_tri_idx(sis: np.ndarray, c_pos: int, neg_strand: bool) -> int | None:
        # On + strand: upstream base is c_pos-1 (base must be A=0,C=1,G=2,T=3)
        # On - strand: mutable C is at c_pos (G on + strand); upstream on - strand is RC(sis[c_pos+1])
        nb = int(om.RC_BASE[sis[c_pos + 1]]) if neg_strand else int(sis[c_pos - 1])
        if nb >= 4:
            return None
        return nb  # 0=ACG, 1=CCG, 2=GCG, 3=TCG

    n_genes_with_sites = 0
    for g_idx, (ag, ac, l_len, gc3_v, l_fpkm, g_gc) in enumerate(kept_genes):
        rs, re_, g_strd, ga = atha_loc_meta[ag]
        a_s = atha_loc_enc[ag]
        al_s = al_aln[ag]
        bo_s = bo_aln[ag]
        L = a_s.size
        any_ins = al_ins[ag] | bo_ins[ag]
        ok3 = (a_s < 4) & (al_s < 4) & (bo_s < 4) & (~any_ins)
        cs_ok = np.concatenate([[0], np.cumsum(ok3, dtype=np.int64)])

        # Build canonical CDS mask and genomic codon map (p0, p1, p2) -> strand
        cds_m = np.zeros(L, dtype=bool)
        coords: list[int] = []
        for idx_s, (st, en, ph) in enumerate(ga["cds_segs"]):
            seg_c = list(range(st, en)) if g_strd == "+" else list(range(en - 1, st - 1, -1))
            if idx_s == 0 and ph in (1, 2):
                seg_c = seg_c[ph:]
            for gp in seg_c:
                rp = gp - rs
                if 0 <= rp < L:
                    cds_m[rp] = True
            coords.extend(seg_c)
        # Map genomic position p2 -> (rp0, rp1) for 4D check using sister+bole ancestral bases ONLY
        p2_to_prefix: dict[int, tuple[int, int]] = {}
        for k in range(0, len(coords) - 2, 3):
            rp0, rp1, rp2 = coords[k] - rs, coords[k + 1] - rs, coords[k + 2] - rs
            if 0 <= rp0 < L and 0 <= rp1 < L and 0 <= rp2 < L:
                p2_to_prefix[rp2] = (rp0, rp1)

        def _is_4d_from_anc(pos_mut: int, sis_arr: np.ndarray, neg_c: bool) -> bool:
            # A C->T at pos_mut is 4D synonymous iff pos_mut is codon pos 3 on the coding strand
            # and sister+bole agree on a 4-fold codon prefix!
            if (g_strd == "+" and neg_c) or (g_strd == "-" and not neg_c):
                return False
            pref = p2_to_prefix.get(pos_mut)
            if pref is None:
                return False
            r0, r1 = pref
            b0s, b1s = int(sis_arr[r0]), int(sis_arr[r1])
            b0o, b1o = int(bo_s[r0]), int(bo_s[r1])
            if b0s >= 4 or b1s >= 4 or b0s != b0o or b1s != b1o:
                return False
            if g_strd == "-":
                b0s, b1s = int(om.RC_BASE[b0s]), int(om.RC_BASE[b1s])
            return (BASE_STR[b0s] + BASE_STR[b1s]) in FOUR_FOLD_PREFIXES

        had_site = False
        # Scan CpG positions on either alyr==bole==CG (atha branch) or atha==bole==CG (alyr branch)
        cand_p = np.nonzero((bo_s[:-1] == 1) & (bo_s[1:] == 2) & (cds_m[:-1] | cds_m[1:]))[0]
        for p_i in cand_p.tolist():
            if p_i < HW or p_i + 1 + HW >= L:
                continue
            for br_id, br_name, tst, sis in ((0, "atha", a_s, al_s), (1, "alyr", al_s, a_s)):
                if int(sis[p_i]) != 1 or int(sis[p_i + 1]) != 2:
                    continue
                d_tst = _dinu_str(tst, p_i)
                sc_key = f"{ac}_{br_name}"
                # Check gap-free window availability for +C (p_i) and -C (p_i+1)
                w_ok_p = (cs_ok[p_i + HW + 1] - cs_ok[p_i - HW]) == (2 * HW + 1)
                w_ok_m = (cs_ok[p_i + 1 + HW + 1] - cs_ok[p_i + 1 - HW]) == (2 * HW + 1)
                if not (w_ok_p and w_ok_m):
                    state_counts[sc_key]["excluded_gap_or_ins"] += 1
                    continue
                if d_tst == "CG":
                    state_counts[sc_key]["CG_conserved"] += 1
                elif d_tst == "TG":
                    state_counts[sc_key]["TG_event"] += 1
                elif d_tst == "CA":
                    state_counts[sc_key]["CA_event"] += 1
                else:
                    state_counts[sc_key][f"excluded_other_{d_tst}"] += 1
                    continue

                # Emit eligible mutable-C rows (+C if CG/TG; -C if CG/CA)
                emit = []
                if d_tst in ("CG", "TG"):
                    emit.append((p_i, False, 1 if d_tst == "TG" else 0))
                if d_tst in ("CG", "CA"):
                    emit.append((p_i + 1, True, 1 if d_tst == "CA" else 0))
                for c_pos, is_neg, ev in emit:
                    tri = _sister_tri_idx(sis, c_pos, is_neg)
                    if tri is None:
                        continue
                    win = sis[c_pos - HW : c_pos + HW + 1]
                    if is_neg:
                        win = om.RC_BASE[win[::-1]]
                    x = om.BASE_X_GC[win]
                    xc5 = x - float(np.dot(w5, x))
                    xc10 = x - float(np.dot(w10, x))
                    raw_f0_5.append(float(np.dot(w5 * xc5, cos_f0_5[0])))
                    raw_f0_10.append(float(np.dot(w10 * xc10, cos_f0_10[0])))
                    raw_grid_5.append((cos_grid_5 @ (w5 * xc5)).astype(np.float32))
                    site_gene_idx.append(g_idx)
                    site_branch.append(br_id)
                    site_event.append(ev)
                    site_tri.append(tri)
                    site_is4d.append(_is_4d_from_anc(c_pos, sis, is_neg))
                    site_neg.append(is_neg)
                    had_site = True
        if had_site:
            n_genes_with_sites += 1

    # Standardize Re(A) at each frequency by ONE pooled SD across all included (atha + alyr) sites
    rf5 = np.asarray(raw_f0_5, dtype=np.float64)
    rf10 = np.asarray(raw_f0_10, dtype=np.float64)
    rg5 = np.vstack(raw_grid_5).T.astype(np.float64)  # [63, N]
    sd5 = float(np.std(rf5))
    sd10 = float(np.std(rf10))
    sd_g = np.maximum(np.std(rg5, axis=1, keepdims=True), 1e-12)
    z5 = rf5 / max(sd5, 1e-12)
    z10 = rf10 / max(sd10, 1e-12)
    zg5 = (rg5 / sd_g).astype(np.float32)

    g_is_gbm = np.array([1 if g[1] == "gbM" else 0 for g in kept_genes], dtype=np.int8)
    g_cov_raw = np.array([[g[2], g[3], g[4], g[5]] for g in kept_genes], dtype=np.float64)
    meta = {
        "n_anc_plan_4p1": n_anc,
        "n_fpkm_found": n_fpkm_found,
        "n_fpkm_missing": n_fpkm_miss,
        "fpkm_coverage": round(fpkm_cov, 6),
        "n_genes_complete": len(kept_genes),
        "n_genes_with_sites": n_genes_with_sites,
        "p_nc_used": {sp: round(meth[sp][1], 6) for sp in ("atha", "alyr", "bole")},
        "meth_class_counts": {sp: dict(Counter(meth[sp][0].values())) for sp in ("atha", "alyr", "bole")},
        "pooled_sd_ReA_f0_pm5": round(sd5, 6),
        "pooled_sd_ReA_f0_pm10": round(sd10, 6),
        "state_counts_phase_blind": {k: dict(v) for k, v in sorted(state_counts.items())},
        "build_elapsed_sec": round(time.time() - t0, 2),
    }
    import json
    np.savez_compressed(
        DATA_CACHE,
        meta_json=np.array(json.dumps(meta)),
        site_gene_idx=np.asarray(site_gene_idx, dtype=np.int32),
        site_branch=np.asarray(site_branch, dtype=np.int8),
        site_event=np.asarray(site_event, dtype=np.int8),
        site_tri=np.asarray(site_tri, dtype=np.int8),
        site_is4d=np.asarray(site_is4d, dtype=bool),
        site_strand_neg=np.asarray(site_neg, dtype=bool),
        gene_is_gbm=g_is_gbm,
        gene_cov_raw=g_cov_raw,
        phase_f0_pm5=z5,
        phase_f0_pm10=z10,
        phase_grid_pm5=zg5,
    )
    print(f"[data] Cached {z5.size:,} mutable-C rows across {n_genes_with_sites:,} genes in {meta['build_elapsed_sec']}s -> {DATA_CACHE}", flush=True)
    return {
        "meta": meta,
        "site_gene_idx": np.asarray(site_gene_idx, dtype=np.int32),
        "site_branch": np.asarray(site_branch, dtype=np.int8),
        "site_event": np.asarray(site_event, dtype=np.int8),
        "site_tri": np.asarray(site_tri, dtype=np.int8),
        "site_is4d": np.asarray(site_is4d, dtype=bool),
        "site_strand_neg": np.asarray(site_neg, dtype=bool),
        "gene_is_gbm": g_is_gbm,
        "gene_cov_raw": g_cov_raw,
        "phase_f0_pm5": z5,
        "phase_f0_pm10": z10,
        "phase_grid_pm5": zg5,
    }


def _fit_overlap_weights(cov_raw: np.ndarray, is_gbm: np.ndarray) -> tuple[np.ndarray, dict]:
    """Compute overlap weights from standardized `[1, Z, Z^2]` logistic propensity on unique genes."""
    mu = cov_raw.mean(axis=0)
    sd = np.maximum(cov_raw.std(axis=0), 1e-9)
    Z = (cov_raw - mu) / sd
    X = np.column_stack([np.ones(Z.shape[0]), Z, Z ** 2])
    y = is_gbm.astype(np.float64)
    b = np.zeros(X.shape[1], dtype=np.float64)
    for _ in range(50):
        eta = np.clip(X @ b, -30.0, 30.0)
        e = 1.0 / (1.0 + np.exp(-eta))
        H = X.T @ (X * (e * (1.0 - e))[:, None]) + 1e-6 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (y - e))
        b += step
        if float(np.linalg.norm(step)) < 1e-9:
            break
    e = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -30.0, 30.0)))
    w = np.where(y == 1.0, 1.0 - e, e)
    # Exact AUC via rank sum
    n1 = int(np.sum(y == 1.0))
    n0 = int(np.sum(y == 0.0))
    ranks = stats.rankdata(e)
    auc = (float(np.sum(ranks[y == 1.0])) - n1 * (n1 + 1) / 2.0) / float(max(n1 * n0, 1))
    ess_g = float(np.sum(w[y == 1.0]) ** 2 / max(np.sum(w[y == 1.0] ** 2), 1e-12))
    ess_u = float(np.sum(w[y == 0.0]) ** 2 / max(np.sum(w[y == 0.0] ** 2), 1e-12))
    # Pre/post weighted |SMD|
    pre_smd, post_smd = {}, {}
    names = ("log10_len", "cds_gc3", "log1p_fpkm", "gene_gc")
    for j, nm in enumerate(names):
        xj = cov_raw[:, j]
        pool_sd = math.sqrt(max(0.5 * (float(np.var(xj[y == 1.0])) + float(np.var(xj[y == 0.0]))), 1e-12))
        pre_smd[nm] = round((float(np.mean(xj[y == 1.0])) - float(np.mean(xj[y == 0.0]))) / pool_sd, 4)
        mu_g = float(np.average(xj[y == 1.0], weights=w[y == 1.0]))
        mu_u = float(np.average(xj[y == 0.0], weights=w[y == 0.0]))
        post_smd[nm] = round((mu_g - mu_u) / pool_sd, 4)
    return w, {
        "n_genes_gbm": n1,
        "n_genes_um": n0,
        "propensity_auc": round(auc, 4),
        "ess_gbm": round(ess_g, 1),
        "ess_um": round(ess_u, 1),
        "pre_smd": pre_smd,
        "post_weighted_smd": post_smd,
        "max_post_abs_smd": round(max(abs(v) for v in post_smd.values()), 4),
    }


def _clogit_dp_stratum_loglik_and_grad(
    eta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    k: int,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact overflow-safe conditional logistic DP for one stratum with `k` events.

    Returns `(logL_s, score_s [p], pi_s [n])`.
    """
    n = eta.size
    if k <= 0 or k >= n:
        return 0.0, np.zeros(X.shape[1], dtype=np.float64), y.astype(np.float64)
    # Exact saddlepoint tilt solving sum(sigmoid(eta + theta)) = k (leaves clogit strictly invariant
    # while aligning forward/backward DP modes on the diagonal j/k ~= i/n so no mass is lost!).
    theta = math.log(k / float(n - k)) - float(np.mean(eta))
    for _ in range(12):
        e = 1.0 / (1.0 + np.exp(-np.clip(eta + theta, -40.0, 40.0)))
        diff = float(np.sum(e)) - float(k)
        if abs(diff) < 1e-10:
            break
        d_sum = float(np.sum(e * (1.0 - e)))
        if d_sum <= 1e-15:
            break
        theta -= diff / d_sum
    eta_t = eta + theta
    u = np.exp(np.clip(eta_t, -40.0, 40.0))
    # Forward DP with step-wise max scaling so F never overflows/underflows even at n=2000, k=400!
    F = np.zeros((n + 1, k + 1), dtype=np.float64)
    log_sf = np.zeros(n + 1, dtype=np.float64)
    F[0, 0] = 1.0
    for i in range(n):
        row = F[i].copy()
        row[1:] += u[i] * F[i, :-1]
        m = float(np.max(row))
        if m > 0.0:
            F[i + 1] = row / m
            log_sf[i + 1] = log_sf[i] + math.log(m)
        else:
            F[i + 1] = row
            log_sf[i + 1] = log_sf[i]

    # Backward DP with step-wise max scaling
    B = np.zeros((n + 1, k + 1), dtype=np.float64)
    log_sb = np.zeros(n + 1, dtype=np.float64)
    B[n, 0] = 1.0
    for i in range(n - 1, -1, -1):
        row = B[i + 1].copy()
        row[1:] += u[i] * B[i + 1, :-1]
        m = float(np.max(row))
        if m > 0.0:
            B[i] = row / m
            log_sb[i] = log_sb[i + 1] + math.log(m)
        else:
            B[i] = row
            log_sb[i] = log_sb[i + 1]

    log_Z = log_sf[n] + math.log(max(F[n, k], 1e-300))
    # Exact inclusion probability pi_i = u_i * sum_{j=0}^{k-1} F[i, j]*B[i+1, k-1-j] * exp(log_sf[i]+log_sb[i+1]-log_Z)
    j_rev = np.arange(k - 1, -1, -1)
    # Vectorized over all i=0..n-1:
    inner = np.sum(F[:n, :k] * B[1 : n + 1, j_rev], axis=1)
    log_fac = log_sf[:n] + log_sb[1 : n + 1] - log_Z
    pi = u * inner * np.exp(np.clip(log_fac, -700.0, 700.0))
    ll = float(np.dot(y, eta_t)) - log_Z
    grad = X.T @ (y - pi)
    return ll, grad, pi


def _build_strata_list(
    gene_idx: np.ndarray,
    branch: np.ndarray,
    event: np.ndarray,
    tri: np.ndarray,
    z_phase: np.ndarray,
    gene_is_gbm: np.ndarray,
    gene_cov_std: np.ndarray,
    gene_weights: np.ndarray,
    include_diff: bool = True,
    include_cov_x_phase: bool = True,
) -> list[dict]:
    """Pack informative `(gene, branch)` strata (`0 < k < n` and `w_g > 0`)."""
    # Order sites by stratum key = 2*gene_idx + branch
    skey = 2 * gene_idx.astype(np.int64) + branch.astype(np.int64)
    order = np.argsort(skey, kind="mergesort")
    sk_s = skey[order]
    gi_s = gene_idx[order]
    ev_s = event[order].astype(np.float64)
    tr_s = tri[order]
    zp_s = z_phase[order].astype(np.float64)
    # Build full design matrix X once
    cols = [zp_s]
    if include_diff:
        cols.append(zp_s * gene_is_gbm[gi_s].astype(np.float64))
    for t_val in (1, 2, 3):  # CCG, GCG, TCG (ref ACG)
        cols.append((tr_s == t_val).astype(np.float64))
    if include_cov_x_phase:
        for c in range(gene_cov_std.shape[1]):
            cols.append(zp_s * gene_cov_std[gi_s, c])
    X_all = np.column_stack(cols)

    # Split at stratum boundaries
    cuts = np.flatnonzero(np.diff(sk_s)) + 1
    starts = np.concatenate([[0], cuts])
    ends = np.concatenate([cuts, [sk_s.size]])
    strata = []
    for s0, s1 in zip(starts.tolist(), ends.tolist()):
        y_s = ev_s[s0:s1]
        k = int(np.sum(y_s))
        n = s1 - s0
        if k <= 0 or k >= n:
            continue
        g_id = int(gi_s[s0])
        w = float(gene_weights[g_id])
        if w <= 0.0:
            continue
        strata.append({
            "g": g_id,
            "w": w,
            "k": k,
            "y": y_s,
            "X": X_all[s0:s1],
        })
    return strata


def _pack_buckets(strata: list[dict]) -> list[dict]:
    """Pack strata into width-matched NumPy buckets for exact vectorized DP (bit-for-bit identical!)."""
    by_n = sorted(strata, key=lambda s: s["y"].size)
    buckets: list[dict] = []
    caps = [16, 32, 64, 128, 256, 512, 1024, 4096]
    idx = 0
    while idx < len(by_n):
        cur_n = by_n[idx]["y"].size
        cap = next((c for c in caps if cur_n <= c), cur_n)
        grp = []
        while idx < len(by_n) and by_n[idx]["y"].size <= cap:
            grp.append(by_n[idx])
            idx += 1
        S = len(grp)
        N = max(s["y"].size for s in grp)
        K = max(s["k"] for s in grp)
        P = grp[0]["X"].shape[1]
        X = np.zeros((S, N, P), dtype=np.float64)
        y = np.zeros((S, N), dtype=np.float64)
        m = np.zeros((S, N), dtype=np.float64)
        w = np.array([s["w"] for s in grp], dtype=np.float64)
        k = np.array([s["k"] for s in grp], dtype=np.int64)
        g = np.array([s["g"] for s in grp], dtype=np.int64)
        for si, s in enumerate(grp):
            ni = s["y"].size
            X[si, :ni] = s["X"]
            y[si, :ni] = s["y"]
            m[si, :ni] = 1.0
        j_mask = (np.arange(K)[None, :] < k[:, None]).astype(np.float64)
        j_idx = np.clip(k[:, None] - 1 - np.arange(K)[None, :], 0, K)
        buckets.append({
            "S": S, "N": N, "K": K, "P": P,
            "X": X, "y": y, "m": m, "w": w, "k": k, "g": g,
            "j_mask": j_mask, "j_idx": j_idx,
        })
    return buckets


def _eval_buckets(
    buckets: list[dict],
    b: np.ndarray,
    return_per_stratum: bool = False,
) -> tuple[float, np.ndarray, list[np.ndarray] | None, list[np.ndarray] | None]:
    """Exact saddlepoint-tilted conditional logistic DP vectorized across all strata in each bucket."""
    ll = 0.0
    P = buckets[0]["P"]
    grad = np.zeros(P, dtype=np.float64)
    g_scores: list[np.ndarray] | None = [] if return_per_stratum else None
    g_ids: list[np.ndarray] | None = [] if return_per_stratum else None
    for bk in buckets:
        S, N, K = bk["S"], bk["N"], bk["K"]
        X, y, m, w, k = bk["X"], bk["y"], bk["m"], bk["w"], bk["k"]
        eta = X @ b
        n_s = m.sum(axis=1)
        mean_e = (eta * m).sum(axis=1) / n_s
        theta = np.log(k / (n_s - k)) - mean_e
        for _ in range(12):
            et = np.clip(eta + theta[:, None], -40.0, 40.0)
            e = m / (1.0 + np.exp(-et))
            diff = e.sum(axis=1) - k
            if np.max(np.abs(diff)) < 1e-10:
                break
            ds = np.maximum((e * (1.0 - e)).sum(axis=1), 1e-15)
            theta -= diff / ds
        eta_t = eta + theta[:, None]
        u = m * np.exp(np.clip(eta_t, -40.0, 40.0))

        F = np.zeros((S, N + 1, K + 1), dtype=np.float64)
        log_sf = np.zeros((S, N + 1), dtype=np.float64)
        F[:, 0, 0] = 1.0
        for i in range(N):
            row = F[:, i].copy()
            row[:, 1:] += u[:, i : i + 1] * F[:, i, :-1]
            mx = np.maximum(row.max(axis=1), 1e-300)
            F[:, i + 1] = row / mx[:, None]
            log_sf[:, i + 1] = log_sf[:, i] + np.log(mx)

        B = np.zeros((S, N + 1, K + 1), dtype=np.float64)
        log_sb = np.zeros((S, N + 1), dtype=np.float64)
        B[:, N, 0] = 1.0
        for i in range(N - 1, -1, -1):
            row = B[:, i + 1].copy()
            row[:, 1:] += u[:, i : i + 1] * B[:, i + 1, :-1]
            mx = np.maximum(row.max(axis=1), 1e-300)
            B[:, i] = row / mx[:, None]
            log_sb[:, i] = log_sb[:, i + 1] + np.log(mx)

        s_idx = np.arange(S)
        log_Z = log_sf[:, N] + np.log(np.maximum(F[s_idx, N, k], 1e-300))
        B_rev = B[s_idx[:, None, None], np.arange(1, N + 1)[None, :, None], bk["j_idx"][:, None, :]]
        inner = (F[:, :N, :K] * B_rev * bk["j_mask"][:, None, :]).sum(axis=2)
        log_fac = log_sf[:, :N] + log_sb[:, 1 : N + 1] - log_Z[:, None]
        pi = u * inner * np.exp(np.clip(log_fac, -700.0, 700.0))

        ll_s = (y * eta_t).sum(axis=1) - log_Z
        ll += float(np.dot(w, ll_s))
        gs = np.einsum("snp,sn->sp", X, y - pi)
        wgs = w[:, None] * gs
        grad += wgs.sum(axis=0)
        if g_scores is not None and g_ids is not None:
            g_scores.append(wgs)
            g_ids.append(bk["g"])
    return ll, grad, g_scores, g_ids


def _fit_weighted_clogit(
    strata: list[dict],
    beta_init: np.ndarray | None = None,
    need_sandwich: bool = True,
    l2_reg: float = 1e-8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, bool]:
    """Fit exact weighted conditional logistic regression with gene-clustered sandwich SE."""
    if not strata:
        raise RuntimeError("Empty informative strata list!")
    p = strata[0]["X"].shape[1]
    b0 = np.zeros(p, dtype=np.float64) if beta_init is None else beta_init.copy()
    buckets = _pack_buckets(strata)

    def _obj_grad(b: np.ndarray) -> tuple[float, np.ndarray]:
        ll, g, _, _ = _eval_buckets(buckets, b, return_per_stratum=False)
        ll -= 0.5 * l2_reg * float(np.dot(b, b))
        g -= l2_reg * b
        return -ll, -g

    res = optimize.minimize(_obj_grad, b0, jac=True, method="L-BFGS-B", options={"gtol": 1e-7, "ftol": 1e-12, "maxiter": 200})
    b_hat = res.x
    if not need_sandwich:
        return b_hat, np.zeros(p), np.zeros((p, p)), bool(res.success)

    # Exact numerical Hessian of negative log-likelihood via central differences of exact score
    eps = 1e-5
    H = np.zeros((p, p), dtype=np.float64)
    for j in range(p):
        ej = np.zeros(p, dtype=np.float64)
        ej[j] = eps
        _, gp = _obj_grad(b_hat + ej)
        _, gm = _obj_grad(b_hat - ej)
        H[:, j] = (gp - gm) / (2.0 * eps)
    H = 0.5 * (H + H.T) + 1e-6 * np.eye(p)
    bread = np.linalg.inv(H)

    # Gene-clustered meat: sum weighted score vectors across BOTH branches of each gene!
    _, _, g_scores, g_ids = _eval_buckets(buckets, b_hat, return_per_stratum=True)
    gene_scores: dict[int, np.ndarray] = defaultdict(lambda: np.zeros(p, dtype=np.float64))
    if g_scores is not None and g_ids is not None:
        for wgs, gids in zip(g_scores, g_ids):
            for row, g_id in zip(wgs, gids.tolist()):
                gene_scores[g_id] += row
    G = len(gene_scores)
    meat = np.zeros((p, p), dtype=np.float64)
    for ug in gene_scores.values():
        meat += np.outer(ug, ug)
    adj = (G / float(max(G - 1, 1))) if G > 1 else 1.0
    cov = adj * (bread @ meat @ bread)
    se_cl = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    return b_hat, se_cl, cov, bool(res.success)


# Global worker state for fast multiprocessing sims
_W_STATE: dict = {}


def _init_sim_worker(state: dict) -> None:
    _W_STATE.update(state)


def _sim_one_draw(args: tuple) -> dict:
    seed, beta_um, beta_diff, do_63, z_idx_inj = args
    rng = np.random.default_rng(seed)
    st = _W_STATE
    ev_sim = np.zeros(st["n_sites"], dtype=np.int8)
    # Phase-blind stratum baseline + phase-blind NCG effect + injected beta*z
    eta_base = st["alpha_site"] + st["gamma_site"]
    if z_idx_inj is None:
        z_inj = st["z_f0"]
    else:
        z_inj = st["z_grid"][z_idx_inj].astype(np.float64)
    eta = eta_base + beta_um * z_inj + beta_diff * (st["site_gbm"] * z_inj)
    probs = 1.0 / (1.0 + np.exp(-np.clip(eta, -25.0, 25.0)))
    ev_sim[:] = (rng.random(probs.size) < probs).astype(np.int8)

    strata = _build_strata_list(
        st["gene_idx"], st["branch"], ev_sim, st["tri"], st["z_f0"],
        st["gene_is_gbm"], st["gene_cov_std"], st["gene_weights"],
    )
    b, se, _, ok = _fit_weighted_clogit(strata, beta_init=st["b_warm"], need_sandwich=True)
    out = {
        "beta_um": float(b[0]),
        "se_um": float(se[0]),
        "beta_diff": float(b[1]),
        "se_diff": float(se[1]),
        "ok": ok,
    }
    if do_63:
        z2 = np.zeros(GRID_FREQS.size, dtype=np.float64)
        for fi in range(GRID_FREQS.size):
            st_f = _build_strata_list(
                st["gene_idx"], st["branch"], ev_sim, st["tri"], st["z_grid"][fi].astype(np.float64),
                st["gene_is_gbm"], st["gene_cov_std"], st["gene_weights"],
            )
            bf, sef, _, _ = _fit_weighted_clogit(st_f, beta_init=b, need_sandwich=True)
            z2[fi] = (float(bf[1]) / max(float(sef[1]), 1e-12)) ** 2
        on_m = float(np.max(z2[25:38]))
        sb_m = float(np.max(np.concatenate([z2[:25], z2[38:]])))
        r_nb = on_m / max(sb_m, 1e-12)
        out["r_nb"] = r_nb
        out["pass_rule_b"] = bool((abs(b[1]) / max(se[1], 1e-12) > Z_CRIT) and (r_nb >= 2.0))
    return out


def _estimate_phase_blind_baseline(data: dict, gene_weights: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[float]]:
    """Estimate ONLY phase-blind `(alpha_{g,b}, gamma_NCG)` for null simulations (zero phase read!)."""
    gi = data["site_gene_idx"]
    br = data["site_branch"]
    ev = data["site_event"]
    tr = data["site_tri"]
    # Stratum-wise baseline rate alpha_{g,b} = logit((k + 0.5) / (n + 1))
    skey = 2 * gi.astype(np.int64) + br.astype(np.int64)
    n_s = Counter(skey.tolist())
    k_s: Counter = Counter()
    for sk, y in zip(skey.tolist(), ev.tolist()):
        if y:
            k_s[sk] += 1
    alpha_site = np.array([math.log((k_s[sk] + 0.5) / (n_s[sk] - k_s[sk] + 0.5)) for sk in skey.tolist()], dtype=np.float64)
    # Phase-blind NCG odds ratios relative to ACG (within gene x branch strata? Simple pooled log-odds diff suffices!)
    gam = [0.0, 0.0, 0.0, 0.0]
    r0 = (np.sum(ev[tr == 0]) + 0.5) / (np.sum(tr == 0) - np.sum(ev[tr == 0]) + 0.5)
    for t in (1, 2, 3):
        rt = (np.sum(ev[tr == t]) + 0.5) / (np.sum(tr == t) - np.sum(ev[tr == t]) + 0.5)
        gam[t] = math.log(rt / r0)
    gam_arr = np.asarray(gam, dtype=np.float64)
    gamma_site = gam_arr[tr]
    return alpha_site, gamma_site, [round(x, 4) for x in gam]


def _run_gene_bootstrap_worker(args: tuple) -> tuple[float, float, bool]:
    seed, = args
    rng = np.random.default_rng(seed)
    st = _W_STATE
    g_gbm = st["gbm_gene_ids"]
    g_um = st["um_gene_ids"]
    pick_g = rng.choice(g_gbm, size=g_gbm.size, replace=True)
    pick_u = rng.choice(g_um, size=g_um.size, replace=True)
    picks = np.concatenate([pick_g, pick_u])
    # Refit overlap weights on bootstrap unique-gene sample (preserving multiplicities!)
    cov_b = st["gene_cov_raw"][picks]
    y_b = st["gene_is_gbm"][picks]
    wb, _ = _fit_overlap_weights(cov_b, y_b)
    # Aggregate multiplicity * wb per original gene id (keeps BOTH branches of every resampled gene together!)
    mult_w = np.zeros(st["gene_is_gbm"].size, dtype=np.float64)
    np.add.at(mult_w, picks, wb)
    strata = _build_strata_list(
        st["gene_idx"], st["branch"], st["event"], st["tri"], st["z_f0"],
        st["gene_is_gbm"], st["gene_cov_std"], mult_w,
    )
    b, _, _, ok = _fit_weighted_clogit(strata, beta_init=st["b_warm"], need_sandwich=False)
    return float(b[0]), float(b[1]), ok


def _verify_dp_gradient() -> float:
    max_err = 0.0
    rng = np.random.default_rng(123)
    for n, k, sc in ((18, 5, 0.3), (600, 60, 0.4), (1000, 150, 0.4)):
        X = rng.normal(size=(n, 4))
        b = rng.normal(scale=sc, size=4)
        y = np.zeros(n, dtype=np.float64)
        y[rng.choice(n, size=k, replace=False)] = 1.0
        ll0, g_an, pi0 = _clogit_dp_stratum_loglik_and_grad(X @ b, y, X, k)
        pi_err = abs(float(np.sum(pi0)) - float(k))
        if pi_err > 1e-8:
            raise RuntimeError(f"DP probability-mass check FAILED (n={n}, k={k}): sum_pi={float(np.sum(pi0)):.8f}")
        g_fd = np.zeros(4)
        eps = 1e-6
        for j in range(4):
            e = np.zeros(4)
            e[j] = eps
            lp, _, _ = _clogit_dp_stratum_loglik_and_grad(X @ (b + e), y, X, k)
            lm, _, _ = _clogit_dp_stratum_loglik_and_grad(X @ (b - e), y, X, k)
            g_fd[j] = (lp - lm) / (2.0 * eps)
        err = float(np.max(np.abs(g_an - g_fd)))
        max_err = max(max_err, err)
        if err > 1e-6:
            raise RuntimeError(f"DP gradient check FAILED (n={n}, k={k}): max_err={err:.2e}")
    # Also verify vectorized bucketed DP matches scalar reference exactly
    st_test = []
    for si, (n, k) in enumerate(((12, 3), (29, 7), (70, 11))):
        X_s = rng.normal(size=(n, 4))
        y_s = np.zeros(n, dtype=np.float64)
        y_s[rng.choice(n, size=k, replace=False)] = 1.0
        st_test.append({"g": si, "w": 0.4 + 0.2 * si, "k": k, "y": y_s, "X": X_s})
    bt = rng.normal(scale=0.3, size=4)
    ll_b, g_b, _, _ = _eval_buckets(_pack_buckets(st_test), bt, return_per_stratum=False)
    ll_r = 0.0
    g_r = np.zeros(4)
    for s in st_test:
        ls, gs, _ = _clogit_dp_stratum_loglik_and_grad(s["X"] @ bt, s["y"], s["X"], s["k"])
        ll_r += s["w"] * ls
        g_r += s["w"] * gs
    if abs(ll_b - ll_r) > 1e-10 or float(np.max(np.abs(g_b - g_r))) > 1e-10:
        raise RuntimeError(f"Vectorized bucketed DP parity FAILED: ll_err={abs(ll_b-ll_r):.2e}, g_err={np.max(np.abs(g_b-g_r)):.2e}")
    return max_err


def _run_freeze(data: dict) -> None:
    t0 = time.time()
    grad_err = _verify_dp_gradient()
    print(f"[freeze] DP exact gradient check max_err={grad_err:.2e} (OK)", flush=True)

    g_is_gbm = data["gene_is_gbm"]
    g_cov_raw = data["gene_cov_raw"]
    g_cov_std = (g_cov_raw - g_cov_raw.mean(axis=0)) / np.maximum(g_cov_raw.std(axis=0), 1e-9)
    w_ov, ov_diag = _fit_overlap_weights(g_cov_raw, g_is_gbm)
    print(f"[freeze] Overlap weights: AUC={ov_diag['propensity_auc']}, ESS_gbM={ov_diag['ess_gbm']}, ESS_UM={ov_diag['ess_um']}, max|SMD|={ov_diag['max_post_abs_smd']}", flush=True)

    # STRICT BLINDNESS: phase-blind site/event counts + baseline ONLY (NEVER pass real `event` with `z_phase`!)
    ev_real = data["site_event"]
    gi = data["site_gene_idx"]
    br = data["site_branch"]
    tr = data["site_tri"]
    is4d = data["site_is4d"]
    counts_blind = {}
    for g_val, g_nm in ((1, "gbM"), (0, "UM")):
        for b_val, b_nm in ((0, "atha"), (1, "alyr")):
            m = (g_is_gbm[gi] == g_val) & (br == b_val)
            m4 = m & is4d
            counts_blind[f"{g_nm}_{b_nm}"] = {
                "n_mutable_c_sites": int(np.sum(m)),
                "n_events": int(np.sum(ev_real[m])),
                "event_rate": round(float(np.mean(ev_real[m])), 5) if np.any(m) else 0.0,
                "n_4d_sites": int(np.sum(m4)),
                "n_4d_events": int(np.sum(ev_real[m4])),
                "n_genes_present": int(len(np.unique(gi[m]))),
            }
    alpha_site, gamma_site, gam_vals = _estimate_phase_blind_baseline(data, w_ov)
    print(f"[freeze] Phase-blind NCG log-odds vs ACG: {gam_vals}", flush=True)
    # Remove real events from worker state completely so sims can NEVER see them!
    w_state = {
        "n_sites": ev_real.size,
        "gene_idx": gi,
        "branch": br,
        "tri": tr,
        "z_f0": data["phase_f0_pm5"],
        "z_grid": data["phase_grid_pm5"],
        "gene_is_gbm": g_is_gbm,
        "site_gbm": g_is_gbm[gi].astype(np.float64),
        "gene_cov_std": g_cov_std,
        "gene_cov_raw": g_cov_raw,
        "gene_weights": w_ov,
        "alpha_site": alpha_site,
        "gamma_site": gamma_site,
        "b_warm": np.array([0.0, 0.0, gam_vals[1], gam_vals[2], gam_vals[3], 0.0, 0.0, 0.0, 0.0]),
        "gbm_gene_ids": np.nonzero(g_is_gbm == 1)[0],
        "um_gene_ids": np.nonzero(g_is_gbm == 0)[0],
    }

    z_11p5_idx = int(np.argmin(np.abs(1.0 / GRID_FREQS - 11.5)))
    n_null = 1000
    n_eq = 250
    n_null = 1000
    n_eq = 1000
    n_pow = 250
    n_off = 50

    print(f"[freeze_v2] Running sims on 8 workers with Z_CRIT={Z_CRIT} (null={n_null}, eq_new={n_eq}, inj0.26={n_pow}, off11.5x63={n_off})...", flush=True)
    with ProcessPoolExecutor(max_workers=8, initializer=_init_sim_worker, initargs=(w_state,)) as ex:
        # 1) Original 1,000 no-effect seeds (10000-10999)
        res_null = list(ex.map(_sim_one_draw, [(10000 + i, 0.0, 0.0, False, None) for i in range(n_null)]))
        # 2) 1,000 NEW equal-slope (0.30 in both groups) draws (120000-120999)
        res_eq = list(ex.map(_sim_one_draw, [(120000 + i, 0.30, 0.0, False, None) for i in range(n_eq)]))
        # 3) Earlier 250 injected Beta = +0.26 seeds (30000-30249), rescored with Z_CRIT=2.13
        res_inj = list(ex.map(_sim_one_draw, [(30000 + i, 0.0, MARGIN_A, False, None) for i in range(n_pow)]))
        # 4) Earlier 50 injected off-band 11.5 bp seeds (40000-40049), rescored with Z_CRIT=2.13
        res_off = list(ex.map(_sim_one_draw, [(40000 + i, 0.0, 0.40, True, z_11p5_idx) for i in range(n_off)]))

    def _sum_sim(rs: list[dict], true_diff: float, label: str) -> dict:
        n = len(rs)
        b_d = np.array([r["beta_diff"] for r in rs])
        s_d = np.array([r["se_diff"] for r in rs])
        b_u = np.array([r["beta_um"] for r in rs])
        s_u = np.array([r["se_um"] for r in rs])
        z_d = np.abs(b_d / np.maximum(s_d, 1e-12))
        z_u = np.abs(b_u / np.maximum(s_u, 1e-12))
        k_rej = int(np.sum(z_d >= Z_CRIT))
        k_cov = int(np.sum((b_d - Z_CRIT * s_d <= true_diff) & (true_diff <= b_d + Z_CRIT * s_d)))
        k_um = int(np.sum(z_u >= Z_CRIT))
        hw = Z_CRIT * float(np.median(s_d))
        out = {
            "label": label,
            "z_crit": Z_CRIT,
            "n_draws": n,
            "n_converged": int(sum(r["ok"] for r in rs)),
            "true_beta_diff": true_diff,
            "mean_beta_diff": round(float(np.mean(b_d)), 4),
            "emp_sd_beta_diff": round(float(np.std(b_d, ddof=1)), 4),
            "median_se_cl_gene": round(float(np.median(s_d)), 4),
            "median_95ci_half_width": round(hw, 4),
            "median_95ci_full_width": round(2.0 * hw, 4),
            "rej_rate_5pct": round(k_rej / float(n), 4),
            "rej_rate_cp95": _clopper_pearson(k_rej, n),
            "coverage_95pct": round(k_cov / float(n), 4),
            "coverage_cp95": _clopper_pearson(k_cov, n),
            "um_rej_rate_5pct": round(k_um / float(n), 4),
            "um_rej_rate_cp95": _clopper_pearson(k_um, n),
        }
        return out

    s_null = _sum_sim(res_null, 0.0, "no_phase_effect_seeds_10000_10999")
    s_eq = _sum_sim(res_eq, 0.0, "equal_phase_slopes_0p30_seeds_120000_120999")
    s_inj = _sum_sim(res_inj, MARGIN_A, "injected_beta_0p26_seeds_30000_30249")
    k_b_pass = int(sum(r["pass_rule_b"] for r in res_off))
    s_off = {
        "label": "injected_offband_11p5bp_0p40_seeds_40000_40049",
        "z_crit": Z_CRIT,
        "n_draws": n_off,
        "target_period_bp": round(float(1.0 / GRID_FREQS[z_11p5_idx]), 3),
        "median_R_nb_63": round(float(np.median([r["r_nb"] for r in res_off])), 3),
        "rule_b_false_accept_count": k_b_pass,
        "rule_b_false_accept_rate": round(k_b_pass / float(n_off), 4),
        "rule_b_false_accept_cp95": _clopper_pearson(k_b_pass, n_off),
        "rule_b_reject_rate": round(1.0 - k_b_pass / float(n_off), 4),
    }

    # Steer 123(ii): pass if lower 95% CP limit of EACH FPR <= 0.05 (rates < 0.05 OK),
    # Rule A still reachable (median half-width < 0.26), and Rule B rejects off-band >= 90%.
    null_lo, null_hi = s_null["rej_rate_cp95"]
    eq_lo, eq_hi = s_eq["rej_rate_cp95"]
    rule_a_reachable = bool(s_null["median_95ci_half_width"] < MARGIN_A)
    freeze_ok = bool(
        (null_lo <= 0.05)
        and (eq_lo <= 0.05)
        and rule_a_reachable
        and s_off["rule_b_reject_rate"] >= 0.90
    )

    script_sha = og.sha256_file(Path(__file__).resolve())
    cache_sha = og.sha256_file(DATA_CACHE)
    rss_dec = og.rss_gb_decimal()
    payload = {
        "stage": "P2_RETAINED_FEASIBILITY_FREEZE_V2_STEER123_124",
        "supersedes_freeze_v1": str(FREEZE_V1_JSON.relative_to(REPO_ROOT)),
        "script_sha256": script_sha,
        "data_cache_sha256": cache_sha,
        "z_crit_interval_b": Z_CRIT,
        "seals": "ZERO esal, scer, bole-branch, Conringia, VAL_DEV, or VAULT_FINAL outcomes read.",
        "real_phase_change_evaluated": False,
        "frozen_decision_rule": {
            "margin_A": MARGIN_A,
            "order": "A -> B -> C",
            "primary_interval": "Wider limit on each side of (a) gene-bootstrap percentile 95% CI (B=1000) and (b) est +/- 2.13 * SE_cl_gene.",
            "A": "Entire primary 95% CI inside [-0.26, +0.26] -> CLOSE.",
            "B": "Else if primary 95% CI excludes 0 AND 63-period R_nb = max_on(z^2)/max_side(z^2) >= 2.0 (on: 10.0-10.6 bp; side: 7.5-9.0, 11.5-13.5 bp) -> RECONSIDER.",
            "C": "Anything else -> CLOSE as non-specific or uninformative.",
            "rule_a_assumption": "Loss moves the phase effect toward zero and does not reverse or amplify it.",
            "rule_b_true_detection_pass31": "Pass 31 external audit: 22/30 at 0.26 (54-88%) and 28/30 at 0.40 (78-99%); outcome C means 'not shown to be specific', not 'absent'.",
            "site_scope_steer126": "Gap-free 147 bp window rule drops ~70% of candidate gbM sites and 61-63% of UM sites; applies to well-aligned coding sequence.",
        },
        "data_summary": data["meta"],
        "overlap_weights": ov_diag,
        "phase_blind_site_event_counts": counts_blind,
        "dp_gradient_check_max_err": grad_err,
        "simulations": {
            "no_phase_effect": s_null,
            "equal_phase_slopes": s_eq,
            "injected_beta_0p26": s_inj,
            "injected_offband_11p5bp": s_off,
            "sandwich_vs_gene_bootstrap_se_ratio_from_freeze_v1_490ae21": {
                "note": "Identical model and cached data; reused from freeze v1 (490ae21).",
                "n_draws": 10,
                "boot_reps_each": 200,
                "median_ratio": 0.9793,
            },
        },
        "rule_a_reachable": rule_a_reachable,
        "freeze_gate_ok": freeze_ok,
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(FREEZE_JSON, payload)
    print(f"\nDONE FREEZE_V2 ({payload['elapsed_sec']}s, RSS={rss_dec:.3f} GB): null_FPR={s_null['rej_rate_5pct']} {s_null['rej_rate_cp95']}, eq_FPR={s_eq['rej_rate_5pct']} {s_eq['rej_rate_cp95']}, half_w={s_null['median_95ci_half_width']}, inj_pwr={s_inj['rej_rate_5pct']}, off11.5_rej={s_off['rule_b_reject_rate']}, freeze_gate_ok={freeze_ok} -> {FREEZE_JSON}", flush=True)


def _plot_real(real_payload: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 8.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), constrained_layout=True)

    # Panel a: Primary Beta (gene-bootstrap 95% CI) + all sensitivities vs +/- 0.26 margin
    prim = real_payload["primary"]
    sens = real_payload["sensitivities"]
    labels = [
        "Primary (overlap, ±5 bp)",
        "4D synonymous only",
        "±10 bp mask",
        "atha branch alone",
        "alyr branch alone",
        "Unweighted (no overlap)",
        "gbM slope alone (β_gbM)",
        "UM slope alone (β_UM)",
    ]
    pts = [
        (prim["beta_diff"], prim["ci95_primary"][0], prim["ci95_primary"][1], "#b2182b"),
        (sens["fourfold_only"]["beta_diff"], sens["fourfold_only"]["ci95_cl"][0], sens["fourfold_only"]["ci95_cl"][1], "#2166ac"),
        (sens["mask_pm10"]["beta_diff"], sens["mask_pm10"]["ci95_cl"][0], sens["mask_pm10"]["ci95_cl"][1], "#2166ac"),
        (sens["atha_only"]["beta_diff"], sens["atha_only"]["ci95_cl"][0], sens["atha_only"]["ci95_cl"][1], "#2166ac"),
        (sens["alyr_only"]["beta_diff"], sens["alyr_only"]["ci95_cl"][0], sens["alyr_only"]["ci95_cl"][1], "#2166ac"),
        (sens["unweighted"]["beta_diff"], sens["unweighted"]["ci95_cl"][0], sens["unweighted"]["ci95_cl"][1], "#2166ac"),
        (sens["gbm_slope_separate"]["beta"], sens["gbm_slope_separate"]["ci95_cl"][0], sens["gbm_slope_separate"]["ci95_cl"][1], "#555555"),
        (sens["um_slope_separate"]["beta"], sens["um_slope_separate"]["ci95_cl"][0], sens["um_slope_separate"]["ci95_cl"][1], "#555555"),
    ]
    y = np.arange(len(labels))
    ax1.axvspan(-MARGIN_A, MARGIN_A, color="#fee08b", alpha=0.35, label="±0.26 Rule A margin")
    ax1.axvline(-MARGIN_A, color="#d9a441", ls="--", lw=1.0)
    ax1.axvline(MARGIN_A, color="#d9a441", ls="--", lw=1.0)
    ax1.axvline(0.0, color="#333333", lw=0.9)
    for yi, (est, lo, hi, col) in zip(y, pts):
        ax1.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="o", color=col, ms=6 if yi == 0 else 4.5, lw=1.8 if yi == 0 else 1.2, capsize=3)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlabel("Log-odds per SD of sister-window Re(A) at 1/10.3 bp⁻¹")
    ax1.set_title(f"a. Retained-species β = β_gbM − β_UM | Outcome: {real_payload['decision']['outcome']}")
    ax1.legend(frameon=False, fontsize=7.6, loc="lower right")

    # Panel b: 63-period z^2 spectrum on primary Beta
    sc = real_payload["period_scan_63"]
    pers = np.array(sc["periods_bp"], dtype=np.float64)
    z2s = np.array(sc["grid_z2"], dtype=np.float64)
    ax2.axvspan(10.0, 10.6, color="#d9ef8b", alpha=0.55, label="On-band (10.0–10.6 bp)")
    # Plot each contiguous band separately so lines don't jump across gaps
    for sl in (slice(0, 25), slice(25, 38), slice(38, 63)):
        order = np.argsort(pers[sl])
        ax2.plot(pers[sl][order], z2s[sl][order], "o-", color="#2166ac", ms=3.0, lw=1.2)
    ax2.axhline(3.8415, color="#888888", ls=":", lw=0.9, label="z² = 3.84 (p = 0.05)")
    ax2.set_xlabel("Period (bp)")
    ax2.set_ylabel("Clustered Wald z² for β = β_gbM − β_UM")
    ax2.set_title(f"b. 63-period specificity scan (R_nb = {sc['R_nb_63']:.2f}; gate ≥ 2.0)")
    ax2.legend(frameon=False, fontsize=7.6, loc="upper right")

    fig.suptitle(
        "Pillar 2 Retained-Species Feasibility Test (atha + alyr, polarized by bole; ZERO esal/scer Outcomes)",
        fontsize=10.0,
        fontweight="bold",
    )
    fig.savefig(REAL_FIG, dpi=170, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(f"WROTE {REAL_FIG}", flush=True)


def _enforce_steer124_freeze_guard(freeze_path: Path) -> dict:
    """Steer 124: hard-refuse `--mode run` unless freeze gate passed AND script + cache SHA256 match."""
    import json
    og.refuse_reserved_path(freeze_path)
    if not freeze_path.is_file():
        raise RuntimeError(f"REFUSED (Steer 124): Missing freeze JSON: {freeze_path}")
    doc = json.loads(freeze_path.read_text(encoding="utf-8"))
    if doc.get("freeze_gate_ok") is not True:
        raise RuntimeError(f"REFUSED (Steer 124): freeze_gate_ok is not True in {freeze_path} (got {doc.get('freeze_gate_ok')!r}).")
    cur_script_sha = og.sha256_file(Path(__file__).resolve())
    cur_cache_sha = og.sha256_file(DATA_CACHE)
    rec_script_sha = doc.get("script_sha256")
    rec_cache_sha = doc.get("data_cache_sha256")
    if rec_script_sha != cur_script_sha:
        raise RuntimeError(f"REFUSED (Steer 124): script SHA256 mismatch (recorded {rec_script_sha!r}, current {cur_script_sha!r}).")
    if rec_cache_sha != cur_cache_sha:
        raise RuntimeError(f"REFUSED (Steer 124): data cache SHA256 mismatch (recorded {rec_cache_sha!r}, current {cur_cache_sha!r}).")
    return doc


def _run_real(data: dict, freeze_path: Path) -> None:
    freeze_doc = _enforce_steer124_freeze_guard(freeze_path)
    print(f"[run] Steer 124 freeze guard PASSED ({freeze_path.name}, script_sha={freeze_doc['script_sha256'][:12]}...)", flush=True)
    t0 = time.time()
    g_is_gbm = data["gene_is_gbm"]
    g_cov_raw = data["gene_cov_raw"]
    g_cov_std = (g_cov_raw - g_cov_raw.mean(axis=0)) / np.maximum(g_cov_raw.std(axis=0), 1e-9)
    w_ov, ov_diag = _fit_overlap_weights(g_cov_raw, g_is_gbm)

    gi, br, ev, tr = data["site_gene_idx"], data["site_branch"], data["site_event"], data["site_tri"]
    z5, z10, zg5 = data["phase_f0_pm5"], data["phase_f0_pm10"], data["phase_grid_pm5"]
    is4d = data["site_is4d"]

    # 1) Primary overlap-weighted clogit at exact 1/10.3 bp^-1 (±5 bp mask)
    print("[run] Fitting primary overlap-weighted clogit (exact 1/10.3, ±5 bp mask)...", flush=True)
    strata_p = _build_strata_list(gi, br, ev, tr, z5, g_is_gbm, g_cov_std, w_ov)
    b_p, se_p, cov_p, ok_p = _fit_weighted_clogit(strata_p, need_sandwich=True)
    beta_diff = float(b_p[1])
    se_diff_cl = float(se_p[1])
    # Exact gene-level bootstrap (B = 1,000, stratified by gbM/UM, keeping BOTH branches together, refitting w_ov!)
    print("[run] Running exact gene-level bootstrap (B = 1,000, 8 workers)...", flush=True)
    w_state = {
        "gene_idx": gi, "branch": br, "event": ev, "tri": tr, "z_f0": z5,
        "gene_is_gbm": g_is_gbm, "gene_cov_std": g_cov_std, "gene_cov_raw": g_cov_raw,
        "b_warm": b_p, "gbm_gene_ids": np.nonzero(g_is_gbm == 1)[0], "um_gene_ids": np.nonzero(g_is_gbm == 0)[0],
    }
    with ProcessPoolExecutor(max_workers=8, initializer=_init_sim_worker, initargs=(w_state,)) as ex:
        boots = list(ex.map(_run_gene_bootstrap_worker, [(90000 + i,) for i in range(1000)]))
    boot_um = np.array([x[0] for x in boots])
    boot_diff = np.array([x[1] for x in boots])
    ci_boot = [float(np.quantile(boot_diff, 0.025)), float(np.quantile(boot_diff, 0.975))]
    ci_cl_213 = [beta_diff - Z_CRIT * se_diff_cl, beta_diff + Z_CRIT * se_diff_cl]
    # Steer 123(i, iii): primary interval = wider limit on each side of (a) boot and (b) est +/- 2.13 * SE_cl
    ci_primary = [min(ci_boot[0], ci_cl_213[0]), max(ci_boot[1], ci_cl_213[1])]

    # 2) Full 63-period specificity scan on primary Beta
    print("[run] Refitting primary Beta across all 63 periods...", flush=True)
    z2_grid = []
    b_grid = []
    se_grid = []
    for fi in range(GRID_FREQS.size):
        st_f = _build_strata_list(gi, br, ev, tr, zg5[fi].astype(np.float64), g_is_gbm, g_cov_std, w_ov)
        bf, sef, _, _ = _fit_weighted_clogit(st_f, beta_init=b_p, need_sandwich=True)
        b_grid.append(float(bf[1]))
        se_grid.append(float(sef[1]))
        z2_grid.append((float(bf[1]) / max(float(sef[1]), 1e-12)) ** 2)
    z2_arr = np.asarray(z2_grid, dtype=np.float64)
    on_max = float(np.max(z2_arr[25:38]))
    sb_max = float(np.max(np.concatenate([z2_arr[:25], z2_arr[38:]])))
    r_nb_63 = on_max / max(sb_max, 1e-12)

    # 3) Exact Decision Rule A -> B -> C using ci_primary in BOTH A and B (Steer 123(iii))
    if ci_primary[0] >= -MARGIN_A and ci_primary[1] <= MARGIN_A:
        outcome = "A"
        verdict = "CLOSE (entire primary 95% CI inside [-0.26, +0.26])"
        required_wording = "Pillar 2 closed before outcomes: insufficient information for the registered contrast."
    elif (ci_primary[0] > 0.0 or ci_primary[1] < 0.0) and (r_nb_63 >= 2.0):
        outcome = "B"
        verdict = "RECONSIDER (primary 95% CI excludes 0 AND 63-period R_nb >= 2.0; does NOT authorise any esal run)"
        required_wording = "Retained-species feasibility met Rule B; Pillar 2 merits reconsideration before any esal run (does NOT authorise any esal run)."
    else:
        outcome = "C"
        verdict = "CLOSE (not shown to be specific or uninformative)"
        required_wording = "Pillar 2 closed before outcomes: insufficient information for the registered contrast."

    # 4) All 6 sensitivities (none can change outcome!)
    print("[run] Computing all 6 sensitivities...", flush=True)
    def _sens_fit(mask: np.ndarray, z_vec: np.ndarray, w_vec: np.ndarray) -> dict:
        st_s = _build_strata_list(gi[mask], br[mask], ev[mask], tr[mask], z_vec[mask], g_is_gbm, g_cov_std, w_vec)
        bs, ses, _, oks = _fit_weighted_clogit(st_s, beta_init=b_p, need_sandwich=True)
        bd, sd = float(bs[1]), float(ses[1])
        return {
            "beta_diff": round(bd, 4), "se_cl": round(sd, 4),
            "ci95_cl": [round(bd - Z_CRIT * sd, 4), round(bd + Z_CRIT * sd, 4)],
            "z": round(bd / max(sd, 1e-12), 3),
            "converged": oks,
            "n_sites": int(np.sum(mask)),
            "n_events": int(np.sum(ev[mask])),
            "n_strata": len(st_s),
        }

    all_m = np.ones(gi.size, dtype=bool)
    b_um = float(b_p[0])
    se_um = float(se_p[0])
    b_gbm = float(b_p[0] + b_p[1])
    se_gbm = math.sqrt(max(float(cov_p[0, 0] + cov_p[1, 1] + 2.0 * cov_p[0, 1]), 1e-12))

    sens = {
        "fourfold_only": _sens_fit(is4d, z5, w_ov),
        "mask_pm10": _sens_fit(all_m, z10, w_ov),
        "atha_only": _sens_fit(br == 0, z5, w_ov),
        "alyr_only": _sens_fit(br == 1, z5, w_ov),
        "unweighted": _sens_fit(all_m, z5, np.ones_like(w_ov)),
        "gbm_slope_separate": {
            "beta": round(b_gbm, 4), "se_cl": round(se_gbm, 4),
            "ci95_cl": [round(b_gbm - Z_CRIT * se_gbm, 4), round(b_gbm + Z_CRIT * se_gbm, 4)],
            "z": round(b_gbm / max(se_gbm, 1e-12), 3),
        },
        "um_slope_separate": {
            "beta": round(b_um, 4), "se_cl": round(se_um, 4),
            "ci95_cl": [round(b_um - Z_CRIT * se_um, 4), round(b_um + Z_CRIT * se_um, 4)],
            "z": round(b_um / max(se_um, 1e-12), 3),
        },
    }

    rss_dec = og.rss_gb_decimal()
    payload = {
        "stage": "P2_RETAINED_FEASIBILITY_REAL_RESULT",
        "freeze_json_verified": str(freeze_path.relative_to(REPO_ROOT)),
        "script_sha256": freeze_doc["script_sha256"],
        "data_cache_sha256": freeze_doc["data_cache_sha256"],
        "z_crit_interval_b": Z_CRIT,
        "seals": "ZERO esal, scer, bole-branch, Conringia, VAL_DEV, or VAULT_FINAL outcomes read.",
        "sign_wording_rule": "Never describe sign as 'outward' or 'histone-facing' (Steer 118).",
        "rule_a_assumption": "Rule A assumes gbM loss moves the phase effect toward zero and does not reverse or amplify it.",
        "rule_b_true_detection_steer125": "Pass 31 external audit: Rule B detected a true 10.3 bp effect in 22/30 simulations at 0.26 and 28/30 at 0.40; outcome C means 'not shown to be specific', not 'absent'.",
        "site_scope_steer126": "The gap-free 147 bp window rule drops ~70% of candidate gbM sites and 61-63% of UM sites; results apply to well-aligned coding sequence.",
        "overlap_weights": ov_diag,
        "primary": {
            "beta_diff": round(beta_diff, 4),
            "se_cl_gene": round(se_diff_cl, 4),
            "se_gene_boot": round(float(np.std(boot_diff, ddof=1)), 4),
            "ci95_boot": [round(ci_boot[0], 4), round(ci_boot[1], 4)],
            "ci95_cl_213": [round(ci_cl_213[0], 4), round(ci_cl_213[1], 4)],
            "ci95_primary": [round(ci_primary[0], 4), round(ci_primary[1], 4)],
            "z_cl": round(beta_diff / max(se_diff_cl, 1e-12), 3),
            "boot_reps": 1000,
            "boot_converged": int(sum(x[2] for x in boots)),
            "n_informative_strata": len(strata_p),
            "converged": ok_p,
        },
        "period_scan_63": {
            "on_band_max_z2": round(on_max, 3),
            "on_band_peak_period_bp": round(float(1.0 / GRID_FREQS[25 + int(np.argmax(z2_arr[25:38]))]), 4),
            "sideband_max_z2": round(sb_max, 3),
            "sideband_peak_period_bp": round(float(1.0 / np.concatenate([GRID_FREQS[:25], GRID_FREQS[38:]])[int(np.argmax(np.concatenate([z2_arr[:25], z2_arr[38:]])))]), 4),
            "R_nb_63": round(r_nb_63, 3),
            "periods_bp": [round(float(1.0 / f), 4) for f in GRID_FREQS],
            "grid_beta_diff": [round(x, 4) for x in b_grid],
            "grid_se_cl": [round(x, 4) for x in se_grid],
            "grid_z2": [round(float(x), 3) for x in z2_arr],
        },
        "decision": {
            "outcome": outcome,
            "verdict": verdict,
            "required_wording": required_wording,
        },
        "sensitivities": sens,
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(REAL_JSON, payload)
    _plot_real(payload)
    print(f"\nDONE REAL ({payload['elapsed_sec']}s, RSS={rss_dec:.3f} GB): Outcome={outcome} | Beta={beta_diff:+.4f} primary95={payload['primary']['ci95_primary']} (boot={payload['primary']['ci95_boot']}, cl213={payload['primary']['ci95_cl_213']}) | R_nb_63={r_nb_63:.3f} -> {REAL_JSON}", flush=True)


def main() -> None:
    og.enforce_origin_dev_lock()
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("freeze", "run"), required=True)
    ap.add_argument("--freeze-json", default=str(FREEZE_JSON))
    args = ap.parse_args()
    data = _build_or_load_data()
    if args.mode == "freeze":
        _run_freeze(data)
    else:
        _run_real(data, Path(args.freeze_json).resolve())


if __name__ == "__main__":
    main()
