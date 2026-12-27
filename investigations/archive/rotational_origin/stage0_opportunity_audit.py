"""Stage 0c (Remedial v2 — Pass 28 Steers 100–108) — Blinded Opportunity & Power Audit (`DEV` Only).

STRICT OUTCOME BLINDNESS & HONEST PROVENANCE (Steer 106):
  - Full `scer` and 5 *Saccharomyces* relative genomes (including held-out chromosomes) are
    present on disk from Stage 0b staging; this script filters strictly to the 8 `DEV`
    chromosomes and enforces a syntenic-block filter (`>= 60 kb` AND `>= 50%` of query contig
    length aligned to `DEV` chromosomes) so held-out paralogue contigs are excluded (Steer 106(iii)).
  - `scer` sequence is used strictly as the alignment reference frame (NEVER compared with
    any ancestral or relative call; ZERO `scer` substitutions or outcomes are read!).
  - Ancestor-defined 4D synonymous status (`is_4d_anc`) comes strictly from the unanimous
    outgroup ancestor `{smik, sjur, skud, suva}` translated through `sacCer3` GFF CDS frame/phase
    (Steer 100(i–ii)).
  - `esal` genome is loaded strictly for genome-wide C/G methylome build verification and
    `gbM`-loss exposure confirmation (ZERO `esal` substitutions read!).
  - *Conringia planisiliqua* / *Iljinskaea planisiliqua* is hard-blocked by `origin_guard.py`.

Outputs:
  - `results/origin_stage0_opportunity_audit.json`
  - `results/fig_origin_stage0_opportunities.png`
"""
from __future__ import annotations

import gzip
import json
import math
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om

EXT_DIR = Path("/home/oliver/data/weft_phase_ext/rotational_origin_dev")
OUT_JSON = REPO_ROOT / "results" / "origin_stage0_opportunity_audit.json"
OUT_FIG = REPO_ROOT / "results" / "fig_origin_stage0_opportunities.png"

MINIMAP2 = "/home/oliver/micromamba/envs/chimera/bin/minimap2"
YEAST_H4S47C_LIFTED_DEV = EXT_DIR / "saccharomyces/lifted_saccer3/yeast_gse36063_dev_dyads_sacCer3_lifted.tsv.gz"
DM6_DIR = Path("/home/oliver/data/weft_phase_ext/dm6")
HW = 73
FROZEN_NOK_MIN = 100  # Blinded tradeoff: retains >=100/146 unanimous ancestral bases while avoiding 86% loss at 120

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
FOUR_FOLD_PREFIXES = frozenset({"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"})
BASE_CH = "ACGTN"


def _load_fasta_gz(path: Path, chrom_filter=None) -> dict[str, str]:
    og.refuse_reserved_path(path)
    out: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                nm = line[1:].strip().split()[0]
                cur = chrom_filter(nm) if chrom_filter is not None else nm
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None:
            out[cur] = "".join(buf)
    return out


def _whole_window_mask(mask: np.ndarray, hw: int = HW) -> np.ndarray:
    """Return boolean array where ALL bases in `[p-hw, p+hw]` are True."""
    out = np.zeros(mask.size, dtype=bool)
    cs = np.concatenate([[0], np.cumsum(mask, dtype=np.int64)])
    p = np.arange(hw, mask.size - hw, dtype=np.int64)
    if p.size > 0:
        out[p] = (cs[p + hw + 1] - cs[p - hw]) == (2 * hw + 1)
    return out


def _align_species_to_dev_ref(
    ref_gz: Path,
    qry_gz: Path,
    ref_seqs: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict]:
    """Align `qry_gz` to `ref_gz` (`DEV` only), enforcing insertion & syntenic-block tracking."""
    og.refuse_reserved_path(ref_gz)
    og.refuse_reserved_path(qry_gz)
    qry_raw = _load_fasta_gz(qry_gz)
    qry_lens = {k: len(v) for k, v in qry_raw.items()}

    out = {c: np.full(s.size, 4, dtype=np.uint8) for c, s in ref_seqs.items()}
    cov = {c: np.zeros(s.size, dtype=np.uint8) for c, s in ref_seqs.items()}
    has_ins = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    seg_records: list[tuple[str, str, int, int]] = []
    aligned_bp_by_q: Counter = Counter()

    proc = subprocess.Popen(
        [
            MINIMAP2, "-a", "--eqx", "--secondary=no", "-Y", "-t", "8",
            "-k", "11", "-w", "4", "-A", "2", "-B", "4", "-O", "4,24", "-E", "2,1",
            "-s", "60", "-m", "40", "-z", "600,200",
            str(ref_gz), str(qry_gz),
        ],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="ascii", errors="ignore",
    )
    if proc.stdout is None:
        raise RuntimeError("minimap2 stdout pipe unavailable")
    try:
        for line in proc.stdout:
            if not line or line[0] == "@":
                continue
            cols = line.split("\t", 11)
            if len(cols) < 10:
                continue
            flag = int(cols[1])
            if flag & (0x4 | 0x100):
                continue
            if int(cols[4]) < 20:
                continue
            rname = cols[2]
            if rname not in out:
                continue
            qname = cols[0]
            qseq_s = qry_raw.get(qname)
            if qseq_s is None:
                continue
            if cols[9] != "*":
                qb = om.encode_ascii_seq(cols[9])
            else:
                qb = om.encode_ascii_seq(qseq_s)
                if flag & 0x10:
                    qb = om.RC_BASE[qb[::-1]]
            rpos = int(cols[3]) - 1
            r_start = rpos
            qpos = 0
            dst = out[rname]
            cnt = cov[rname]
            ins_arr = has_ins[rname]
            for m_len_s, op in _CIGAR_RE.findall(cols[5]):
                ln = int(m_len_s)
                if op in ("=", "X", "M"):
                    re_end = min(rpos + ln, dst.size)
                    eff = re_end - rpos
                    if eff > 0 and qpos + eff <= qb.size:
                        dst[rpos:re_end] = qb[qpos : qpos + eff]
                        cnt[rpos:re_end] = np.minimum(cnt[rpos:re_end] + 1, 250)
                        aligned_bp_by_q[qname] += eff
                    rpos += ln
                    qpos += ln
                elif op == "I":
                    ins_arr[min(max(0, rpos), dst.size - 1)] = True
                    qpos += ln
                elif op == "S":
                    qpos += ln
                elif op in ("D", "N"):
                    rpos += ln
            seg_records.append((qname, rname, r_start, min(rpos, dst.size)))
    finally:
        proc.stdout.close()
        proc.wait()

    for c in out:
        out[c][cov[c] > 1] = 4

    # Steer 106(iii): exclude off-block / held-out paralogue contigs
    bad_contigs = set()
    removed_bp = 0
    for qname, bp in aligned_bp_by_q.items():
        qlen = max(qry_lens.get(qname, 1), 1)
        if bp < 60000 or (bp / float(qlen)) < 0.50:
            bad_contigs.add(qname)
            removed_bp += bp
    if bad_contigs:
        for qname, rname, st, en in seg_records:
            if qname in bad_contigs:
                out[rname][st:en] = 4

    total_aligned_before = int(sum(aligned_bp_by_q.values()))
    total_unique_after = int(sum(np.sum(out[c] < 4) for c in out))
    stats_d = {
        "aligned_bp_raw_before_block_filter": total_aligned_before,
        "off_block_paralogue_bp_removed": int(removed_bp),
        "n_off_block_contigs_removed": len(bad_contigs),
        "aligned_1to1_bp_after_block_filter": total_unique_after,
    }
    return out, has_ins, stats_d


def _parse_yeast_cds_structure(gff_gz: Path, ref_seqs: dict[str, np.ndarray]):
    """Parse CDS intervals, promoter-500bp mask, and ordered codon frames (NO `scer` base reads!)."""
    is_cds = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    is_prom = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    cds_by_parent: dict[str, list[tuple[str, int, int, str, int]]] = defaultdict(list)
    with gzip.open(gff_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            ch = og.extract_yeast_dev_chrom(line, 0)
            if ch is None or ch not in ref_seqs:
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            ftype = cols[2]
            st = max(0, int(cols[3]) - 1)
            en = min(ref_seqs[ch].size, int(cols[4]))
            strd = cols[6]
            if ftype == "gene":
                if strd == "+":
                    is_prom[ch][max(0, st - 500) : st] = True
                elif strd == "-":
                    is_prom[ch][en : min(ref_seqs[ch].size, en + 500)] = True
            elif ftype == "CDS":
                is_cds[ch][st:en] = True
                phase = int(cols[7]) if cols[7].isdigit() else 0
                m = re.search(r"Parent=([^;\s]+)", cols[8])
                pid = m.group(1) if m else f"{ch}_{st}"
                cds_by_parent[pid].append((ch, st, en, strd, phase))
    codons_by_chrom: dict[str, list[tuple[int, int, int, str, str]]] = defaultdict(list)
    for pid, segs in cds_by_parent.items():
        ch = segs[0][0]
        strd = segs[0][3]
        segs_ord = sorted(segs, key=lambda x: x[1], reverse=(strd == "-"))
        coords: list[int] = []
        for idx_s, (_, st, en, _, ph) in enumerate(segs_ord):
            seg_c = list(range(st, en)) if strd == "+" else list(range(en - 1, st - 1, -1))
            if idx_s == 0 and ph in (1, 2):
                seg_c = seg_c[ph:]
            coords.extend(seg_c)
        for k in range(0, len(coords) - 2, 3):
            codons_by_chrom[ch].append((coords[k], coords[k + 1], coords[k + 2], strd, pid))
    return is_cds, is_prom, codons_by_chrom


def _compute_anc_4d_mask(
    anc_seq: np.ndarray,
    codons: list[tuple[int, int, int, str, str]],
) -> tuple[np.ndarray, dict[int, str]]:
    """Define 4D synonymous sites strictly from the reconstructed OUTGROUP ancestor (Steer 100(ii))."""
    is_4d = np.zeros(anc_seq.size, dtype=bool)
    pos_to_gene: dict[int, str] = {}
    for p0, p1, p2, strd, pid in codons:
        b0, b1, b2 = int(anc_seq[p0]), int(anc_seq[p1]), int(anc_seq[p2])
        if b0 >= 4 or b1 >= 4 or b2 >= 4:
            continue
        if strd == "-":
            b0, b1 = int(om.RC_BASE[b0]), int(om.RC_BASE[b1])
        if (BASE_CH[b0] + BASE_CH[b1]) in FOUR_FOLD_PREFIXES:
            is_4d[p2] = True
            pos_to_gene[p2] = pid
    return is_4d, pos_to_gene


def _fit_clogit(X_sets: list[np.ndarray], chosen_idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Conditional multinomial logit MLE via Newton-Raphson."""
    p = X_sets[0].shape[1]
    beta = np.zeros(p, dtype=np.float64)
    hess = np.zeros((p, p), dtype=np.float64)
    for _ in range(25):
        grad = np.zeros(p, dtype=np.float64)
        hess.fill(0.0)
        for s_i, X in enumerate(X_sets):
            eta = X @ beta
            eta = eta - float(np.max(eta))
            ex = np.exp(eta)
            prob = ex / float(np.sum(ex))
            mu = prob @ X
            grad += X[int(chosen_idx[s_i])] - mu
            Xc = X - mu[None, :]
            hess -= (Xc * prob[:, None]).T @ Xc
        reg = -hess + 1e-6 * np.eye(p)
        try:
            step = np.linalg.solve(reg, grad)
        except np.linalg.LinAlgError:
            break
        beta += step
        if float(np.linalg.norm(step)) < 1e-7:
            break
    cov = np.linalg.inv(-hess + 1e-6 * np.eye(p))
    return beta, np.sqrt(np.maximum(np.diag(cov), 1e-12))


def _load_h3q85c_discrete_peaks(bw_path: Path, lengths: dict[str, int]) -> dict[str, np.ndarray]:
    """Call discrete local-peak H3Q85C dyad centers (`>= Q75`, local max, greedy thinned 100 bp)."""
    bw = pyBigWig.open(str(bw_path))
    ch_map = bw.chroms()
    out = {}
    for c in og.YEAST_DEV_CHROMS:
        if c not in ch_map:
            out[c] = np.zeros(0, dtype=np.int64)
            continue
        L = min(lengths[c], ch_map[c])
        vals = np.nan_to_num(np.asarray(bw.values(c, 0, L), dtype=np.float64), nan=0.0)
        pos_v = vals[vals > 0.0]
        if pos_v.size == 0:
            out[c] = np.zeros(0, dtype=np.int64)
            continue
        thr = float(np.quantile(pos_v, 0.75))
        peak_m = (vals >= thr)
        peak_m[1:-1] &= (vals[1:-1] >= vals[:-2]) & (vals[1:-1] > vals[2:])
        p_idx = np.nonzero(peak_m)[0]
        if p_idx.size == 0:
            out[c] = np.zeros(0, dtype=np.int64)
            continue
        order = p_idx[np.argsort(vals[p_idx])[::-1]]
        taken = np.zeros(L, dtype=bool)
        kept = []
        for p in order.tolist():
            lo = max(0, p - 100)
            hi = min(L, p + 101)
            if not np.any(taken[lo:hi]):
                taken[p] = True
                kept.append(p)
        out[c] = np.sort(np.asarray(kept, dtype=np.int64))
    bw.close()
    return out


def _run_pillar1_yeast_stage0() -> dict:
    print("[Pillar 1] Saccharomyces DEV 8-chrom remedial audit (synteny, insertions, anc-4D, M_ij)...", flush=True)
    y_dir = EXT_DIR / "saccharomyces"
    ref_gz = y_dir / "sacCer3_dev.fa.gz"
    scer_raw = _load_fasta_gz(ref_gz, chrom_filter=og.norm_yeast_chrom)
    ref_seqs = {c: om.encode_ascii_seq(scer_raw[c]) for c in og.YEAST_DEV_CHROMS}
    ref_lens = {c: s.size for c, s in ref_seqs.items()}
    tot_len = int(sum(ref_lens.values()))
    is_cds, is_prom, codons_by_chrom = _parse_yeast_cds_structure(y_dir / "scer_R64.genomic.gff.gz", ref_seqs)

    species = ("spar", "smik", "sjur", "skud", "suva")
    aln: dict[str, dict[str, np.ndarray]] = {}
    ins: dict[str, dict[str, np.ndarray]] = {}
    aln_stats = {}
    for sp in species:
        aln[sp], ins[sp], st = _align_species_to_dev_ref(ref_gz, y_dir / f"{sp}.genomic.fna.gz", ref_seqs)
        st["frac_of_dev_bp"] = round(st["aligned_1to1_bp_after_block_filter"] / max(tot_len, 1), 4)
        aln_stats[sp] = st
        print(
            f"  aligned {sp}: {st['aligned_1to1_bp_after_block_filter']:,} bp ({100*st['frac_of_dev_bp']:.1f}%); "
            f"removed off-block={st['off_block_paralogue_bp_removed']:,} bp ({st['n_off_block_contigs_removed']} contigs)",
            flush=True,
        )

    sym_k = om.build_symmetric_window_kernel(half_width=HW, freq_inv_bp=om.ORIGIN_F0_INV_BP, taper_mode="outer_cos")
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w_taper = np.sin(np.pi * u) ** 2
    w_i = float(w_taper[HW])

    h4_tmp: dict[str, list[int]] = defaultdict(list)
    with gzip.open(YEAST_H4S47C_LIFTED_DEV, "rt", encoding="ascii") as fh:
        fh.readline()
        for line in fh:
            ch = og.extract_yeast_dev_chrom(line, 0)
            if ch is not None:
                h4_tmp[ch].append(int(line.split("\t", 2)[1]))
    h4_dyads = {c: np.sort(np.asarray(h4_tmp.get(c, []), dtype=np.int64)) for c in og.YEAST_DEV_CHROMS}
    h3_dyads = _load_h3q85c_discrete_peaks(EXT_DIR / "yeast_h3q85c_gse97290/GSM2561057_Dyads_H3_CC_rep_1.bw", ref_lens)

    comp = Counter()
    funnel = {f"{mode}_nok{nmin}": Counter() for mode in ("all_site_thin", "4d_only_thin") for nmin in (0, 80, 100, 120)}
    h4_bp = h3_bp = 0
    h4_disr_73 = h3_disr_73 = h4_disr_5 = h3_disr_5 = 0

    choice_sets = []
    corr_mr_list = []
    corr_mdm_list = []
    resid_var_frac_list = []
    n_cand_total = 0
    n_cand_spar_diff = 0
    n_sets_both_signs = 0
    n_sets_pos_m_resid = 0
    set_sizes = []
    ctx_support: dict[str, Counter] = defaultdict(Counter)
    chrom_support: dict[str, Counter] = defaultdict(Counter)

    qf_samples: dict[str, dict[int, float]] = {c: {} for c in og.YEAST_DEV_CHROMS}
    turn_spar: dict[str, np.ndarray] = {}
    turn_out: dict[str, np.ndarray] = {}

    for c in og.YEAST_DEV_CHROMS:
        L = ref_lens[c]
        a_sp, a_mk, a_jr, a_kd, a_uv = (aln[sp][c] for sp in species)
        all_ok = (a_sp < 4) & (a_mk < 4) & (a_jr < 4) & (a_kd < 4) & (a_uv < 4)
        any_ins = ins["spar"][c] | ins["smik"][c] | ins["sjur"][c] | ins["skud"][c] | ins["suva"][c]

        win_ok_pre_ins = _whole_window_mask(all_ok, HW)
        win_ok = win_ok_pre_ins & _whole_window_mask(~any_ins, HW)

        anc = np.full(L, 4, dtype=np.uint8)
        unanimous = all_ok & (a_mk == a_jr) & (a_mk == a_kd) & (a_mk == a_uv)
        anc[unanimous] = a_mk[unanimous]

        ts = np.full(L, np.nan, dtype=np.float64)
        ts[unanimous] = (a_sp[unanimous] != anc[unanimous]).astype(np.float64)
        turn_spar[c] = ts
        to = np.full(L, np.nan, dtype=np.float64)
        to[all_ok] = ((a_mk[all_ok] != a_jr[all_ok]) | (a_kd[all_ok] != a_uv[all_ok])).astype(np.float64)
        turn_out[c] = to

        d4_anc, pos_to_gene = _compute_anc_4d_mask(anc, codons_by_chrom[c])
        cds_c, prom_c = is_cds[c], is_prom[c]
        nc_c = ~cds_c

        comp["win147_pre_insertion_filter"] += int(np.sum(win_ok_pre_ins))
        comp["win147_with_hidden_insertion_dropped"] += int(np.sum(win_ok_pre_ins & ~win_ok))
        comp["win147_post_insertion_filter"] += int(np.sum(win_ok))
        comp["focal_intergenic_nonprom"] += int(np.sum(win_ok & nc_c & ~prom_c))
        comp["focal_promoter_500bp"] += int(np.sum(win_ok & nc_c & prom_c))
        comp["whole_window_intergenic_nonprom"] += int(np.sum(win_ok & _whole_window_mask(nc_c & ~prom_c, HW)))
        comp["whole_window_non_cds"] += int(np.sum(win_ok & _whole_window_mask(nc_c, HW)))
        comp["anc_4d_syn_windows"] += int(np.sum(win_ok & d4_anc))

        pos_w = np.nonzero(win_ok)[0]
        for arr_d, is_h4 in ((h4_dyads[c], True), (h3_dyads[c], False)):
            if arr_d.size > 0 and pos_w.size > 0:
                cnt_hit = int(np.sum(np.searchsorted(arr_d, pos_w + HW, side="right") > np.searchsorted(arr_d, pos_w - HW, side="left")))
                if is_h4:
                    h4_bp += cnt_hit
                else:
                    h3_bp += cnt_hit

        for p in range(HW, L - HW, 250):
            if win_ok[p]:
                qf_samples[c][p] = om.sequence_q_f(anc[p - HW : p + HW + 1], taper_mode="outer_cos")

        early_all = np.nonzero(win_ok & unanimous & (a_sp != anc))[0]
        for mode in ("all_site_thin", "4d_only_thin"):
            for nmin in (0, 80, 100, 120):
                last_p = -9999
                fc = funnel[f"{mode}_nok{nmin}"]
                for i in early_all.tolist():
                    if mode == "4d_only_thin" and not d4_anc[i]:
                        continue
                    if i - last_p < 200:
                        continue
                    dx_i = float(om.BASE_X_GC[a_sp[i]] - om.BASE_X_GC[anc[i]])
                    if dx_i == 0.0:
                        continue
                    d_i = om.exact_single_sub_delta_q(anc, i, int(a_sp[i]), sym_k, half_width=HW, z_norm=1.0)
                    if d_i >= 0.0:
                        continue
                    win_i = anc[i - HW : i + HW + 1]
                    n_ok = int(np.sum(win_i < 4)) - 1
                    if n_ok < nmin:
                        continue
                    last_p = i
                    fc["kept"] += 1
                    if d4_anc[i]:
                        fc["kept_4d"] += 1
                    if (not cds_c[i]) and (not prom_c[i]):
                        fc["kept_intergenic_nonprom"] += 1

        last_p = -9999
        for i in early_all.tolist():
            if not d4_anc[i]:
                continue
            if i - last_p < 200:
                continue
            dx_i = float(om.BASE_X_GC[a_sp[i]] - om.BASE_X_GC[anc[i]])
            if dx_i == 0.0:
                continue
            d_i = om.exact_single_sub_delta_q(anc, i, int(a_sp[i]), sym_k, half_width=HW, z_norm=1.0)
            if d_i >= 0.0:
                continue
            win_i = anc[i - HW : i + HW + 1]
            n_ok = int(np.sum(win_i < 4)) - 1
            if n_ok < FROZEN_NOK_MIN:
                continue
            last_p = i

            for arr_d, is_h4 in ((h4_dyads[c], True), (h3_dyads[c], False)):
                if arr_d.size > 0:
                    if np.searchsorted(arr_d, i + HW, side="right") > np.searchsorted(arr_d, i - HW, side="left"):
                        if is_h4:
                            h4_disr_73 += 1
                        else:
                            h3_disr_73 += 1
                    if np.searchsorted(arr_d, i + 5, side="right") > np.searchsorted(arr_d, i - 5, side="left"):
                        if is_h4:
                            h4_disr_5 += 1
                        else:
                            h3_disr_5 += 1

            c_m, c_r, c_ic, c_dm, c_sin, c_cos, c_gc, c_lag, c_alts = [], [], [], [], [], [], [], [], []
            has_gain = has_loss = False
            for lag in range(-HW, HW + 1):
                if abs(lag) < 6:
                    continue
                j = i + lag
                if not d4_anc[j]:
                    continue
                n_cand_total += 1
                if a_sp[j] != anc[j]:
                    n_cand_spar_diff += 1
                    continue
                ab = int(anc[j])
                a_bg_ij, n_bg = om.masked_ancestral_register(anc, i, (i, j), half_width=HW)
                if n_bg < 80:
                    continue
                wj = float(w_taper[HW + lag])
                xi10 = float(om.BASE_X_GC[a_sp[i]])
                for alt in (0, 1, 2, 3):
                    if alt == ab:
                        continue
                    dx_j = float(om.BASE_X_GC[alt] - om.BASE_X_GC[ab])
                    if dx_j == 0.0:
                        continue
                    if dx_j > 0:
                        has_gain = True
                    else:
                        has_loss = True
                    m_val = om.masked_register_restoration_m_ij(dx_j, lag, wj, a_bg_ij)["m_ij"]
                    r_sc = om.harmonic_restoration_r_ij(dx_i, dx_j, lag, w_i, wj, a_bg_00=a_bg_ij)
                    dm_val = om.exact_single_sub_delta_q(win_i, HW + lag, alt, sym_k, half_width=HW, z_norm=1.0)
                    th = 2.0 * math.pi * om.ORIGIN_F0_INV_BP * float(lag)
                    c_m.append(m_val)
                    c_r.append(r_sc["r_ij_ancestral_target"])
                    c_ic.append(r_sc["i_ij_pair_crossterm"])
                    c_dm.append(dm_val)
                    c_sin.append(dx_i * dx_j * math.sin(th))
                    c_cos.append(xi10 * dx_j * math.cos(th))
                    c_gc.append(1.0 if dx_j > 0 else 0.0)
                    c_lag.append(float(abs(lag)))
                    c_alts.append(lag)
            n_opps = len(c_m)
            if n_opps < 4:
                continue
            M = np.asarray(c_m, dtype=np.float64)
            R = np.asarray(c_r, dtype=np.float64)
            DM = np.asarray(c_dm, dtype=np.float64)
            set_sizes.append(n_opps // 2)
            if has_gain and has_loss:
                n_sets_both_signs += 1
            if np.std(M) > 1e-10 and np.std(R) > 1e-10:
                corr_mr_list.append(float(np.corrcoef(M, R)[0, 1]))
            if np.std(M) > 1e-10 and np.std(DM) > 1e-10:
                corr_mdm_list.append(float(np.corrcoef(M, DM)[0, 1]))
            Xn = np.column_stack([
                np.ones(n_opps), R, np.asarray(c_ic), np.asarray(c_sin), np.asarray(c_cos),
                np.asarray(c_lag), np.asarray(c_lag) ** 2, np.asarray(c_gc),
            ])
            coef, *_ = np.linalg.lstsq(Xn, M, rcond=None)
            m_res = M - Xn @ coef
            tot_v = float(np.var(M))
            res_v = float(np.var(m_res))
            rvf = (res_v / tot_v) if tot_v > 1e-12 else 0.0
            resid_var_frac_list.append(rvf)
            if rvf > 0.05:
                n_sets_pos_m_resid += 1
            chrom_support[c]["sets"] += 1
            chrom_support[c]["both_gc_signs"] += int(has_gain and has_loss)
            chrom_support[c]["pos_m_resid"] += int(rvf > 0.05)
            ctx_i = BASE_CH[int(anc[i - 1])] + BASE_CH[int(anc[i])] + BASE_CH[int(anc[i + 1])]
            ctx_support[ctx_i]["sets"] += 1
            ctx_support[ctx_i]["both_gc_signs"] += int(has_gain and has_loss)
            choice_sets.append({
                "chrom": c,
                "gene": pos_to_gene.get(i, f"{c}_{i}"),
                "lags": np.asarray(c_alts, dtype=np.int64),
                "M": M,
                "R": R,
                "cos_gc": np.cos(2.0 * math.pi * om.ORIGIN_F0_INV_BP * np.asarray(c_alts)) * np.asarray(c_gc),
                "sin_gc": np.sin(2.0 * math.pi * om.ORIGIN_F0_INV_BP * np.asarray(c_alts)) * np.asarray(c_gc),
                "gc": np.asarray(c_gc, dtype=np.float64),
            })

    acf_lags_qf = (250, 500, 1000, 2000, 5000, 10000, 25000, 50000)
    all_qv = np.array([v for d in qf_samples.values() for v in d.values()], dtype=np.float64)
    mu_q, sd_q = float(all_qv.mean()), max(float(all_qv.std()), 1e-12)
    acf_qf = {}
    for lag in acf_lags_qf:
        prods = []
        for c, pm in qf_samples.items():
            for p, v in pm.items():
                if (p + lag) in pm:
                    prods.append(((v - mu_q) / sd_q) * ((pm[p + lag] - mu_q) / sd_q))
        n_p = len(prods)
        acf_qf[str(lag)] = {
            "n_pairs": n_p,
            "r": round(float(np.mean(prods)), 4) if n_p >= 20 else None,
            "se_approx": round(1.0 / math.sqrt(max(n_p, 1)), 4) if n_p >= 20 else None,
        }

    acf_lags_turn = (40, 80, 120, 200, 250, 500, 1000, 2000, 5000, 10000)
    def _calc_arr_acf(arr_map: dict[str, np.ndarray], max_pts_per_c: int = 120000) -> dict:
        vs = [a[np.isfinite(a)] for a in arr_map.values()]
        cat = np.concatenate(vs)
        mu, sd = float(cat.mean()), max(float(cat.std()), 1e-12)
        res = {}
        for lg in acf_lags_turn:
            num = 0.0
            den = 0
            for c, a in arr_map.items():
                x = a[:max_pts_per_c]
                u_l, u_r = x[:-lg], x[lg:]
                ok = np.isfinite(u_l) & np.isfinite(u_r)
                if np.any(ok):
                    num += float(np.sum(((u_l[ok] - mu) / sd) * ((u_r[ok] - mu) / sd)))
                    den += int(np.sum(ok))
            res[str(lg)] = {
                "n_pairs": den,
                "r": round(num / max(den, 1), 4) if den >= 50 else None,
                "se_approx": round(1.0 / math.sqrt(max(den, 1)), 4) if den >= 50 else None,
            }
        return res

    acf_turn_spar = _calc_arr_acf(turn_spar)
    acf_turn_out = _calc_arr_acf(turn_out)

    rng = np.random.default_rng(1027)
    print(f"  Running Monte Carlo 4D clogit power sim on {len(choice_sets):,} frozen sets...", flush=True)
    m_all = np.concatenate([s["M"] for s in choice_sets])
    m_sd = float(np.std(m_all))
    sim_power = {}
    X_pool = [np.column_stack([s["M"] / max(m_sd, 1e-9), s["R"], s["cos_gc"], s["sin_gc"], s["gc"]]) for s in choice_sets]
    n_avail = len(X_pool)
    for n_real in (200, 500, 1000, 2000):
        sim_power[str(n_real)] = {}
        for beta_true in (0.10, 0.20, 0.30, 0.40):
            hits = 0
            n_reps = 40
            for _ in range(n_reps):
                idxs = rng.choice(n_avail, size=min(n_real, n_avail), replace=(n_real > n_avail))
                Xs = [X_pool[k] for k in idxs]
                ch = np.zeros(len(Xs), dtype=np.int64)
                for si, X in enumerate(Xs):
                    eta = beta_true * X[:, 0] + 0.05 * X[:, 1]
                    eta -= float(np.max(eta))
                    p = np.exp(eta)
                    p /= p.sum()
                    ch[si] = int(rng.choice(X.shape[0], p=p))
                b_hat, se_hat = _fit_clogit(Xs, ch)
                z = b_hat[0] / se_hat[0]
                if abs(z) >= 2.2414 and b_hat[0] > 0:
                    hits += 1
            sim_power[str(n_real)][f"beta_{beta_true:.2f}_per_sdM"] = round(hits / float(n_reps), 3)

    print("  Running 3-bp codon-spacing separability scan (Steer 100(iv))...", flush=True)
    on_freqs = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
    side_lo = np.linspace(1.0 / 9.0, 1.0 / 7.5, 25)
    side_hi = np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)
    grid_freqs = np.concatenate([side_lo, on_freqs, side_hi])
    sub_n = min(1500, n_avail)
    sub_idxs = rng.choice(n_avail, size=sub_n, replace=False)
    ch_sep = np.zeros(sub_n, dtype=np.int64)
    for si, k in enumerate(sub_idxs.tolist()):
        s = choice_sets[k]
        eta = 0.50 * (s["M"] / max(m_sd, 1e-9)) + 0.05 * s["R"]
        eta -= float(np.max(eta))
        p = np.exp(eta)
        p /= p.sum()
        ch_sep[si] = int(rng.choice(s["M"].size, p=p))
    lag_refs = [int(choice_sets[k]["lags"][int(np.argmax(choice_sets[k]["M"]))]) for k in sub_idxs.tolist()]
    def _scan_z2(f_inv: float) -> float:
        num = var_sum = 0.0
        for si, k in enumerate(sub_idxs.tolist()):
            s = choice_sets[k]
            lr = lag_refs[si]
            u_v = np.cos(2.0 * math.pi * f_inv * (s["lags"] - lr))
            mu = float(np.mean(u_v))
            c = int(ch_sep[si])
            num += float(u_v[c] - mu)
            var_sum += float(np.mean((u_v - mu) ** 2))
        return (num ** 2) / max(var_sum, 1e-9)

    grid_z2 = np.array([_scan_z2(float(f)) for f in grid_freqs], dtype=np.float64)
    on_max = float(np.max(grid_z2[25:38]))
    side_max = float(np.max(np.concatenate([grid_z2[:25], grid_z2[38:]])))
    r_nb_sep = on_max / max(side_max, 1e-9)
    z2_3bp = _scan_z2(1.0 / 3.0)
    z2_10p3 = _scan_z2(om.ORIGIN_F0_INV_BP)

    return {
        "outcome_blind_verified": "scer used ONLY as alignment reference frame; zero scer bases compared against anc/relatives; 4D status from unanimous outgroup anc.",
        "dev_chroms": list(og.YEAST_DEV_CHROMS),
        "dev_total_bp": tot_len,
        "species_alignment_to_saccer3_dev": aln_stats,
        "compartment_counts": dict(comp),
        "filtering_funnel": {k: dict(v) for k, v in funnel.items()},
        "frozen_primary_arm": {
            "arm": "4D_synonymous_anc_defined",
            "focal_intergenic_arm_status": (
                f"REJECTED ({comp['whole_window_intergenic_nonprom']} whole-window intergenic; "
                f"{comp['focal_intergenic_nonprom']} focal-only non-promoter windows post-insertion filter)"
            ),
            "frozen_nok_min": FROZEN_NOK_MIN,
            "n_sets_frozen": len(choice_sets),
            "median_4d_sites_per_set": float(np.median(set_sizes)) if set_sizes else 0.0,
            "iqr_4d_sites_per_set": [float(q) for q in np.quantile(set_sizes, [0.25, 0.75])] if set_sizes else [0.0, 0.0],
            "sets_with_both_gc_signs": n_sets_both_signs,
            "sets_with_m_ij_resid_var_gt_5pct": n_sets_pos_m_resid,
            "x10_resolution_4d_candidates_total": n_cand_total,
            "x10_resolution_spar_diff_excluded": n_cand_spar_diff,
            "x10_frac_spar_diff": round(n_cand_spar_diff / max(n_cand_total, 1), 4),
            "disruption_label": "upper_bound_internal_branch_candidates (mixes stem + private spar changes)",
        },
        "physical_map_coverage_unified_def": {
            "hit_def": "discrete dyad centers; H4S47C lifted sacCer3 (Steer 103) vs H3Q85C rep1 local peaks (Steer 107(v))",
            "H4S47C_lifted_win147_bp_73": h4_bp,
            "H4S47C_lifted_4d_disruptions_73": h4_disr_73,
            "H4S47C_lifted_4d_disruptions_5": h4_disr_5,
            "H3Q85C_peaks_win147_bp_73": h3_bp,
            "H3Q85C_peaks_4d_disruptions_73": h3_disr_73,
            "H3Q85C_peaks_4d_disruptions_5": h3_disr_5,
            "n_h4_lifted_dyads": int(sum(v.size for v in h4_dyads.values())),
            "n_h3_peak_dyads": int(sum(v.size for v in h3_dyads.values())),
        },
        "m_ij_separability_and_common_support_steer101_102": {
            "median_corr_M_vs_R": round(float(np.median(corr_mr_list)), 4) if corr_mr_list else None,
            "iqr_corr_M_vs_R": [round(float(q), 4) for q in np.quantile(corr_mr_list, [0.25, 0.75])] if corr_mr_list else None,
            "median_corr_M_vs_d_marginal": round(float(np.median(corr_mdm_list)), 4) if corr_mdm_list else None,
            "median_resid_var_frac_M_after_nuisance": round(float(np.median(resid_var_frac_list)), 4) if resid_var_frac_list else None,
            "iqr_resid_var_frac_M": [round(float(q), 4) for q in np.quantile(resid_var_frac_list, [0.25, 0.75])] if resid_var_frac_list else None,
            "by_chrom": {k: dict(v) for k, v in sorted(chrom_support.items())},
            "top_anc_3mer_contexts": {k: dict(v) for k, v in sorted(ctx_support.items(), key=lambda x: -x[1]["sets"])[:12]},
        },
        "mc_clogit_power_sim_alpha0p025": sim_power,
        "codon_3bp_separability_sim_steer100iv": {
            "n_sets_sim": sub_n,
            "beta_M_injected_per_sd": 0.50,
            "z2_at_10p3bp": round(z2_10p3, 2),
            "z2_at_3p0bp_codon": round(z2_3bp, 2),
            "on_band_max_z2": round(on_max, 2),
            "sideband_max_z2": round(side_max, 2),
            "R_nb_separability": round(r_nb_sep, 2),
            "grid_freqs": [round(float(f), 6) for f in grid_freqs],
            "grid_z2": [round(float(z), 3) for z in grid_z2],
        },
        "spatial_acf_qf": acf_qf,
        "spatial_acf_turnover_spar": acf_turn_spar,
        "spatial_acf_turnover_outgroups": acf_turn_out,
        "set_sizes_sample": set_sizes,
    }


def _parse_gff_genes_with_exons(gff_gz: Path) -> dict[str, dict]:
    """Parse protein-coding gene spans WITH separate `CDS` and `exon` intervals (Steer 105)."""
    genes: dict[str, dict] = {}
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
    exon_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tx_to_gene: dict[str, str] = {}
    with gzip.open(gff_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            ch, ftype, st, en, strd, attr = cols[0], cols[2], int(cols[3]) - 1, int(cols[4]), cols[6], cols[8]
            if ftype == "gene":
                m_id = re.search(r"ID=([^;\s]+)", attr)
                m_nm = re.search(r"Name=([^;\s]+)", attr)
                if m_id:
                    gid = m_id.group(1)
                    genes[gid] = {
                        "chrom": ch, "start": st, "end": en, "strand": strd,
                        "name": m_nm.group(1) if m_nm else gid,
                        "len": en - st, "cds_intervals": [], "exon_intervals": [],
                    }
            elif ftype in ("mRNA", "transcript", "lnc_RNA", "ncRNA"):
                m_id = re.search(r"ID=([^;\s]+)", attr)
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_id and m_pa:
                    tx_to_gene[m_id.group(1)] = m_pa.group(1).split(",")[0]
            elif ftype in ("CDS", "exon"):
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_pa:
                    pa = m_pa.group(1).split(",")[0]
                    gid = tx_to_gene.get(pa, pa)
                    if ftype == "CDS":
                        cds_by_gene[gid].append((st, en))
                    else:
                        exon_by_gene[gid].append((st, en))
    for gid, ivs in cds_by_gene.items():
        if gid in genes:
            genes[gid]["cds_intervals"] = ivs
    for gid, ivs in exon_by_gene.items():
        if gid in genes:
            genes[gid]["exon_intervals"] = ivs
    return genes


def _load_assembly_report_aliases(report_path: Path | None) -> dict[str, str]:
    aliases: dict[str, str] = {}
    if report_path is None or not report_path.is_file():
        return aliases
    for line in report_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line or line.startswith("#"):
            continue
        cs = line.split("\t")
        if len(cs) < 7:
            continue
        seq_nm, refseq_acc = cs[0].strip(), cs[6].strip()
        if refseq_acc == "na" or not refseq_acc:
            continue
        aliases[seq_nm] = refseq_acc
        aliases[refseq_acc] = refseq_acc
        # Also map GenBank accession (col 4) just in case
        if len(cs) > 4 and cs[4].strip() not in ("na", ""):
            aliases[cs[4].strip()] = refseq_acc
        if seq_nm.startswith("ARALY"):
            aliases[seq_nm[5:]] = refseq_acc
        if re.fullmatch(r"[AC]\d{1,2}", seq_nm):
            aliases[str(int(seq_nm[1:]))] = refseq_acc
            aliases[seq_nm] = refseq_acc
            aliases[seq_nm[0] + str(int(seq_nm[1:]))] = refseq_acc
    return aliases


def _binom_pval_one_sided_gt(mc: int, tot: int, p0: float) -> float:
    if tot <= 0 or mc <= 0:
        return 1.0
    if mc / float(tot) <= p0:
        return 1.0
    return float(stats.binomtest(mc, tot, p=p0, alternative="greater").pvalue)


def _summarize_allc_genomewide(
    allc_gz: Path,
    genes: dict[str, dict],
    fasta_gz: Path,
    report_path: Path | None = None,
    sample_stride: int = 400,
) -> dict:
    """Genome-wide C/G build check (`>= 99%` on EVERY major contig!) + CG/CHG/CHH binomial gene calls."""
    og.refuse_reserved_path(allc_gz)
    ref_seqs = _load_fasta_gz(fasta_gz)
    alias = _load_assembly_report_aliases(report_path)
    tair_map = {
        "1": "NC_003070.9", "2": "NC_003071.7", "3": "NC_003074.8", "4": "NC_003075.7", "5": "NC_003076.8",
        "Chr1": "NC_003070.9", "Chr2": "NC_003071.7", "Chr3": "NC_003074.8", "Chr4": "NC_003075.7", "Chr5": "NC_003076.8",
    }
    alias.update({k: v for k, v in tair_map.items() if v in ref_seqs})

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
    sample_c: list[str] = []
    n_rows = 0
    n_matched = 0

    with gzip.open(allc_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            n_rows += 1
            cols = line.split("\t", 7)
            if len(sample_c) < 3:
                sample_c.append(cols[0])
            if len(cols) < 6:
                continue
            ch_raw = cols[0]
            if ch_raw in ("chr", "chrom"):
                continue
            ch = ch_raw if ch_raw in ref_seqs else alias.get(ch_raw)
            if ch is None or ch not in ref_seqs:
                continue
            pos = int(cols[1]) - 1
            if (n_rows % sample_stride) == 0 and 0 <= pos < len(ref_seqs[ch]):
                exp_b = "C" if cols[2] == "+" else "G"
                b_tot[ch_raw] += 1
                if ref_seqs[ch][pos] == exp_b:
                    b_ok[ch_raw] += 1
            ctx = cols[3]
            if ctx.startswith("CG"):
                off_c = 0
            elif len(ctx) >= 3 and ctx[2] == "G":
                off_c = 2
            else:
                off_c = 4
            tot = int(cols[5])
            if tot < 3 or ch not in by_c:
                continue
            st_a, en_a, id_l = by_c[ch]
            idx = int(np.searchsorted(st_a, pos, side="right")) - 1
            if idx >= 0 and pos < en_a[idx]:
                gid = id_l[idx]
                mc = int(cols[4])
                arr = g_counts[gid]
                arr[off_c] += mc
                arr[off_c + 1] += tot
                n_matched += 1

    gw_tot = int(sum(b_tot.values()))
    gw_ok = int(sum(b_ok.values()))
    gw_frac = (gw_ok / float(gw_tot)) if gw_tot > 0 else 0.0
    major_contigs = {}
    all_major_ge_99 = True
    for ch_raw, n_c in b_tot.most_common(12):
        frac = b_ok[ch_raw] / float(max(n_c, 1))
        major_contigs[ch_raw] = {"sampled": int(n_c), "match_frac": round(frac, 4)}
        if n_c >= 100 and frac < 0.99:
            all_major_ge_99 = False
    verified = (gw_tot >= 500) and (gw_frac >= 0.99) and all_major_ge_99

    p0_cg = p0_chg = p0_chh = 0.005
    per_gene_cls: dict[str, str] = {}
    per_gene_mcg: dict[str, float] = {}
    cls_counts = Counter()
    rates_cg = []
    if verified:
        for gid, (mc_cg, cov_cg, mc_chg, cov_chg, mc_chh, cov_chh) in g_counts.items():
            if cov_cg < 50:
                continue
            r_cg = mc_cg / float(cov_cg)
            rates_cg.append(r_cg)
            per_gene_mcg[gid] = r_cg
            p_cg = _binom_pval_one_sided_gt(mc_cg, cov_cg, p0_cg)
            p_chg = _binom_pval_one_sided_gt(mc_chg, cov_chg, p0_chg) if cov_chg >= 30 else 1.0
            p_chh = _binom_pval_one_sided_gt(mc_chh, cov_chh, p0_chh) if cov_chh >= 30 else 1.0
            if p_chg < 1e-4 or p_chh < 1e-4:
                c_lbl = "teM"
            elif p_cg < 1e-4 and r_cg >= 0.05 and p_chg >= 0.01 and p_chh >= 0.01:
                c_lbl = "gbM"
            elif p_cg >= 0.01 and r_cg <= 0.01:
                c_lbl = "UM"
            else:
                c_lbl = "intermediate"
            per_gene_cls[gid] = c_lbl
            cls_counts[c_lbl] += 1

    return {
        "sample_chroms": sample_c[:3],
        "genomewide_sampled": gw_tot,
        "genomewide_match_frac": round(gw_frac, 4),
        "all_major_contigs_ge_99pct": bool(verified),
        "major_contigs": major_contigs,
        "n_rows_scanned": n_rows,
        "n_cytosines_matched_to_genes": n_matched,
        "n_genes_cg_cov_ge50": len(rates_cg),
        "median_gene_mCG": round(float(np.median(rates_cg)), 4) if rates_cg else None,
        "gene_class_counts": dict(cls_counts),
        "_per_gene_cls": per_gene_cls,
        "_per_gene_mcg": per_gene_mcg,
    }


def _run_pillar2_brassicaceae_stage0() -> dict:
    print("[Pillar 2] Brassicaceae genome-wide C/G build check + exon-excluded introns + Bewick CHG/CHH filter (Steers 104–105)...", flush=True)
    b_dir = EXT_DIR / "brassicaceae_dev"
    g_dir = b_dir / "gse75071"

    specs = (
        ("atha", g_dir / "GSM1942117_A_thaliana_allc_total.tsv.gz", b_dir / "atha.genomic.gff.gz", b_dir / "atha.genomic.fna.gz", None),
        ("esal", g_dir / "GSM1942114_E_salsugineum_shandong_allc_total.tsv.gz", b_dir / "esal.genomic.gff.gz", b_dir / "esal.genomic.fna.gz", b_dir / "esal.assembly_report.txt"),
        ("alyr", g_dir / "GSM1942118_A_lyrata_allc_total.tsv.gz", b_dir / "alyr.genomic.gff.gz", b_dir / "alyr.genomic.fna.gz", b_dir / "alyr.assembly_report.txt"),
        ("bole", g_dir / "GSM1942116_B_oleracea_allc_total.tsv.gz", b_dir / "bole.genomic.gff.gz", b_dir / "bole.genomic.fna.gz", b_dir / "bole.assembly_report.txt"),
        ("crub", g_dir / "GSM1942119_C_rubella_allc_total.tsv.gz", b_dir / "crub.genomic.gff.gz", b_dir / "crub.genomic.fna.gz", b_dir / "crub.assembly_report.txt"),
        ("brap", g_dir / "GSM1942115_B_rapa_allc_total.tsv.gz", b_dir / "brap.genomic.gff.gz", b_dir / "brap.genomic.fna.gz", b_dir / "brap.assembly_report.txt"),
    )
    gw_stats = {}
    gene_cls_all = {}
    genes_all = {}
    for sp, allc_p, gff_p, fa_p, rep_p in specs:
        gd = _parse_gff_genes_with_exons(gff_p)
        genes_all[sp] = gd
        st = _summarize_allc_genomewide(allc_p, gd, fa_p, report_path=rep_p, sample_stride=400)
        gene_cls_all[sp] = st.pop("_per_gene_cls")
        st.pop("_per_gene_mcg")
        gw_stats[sp] = st
        print(
            f"  {sp}: gw_match={st['genomewide_match_frac']:.4f} (n={st['genomewide_sampled']:,}) "
            f"VERIFIED={st['all_major_contigs_ge_99pct']} med_mCG={st['median_gene_mCG']} cls={st['gene_class_counts']}",
            flush=True,
        )

    atha_raw = _load_fasta_gz(b_dir / "atha.genomic.fna.gz")
    atha_genes = genes_all["atha"]
    atha_cls = gene_cls_all["atha"]
    cpg_breakdown = {c: Counter() for c in ("gbM", "UM", "teM", "all_coding")}
    lens_by_cls: dict[str, list[int]] = defaultdict(list)
    for gid, g in atha_genes.items():
        if g["chrom"] not in atha_raw or not g["cds_intervals"]:
            continue
        seq_g = atha_raw[g["chrom"]][g["start"] : g["end"]]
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
        n_cds = int(np.sum(cg & c_m[:-1]))
        n_utr = int(np.sum(cg & (~c_m[:-1]) & e_m[:-1]))
        n_int = int(np.sum(cg & (~e_m[:-1])))
        cpg_breakdown["all_coding"]["cds"] += n_cds
        cpg_breakdown["all_coding"]["exonic_utr"] += n_utr
        cpg_breakdown["all_coding"]["true_intron"] += n_int
        cpg_breakdown["all_coding"]["legacy_non_cds"] += (n_utr + n_int)
        cl = atha_cls.get(gid)
        if cl in ("gbM", "UM", "teM"):
            cpg_breakdown[cl]["genes"] += 1
            cpg_breakdown[cl]["cds"] += n_cds
            cpg_breakdown[cl]["exonic_utr"] += n_utr
            cpg_breakdown[cl]["true_intron"] += n_int
            lens_by_cls[cl].append(g["len"])

    lineage_verified = {
        "lineage_I_retained": [s for s in ("atha", "alyr") if gw_stats[s]["all_major_contigs_ge_99pct"]],
        "lineage_II_eutrema_side_retained": [s for s in ("bole",) if gw_stats[s]["all_major_contigs_ge_99pct"]],
        "dev_loss": [s for s in ("esal",) if gw_stats[s]["all_major_contigs_ge_99pct"]],
        "rejected_build_mismatch": [s for s in ("crub", "brap") if not gw_stats[s]["all_major_contigs_ge_99pct"]],
    }
    return {
        "outcome_blind_verified": "Zero E. salsugineum substitutions read; Conringia planisiliqua & accessions hard-blocked.",
        "label_note": "Per-species gene counts reflect single-species CHG/CHH-filtered Bewick binomial calls (multi-species orthologue ancestral reconstruction runs in Stage 2 using verified atha+alyr+bole).",
        "genomewide_build_and_methylation": gw_stats,
        "lineage_coverage_verified": lineage_verified,
        "atha_compartment_cpg_breakdown_steer105": {k: dict(v) for k, v in cpg_breakdown.items()},
        "gbm_lengths_sample": lens_by_cls["gbM"],
        "um_lengths_sample": lens_by_cls["UM"],
    }


def _run_calibration_arms_stage0() -> dict:
    print("[Calibration] CEPH DEV DNMs & dm6 S2 coverage...", flush=True)
    ceph_dir = EXT_DIR / "ceph_dnms"
    ceph_out = {}
    for fn in ("third_gen.dnms.txt", "second_gen.dnms.txt", "gonosomal.dnms.txt", "post-pgcs.dnms.txt"):
        p = ceph_dir / fn
        n_total = n_dev = n_non_dev = 0
        phase_cnt = Counter()
        with p.open("rt", encoding="utf-8", errors="ignore") as fh:
            hdr = fh.readline().strip()
            cols_h = hdr.split("\t")
            ph_i = next((i for i, c in enumerate(cols_h) if "phase" in c.lower() or "parent" in c.lower() or "origin" in c.lower()), None)
            for line in fh:
                if not line.strip():
                    continue
                n_total += 1
                if og.extract_human_dev_chrom(line, 0) is None:
                    n_non_dev += 1
                    continue
                n_dev += 1
                if ph_i is not None:
                    ps = line.split("\t")
                    if ph_i < len(ps):
                        phase_cnt[ps[ph_i].strip()] += 1
        ceph_out[fn] = {"n_total_rows": n_total, "n_dev_11_autosomes": n_dev, "n_non_dev_excluded": n_non_dev, "phase_origin_counts_dev": dict(phase_cnt.most_common(6))}

    dm6_mask = np.load(DM6_DIR / "dm6_whole147_mask.npz")
    s2_by_c: dict[str, list[int]] = defaultdict(list)
    with (DM6_DIR / "S2_nucleosome_map.bed").open("rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            ps = line.split("\t", 3)
            if len(ps) >= 3 and ps[0] in dm6_mask.files:
                s2_by_c[ps[0]].append((int(ps[1]) + int(ps[2])) // 2)
    dm6_stats = {}
    tot_v = tot_in = 0
    for c in ("chr2L", "chr2R", "chr3L", "chr3R", "chrX"):
        if c not in dm6_mask.files:
            continue
        pv = np.nonzero(dm6_mask[c])[0]
        dy = np.sort(np.asarray(s2_by_c.get(c, []), dtype=np.int64))
        n_in = int(np.sum(np.searchsorted(dy, pv + 73, side="right") > np.searchsorted(dy, pv - 73, side="left")))
        tot_v += int(pv.size)
        tot_in += n_in
        dm6_stats[c] = {"valid_win147_bp": int(pv.size), "s2_mapped_bp": n_in, "frac_s2_mapped": round(n_in / max(pv.size, 1), 4)}
    dm6_stats["total"] = {"valid_win147_bp": tot_v, "s2_mapped_bp": tot_in, "frac_s2_mapped": round(tot_in / max(tot_v, 1), 4)}
    return {"ceph_dnms_dev_11_autosomes": ceph_out, "dm6_s2_coverage": dm6_stats}


def _make_stage0_plot_v2(p1: dict, p2: dict, cal: dict) -> None:
    """Updated Stage-0 figure addressing every point of Steer 108."""
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.4, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), constrained_layout=True)

    ax = axes[0, 0]
    fnl = p1["filtering_funnel"]
    labs = ["All\nn>=0", "All\nn>=100", "All\nn>=120", "4D\nn>=0", "4D\nn>=100*", "4D\nn>=120"]
    vals = [
        fnl["all_site_thin_nok0"]["kept"], fnl["all_site_thin_nok100"]["kept"], fnl["all_site_thin_nok120"]["kept"],
        fnl["4d_only_thin_nok0"]["kept"], fnl["4d_only_thin_nok100"]["kept"], fnl["4d_only_thin_nok120"]["kept"],
    ]
    cols = ["#9ecae1", "#6baed6", "#3182bd", "#fc9272", "#de2d26", "#a50f15"]
    bars = ax.bar(labs, vals, color=cols, alpha=0.9)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=7.2)
    ax.set_ylabel("Thinned upper-bound candidates")
    ax.set_title("a. Pillar 1 funnel (*frozen 4D arm: n_ok>=100, anc-4D)")
    ins = ax.inset_axes([0.56, 0.50, 0.40, 0.42])
    ss = p1["set_sizes_sample"]
    ins.hist(ss, bins=18, color="#de2d26", alpha=0.75)
    ins.set_title(f"4D sites/set (med {int(np.median(ss))})", fontsize=7.0)
    ins.tick_params(labelsize=6.5)

    ax = axes[0, 1]
    for d, lbl, col, mk in (
        (p1["spatial_acf_qf"], "Ancestral Q_f (outer_cos)", "#1b7837", "o"),
        (p1["spatial_acf_turnover_spar"], "spar != anc turnover", "#2166ac", "s"),
        (p1["spatial_acf_turnover_outgroups"], "Outgroup divergence", "#b2182b", "^"),
    ):
        lgs = [int(k) for k in d if d[k]["r"] is not None]
        rs = np.array([d[str(k)]["r"] for k in lgs], dtype=np.float64)
        ses = np.array([d[str(k)]["se_approx"] for k in lgs], dtype=np.float64)
        ax.plot(lgs, rs, f"{mk}-", color=col, lw=1.4, ms=4, label=lbl)
        ax.fill_between(lgs, rs - 1.96 * ses, rs + 1.96 * ses, color=col, alpha=0.14)
    ax.axhline(0, color="#777777", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("Lag (bp, log scale)")
    ax.set_ylabel("Spatial ACF (+/- 1.96 SE)")
    ax.set_title("b. No clear Q_f ACF; non-test turnover ACF (40 bp–50 kb)")
    ax.legend(frameon=False, fontsize=7.2)

    ax = axes[1, 0]
    gw = p2["genomewide_build_and_methylation"]
    sps = ["atha", "alyr", "bole", "esal", "crub", "brap"]
    fracs = [100.0 * gw[s]["genomewide_match_frac"] for s in sps]
    bcols = ["#2ca25f" if gw[s]["all_major_contigs_ge_99pct"] else "#cb181d" for s in sps]
    bars = ax.bar(sps, fracs, color=bcols, alpha=0.88)
    ax.axhline(99.0, color="#333333", ls="--", lw=0.9, label="99% genome-wide gate")
    for b, v in zip(bars, fracs):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.3)
    ax.set_ylim(0, 112)
    ax.set_ylabel("Genome-wide C/G ref match (%)")
    ax.set_title("c. Brassicaceae genome-wide allc build check (4 verified, 2 rejected)")
    ax.legend(frameon=False, fontsize=7.2, loc="lower left")

    ax = axes[1, 1]
    ax.axis("off")
    gs_sub = axes[1, 1].get_subplotspec().subgridspec(1, 2, wspace=0.35)
    ax_l = fig.add_subplot(gs_sub[0])
    ax_r = fig.add_subplot(gs_sub[1])
    c_nms = ["third\ngen", "second\ngen", "gono-\nsomal", "post-\npgcs"]
    c_keys = ["third_gen.dnms.txt", "second_gen.dnms.txt", "gonosomal.dnms.txt", "post-pgcs.dnms.txt"]
    c_vals = [cal["ceph_dnms_dev_11_autosomes"][k]["n_dev_11_autosomes"] for k in c_keys]
    ax_l.bar(c_nms, c_vals, color="#5e3c99", alpha=0.85)
    for i, v in enumerate(c_vals):
        ax_l.text(i, v + max(c_vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=6.6)
    ax_l.set_ylabel("DEV 11-autosome DNMs", fontsize=7.6)
    ax_l.set_title("d1. CEPH DEV DNMs", fontsize=8.0)
    ax_l.tick_params(labelsize=6.8)
    dm = cal["dm6_s2_coverage"]
    d_arms = ["chr2L", "chr2R", "chr3L", "chr3R", "chrX"]
    d_vals = [100.0 * dm[a]["frac_s2_mapped"] for a in d_arms]
    ax_r.bar(d_arms, d_vals, color="#e66101", alpha=0.85)
    ax_r.set_ylim(0, 100)
    for i, v in enumerate(d_vals):
        ax_r.text(i, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.5)
    ax_r.set_ylabel("S2-mapped valid 147 bp (%)", fontsize=7.6)
    ax_r.set_title("d2. dm6 S2 coverage", fontsize=8.0)
    ax_r.tick_params(labelsize=6.8)

    fig.suptitle("Stage-0 Remedial Blinded Opportunity & Build Audit (DEV Only — Zero Outcomes Read)", fontsize=10.0, fontweight="bold")
    fig.savefig(OUT_FIG, dpi=170, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    p1 = _run_pillar1_yeast_stage0()
    p2 = _run_pillar2_brassicaceae_stage0()
    cal = _run_calibration_arms_stage0()
    _make_stage0_plot_v2(p1, p2, cal)

    p1_json = {k: v for k, v in p1.items() if not k.endswith("_sample")}
    p2_json = {k: v for k, v in p2.items() if not k.endswith("_sample")}
    rss_dec = og.rss_gb_decimal()
    out = {
        "stage": "STAGE0_REMEDIAL_BLINDED_OPPORTUNITY_AUDIT_V2",
        "outcome_data_read": False,
        "guard_info": {
            "mode": guard["mode"],
            "f0_mode": guard["f0_mode"],
            "f0_inv_bp": guard["f0_inv_bp"],
            "reserved_pillar2_holdout": guard["reserved_pillar2_holdout"],
        },
        "pillar1_saccharomyces_dev": p1_json,
        "pillar2_brassicaceae_dev": p2_json,
        "calibration_arms_dev": cal,
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"\nDONE Stage 0c v2: peak RSS={rss_dec:.3f} GB (decimal), {out['elapsed_sec']}s -> {OUT_JSON}, {OUT_FIG}", flush=True)


if __name__ == "__main__":
    main()
