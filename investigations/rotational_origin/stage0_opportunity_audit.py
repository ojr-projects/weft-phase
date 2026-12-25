"""Stage 0c — Blinded Opportunity, Disagreement & Empirical Power Audit (`DEV` Only).

STRICT OUTCOME BLINDNESS:
  - Pillar 1 (*Saccharomyces* `DEV` 8 chroms): uses `sacCer3_dev.fa.gz` strictly for synteny
    coordinates & GFF compartmentalization; **withholds `scer` sequences** when calling
    ancestral bases (`{smik, sjur, skud, suva}`), early disruptions (internal-branch proxies
    using `spar != anc`), and candidate second-step `(j, b_j)` opportunities (`j != i`).
    ZERO descendant `scer` substitution outcomes are read or counted!
  - Pillar 2 (Brassicaceae `DEV` — *Eutrema salsugineum* transition): computes ancestral `gbM`
    status strictly from retained species (`A. thaliana`, `A. lyrata`, `C. rubella`, `B. rapa`);
    checks *E. salsugineum* `mCG` demethylation exposure only (zero *Eutrema* substitution
    outcomes counted!). *Conringia planisiliqua* is hard-blocked by `origin_guard.py`.
  - Calibration arms (`DEV` only): tabulates open `CEPH` 3-gen phased DNM counts on the
    11 human `DEV` autosomes and `dm6` S2-mapped vs unmapped neutral window counts.

Outputs:
  - `results/origin_stage0_opportunity_audit.json`
  - `results/fig_origin_stage0_opportunities.png`
"""
from __future__ import annotations

import gzip
import json
import math
import re
import resource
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
YEAST_H4S47C_DEV = REPO_ROOT / "data/staged/yeast_gse36063_dev_dyads.tsv.gz"
DM6_DIR = Path("/home/oliver/data/weft_phase_ext/dm6")


def _rss_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024.0 * 1024.0)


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
                if chrom_filter is not None:
                    nm_f = chrom_filter(nm)
                    cur = nm_f
                else:
                    cur = nm
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None:
            out[cur] = "".join(buf)
    return out


_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _align_species_to_dev_ref(ref_gz: Path, qry_gz: Path, ref_seqs: dict[str, np.ndarray], preset: str = "asm20") -> dict[str, np.ndarray]:
    """Map `qry_gz` against `ref_gz` (`minimap2 -ax preset --eqx --secondary=no`) and return 1-to-1 base arrays.

    Returns `{chrom: uint8[len(ref)]}` with `4` for unaligned/indel/ambiguous positions.
    """
    og.refuse_reserved_path(ref_gz)
    og.refuse_reserved_path(qry_gz)
    qry_raw = _load_fasta_gz(qry_gz)
    out = {c: np.full(s.size, 4, dtype=np.uint8) for c, s in ref_seqs.items()}
    cov = {c: np.zeros(s.size, dtype=np.uint8) for c, s in ref_seqs.items()}

    proc = subprocess.Popen(
        [
            MINIMAP2, "-a", "--eqx", "--secondary=no", "-Y", "-t", "8",
            "-k", "11", "-w", "4", "-A", "2", "-B", "4", "-O", "4,24", "-E", "2,1",
            "-s", "60", "-m", "40", "-z", "600,200",
            str(ref_gz), str(qry_gz),
        ],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, encoding="ascii", errors="ignore",
    )
    assert_ok = proc.stdout is not None
    if not assert_ok:
        raise RuntimeError("minimap2 stdout pipe unavailable")
    try:
        for line in proc.stdout:
            if not line or line[0] == "@":
                continue
            cols = line.split("\t", 11)
            if len(cols) < 10:
                continue
            flag = int(cols[1])
            if flag & (0x4 | 0x100):  # skip unmapped & secondary; KEEP 0x800 supplementary syntenic blocks!
                continue
            mapq = int(cols[4])
            if mapq < 20:
                continue
            rname = cols[2]
            if rname not in out:
                continue
            qname = cols[0]
            qseq_s = qry_raw.get(qname)
            if qseq_s is None:
                continue
            # Use SAM SEQ if present & not '*'; otherwise fall back to raw query
            if cols[9] != "*":
                qb = om.encode_ascii_seq(cols[9])
            else:
                qb = om.encode_ascii_seq(qseq_s)
                if flag & 0x10:
                    qb = om.RC_BASE[qb[::-1]]
            rpos = int(cols[3]) - 1
            qpos = 0
            cigar = cols[5]
            dst = out[rname]
            cnt = cov[rname]
            for m_len_s, op in _CIGAR_RE.findall(cigar):
                ln = int(m_len_s)
                if op in ("=", "X", "M"):
                    re_end = min(rpos + ln, dst.size)
                    eff = re_end - rpos
                    if eff > 0 and qpos + eff <= qb.size:
                        dst[rpos:re_end] = qb[qpos : qpos + eff]
                        cnt[rpos:re_end] = np.minimum(cnt[rpos:re_end] + 1, 250)
                    rpos += ln
                    qpos += ln
                elif op in ("I", "S"):
                    qpos += ln
                elif op in ("D", "N"):
                    rpos += ln
                # H / P consume neither
    finally:
        proc.stdout.close()
        proc.wait()
    # Mask any multi-hit coordinate (cov > 1) strictly to 4 (ambiguous)
    for c in out:
        out[c][cov[c] > 1] = 4
    return out


def _parse_yeast_cds_and_4d(gff_gz: Path, ref_seqs: dict[str, np.ndarray]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Parse `sacCer3` DEV GFF3 -> `(is_cds, is_promoter_500, is_4d_syn)` masks on 8 DEV chroms."""
    is_cds = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    is_prom = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    is_4d = {c: np.zeros(s.size, dtype=bool) for c, s in ref_seqs.items()}
    four_fold_prefixes = {"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"}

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

    base_ch = "ACGTN"
    for pid, segs in cds_by_parent.items():
        ch = segs[0][0]
        strd = segs[0][3]
        seq = ref_seqs[ch]
        segs_ord = sorted(segs, key=lambda x: x[1], reverse=(strd == "-"))
        coords = []
        bases = []
        for idx_s, (_, st, en, _, ph) in enumerate(segs_ord):
            seg_c = []
            seg_b = []
            if strd == "+":
                for p in range(st, en):
                    seg_c.append(p)
                    seg_b.append(int(seq[p]))
            else:
                for p in range(en - 1, st - 1, -1):
                    seg_c.append(p)
                    seg_b.append(int(om.RC_BASE[seq[p]]))
            if idx_s == 0 and ph in (1, 2):
                seg_c = seg_c[ph:]
                seg_b = seg_b[ph:]
            coords.extend(seg_c)
            bases.extend(seg_b)
        for k in range(0, len(bases) - 2, 3):
            b0, b1 = bases[k], bases[k + 1]
            if b0 < 4 and b1 < 4 and (base_ch[b0] + base_ch[b1]) in four_fold_prefixes:
                is_4d[ch][coords[k + 2]] = True
    return is_cds, is_prom, is_4d


def _run_pillar1_yeast_stage0() -> dict:
    print("[Pillar 1] Saccharomyces DEV 8-chrom synteny & BLIND opportunity audit (scer withheld)...", flush=True)
    y_dir = EXT_DIR / "saccharomyces"
    ref_gz = y_dir / "sacCer3_dev.fa.gz"
    scer_raw = _load_fasta_gz(ref_gz, chrom_filter=og.norm_yeast_chrom)
    ref_seqs = {c: om.encode_ascii_seq(scer_raw[c]) for c in og.YEAST_DEV_CHROMS}
    is_cds, is_prom, is_4d = _parse_yeast_cds_and_4d(y_dir / "scer_R64.genomic.gff.gz", ref_seqs)

    # Align the 5 non-test species (spar, smik, sjur, skud, suva) against sacCer3_dev coordinates
    # Note: ONLY non-test species bases are read in Stage 0! scer bases are NOT read for outcomes!
    species = ("spar", "smik", "sjur", "skud", "suva")
    aln: dict[str, dict[str, np.ndarray]] = {}
    aln_stats = {}
    tot_len = int(sum(s.size for s in ref_seqs.values()))
    for sp in species:
        aln[sp] = _align_species_to_dev_ref(ref_gz, y_dir / f"{sp}.genomic.fna.gz", ref_seqs, preset="asm20")
        n_cov = int(sum(np.sum(aln[sp][c] < 4) for c in og.YEAST_DEV_CHROMS))
        aln_stats[sp] = {"aligned_1to1_bp": n_cov, "frac_of_dev_bp": round(n_cov / max(tot_len, 1), 4)}
        print(f"  aligned {sp}: {n_cov:,} / {tot_len:,} bp ({100*n_cov/tot_len:.1f}%)", flush=True)

    # Build ancestral 00 consensus strictly from outgroups {smik, sjur, skud, suva}
    # Require >=3/4 agreement (or >=2/2 including suva outgroup for unambiguous root),
    # completely BLIND to scer!
    sym_k = om.build_symmetric_window_kernel(half_width=73, freq_inv_bp=om.ORIGIN_F0_INV_BP)
    hw = 73
    offs = np.arange(-hw, hw + 1, dtype=np.float64)
    u = (offs + hw) / float(2 * hw)
    w_taper = np.sin(np.pi * u) ** 2

    comp_counts = Counter()
    disruptions_total = 0
    disruptions_intergenic = 0
    disruptions_promoter = 0
    disruptions_4d = 0
    opp_gc_gain = 0
    opp_gc_loss = 0
    n_disagree_vs_marginal = 0
    n_disagree_vs_gc_restore = 0
    n_disagree_vs_icross = 0
    n_sets_with_both_signs = 0
    r_vars_within_set = []
    qf_samples: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in og.YEAST_DEV_CHROMS}

    # Physical map coverage (H4S47C vs H3Q85C strictly separate!)
    h4_dyads: dict[str, np.ndarray] = {}
    tmp_h4: dict[str, list[int]] = defaultdict(list)
    with gzip.open(YEAST_H4S47C_DEV, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            ch = og.extract_yeast_dev_chrom(line, 0)
            if ch is not None:
                tmp_h4[ch].append(int(line.split("\t", 2)[1]))
    for c in og.YEAST_DEV_CHROMS:
        h4_dyads[c] = np.sort(np.asarray(tmp_h4.get(c, []), dtype=np.int64))

    h3_bw = pyBigWig.open(str(EXT_DIR / "yeast_h3q85c_gse97290" / "GSM2561057_Dyads_H3_CC_rep_1.bw"))
    h3_chrom_set = set(h3_bw.chroms().keys())
    cov_h4_disr = 0
    cov_h3_disr = 0
    cov_h4_bp = 0
    cov_h3_bp = 0

    for c in og.YEAST_DEV_CHROMS:
        L = ref_seqs[c].size
        a_sp = aln["spar"][c]
        a_mk = aln["smik"][c]
        a_jr = aln["sjur"][c]
        a_kd = aln["skud"][c]
        a_uv = aln["suva"][c]

        # Valid 5-species column (all non-test species aligned 1-to-1)
        all_ok = (a_sp < 4) & (a_mk < 4) & (a_jr < 4) & (a_kd < 4) & (a_uv < 4)
        # Outgroup ancestral state (unanimous across smik, sjur, skud, suva -> conservative high-conf ancestor!)
        anc = np.full(L, 4, dtype=np.uint8)
        unanimous = all_ok & (a_mk == a_jr) & (a_mk == a_kd) & (a_mk == a_uv)
        anc[unanimous] = a_mk[unanimous]

        # Whole-window 147 bp gap-free ancestral coverage (all 5 non-test species aligned in [p-73..p+73])
        cs_ok = np.concatenate([[0], np.cumsum(all_ok, dtype=np.int32)])
        p_idx = np.arange(hw, L - hw, dtype=np.int64)
        win_ok = np.zeros(L, dtype=bool)
        win_ok[p_idx] = (cs_ok[p_idx + hw + 1] - cs_ok[p_idx - hw]) == (2 * hw + 1)

        # Compartment counts on valid 147 bp windows
        cds_c, prom_c, d4_c = is_cds[c], is_prom[c], is_4d[c]
        comp_counts["win147_total"] += int(np.sum(win_ok))
        comp_counts["win147_intergenic_nonprom"] += int(np.sum(win_ok & (~cds_c) & (~prom_c)))
        comp_counts["win147_promoter_500bp"] += int(np.sum(win_ok & (~cds_c) & prom_c))
        comp_counts["win147_4d_syn"] += int(np.sum(win_ok & d4_c))

        # Physical map coverage (strictly separate H4S47C vs H3Q85C)
        dy_h4 = h4_dyads[c]
        if dy_h4.size > 0:
            pos_w = np.nonzero(win_ok)[0]
            lo_h = np.searchsorted(dy_h4, pos_w - hw, side="left")
            hi_h = np.searchsorted(dy_h4, pos_w + hw, side="right")
            cov_h4_bp += int(np.sum(hi_h > lo_h))
        h3_arr = np.zeros(L, dtype=bool)
        if c in h3_chrom_set:
            vals = np.nan_to_num(np.asarray(h3_bw.values(c, 0, min(L, h3_bw.chroms()[c])), dtype=np.float64), nan=0.0)
            pos_vals = vals[vals > 0.0]
            thr = float(np.quantile(pos_vals, 0.75)) if pos_vals.size > 0 else 0.0
            h3_arr[: vals.size] = vals >= thr
            cov_h3_bp += int(np.sum(win_ok & h3_arr))

        # Sample ancestral Q_f every 250 bp for spatial ACF
        for p in range(hw, L - hw, 250):
            if win_ok[p]:
                qf_samples[c][0].append(p)
                qf_samples[c][1].append(om.sequence_q_f(anc[p - hw : p + hw + 1]))

        # Identify proxy early internal-branch disruptions strictly using spar != anc (BLIND to scer!)
        # Note: in Stage 2 we intersect with scer==spar at index i only (never reading j!=i).
        early_idx = np.nonzero(win_ok & unanimous & (a_sp != anc))[0]
        # Thin disruptions at 200 bp to count independent ancestral events
        last_p = -9999
        for i in early_idx.tolist():
            if i - last_p < 200:
                continue
            dx_i = float(om.BASE_X_GC[a_sp[i]] - om.BASE_X_GC[anc[i]])
            if dx_i == 0.0:
                continue  # GC-changing disruptions for primary Q_f / R_ij check
            # Compute D_i using ancestral 00 window (BLIND to scer!)
            d_i = om.exact_single_sub_delta_q(anc, i, int(a_sp[i]), sym_k, half_width=hw, z_norm=1.0)
            if d_i >= 0.0:
                continue  # strictly disruptive (D_i < 0)
            # Check non-zero ancestral flanking register confidence
            a_bg, n_ok = om.masked_ancestral_register(anc, i, (i,), half_width=hw)
            if n_ok < 120:
                continue
            last_p = i
            disruptions_total += 1
            if (not cds_c[i]) and (not prom_c[i]):
                disruptions_intergenic += 1
            elif (not cds_c[i]) and prom_c[i]:
                disruptions_promoter += 1
            elif d4_c[i]:
                disruptions_4d += 1
            if dy_h4.size > 0 and np.searchsorted(dy_h4, i + hw, side="right") > np.searchsorted(dy_h4, i - hw, side="left"):
                cov_h4_disr += 1
            if h3_arr[i]:
                cov_h3_disr += 1

            # Enumerate ALL callable second-step opportunities (j, b_j) within ±73 bp (lag >= 6 bp)
            # Strictly using fixed ancestral window anc[i-hw : i+hw+1] (zero scer outcomes read!)
            anc_win_i = anc[i - hw : i + hw + 1]
            best_r = (-1e18, None)
            best_marg = (-1e18, None)
            best_gc = (-1e18, -1e18, None)
            best_ic = (-1e18, None)
            r_list = []
            has_gain = has_loss = False
            w_i = float(w_taper[hw])
            for lag in range(-hw, hw + 1):
                if abs(lag) < 6:
                    continue
                j = i + lag
                ab = int(anc[j])
                if ab >= 4:
                    continue
                w_j = float(w_taper[hw + lag])
                for alt in (0, 1, 2, 3):
                    if alt == ab:
                        continue
                    dx_j = float(om.BASE_X_GC[alt] - om.BASE_X_GC[ab])
                    if dx_j > 0:
                        opp_gc_gain += 1
                        has_gain = True
                    elif dx_j < 0:
                        opp_gc_loss += 1
                        has_loss = True
                    else:
                        continue
                    scores = om.harmonic_restoration_r_ij(dx_i, dx_j, lag, w_i, w_j, a_bg_00=a_bg)
                    rv = scores["r_ij_ancestral_target"]
                    ic = scores["i_ij_pair_crossterm"]
                    dm = om.exact_single_sub_delta_q(anc_win_i, hw + lag, alt, sym_k, half_width=hw, z_norm=1.0)
                    gc_sc = 1.0 if (dx_j * dx_i < 0) else 0.0
                    key = (j, alt)
                    r_list.append(rv)
                    if rv > best_r[0]:
                        best_r = (rv, key)
                    if dm > best_marg[0]:
                        best_marg = (dm, key)
                    if (gc_sc, dm) > (best_gc[0], best_gc[1]):
                        best_gc = (gc_sc, dm, key)
                    if ic > best_ic[0]:
                        best_ic = (ic, key)
            if has_gain and has_loss:
                n_sets_with_both_signs += 1
            if best_r[1] != best_marg[1]:
                n_disagree_vs_marginal += 1
            if best_r[1] != best_gc[2]:
                n_disagree_vs_gc_restore += 1
            if best_r[1] != best_ic[1]:
                n_disagree_vs_icross += 1
            if r_list:
                r_vars_within_set.append(float(np.var(r_list)))

    h3_bw.close()

    # Spatial ACF of Q_f across lags 250..50000 bp
    acf_lags = (250, 500, 1000, 2000, 5000, 10000, 25000, 50000)
    acf_out = {}
    all_v = np.concatenate([np.asarray(v[1]) for v in qf_samples.values() if v[1]])
    mu_q, sd_q = float(all_v.mean()), max(float(all_v.std()), 1e-12)
    for lag in acf_lags:
        prods = []
        for c, (ps, vs) in qf_samples.items():
            if len(ps) < 2:
                continue
            pm = {p: (v - mu_q) / sd_q for p, v in zip(ps, vs)}
            for p, v in pm.items():
                if (p + lag) in pm:
                    prods.append(v * pm[p + lag])
        acf_out[str(lag)] = {"n_pairs": len(prods), "r": round(float(np.mean(prods)), 4) if len(prods) >= 20 else None}

    # Empirical MDE_80% on beta_restore (per unit SD of R_ij) at split-alpha=0.025 (two-sided Z=2.2414 + Z_80=0.8416 = 3.083)
    # In a conditional logit with 1 realized event per set, Fisher info per set ≈ Var(R_ij | set) * beta_var
    mean_var_r = float(np.mean(r_vars_within_set)) if r_vars_within_set else 0.0
    sd_r = math.sqrt(max(mean_var_r, 1e-12))
    # Assume ~15-35% of proxy stem events share a scer+spar disruption and realize a later substitution on scer branch
    # Report exact MDE across realized-pair counts N_realized in {200, 500, 1000, 2500}
    mde_by_n = {
        str(n_r): round(3.083 / math.sqrt(max(float(n_r), 1.0)), 4)
        for n_r in (200, 500, 1000, 2500)
    }

    return {
        "outcome_blind_verified": "scer sequence withheld during ancestral 00, disruption D_i, and opportunity R_ij enumeration",
        "dev_chroms": list(og.YEAST_DEV_CHROMS),
        "dev_total_bp": tot_len,
        "species_alignment_to_saccer3_dev": aln_stats,
        "compartment_counts": dict(comp_counts),
        "physical_map_coverage_strictly_separate": {
            "H4S47C_GSE36063_win147_bp": cov_h4_bp,
            "H4S47C_GSE36063_disruptions_hit": cov_h4_disr,
            "H3Q85C_GSE97290_win147_bp": cov_h3_bp,
            "H3Q85C_GSE97290_disruptions_hit": cov_h3_disr,
        },
        "proxy_early_gc_disruptions_thinned_200bp": {
            "total": disruptions_total,
            "intergenic_nonprom": disruptions_intergenic,
            "promoter_500bp": disruptions_promoter,
            "fourfold_synonymous": disruptions_4d,
            "sets_with_both_gc_signs": n_sets_with_both_signs,
            "callable_gc_gain_opps": opp_gc_gain,
            "callable_gc_loss_opps": opp_gc_loss,
        },
        "model_disagreement_counts": {
            "R_ij_vs_standalone_marginal_Q": n_disagree_vs_marginal,
            "R_ij_vs_bulk_GC_restoration": n_disagree_vs_gc_restore,
            "R_ij_vs_pair_crossterm_I_ij": n_disagree_vs_icross,
            "frac_disagree_vs_icross": round(n_disagree_vs_icross / max(disruptions_total, 1), 4),
            "frac_disagree_vs_marginal": round(n_disagree_vs_marginal / max(disruptions_total, 1), 4),
        },
        "spatial_acf_qf": acf_out,
        "empirical_power_beta_restore_per_sd_R": {
            "alpha_two_sided": 0.025,
            "power": 0.80,
            "within_set_sd_R": round(sd_r, 6),
            "mde_log_odds_per_sd_by_realized_pairs": mde_by_n,
            "note": "Exact realized pair count on scer terminal branch remains blinded until Stage 2 (AUDIT 1b).",
        },
    }


def _parse_gff_genes_with_compartments(gff_gz: Path) -> dict[str, dict]:
    """Parse longest-span protein-coding gene intervals + introns/CDS from GFF3."""
    genes: dict[str, dict] = {}
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
    mrna_to_gene: dict[str, str] = {}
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
                        "len": en - st, "cds_intervals": [],
                    }
            elif ftype == "mRNA":
                m_id = re.search(r"ID=([^;\s]+)", attr)
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_id and m_pa:
                    mrna_to_gene[m_id.group(1)] = m_pa.group(1)
            elif ftype == "CDS":
                m_pa = re.search(r"Parent=([^;\s]+)", attr)
                if m_pa:
                    pa = m_pa.group(1).split(",")[0]
                    gid = mrna_to_gene.get(pa, pa)
                    cds_by_gene[gid].append((st, en))
    for gid, ivs in cds_by_gene.items():
        if gid in genes:
            genes[gid]["cds_intervals"] = ivs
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
        if seq_nm.startswith("ARALY"):
            aliases[seq_nm[5:]] = refseq_acc
        if re.fullmatch(r"A\d{2}", seq_nm):
            aliases[str(int(seq_nm[1:]))] = refseq_acc
            aliases[seq_nm] = refseq_acc
    return aliases


def _summarize_allc_gene_body_mcg(
    allc_gz: Path,
    genes: dict[str, dict],
    report_path: Path | None = None,
    fasta_gz: Path | None = None,
) -> dict:
    """Compute per-gene `CG` methylation rate strictly as exposure verification (`mCG = sum mc / sum cov`)."""
    og.refuse_reserved_path(allc_gz)
    by_c: dict[str, tuple[np.ndarray, np.ndarray, list[str]]] = {}
    tmp: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for gid, g in genes.items():
        tmp[g["chrom"]].append((g["start"], g["end"], gid))
    for ch, lst in tmp.items():
        lst.sort()
        by_c[ch] = (
            np.array([x[0] for x in lst], dtype=np.int64),
            np.array([x[1] for x in lst], dtype=np.int64),
            [x[2] for x in lst],
        )

    alias = _load_assembly_report_aliases(report_path)
    tair_map = {
        "1": "NC_003070.9", "2": "NC_003071.7", "3": "NC_003074.8", "4": "NC_003075.7", "5": "NC_003076.8",
        "Chr1": "NC_003070.9", "Chr2": "NC_003071.7", "Chr3": "NC_003074.8", "Chr4": "NC_003075.7", "Chr5": "NC_003076.8",
    }
    alias.update({k: v for k, v in tair_map.items() if v in by_c})

    ref_seqs = _load_fasta_gz(fasta_gz) if (fasta_gz is not None and fasta_gz.is_file()) else None
    n_build_chk = 0
    n_build_ok = 0

    mc_map: dict[str, int] = defaultdict(int)
    cov_map: dict[str, int] = defaultdict(int)
    sample_c: list[str] = []
    n_cg_rows = 0
    n_cg_matched = 0
    with gzip.open(allc_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line:
                continue
            cols = line.split("\t", 7)
            if len(sample_c) < 3:
                sample_c.append(cols[0])
            if len(cols) < 6 or not cols[3].startswith("CG"):
                continue
            n_cg_rows += 1
            ch_raw = cols[0]
            ch = ch_raw if ch_raw in by_c else alias.get(ch_raw)
            if ch is None or ch not in by_c:
                continue
            pos = int(cols[1]) - 1
            if ref_seqs is not None and n_build_chk < 500 and ch in ref_seqs and 0 <= pos < len(ref_seqs[ch]):
                expected_base = "C" if cols[2] == "+" else "G"
                n_build_chk += 1
                if ref_seqs[ch][pos] == expected_base:
                    n_build_ok += 1
            mc = int(cols[4])
            tot = int(cols[5])
            if tot < 3:
                continue
            st_a, en_a, id_l = by_c[ch]
            idx = int(np.searchsorted(st_a, pos, side="right")) - 1
            if idx >= 0 and pos < en_a[idx]:
                gid = id_l[idx]
                mc_map[gid] += mc
                cov_map[gid] += tot
                n_cg_matched += 1

    rates = []
    per_gene_mcg = {}
    for gid, tot in cov_map.items():
        if tot >= 50:
            r = mc_map[gid] / float(tot)
            rates.append(r)
            per_gene_mcg[gid] = r
    return {
        "sample_chroms": sample_c[:3],
        "build_check_C_or_G_match": f"{n_build_ok}/{n_build_chk}" if n_build_chk else "NA",
        "build_verified_ge_95pct": (n_build_ok / n_build_chk >= 0.95) if n_build_chk >= 100 else False,
        "n_cg_rows_scanned": n_cg_rows,
        "n_cg_matched_to_genes": n_cg_matched,
        "n_genes_cov_ge50": len(rates),
        "median_gene_mCG": round(float(np.median(rates)), 4) if rates else None,
        "frac_genes_mCG_ge_0p05": round(float(np.mean(np.array(rates) >= 0.05)), 4) if rates else None,
        "frac_genes_mCG_ge_0p20": round(float(np.mean(np.array(rates) >= 0.20)), 4) if rates else None,
        "per_gene_mCG": per_gene_mcg,
    }


def _run_pillar2_brassicaceae_stage0() -> dict:
    print("[Pillar 2] Brassicaceae DEV exposure & ancestral opportunity audit (NO Conringia!)...", flush=True)
    b_dir = EXT_DIR / "brassicaceae_dev"
    g_dir = b_dir / "gse75071"

    # Parse genes for A. thaliana (ancestral reference!), E. salsugineum (DEV loss exposure check only), B. rapa (sister)
    atha_genes = _parse_gff_genes_with_compartments(b_dir / "atha.genomic.gff.gz")
    esal_genes = _parse_gff_genes_with_compartments(b_dir / "esal.genomic.gff.gz")
    brap_genes = _parse_gff_genes_with_compartments(b_dir / "brap.genomic.gff.gz")
    alyr_genes = _parse_gff_genes_with_compartments(b_dir / "alyr.genomic.gff.gz")
    crub_genes = _parse_gff_genes_with_compartments(b_dir / "crub.genomic.gff.gz")

    print(f"  GFF genes: atha={len(atha_genes):,}, esal={len(esal_genes):,}, brap={len(brap_genes):,}, alyr={len(alyr_genes):,}, crub={len(crub_genes):,}", flush=True)

    # Check mCG exposure across all 5 GSE75071 allc files (exposure ONLY — zero substitution outcomes read!)
    mcg_stats = {}
    allc_specs = (
        ("atha", g_dir / "GSM1942117_A_thaliana_allc_total.tsv.gz", atha_genes, None, b_dir / "atha.genomic.fna.gz"),
        ("esal", g_dir / "GSM1942114_E_salsugineum_shandong_allc_total.tsv.gz", esal_genes, b_dir / "esal.assembly_report.txt", b_dir / "esal.genomic.fna.gz"),
        ("brap", g_dir / "GSM1942115_B_rapa_allc_total.tsv.gz", brap_genes, b_dir / "brap.assembly_report.txt", b_dir / "brap.genomic.fna.gz"),
        ("alyr", g_dir / "GSM1942118_A_lyrata_allc_total.tsv.gz", alyr_genes, b_dir / "alyr.assembly_report.txt", b_dir / "alyr.genomic.fna.gz"),
        ("crub", g_dir / "GSM1942119_C_rubella_allc_total.tsv.gz", crub_genes, b_dir / "crub.assembly_report.txt", b_dir / "crub.genomic.fna.gz"),
    )
    per_gene_maps = {}
    for sp, path, gdict, rep_p, fa_p in allc_specs:
        st = _summarize_allc_gene_body_mcg(path, gdict, report_path=rep_p, fasta_gz=fa_p)
        per_gene_maps[sp] = st.pop("per_gene_mCG")
        mcg_stats[sp] = st
        print(f"  allc {sp}: build={st['build_check_C_or_G_match']} matched={st['n_cg_matched_to_genes']:,}, genes>=50={st['n_genes_cov_ge50']:,}, median_mCG={st['median_gene_mCG']}, frac>=0.05={st['frac_genes_mCG_ge_0p05']}", flush=True)

    # Compute A. thaliana ancestral gbM vs unmethylated compartments (introns vs 4-fold/CDS CpG opportunities)
    # Blind to E. salsugineum substitutions!
    atha_raw = _load_fasta_gz(b_dir / "atha.genomic.fna.gz")
    atha_fpkm = {}
    with gzip.open(g_dir / "GSM1942134_A_thaliana_Col_0_fpkm_rep1.tsv.gz", "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline()
        for line in fh:
            ps = line.split("\t")
            if len(ps) >= 2:
                try:
                    atha_fpkm[ps[0].strip()] = float(ps[1])
                except ValueError:
                    pass

    am = per_gene_maps["atha"]
    gbm_genes, um_genes = [], []
    cpg_cds_gbm = cpg_intron_gbm = cpg_cds_um = cpg_intron_um = 0
    for gid, g in atha_genes.items():
        if g["chrom"] not in atha_raw or gid not in am:
            continue
        r = am[gid]
        if r >= 0.05:
            cls = "gbM"
        elif r <= 0.01:
            cls = "UM"
        else:
            continue
        seq_g = atha_raw[g["chrom"]][g["start"] : g["end"]]
        if len(seq_g) < 300:
            continue
        gc_f = (seq_g.count("G") + seq_g.count("C")) / float(len(seq_g))
        fp = atha_fpkm.get(g["name"], float("nan"))
        rec = (g["len"], gc_f, fp)
        # Count CpG opportunities in CDS vs introns
        cds_m = np.zeros(len(seq_g), dtype=bool)
        for s0, e0 in g["cds_intervals"]:
            cds_m[max(0, s0 - g["start"]) : min(len(seq_g), e0 - g["start"])] = True
        seq_b = om.encode_ascii_seq(seq_g)
        is_cpg = (seq_b[:-1] == 1) & (seq_b[1:] == 2)
        c_cds = int(np.sum(is_cpg & cds_m[:-1]))
        c_int = int(np.sum(is_cpg & (~cds_m[:-1])))
        if cls == "gbM":
            gbm_genes.append(rec)
            cpg_cds_gbm += c_cds
            cpg_intron_gbm += c_int
        else:
            um_genes.append(rec)
            cpg_cds_um += c_cds
            cpg_intron_um += c_int

    gbm_len = [x[0] for x in gbm_genes]
    um_len = [x[0] for x in um_genes]
    gbm_gc = [x[1] for x in gbm_genes]
    um_gc = [x[1] for x in um_genes]

    # Common support overlap on (log10 length, GC%) between gbM and UM
    g_lo_l, g_hi_l = np.quantile(gbm_len, [0.05, 0.95]) if gbm_len else (0, 0)
    u_lo_l, u_hi_l = np.quantile(um_len, [0.05, 0.95]) if um_len else (0, 0)
    ov_lo_l, ov_hi_l = max(g_lo_l, u_lo_l), min(g_hi_l, u_hi_l)
    n_gbm_ov = sum(1 for x in gbm_len if ov_lo_l <= x <= ov_hi_l)
    n_um_ov = sum(1 for x in um_len if ov_lo_l <= x <= ov_hi_l)

    return {
        "outcome_blind_verified": "Zero E. salsugineum substitution outcomes read; Conringia planisiliqua hard-blocked.",
        "allc_mcg_exposure_by_species": mcg_stats,
        "atha_ancestral_gbm_vs_um": {
            "n_gbm_genes_mCG_ge_0p05": len(gbm_genes),
            "n_um_genes_mCG_le_0p01": len(um_genes),
            "cpg_opp_cds_gbm": cpg_cds_gbm,
            "cpg_opp_intron_gbm": cpg_intron_gbm,
            "cpg_opp_cds_um": cpg_cds_um,
            "cpg_opp_intron_um": cpg_intron_um,
            "median_len_gbm": round(float(np.median(gbm_len)), 1) if gbm_len else None,
            "median_len_um": round(float(np.median(um_len)), 1) if um_len else None,
            "median_gc_gbm": round(float(np.median(gbm_gc)), 4) if gbm_gc else None,
            "median_gc_um": round(float(np.median(um_gc)), 4) if um_gc else None,
            "len_common_support_range_bp": [round(float(ov_lo_l), 1), round(float(ov_hi_l), 1)],
            "n_gbm_in_len_support": n_gbm_ov,
            "n_um_in_len_support": n_um_ov,
            "fpkm_loaded_entries": len(atha_fpkm),
        },
        "gbm_lengths_sample": [int(x) for x in gbm_len],
        "um_lengths_sample": [int(x) for x in um_len],
        "gbm_gc_sample": [round(float(x), 4) for x in gbm_gc],
        "um_gc_sample": [round(float(x), 4) for x in um_gc],
    }


def _run_calibration_arms_stage0() -> dict:
    print("[Calibration] CEPH DEV DNMs & dm6 S2 coverage audit...", flush=True)
    ceph_dir = EXT_DIR / "ceph_dnms"
    ceph_out = {}
    for fn in ("third_gen.dnms.txt", "second_gen.dnms.txt", "gonosomal.dnms.txt", "post-pgcs.dnms.txt"):
        p = ceph_dir / fn
        hdr = ""
        n_total = 0
        n_dev = 0
        n_non_dev = 0
        phase_cnt = Counter()
        with p.open("rt", encoding="utf-8", errors="ignore") as fh:
            hdr = fh.readline().strip()
            cols_h = hdr.split("\t")
            ch_i = 0
            ph_i = next((i for i, c in enumerate(cols_h) if "phase" in c.lower() or "parent" in c.lower() or "origin" in c.lower()), None)
            for line in fh:
                if not line.strip():
                    continue
                n_total += 1
                ch = og.extract_human_dev_chrom(line, ch_i)
                if ch is None:
                    n_non_dev += 1
                    continue
                n_dev += 1
                if ph_i is not None:
                    ps = line.split("\t")
                    if ph_i < len(ps):
                        phase_cnt[ps[ph_i].strip()] += 1
        ceph_out[fn] = {
            "header": hdr[:200],
            "n_total_rows": n_total,
            "n_dev_11_autosomes": n_dev,
            "n_non_dev_excluded": n_non_dev,
            "phase_origin_counts_dev": dict(phase_cnt.most_common(10)),
        }

    # dm6 S2-mapped vs unmapped valid 147-bp windows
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
        wm = dm6_mask[c]
        pv = np.nonzero(wm)[0]
        dy = np.sort(np.asarray(s2_by_c.get(c, []), dtype=np.int64))
        hi = np.searchsorted(dy, pv + 73, side="right")
        lo = np.searchsorted(dy, pv - 73, side="left")
        n_in = int(np.sum(hi > lo))
        tot_v += int(pv.size)
        tot_in += n_in
        dm6_stats[c] = {"valid_win147_bp": int(pv.size), "s2_mapped_bp": n_in, "frac_s2_mapped": round(n_in / max(pv.size, 1), 4)}
    dm6_stats["total"] = {"valid_win147_bp": tot_v, "s2_mapped_bp": tot_in, "frac_s2_mapped": round(tot_in / max(tot_v, 1), 4)}

    return {"ceph_dnms_dev_11_autosomes": ceph_out, "dm6_s2_coverage": dm6_stats}


def _make_stage0_plot(p1: dict, p2: dict, cal: dict) -> None:
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.6, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6), constrained_layout=True)

    # Panel a: Pillar 1 Saccharomyces DEV opportunity & model disagreement counts
    ax = axes[0, 0]
    pd = p1["proxy_early_gc_disruptions_thinned_200bp"]
    md = p1["model_disagreement_counts"]
    cats = ["Proxy disr.\n(thinned)", "Both GC\nsigns", "Disagree vs\nmarginal Q", "Disagree vs\nGC restore", "Disagree vs\nI_ij cross"]
    vals = [pd["total"], pd["sets_with_both_gc_signs"], md["R_ij_vs_standalone_marginal_Q"], md["R_ij_vs_bulk_GC_restoration"], md["R_ij_vs_pair_crossterm_I_ij"]]
    bars = ax.bar(cats, vals, color=["#2166ac", "#4393c3", "#d95f02", "#7570b3", "#b2182b"], alpha=0.88)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylabel("Count (scer outcomes blinded)")
    ax.set_title("a. Pillar 1 Saccharomyces DEV opportunities & disagreements")
    ax.tick_params(axis="x", labelsize=7.4)

    # Panel b: Spatial ACF of ancestral Q_f
    ax = axes[0, 1]
    acf = p1["spatial_acf_qf"]
    lags = [int(k) for k in acf if acf[k]["r"] is not None]
    rs = [acf[str(k)]["r"] for k in lags]
    ax.axhline(0, color="#888888", lw=0.8)
    ax.plot(lags, rs, "o-", color="#1b7837", lw=1.8, ms=5)
    ax.set_xscale("log")
    ax.set_xlabel("Lag (bp, log scale)")
    ax.set_ylabel("Spatial ACF of ancestral Q_f")
    ax.set_title("b. Pillar 1 ancestral Q_f spatial autocorrelation (DEV)")

    # Panel c: Brassicaceae gene-body mCG exposure + A. thaliana gbM vs UM length support
    ax = axes[1, 0]
    gl = np.log10(np.maximum(np.array(p2["gbm_lengths_sample"], dtype=np.float64), 1.0))
    ul = np.log10(np.maximum(np.array(p2["um_lengths_sample"], dtype=np.float64), 1.0))
    ax.hist(ul, bins=30, alpha=0.55, density=True, color="#4393c3", label=f"A. thaliana UM (n={p2['atha_ancestral_gbm_vs_um']['n_um_genes_mCG_le_0p01']:,})")
    ax.hist(gl, bins=30, alpha=0.60, density=True, color="#b2182b", label=f"A. thaliana gbM (n={p2['atha_ancestral_gbm_vs_um']['n_gbm_genes_mCG_ge_0p05']:,})")
    ax.set_xlabel("log10 gene length (bp)")
    ax.set_ylabel("Density")
    esal_m = p2["allc_mcg_exposure_by_species"]["esal"]["median_gene_mCG"]
    atha_m = p2["allc_mcg_exposure_by_species"]["atha"]["median_gene_mCG"]
    ax.set_title(f"c. Pillar 2 length overlap (mCG med: atha={atha_m}, esal={esal_m})")
    ax.legend(frameon=False, fontsize=7.6)

    # Panel d: CEPH DEV DNM counts & dm6 S2 map coverage
    ax = axes[1, 1]
    c_nms = ["third_gen", "second_gen", "gonosomal", "post-pgcs"]
    c_vals = [cal["ceph_dnms_dev_11_autosomes"][f"{nm}.dnms.txt"]["n_dev_11_autosomes"] for nm in c_nms]
    ax.bar(c_nms, c_vals, color="#5e3c99", alpha=0.85)
    for idx, v in enumerate(c_vals):
        ax.text(idx, v + max(c_vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=7.8)
    ax.set_ylabel("DEV 11-autosome DNMs")
    dm_f = cal["dm6_s2_coverage"]["total"]["frac_s2_mapped"]
    ax.set_title(f"d. CEPH DEV DNMs (dm6 S2 mapped={100*dm_f:.1f}%)")

    fig.suptitle("Stage-0 Blinded Opportunity & Common-Support Audit (DEV Only — Zero Outcomes Read)", fontsize=10.2, fontweight="bold")
    fig.savefig(OUT_FIG, dpi=170, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    p1 = _run_pillar1_yeast_stage0()
    p2 = _run_pillar2_brassicaceae_stage0()
    cal = _run_calibration_arms_stage0()
    _make_stage0_plot(p1, p2, cal)

    # Drop large histogram arrays before writing clean JSON
    p2_json = {k: v for k, v in p2.items() if not k.endswith("_sample")}
    out = {
        "stage": "STAGE0_BLINDED_OPPORTUNITY_AUDIT",
        "outcome_data_read": False,
        "guard_info": {
            "mode": guard["mode"],
            "f0_mode": guard["f0_mode"],
            "f0_inv_bp": guard["f0_inv_bp"],
            "reserved_pillar2_holdout": guard["reserved_pillar2_holdout"],
        },
        "pillar1_saccharomyces_dev": p1,
        "pillar2_brassicaceae_dev": p2_json,
        "calibration_arms_dev": cal,
        "peak_rss_gb": round(_rss_gb(), 2),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"\nDONE Stage 0c: RSS={out['peak_rss_gb']} GB, {out['elapsed_sec']}s -> {OUT_JSON}, {OUT_FIG}", flush=True)


if __name__ == "__main__":
    main()
