#!/usr/bin/env python3
"""Post-hoc Equal-Read-Depth, Read-Weighted, and All-4-Pairings Sensitivity Check for Track 5.

Explicitly labelled as a POST-HOC sensitivity analysis responding to pre-upload review item 3.4
(testing whether unique-site saturation or arbitrary Rep1/Rep2 pairing affects the cross-phylum
Drosophila GSE267055 and C. elegans GSE280347 results). Does NOT touch or replace the frozen
single-shot output `results/track5_cross_phylum_uv.json`.

Computes for both Drosophila (dm6) and C. elegans (ce11, PATC < 275 primary & PATC < 100):
  1. Equal-read-depth downsampling (exact M_target reads without replacement before collapsing
     to unique sites and 200-bp thinning) across 0 h, naked, No-UV, and 8/24/48 h repair.
  2. Read-count-weighted (uncollapsed) 200-bp thinning where each site's selection priority
     equals Exp(1) / c_i (exact distribution of min of c_i independent Uniform(0,1) draws,
     selecting sites with probability proportional to read count in every 200-bp window and
     completely eliminating unique-site saturation).
  3. All four in-vivo-vs-naked pairings in C. elegans (Rep1-Nak1, Rep1-Nak2, Rep2-Nak1,
     Rep2-Nak2) at 6-mer and 4-mer contexts.

Writes:
  - results/track5_posthoc_equal_depth.json
"""
from __future__ import annotations

import gzip
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "pilot"))

from pilot.track5_cross_phylum_uv import (
    CE11_CHROMS,
    DM6_CHROMS,
    EXT_DIR,
    _KmerLocalMatcher,
    compute_a1_cells_minus_naked,
    compute_a1_macroblocks,
    load_fasta,
    load_npz_dict,
    summarize_a1_arm,
    to_half_int_148_mask,
)
from weft_phase.dsp import (
    ALL_FREQS,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    greedy_thin_positions,
    load_mouse_templates,
)

OUT_JSON = REPO_ROOT / "results" / "track5_posthoc_equal_depth.json"


def parse_dm6_wigs_counts(
    wig_paths: list[Path], valid_mask: dict[str, np.ndarray], keep_chroms: list[str]
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Return {chrom: (unique_pos0_sorted, int64_read_counts)} strictly inside valid_mask."""
    keep = set(keep_chroms)
    acc: dict[str, dict[int, int]] = {c: {} for c in keep_chroms}
    for wp in wig_paths:
        cur_c = None
        vm = None
        L = 0
        with gzip.open(wp, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                if line.startswith("variableStep"):
                    m = re.search(r"chrom=(\S+)", line)
                    c = m.group(1) if m else None
                    if c and not c.startswith("chr"):
                        c = "chr" + c
                    cur_c = c if c in keep else None
                    if cur_c is not None:
                        vm = valid_mask[cur_c]
                        L = vm.size
                elif line.startswith(("track", "#", "fixedStep")):
                    continue
                elif cur_c is not None:
                    parts = line.split()
                    if len(parts) >= 2:
                        cnt = int(round(float(parts[1])))
                        if cnt <= 0:
                            continue
                        p = int(round(float(parts[0]) - 0.5)) - 1
                        if 75 <= p < L - 76 and vm[p]:
                            d = acc[cur_c]
                            d[p] = d.get(p, 0) + cnt
    out = {}
    for c in keep_chroms:
        items = sorted(acc[c].items())
        if items:
            pos = np.fromiter((k for k, _ in items), dtype=np.int64, count=len(items))
            cnt = np.fromiter((v for _, v in items), dtype=np.int64, count=len(items))
        else:
            pos = np.empty(0, dtype=np.int64)
            cnt = np.empty(0, dtype=np.int64)
        out[c] = (pos, cnt)
    return out


def parse_ce11_beds_counts(
    bed_paths: list[Path], valid_mask: dict[str, np.ndarray], keep_chroms: list[str]
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Return {chrom: (unique_pos0_sorted, int64_read_counts)} strictly inside valid_mask."""
    keep = set(keep_chroms)
    raw_pos: dict[str, list[int]] = {c: [] for c in keep_chroms}
    for bp in bed_paths:
        with gzip.open(bp, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 6:
                    continue
                c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
                if c not in keep:
                    continue
                pos = int(p[1]) + 4
                vm = valid_mask[c]
                if 75 <= pos < vm.size - 76 and vm[pos]:
                    raw_pos[c].append(pos)
    out = {}
    for c in keep_chroms:
        if raw_pos[c]:
            arr = np.asarray(raw_pos[c], dtype=np.int64)
            u, cnt = np.unique(arr, return_counts=True)
            out[c] = (u, cnt.astype(np.int64))
        else:
            out[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
    return out


def total_reads(lib: dict[str, tuple[np.ndarray, np.ndarray]]) -> int:
    return int(sum(int(cnt.sum()) for _, cnt in lib.values()))


def downsample_equal_reads_then_thin(
    lib: dict[str, tuple[np.ndarray, np.ndarray]],
    m_target: int,
    stratum_mask: dict[str, np.ndarray],
    seed: int = 101,
    min_dist: int = 200,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Draw exact m_target reads without replacement across whole genome, then filter to
    stratum_mask, collapse to unique sites, and 200-bp greedy-thin.
    """
    rng = np.random.default_rng(seed)
    chroms = list(lib.keys())
    c_totals = np.array([int(lib[c][1].sum()) for c in chroms], dtype=np.int64)
    tot = int(c_totals.sum())
    if m_target >= tot:
        out = {}
        n_uniq = n_thin = 0
        for ci, c in enumerate(chroms):
            pos, _ = lib[c]
            sm = stratum_mask[c]
            pos = pos[sm[pos]]
            n_uniq += int(pos.size)
            th = greedy_thin_positions(pos, min_dist=min_dist, seed=seed + ci * 17)
            out[c] = th
            n_thin += int(th.size)
        return out, {"n_reads_total": tot, "n_reads_sampled": tot, "n_stratum_unique": n_uniq, "n_thinned": n_thin}

    c_draws = rng.multivariate_hypergeometric(c_totals, m_target)
    out = {}
    n_uniq = n_thin = 0
    for ci, c in enumerate(chroms):
        k_c = int(c_draws[ci])
        pos, cnt = lib[c]
        if k_c <= 0 or pos.size == 0:
            out[c] = np.empty(0, dtype=np.int64)
            continue
        tot_c = int(cnt.sum())
        if tot_c <= 40_000_000:
            expanded = np.repeat(pos, cnt)
            if k_c < tot_c:
                # Exact uniform k_c-subset without replacement via O(N) random priorities
                perm = np.argpartition(rng.random(tot_c), k_c)[:k_c]
                u = np.unique(expanded[perm])
            else:
                u = pos
        else:
            p = k_c / float(tot_c)
            kept = rng.binomial(cnt, p) > 0
            u = pos[kept]
        sm = stratum_mask[c]
        u = u[sm[u]]
        n_uniq += int(u.size)
        th = greedy_thin_positions(u, min_dist=min_dist, seed=seed + ci * 17)
        out[c] = th
        n_thin += int(th.size)
    return out, {"n_reads_total": tot, "n_reads_sampled": m_target, "n_stratum_unique": n_uniq, "n_thinned": n_thin}


def read_weighted_thin(
    lib: dict[str, tuple[np.ndarray, np.ndarray]],
    stratum_mask: dict[str, np.ndarray],
    seed: int = 202,
    min_dist: int = 200,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Read-count-weighted 200-bp greedy thinning (NO collapsing to equal site weight).
    Priority = Exp(1) / c_i has the exact order statistics of assigning every individual read
    an independent Uniform(0,1) priority and thinning reads at 200 bp.
    """
    rng = np.random.default_rng(seed)
    out = {}
    n_reads_strat = n_thin = 0
    for c, (pos, cnt) in lib.items():
        sm = stratum_mask[c]
        ok = sm[pos]
        p_ok = pos[ok]
        c_ok = cnt[ok]
        n_reads_strat += int(c_ok.sum())
        if p_ok.size == 0:
            out[c] = np.empty(0, dtype=np.int64)
            continue
        prio = rng.exponential(scale=1.0, size=p_ok.size) / c_ok.astype(np.float64)
        order = np.argsort(prio, kind="mergesort")
        used = np.zeros(p_ok.size, dtype=bool)
        kept = []
        for idx in order:
            if used[idx]:
                continue
            x = int(p_ok[idx])
            kept.append(x)
            lo = int(np.searchsorted(p_ok, x - min_dist + 1, side="left"))
            hi = int(np.searchsorted(p_ok, x + min_dist, side="left"))
            used[lo:hi] = True
        kept.sort()
        kept_arr = np.asarray(kept, dtype=np.int64)
        out[c] = kept_arr
        n_thin += int(kept_arr.size)
    return out, {"n_stratum_reads": n_reads_strat, "n_thinned": n_thin}


def eval_arm_set(
    arms_thin: dict[str, dict[str, np.ndarray]],
    seqs: dict[str, str],
    matchers: dict[str, _KmerLocalMatcher],
    P6: np.ndarray,
    tmpl: dict,
    chroms: list[str],
    pairings: list[tuple[str, str, str]],
    seed_base: int,
) -> dict:
    mbs: dict[str, tuple] = {}
    res_arms = {}
    for idx, (name, th) in enumerate(arms_thin.items()):
        rng = np.random.default_rng(seed_base + idx * 31)
        ctrl_by_c = {
            c: (matchers[c].sample_controls(th[c], rng) if th[c].size > 0 else np.empty(0, dtype=np.int64))
            for c in chroms
        }
        mb_z, mb_n = compute_a1_macroblocks(th, ctrl_by_c, seqs, P6, tmpl, chroms)
        mbs[name] = (mb_z, mb_n)
        res_arms[name] = summarize_a1_arm(mb_z, mb_n, n_perm=1000, n_boot=1000, seed=seed_base + 200 + idx * 31)
    res_pc = {}
    for idx, (pname, c_name, n_name) in enumerate(pairings):
        mb_zc, mb_nc = mbs[c_name]
        mb_zn, mb_nn = mbs[n_name]
        res_pc[pname] = compute_a1_cells_minus_naked(
            mb_zc, mb_nc, mb_zn, mb_nn, n_perm=1000, n_boot=1000, seed=seed_base + 500 + idx * 37
        )
    return {"arms": res_arms, "paired_contrasts": res_pc}


def main() -> None:
    t0 = time.time()
    print("=== Track 5 Post-Hoc Equal-Depth, Read-Weighted & All-4-Pairings Sensitivity Check ===", flush=True)
    tmpl = load_mouse_templates()[6]
    P6 = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, 6)

    out: dict = {
        "purpose": "Post-hoc sensitivity check (review item 3.4): equal-read-depth downsampling before collapsing, read-count-weighted (uncollapsed) 200-bp thinning, and all 4 worm in-vivo-vs-naked pairings.",
        "note": "Explicitly post-hoc sensitivity analysis; does not alter or replace frozen single-shot results/track5_cross_phylum_uv.json.",
    }

    # --- 1. DROSOPHILA dm6 ---
    print("\n[1/2] Drosophila melanogaster (dm6, GSE267055)...", flush=True)
    dm_seqs = load_fasta(EXT_DIR / "dm6" / "dm6.fa.gz", DM6_CHROMS)
    dm_m148 = to_half_int_148_mask(load_npz_dict(EXT_DIR / "dm6" / "dm6_whole147_mask.npz", DM6_CHROMS))
    dm_matchers = {
        km: {c: _KmerLocalMatcher(dm_seqs[c], dm_m148[c], k_mode=km, min_d=200, max_d=500) for c in DM6_CHROMS}
        for km in ("6mer", "4mer")
    }
    dm_dir = EXT_DIR / "dm6" / "gse267055"
    dm_libs = {
        "UV0hr_Rep1": parse_dm6_wigs_counts(sorted(dm_dir.glob("GSM8259006_*.wig.gz")), dm_m148, DM6_CHROMS),
        "UV0hr_Rep2": parse_dm6_wigs_counts(sorted(dm_dir.glob("GSM8259007_*.wig.gz")), dm_m148, DM6_CHROMS),
        "Naked_DNA": parse_dm6_wigs_counts(sorted(dm_dir.glob("GSM8259008_*.wig.gz")), dm_m148, DM6_CHROMS),
    }
    dm_reads = {k: total_reads(v) for k, v in dm_libs.items()}
    dm_m_target = min(dm_reads.values())
    print(f"  dm6 valid-mask reads: {dm_reads} -> equal-depth target = {dm_m_target:,}", flush=True)

    dm_eq_thin, dm_rw_thin = {}, {}
    for i, (name, lib) in enumerate(dm_libs.items()):
        dm_eq_thin[name], _ = downsample_equal_reads_then_thin(lib, dm_m_target, dm_m148, seed=7100 + i * 19)
        dm_rw_thin[name], _ = read_weighted_thin(lib, dm_m148, seed=7200 + i * 19)

    dm_pairs = [("Rep1_minus_Naked", "UV0hr_Rep1", "Naked_DNA"), ("Rep2_minus_Naked", "UV0hr_Rep2", "Naked_DNA")]
    dm_res = {
        "valid_mask_reads_per_library": dm_reads,
        "equal_depth_target_reads": dm_m_target,
        "equal_depth_6mer": eval_arm_set(dm_eq_thin, dm_seqs, dm_matchers["6mer"], P6, tmpl, DM6_CHROMS, dm_pairs, 7300),
        "equal_depth_4mer": eval_arm_set(dm_eq_thin, dm_seqs, dm_matchers["4mer"], P6, tmpl, DM6_CHROMS, dm_pairs, 7400),
        "read_weighted_6mer": eval_arm_set(dm_rw_thin, dm_seqs, dm_matchers["6mer"], P6, tmpl, DM6_CHROMS, dm_pairs, 7500),
        "read_weighted_4mer": eval_arm_set(dm_rw_thin, dm_seqs, dm_matchers["4mer"], P6, tmpl, DM6_CHROMS, dm_pairs, 7600),
    }
    for mode in ("equal_depth_6mer", "equal_depth_4mer", "read_weighted_6mer", "read_weighted_4mer"):
        r1 = dm_res[mode]["paired_contrasts"]["Rep1_minus_Naked"]["rank12"]
        r2 = dm_res[mode]["paired_contrasts"]["Rep2_minus_Naked"]["rank12"]
        nk = dm_res[mode]["arms"]["Naked_DNA"]["rank12"]
        print(f"  [dm6 {mode:18s}] R1-Nak={r1['signed_diff_0deg']:+.4f} ({r1['phi_diff_deg']:+.1f}°) | R2-Nak={r2['signed_diff_0deg']:+.4f} ({r2['phi_diff_deg']:+.1f}°) | Nak={nk['signed_0deg']:+.4f}", flush=True)
    out["drosophila_dm6"] = dm_res

    # --- 2. C. ELEGANS ce11 ---
    print("\n[2/2] Caenorhabditis elegans (ce11, GSE280347)...", flush=True)
    ce_seqs = load_fasta(EXT_DIR / "ce11" / "ce11.fa.gz", CE11_CHROMS)
    ce_m148 = to_half_int_148_mask(load_npz_dict(EXT_DIR / "ce11" / "ce11_whole147_mask.npz", CE11_CHROMS))
    patc = load_npz_dict(EXT_DIR / "ce11" / "ce11_patc_scores.npz", CE11_CHROMS)

    def build_outside_patc(thresh: int) -> dict[str, np.ndarray]:
        res = {}
        for c in CE11_CHROMS:
            p = patc[c] >= thresh
            cs = np.concatenate([[0], np.cumsum(p, dtype=np.int64)])
            L = p.size
            ok = np.zeros(L, dtype=np.bool_)
            idx = np.arange(73, L - 75)
            ok[idx] = (cs[idx + 75] - cs[idx - 73]) == 0
            res[c] = ce_m148[c] & ok
        return res

    ce_masks = {
        "outside_PATC_275": build_outside_patc(275),
        "outside_PATC_100": build_outside_patc(100),
    }
    ce_dir = EXT_DIR / "ce11" / "gse280347"
    ce_files = {
        "CPD_0h_Rep1": "GSM8595188_R1WTL1CPD0h_dip.bed.gz",
        "CPD_0h_Rep2": "GSM8595189_R2WTL1CPD0h_dip.bed.gz",
        "CPD_nak_Rep1": "GSM9094672_R1WTL1CPDnak_dip.bed.gz",
        "CPD_nak_Rep2": "GSM9094676_R2WTL1CPDnak_dip.bed.gz",
        "CPD_noUV_Rep1": "GSM9097180_R1WTL1CPDnoUV_dip.bed.gz",
        "CPD_noUV_Rep2": "GSM9094677_R2WTL1CPDnoUV_dip.bed.gz",
        "CPD_8h_Rep1": "GSM8595190_R1WTL1CPD8h_dip.bed.gz",
        "CPD_8h_Rep2": "GSM8595191_R2WTL1CPD8h_dip.bed.gz",
        "CPD_24h_Rep1": "GSM8595192_R1WTL1CPD24h_dip.bed.gz",
        "CPD_24h_Rep2": "GSM8595193_R2WTL1CPD24h_dip.bed.gz",
        "CPD_48h_Rep1": "GSM8595194_R1WTL1CPD48h_dip.bed.gz",
        "CPD_48h_Rep2": "GSM8595195_R2WTL1CPD48h_dip.bed.gz",
    }
    ce_libs, ce_reads = {}, {}
    for name, fn in ce_files.items():
        ce_libs[name] = parse_ce11_beds_counts([ce_dir / fn], ce_m148, CE11_CHROMS)
        ce_reads[name] = total_reads(ce_libs[name])
    print(f"  ce11 valid-mask reads: {ce_reads}", flush=True)

    m_target_0h_nak_repair = min(ce_reads[k] for k in ce_files if "noUV" not in k)
    print(f"  ce11 equal-depth target (0h/nak/8-48h) = {m_target_0h_nak_repair:,}", flush=True)

    all4_pairings = [
        ("Rep1_minus_Nak1", "CPD_0h_Rep1", "CPD_nak_Rep1"),
        ("Rep1_minus_Nak2", "CPD_0h_Rep1", "CPD_nak_Rep2"),
        ("Rep2_minus_Nak1", "CPD_0h_Rep2", "CPD_nak_Rep1"),
        ("Rep2_minus_Nak2", "CPD_0h_Rep2", "CPD_nak_Rep2"),
        ("NoUV1_minus_Nak1", "CPD_noUV_Rep1", "CPD_nak_Rep1"),
        ("NoUV2_minus_Nak2", "CPD_noUV_Rep2", "CPD_nak_Rep2"),
        ("8h_R1_minus_Nak1", "CPD_8h_Rep1", "CPD_nak_Rep1"),
        ("8h_R2_minus_Nak2", "CPD_8h_Rep2", "CPD_nak_Rep2"),
        ("24h_R1_minus_Nak1", "CPD_24h_Rep1", "CPD_nak_Rep1"),
        ("24h_R2_minus_Nak2", "CPD_24h_Rep2", "CPD_nak_Rep2"),
        ("48h_R1_minus_Nak1", "CPD_48h_Rep1", "CPD_nak_Rep1"),
        ("48h_R2_minus_Nak2", "CPD_48h_Rep2", "CPD_nak_Rep2"),
    ]

    ce_out: dict = {
        "valid_mask_reads_per_library": ce_reads,
        "equal_depth_target_0h_nak_repair": m_target_0h_nak_repair,
        "strata": {},
    }
    for s_idx, (sname, smask) in enumerate(ce_masks.items()):
        print(f"\n  --- Stratum: {sname} ---", flush=True)
        smatchers = {
            km: {c: _KmerLocalMatcher(ce_seqs[c], smask[c], k_mode=km, min_d=200, max_d=500) for c in CE11_CHROMS}
            for km in ("6mer", "4mer")
        }
        eq_thin, rw_thin = {}, {}
        for i, (name, lib) in enumerate(ce_libs.items()):
            t_m = m_target_0h_nak_repair if "noUV" not in name else ce_reads[name]
            eq_thin[name], _ = downsample_equal_reads_then_thin(lib, t_m, smask, seed=8100 + s_idx * 500 + i * 13)
            rw_thin[name], _ = read_weighted_thin(lib, smask, seed=8200 + s_idx * 500 + i * 13)

        s_res = {
            "equal_depth_6mer": eval_arm_set(eq_thin, ce_seqs, smatchers["6mer"], P6, tmpl, CE11_CHROMS, all4_pairings, 8300 + s_idx * 1000),
            "equal_depth_4mer": eval_arm_set(eq_thin, ce_seqs, smatchers["4mer"], P6, tmpl, CE11_CHROMS, all4_pairings, 8400 + s_idx * 1000),
            "read_weighted_6mer": eval_arm_set(rw_thin, ce_seqs, smatchers["6mer"], P6, tmpl, CE11_CHROMS, all4_pairings, 8500 + s_idx * 1000),
            "read_weighted_4mer": eval_arm_set(rw_thin, ce_seqs, smatchers["4mer"], P6, tmpl, CE11_CHROMS, all4_pairings, 8600 + s_idx * 1000),
        }
        for mode in ("equal_depth_6mer", "equal_depth_4mer", "read_weighted_6mer", "read_weighted_4mer"):
            pcs = s_res[mode]["paired_contrasts"]
            p4 = [f"{k}={pcs[k]['rank12']['signed_diff_0deg']:+.4f}({pcs[k]['rank12']['phi_diff_deg']:+.1f}°)" for k in ("Rep1_minus_Nak1", "Rep1_minus_Nak2", "Rep2_minus_Nak1", "Rep2_minus_Nak2")]
            r8 = pcs["8h_R1_minus_Nak1"]["rank12"]["signed_diff_0deg"]
            r24 = pcs["24h_R1_minus_Nak1"]["rank12"]["signed_diff_0deg"]
            r48 = pcs["48h_R1_minus_Nak1"]["rank12"]["signed_diff_0deg"]
            print(f"    [{mode:18s}] " + " | ".join(p4) + f" || 8/24/48h R1={r8:+.3f}/{r24:+.3f}/{r48:+.3f}", flush=True)
        ce_out["strata"][sname] = s_res

    out["celegans_ce11"] = ce_out
    out["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {out['runtime_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
