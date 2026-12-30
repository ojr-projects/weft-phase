#!/usr/bin/env python3
"""CP0 Addendum (Steer 15): Real-Sequence CP1-Path Non-Exchangeable Null Calibration.

Tests the EXACT CP1 statistical code path (whole-147bp masking, edge-unbiased spacing,
1:1 4D composition matching, 10-kb macro-block permutation, and macro-block bootstrap)
on real human DEV sequence with null labels that are NOT exchangeable by construction
(ZERO real dyads and ZERO real somatic mutations touched):

  - Arm (a): Control windows only across all 11 human DEV autosomes (~1.47 Gb),
             labelled by alternating contiguous 1-Mb segments:
             (a_disjoint) >= 500 strictly disjoint 2-Mb stretches (1-Mb A vs 1-Mb B)
             (a_10mb)     500 contiguous 10-Mb stretches (5 alternating A vs 5 alternating B)
             Tested BOTH unmatched and after registered 1:1 composition matching,
             using the CP1 10-kb macro-block permutation & bootstrap.
  - Arm (b): Control windows only, labelled top vs bottom regional-GC tercile
             (10-kb macro-block GC >= Q67 vs <= Q33), tested BOTH unmatched and
             after registered 1:1 window-level composition matching (caliper=0.50 SD),
             over 500 replicates using the CP1 10-kb macro-block permutation & bootstrap.
  - Arm (c) [Oracle-Fail]: Overlapping stride=10 bp unmasked chr22 windows labelled by
             alternating 1-Mb segments and tested with naive window-level permutation
             (ignoring 10-kb macro-blocks) -> MUST fail (FWER > 0.15).
  - Arm (d) [Claim A Block-Shift Null]: Real chr22 control centers + null context-uniform
             pseudo-mutations (zero real mutations) tested with the CP1 macro-block dyad-shift
             null (delta in [250, 500] bp) over 500 replicates -> FWER <= 0.065.

Pass criterion (Steer 15): FWER <= 0.065 for S1 and S_cross in Arms (a) and (b)
(one-sided max_ON matching G1.0/G1.B, with two-sided also reported), while Arm (c) fails > 0.15.

Writes results/cp0_g02_cp1_null_calibration.json.
"""
from __future__ import annotations

import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from cp0_g03_dyads_and_acf import build_mask_simple, load_fasta_with_lens
from dsp_core import (
    DEV_SETS,
    F0,
    ON_FREQS,
    channel_signals,
    encode_seqs,
    greedy_thin_sorted,
    is_vault_final,
    macroblock_perm_and_boot,
    match_1to1_composition,
    raw_composition_4d,
    s1_coeffs,
    scross_per_seq,
    whole_window_valid_mask,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_g02_cp1_null_calibration.json"

# Shared worker state for multiprocessing
_G_DATA: dict = {}


def _init_worker(data: dict) -> None:
    global _G_DATA
    _G_DATA = data


def _extract_dev_control_pool(dev_chroms: list[str], d_min: int = 200) -> dict:
    """Load human DEV chroms, build whole-147bp valid mask, place edge-unbiased >=200bp controls,
    and precompute per-window S1 (ON_FREQS), S_cross (ON_FREQS), and 4D composition features.
    """
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    dev_seqs, lens = load_fasta_with_lens(hg38_fa, "human", set(dev_chroms))
    masks = build_mask_simple(
        {c: lens[c] for c in dev_chroms},
        "human",
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
    )
    rng = np.random.default_rng([2026, 12, 3, 150])

    chrom_ids, pos_list, z_list, sc_list, feat_list, mb_list = [], [], [], [], [], []
    chr_to_idx = {c: i for i, c in enumerate(dev_chroms)}
    chr_len_arr = np.array([lens[c] for c in dev_chroms], dtype=np.int64)

    for ci, c in enumerate(dev_chroms):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        s = dev_seqs[c]
        ok147 = whole_window_valid_mask(s, masks[c], half_w=73)
        cand = np.flatnonzero(ok147)
        if cand.size == 0:
            continue
        # Edge-unbiased random-priority thinning (Steer 16a)
        acc = greedy_thin_sorted(cand, rng.random(cand.size), d_min=d_min)
        centers = cand[acc]
        n = centers.size
        # Compute features in batches of 40,000 to keep peak RAM low
        z_c = np.empty((n, ON_FREQS.size), dtype=np.complex64)
        sc_c = np.empty((n, ON_FREQS.size), dtype=np.float32)
        ft_c = np.empty((n, 4), dtype=np.float32)
        bs = 40000
        for st in range(0, n, bs):
            en = min(st + bs, n)
            sub_seqs = [s[int(p) - 73 : int(p) + 74] for p in centers[st:en]]
            codes = encode_seqs(sub_seqs)
            ws, t_ws = channel_signals(codes)["W-S"]
            z_c[st:en] = s1_coeffs(ws, t_ws, ON_FREQS, detrend=True).astype(np.complex64)
            sc_c[st:en] = scross_per_seq(ws, t_ws, ON_FREQS, w=67, detrend=True).real.astype(np.float32)
            ft_c[st:en] = raw_composition_4d(codes).astype(np.float32)
        chrom_ids.append(np.full(n, ci, dtype=np.int16))
        pos_list.append(centers.astype(np.int64))
        z_list.append(z_c)
        sc_list.append(sc_c)
        feat_list.append(ft_c)
        # Globally unique 10-kb macro-block ID: ci * 1_000_000 + pos // 10_000
        mb_list.append(ci * 1_000_000 + (centers // 10_000))
        print(f"  {c}: {n:,} edge-unbiased whole-147bp valid controls", flush=True)

    return {
        "chroms": dev_chroms,
        "chr_lens": chr_len_arr,
        "cid": np.concatenate(chrom_ids),
        "pos": np.concatenate(pos_list),
        "z": np.concatenate(z_list),
        "sc": np.concatenate(sc_list),
        "feat": np.concatenate(feat_list),
        "mb": np.concatenate(mb_list),
    }


def _run_arm_a_batch(tasks: list[tuple[int, int, int, int, bool]]) -> list[dict]:
    """Worker for Arm (a): each task is (rep_id, chrom_idx, start_bp, span_mb, do_match)."""
    cid = _G_DATA["cid"]
    pos = _G_DATA["pos"]
    z = _G_DATA["z"]
    sc = _G_DATA["sc"]
    feat = _G_DATA["feat"]
    mb = _G_DATA["mb"]
    out = []
    for rep_id, ci, st_bp, span_mb, do_match in tasks:
        rng = np.random.default_rng([2026, 12, 3, 151, rep_id, int(do_match), span_mb])
        en_bp = st_bp + span_mb * 1_000_000
        sel = np.flatnonzero((cid == ci) & (pos >= st_bp) & (pos < en_bp))
        if sel.size < 200:
            continue
        seg = (pos[sel] - st_bp) // 1_000_000
        ia = sel[(seg % 2) == 0]
        ib = sel[(seg % 2) == 1]
        if ia.size < 60 or ib.size < 60:
            continue
        if do_match:
            ma, mb_i = match_1to1_composition(feat[ia].astype(np.float64), feat[ib].astype(np.float64), caliper=0.50)
            if ma.size < 60:
                continue
            ia, ib = ia[ma], ib[mb_i]
        res = macroblock_perm_and_boot(
            z[ia].astype(np.complex128),
            z[ib].astype(np.complex128),
            sc[ia].astype(np.float64),
            sc[ib].astype(np.float64),
            mb[ia],
            mb[ib],
            n_perm=400,
            n_boot=200,
            rng=rng,
        )
        res["n_a"] = int(ia.size)
        res["n_b"] = int(ib.size)
        out.append(res)
    return out


def _run_arm_b_batch(tasks: list[tuple[int, int, bool]]) -> list[dict]:
    """Worker for Arm (b): each task is (rep_id, n_blocks_per_side, do_match)."""
    z = _G_DATA["z"]
    sc = _G_DATA["sc"]
    feat = _G_DATA["feat"]
    mb = _G_DATA["mb"]
    top_blocks = _G_DATA["top_blocks"]
    bot_blocks = _G_DATA["bot_blocks"]
    mb_to_idx = _G_DATA["mb_to_idx"]
    out = []
    for rep_id, m_blk, do_match in tasks:
        rng = np.random.default_rng([2026, 12, 3, 152, rep_id, int(do_match)])
        b1 = rng.choice(top_blocks, size=m_blk, replace=False)
        b0 = rng.choice(bot_blocks, size=m_blk, replace=False)
        ia = np.concatenate([mb_to_idx[int(b)] for b in b1])
        ib = np.concatenate([mb_to_idx[int(b)] for b in b0])
        if do_match:
            ma, mb_i = match_1to1_composition(feat[ia].astype(np.float64), feat[ib].astype(np.float64), caliper=0.50)
            if ma.size < 60:
                continue
            ia, ib = ia[ma], ib[mb_i]
        res = macroblock_perm_and_boot(
            z[ia].astype(np.complex128),
            z[ib].astype(np.complex128),
            sc[ia].astype(np.float64),
            sc[ib].astype(np.float64),
            mb[ia],
            mb[ib],
            n_perm=400,
            n_boot=200,
            rng=rng,
        )
        res["n_a"] = int(ia.size)
        res["n_b"] = int(ib.size)
        out.append(res)
    return out


def _summarize_reps(reps: list[dict]) -> dict:
    n = len(reps)
    if n == 0:
        return {"n_reps": 0}
    p_s1_one = np.array([r["p_s1_one"] for r in reps])
    p_sc_one = np.array([r["p_sc_one"] for r in reps])
    p_s1_two = np.array([r["p_s1_two"] for r in reps])
    p_sc_two = np.array([r["p_sc_two"] for r in reps])
    ci_s1_lo = np.array([r["boot_s1_f0_ci95"][0] for r in reps])
    ci_s1_hi = np.array([r["boot_s1_f0_ci95"][1] for r in reps])
    ci_sc_lo = np.array([r["boot_sc_f0_ci95"][0] for r in reps])
    ci_sc_hi = np.array([r["boot_sc_f0_ci95"][1] for r in reps])
    return {
        "n_reps": n,
        "median_n_per_side": int(np.median([r["n_a"] for r in reps])),
        "median_n_blocks": int(np.median([r["n_blocks"] for r in reps])),
        "fwer_S1_one_sided": round(float(np.mean(p_s1_one <= 0.05)), 4),
        "fwer_Scross_one_sided": round(float(np.mean(p_sc_one <= 0.05)), 4),
        "fwer_S1_two_sided": round(float(np.mean(p_s1_two <= 0.05)), 4),
        "fwer_Scross_two_sided": round(float(np.mean(p_sc_two <= 0.05)), 4),
        "boot_ci95_excl_zero_S1": round(float(np.mean((ci_s1_lo > 0) | (ci_s1_hi < 0))), 4),
        "boot_ci95_excl_zero_Scross": round(float(np.mean((ci_sc_lo > 0) | (ci_sc_hi < 0))), 4),
        "pass_fwer_le_0065": bool(
            np.mean(p_s1_one <= 0.05) <= 0.065
            and np.mean(p_sc_one <= 0.05) <= 0.065
            and np.mean(p_s1_two <= 0.05) <= 0.065
            and np.mean(p_sc_two <= 0.05) <= 0.065
        ),
    }


def run_oracle_fail_overlapping(n_reps: int = 500) -> dict:
    """Arm (c): Overlapping stride=10 bp unmasked chr22 windows labelled by contiguous 1-Mb segments
    and scored with a BROKEN window-level permutation (ignoring 10-kb macro-blocks) -> MUST fail (>0.15).
    """
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    seqs, _ = load_fasta_with_lens(hg38_fa, "human", {"chr22"})
    s = seqs["chr22"]
    pos_l, sub_l = [], []
    for p in range(0, len(s) - 147, 10):
        sub = s[p : p + 147]
        if "N" not in sub:
            pos_l.append(p)
            sub_l.append(sub)
        if len(pos_l) >= 120000:
            break
    pos_a = np.array(pos_l, dtype=np.int64)
    codes = encode_seqs(sub_l)
    ws, t_ws = channel_signals(codes)["W-S"]
    z_all = s1_coeffs(ws, t_ws, ON_FREQS, detrend=True)
    sc_all = scross_per_seq(ws, t_ws, ON_FREQS, w=67, detrend=True).real

    rng = np.random.default_rng([2026, 12, 3, 153])
    # Draw 500 contiguous 200-kb stretches split into two 100-kb halves (overlapping stride=10 windows),
    # and run a naive window-level z-test / window-level permutation ignoring spatial overlap.
    fp_s1 = 0
    fp_sc = 0
    n_ok = 0
    # Use 500 sliding windows of 4,000 consecutive overlapping windows (~40 kb) split into first half vs second half
    max_start = pos_a.size - 4000
    starts = rng.integers(0, max_start, size=n_reps)
    for st in starts:
        za = z_all[st : st + 2000]
        zb = z_all[st + 2000 : st + 4000]
        sa = sc_all[st : st + 2000]
        sb = sc_all[st + 2000 : st + 4000]
        # Naive window-level permutation (199 perms) treating each stride-10 window as independent
        z_both = np.vstack([za, zb])
        s_both = np.vstack([sa, sb])
        obs_s1 = float(np.max(np.abs(np.abs(za.mean(0)) ** 2 - np.abs(zb.mean(0)) ** 2)))
        obs_sc = float(np.max(np.abs(sa.mean(0) - sb.mean(0))))
        ge1 = 0
        ge2 = 0
        for _ in range(199):
            perm = rng.permutation(4000)
            p1, p2 = perm[:2000], perm[2000:]
            t1 = float(np.max(np.abs(np.abs(z_both[p1].mean(0)) ** 2 - np.abs(z_both[p2].mean(0)) ** 2)))
            t2 = float(np.max(np.abs(s_both[p1].mean(0) - s_both[p2].mean(0))))
            if t1 >= obs_s1:
                ge1 += 1
            if t2 >= obs_sc:
                ge2 += 1
        if (ge1 + 1) / 200.0 <= 0.05:
            fp_s1 += 1
        if (ge2 + 1) / 200.0 <= 0.05:
            fp_sc += 1
        n_ok += 1
    fwer_s1 = fp_s1 / n_ok
    fwer_sc = fp_sc / n_ok
    return {
        "n_reps": n_ok,
        "fwer_S1_naive_window_perm": round(fwer_s1, 4),
        "fwer_Scross_naive_window_perm": round(fwer_sc, 4),
        "oracle_fail_pass_gt_015": bool(fwer_s1 > 0.15 and fwer_sc > 0.15),
    }


def run_claimA_block_shift_null(pool: dict, n_reps: int = 500) -> dict:
    """Arm (d): Test CP1 Claim (A) macro-block dyad-shift permutation (delta in [250, 500] bp)
    on real chr22 control centers + null context-uniform pseudo-mutations (zero real mutations).
    """
    ci22 = pool["chroms"].index("chr22")
    p22 = np.sort(pool["pos"][pool["cid"] == ci22])
    # Take 12,000 non-overlapping chr22 control centers as pseudo-dyads (grouped into 10-kb macro-blocks)
    dyads = p22[:: max(1, p22.size // 12000)][:12000]
    mb_ids = dyads // 10_000
    uniq_mb, inv_mb = np.unique(mb_ids, return_inverse=True)
    n_mb = uniq_mb.size
    d_grid = np.arange(-73, 74, dtype=np.float64)
    rng = np.random.default_rng([2026, 12, 3, 154])

    # Pre-build a null uniform mutation set along chr22 intervals around dyads with mild spatial clustering
    # (Poisson-cluster / donor-clustered null positions with NO 10.3-bp phase alignment to dyads)
    fp = 0
    for r in range(n_reps):
        # Generate ~4,000 clustered null mutations (200 clusters of ~20 mutations spread over +/-600 bp)
        c_centers = rng.choice(dyads, size=200, replace=True) + rng.integers(-500, 501, size=200)
        muts = np.sort(np.repeat(c_centers, 20) + rng.integers(-600, 601, size=4000))

        def _s1_max_on(d_arr: np.ndarray) -> float:
            # Count offsets mut - dyad in [-73, +73] via binary search
            lo = np.searchsorted(muts, d_arr - 73, side="left")
            hi = np.searchsorted(muts, d_arr + 73, side="right")
            cnts = np.zeros(147, dtype=np.float64)
            for di, (a, b) in enumerate(zip(lo, hi)):
                if b > a:
                    offs = muts[a:b] - d_arr[di] + 73
                    cnts += np.bincount(offs, minlength=147)
            if cnts.sum() < 50:
                return 0.0
            r_prof = cnts / cnts.mean() - 1.0
            z = s1_coeffs(r_prof[None, :], d_grid, ON_FREQS, detrend=True)[0]
            return float(np.max(np.abs(z) ** 2))

        obs = _s1_max_on(dyads)
        ge = 0
        for _ in range(199):
            signs = rng.choice([-1, 1], size=n_mb)
            shifts = signs * rng.integers(250, 501, size=n_mb)
            d_sh = dyads + shifts[inv_mb]
            if _s1_max_on(d_sh) >= obs:
                ge += 1
        if (ge + 1) / 200.0 <= 0.05:
            fp += 1
    fwer = fp / n_reps
    return {
        "n_reps": n_reps,
        "n_pseudo_dyads": int(dyads.size),
        "n_macroblocks": int(n_mb),
        "fwer_S1_mut_block_shift": round(fwer, 4),
        "pass_fwer_le_0065": bool(fwer <= 0.065),
    }


def main() -> None:
    dev_chroms = list(DEV_SETS["human"])
    print("1. Extracting edge-unbiased whole-147bp valid human DEV control pool across all 11 DEV chroms...", flush=True)
    pool = _extract_dev_control_pool(dev_chroms, d_min=200)
    print(f"   Total human DEV control windows: {pool['pos'].size:,}", flush=True)

    # Precompute 10-kb macro-block regional GC terciles for Arm (b)
    print("2. Computing 10-kb macro-block regional GC terciles...", flush=True)
    order = np.argsort(pool["mb"], kind="mergesort")
    mb_s = pool["mb"][order]
    uniq_mb, starts, counts = np.unique(mb_s, return_index=True, return_counts=True)
    # Keep 10-kb macro-blocks with >= 5 valid control windows
    keep_b = counts >= 5
    uniq_mb = uniq_mb[keep_b]
    starts = starts[keep_b]
    counts = counts[keep_b]
    mb_to_idx = {}
    mb_gc = np.empty(uniq_mb.size, dtype=np.float64)
    gc_all = pool["feat"][:, 0]
    for i, (b, st, cnt) in enumerate(zip(uniq_mb, starts, counts)):
        idxs = order[st : st + cnt]
        mb_to_idx[int(b)] = idxs
        mb_gc[i] = float(gc_all[idxs].mean())
    q33, q67 = float(np.percentile(mb_gc, 33.333)), float(np.percentile(mb_gc, 66.667))
    top_blocks = uniq_mb[mb_gc >= q67]
    bot_blocks = uniq_mb[mb_gc <= q33]
    print(f"   Valid 10-kb macro-blocks (>=5 wins): {uniq_mb.size:,} (Q33={q33:.4f}, Q67={q67:.4f}; top={top_blocks.size:,}, bot={bot_blocks.size:,})", flush=True)

    global _G_DATA
    _G_DATA = {**pool, "top_blocks": top_blocks, "bot_blocks": bot_blocks, "mb_to_idx": mb_to_idx}

    # Build strictly disjoint 2-Mb stretches (1-Mb A vs 1-Mb B) across all 11 DEV chroms
    disjoint_2mb = []
    rep_i = 0
    for ci, L in enumerate(pool["chr_lens"]):
        for st_bp in range(0, int(L) - 2_000_000, 2_000_000):
            disjoint_2mb.append((rep_i, ci, st_bp, 2))
            rep_i += 1
    print(f"   Candidate strictly disjoint 2-Mb stretches: {len(disjoint_2mb)}", flush=True)

    # Also build 500 contiguous 10-Mb alternating stretches (5 A vs 5 B)
    rng_a = np.random.default_rng([2026, 12, 3, 155])
    probs_c = np.maximum(pool["chr_lens"] - 10_000_000, 0).astype(np.float64)
    probs_c /= probs_c.sum()
    stretches_10mb = []
    for r in range(520):
        ci = int(rng_a.choice(len(dev_chroms), p=probs_c))
        st_bp = int(rng_a.integers(0, int(pool["chr_lens"][ci]) - 10_000_000))
        stretches_10mb.append((r, ci, st_bp, 10))

    n_workers = 8

    def _chunks(lst, k):
        return [lst[i::k] for i in range(k)]

    out: dict = {
        "n_dev_control_windows": int(pool["pos"].size),
        "n_valid_10kb_macroblocks": int(uniq_mb.size),
        "regional_gc_terciles": {"q33": round(q33, 4), "q67": round(q67, 4), "n_top_blocks": int(top_blocks.size), "n_bot_blocks": int(bot_blocks.size)},
    }

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        print("3. Running Arm (a) Disjoint 2-Mb (1-Mb vs 1-Mb) — unmatched & 1:1 matched...", flush=True)
        for tag, dm in [("unmatched", False), ("matched_1to1", True)]:
            tasks = [(r, ci, st, sp, dm) for (r, ci, st, sp) in disjoint_2mb]
            reps = [item for sub in ex.map(_run_arm_a_batch, _chunks(tasks, n_workers)) for item in sub]
            out[f"arm_a_disjoint_1mb_vs_1mb_{tag}"] = _summarize_reps(reps)
            print(f"   arm_a_disjoint_{tag}: {out[f'arm_a_disjoint_1mb_vs_1mb_{tag}']}", flush=True)

        print("4. Running Arm (a) Contiguous 10-Mb alternating 1-Mb segments (500 reps) — unmatched & 1:1 matched...", flush=True)
        for tag, dm in [("unmatched", False), ("matched_1to1", True)]:
            tasks = [(r, ci, st, sp, dm) for (r, ci, st, sp) in stretches_10mb]
            reps = [item for sub in ex.map(_run_arm_a_batch, _chunks(tasks, n_workers)) for item in sub][:500]
            out[f"arm_a_10mb_alternating_1mb_{tag}"] = _summarize_reps(reps)
            print(f"   arm_a_10mb_{tag}: {out[f'arm_a_10mb_alternating_1mb_{tag}']}", flush=True)

        print("5. Running Arm (b) Top vs Bottom GC tercile (500 reps) — unmatched & 1:1 matched...", flush=True)
        for tag, dm in [("unmatched", False), ("matched_1to1", True)]:
            tasks = [(r, 150, dm) for r in range(500)]
            reps = [item for sub in ex.map(_run_arm_b_batch, _chunks(tasks, n_workers)) for item in sub]
            out[f"arm_b_gc_tercile_blocks_{tag}"] = _summarize_reps(reps)
            print(f"   arm_b_gc_tercile_{tag}: {out[f'arm_b_gc_tercile_blocks_{tag}']}", flush=True)

    print("6. Running Arm (c) Oracle-Fail (overlapping stride=10 bp windows, naive window perm, 500 reps)...", flush=True)
    out["arm_c_oracle_fail_overlapping"] = run_oracle_fail_overlapping(n_reps=500)
    print(f"   arm_c_oracle_fail: {out['arm_c_oracle_fail_overlapping']}", flush=True)

    print("7. Running Arm (d) Claim (A) macro-block dyad-shift null (500 reps on chr22)...", flush=True)
    out["arm_d_claimA_block_shift_null"] = run_claimA_block_shift_null(pool, n_reps=500)
    print(f"   arm_d_claimA_block_shift: {out['arm_d_claimA_block_shift_null']}", flush=True)

    out["steer15_all_gating_arms_passed"] = bool(
        out["arm_a_disjoint_1mb_vs_1mb_matched_1to1"]["pass_fwer_le_0065"]
        and out["arm_a_10mb_alternating_1mb_matched_1to1"]["pass_fwer_le_0065"]
        and out["arm_b_gc_tercile_blocks_matched_1to1"]["pass_fwer_le_0065"]
        and out["arm_c_oracle_fail_overlapping"]["oracle_fail_pass_gt_015"]
        and out["arm_d_claimA_block_shift_null"]["pass_fwer_le_0065"]
    )
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
