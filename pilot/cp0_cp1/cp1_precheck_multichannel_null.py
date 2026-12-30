#!/usr/bin/env python3
"""CP1 Pre-Check (Claude Fable Pass 5 Conditions 1 & 2 — BEFORE reading any real dyad contrast):

Runs Steer 15 non-exchangeable real-sequence calibration Arms (a) and (b) across ALL FOUR
biophysical channels (W-S, WW-SS, TA-AT, YR-RY) and for the exact registered narrowband
statistics R_nb(T_diff) and Delta_nb(T_diff) with 1,000-resample macro-block bootstrap CIs.

ZERO real dyads and ZERO real somatic mutations are read by this script.

Writes:
  - results/cp1_precheck_multichannel_null.json
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from cp0_g03_dyads_and_acf import build_mask_simple, load_fasta_with_lens
from dsp_core import (
    ALL_FREQS,
    CHANNELS,
    N_ON,
    channel_signals,
    encode_seqs,
    greedy_thin_sorted,
    is_vault_final,
    match_1to1_composition,
    raw_composition_4d,
    s1_coeffs,
    scross_per_seq,
    whole_window_valid_mask,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp1_precheck_multichannel_null.json"

# 8 large human DEV chroms (~1.16 Gb -> >550 strictly disjoint 2-Mb stretches, >90k 10-kb blocks)
PRECHECK_CHROMS = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr22")
_G: dict = {}


def _extract_pool(chroms: tuple[str, ...], d_min: int = 200) -> dict:
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    dev_seqs, lens = load_fasta_with_lens(hg38_fa, "human", set(chroms))
    masks = build_mask_simple(
        {c: lens[c] for c in chroms},
        "human",
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
    )
    rng = np.random.default_rng([2026, 12, 3, 210])
    F = ALL_FREQS.size
    cid_l, pos_l, mb_l, feat_l = [], [], [], []
    z_by_ch: dict[str, list[np.ndarray]] = {ch: [] for ch in CHANNELS}
    sc_by_ch: dict[str, list[np.ndarray]] = {ch: [] for ch in CHANNELS}
    chr_lens = np.array([lens[c] for c in chroms], dtype=np.int64)

    for ci, c in enumerate(chroms):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        s = dev_seqs[c]
        ok147 = whole_window_valid_mask(s, masks[c], half_w=73)
        cand = np.flatnonzero(ok147)
        acc = greedy_thin_sorted(cand, rng.random(cand.size), d_min=d_min)
        centers = cand[acc]
        n = centers.size
        ft_c = np.empty((n, 4), dtype=np.float32)
        zc_d = {ch: np.empty((n, F), dtype=np.complex64) for ch in CHANNELS}
        scc_d = {ch: np.empty((n, F), dtype=np.float32) for ch in CHANNELS}
        bs = 30000
        for st in range(0, n, bs):
            en = min(st + bs, n)
            codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in centers[st:en]])
            ft_c[st:en] = raw_composition_4d(codes).astype(np.float32)
            sigs = channel_signals(codes)
            for ch in CHANNELS:
                x, t = sigs[ch]
                zc_d[ch][st:en] = s1_coeffs(x, t, ALL_FREQS, detrend=True).astype(np.complex64)
                scc_d[ch][st:en] = scross_per_seq(x, t, ALL_FREQS, w=67, detrend=True).real.astype(np.float32)
        cid_l.append(np.full(n, ci, dtype=np.int16))
        pos_l.append(centers.astype(np.int64))
        mb_l.append(ci * 1_000_000 + (centers // 10_000))
        feat_l.append(ft_c)
        for ch in CHANNELS:
            z_by_ch[ch].append(zc_d[ch])
            sc_by_ch[ch].append(scc_d[ch])
        print(f"  {c}: {n:,} edge-unbiased whole-147bp controls (4 channels x 63 freqs)", flush=True)

    return {
        "chroms": chroms,
        "chr_lens": chr_lens,
        "cid": np.concatenate(cid_l),
        "pos": np.concatenate(pos_l),
        "mb": np.concatenate(mb_l),
        "feat": np.concatenate(feat_l),
        "z": {ch: np.concatenate(z_by_ch[ch]) for ch in CHANNELS},
        "sc": {ch: np.concatenate(sc_by_ch[ch]) for ch in CHANNELS},
    }


def _eval_one_channel_fast(
    za: np.ndarray,
    zb: np.ndarray,
    sca: np.ndarray,
    scb: np.ndarray,
    mba: np.ndarray,
    mbb: np.ndarray,
    n_perm: int,
    n_boot: int,
    rng: np.random.Generator,
) -> dict:
    """Vectorized 10-kb macro-block permutation (max_ON) + 1,000-resample macro-block bootstrap
    for registered narrowband R_nb(T_diff) and Delta_nb(T_diff) on ALL_FREQS.
    """
    F = za.shape[1]
    all_mb = np.unique(np.concatenate([mba, mbb]))
    B = all_mb.size
    ia = np.searchsorted(all_mb, mba)
    ib = np.searchsorted(all_mb, mbb)

    n1 = np.bincount(ia, minlength=B).astype(np.float64)
    n0 = np.bincount(ib, minlength=B).astype(np.float64)
    zr1 = np.zeros((B, F), dtype=np.float64)
    zi1 = np.zeros((B, F), dtype=np.float64)
    sc1 = np.zeros((B, F), dtype=np.float64)
    zr0 = np.zeros((B, F), dtype=np.float64)
    zi0 = np.zeros((B, F), dtype=np.float64)
    sc0 = np.zeros((B, F), dtype=np.float64)
    np.add.at(zr1, ia, za.real)
    np.add.at(zi1, ia, za.imag)
    np.add.at(sc1, ia, sca)
    np.add.at(zr0, ib, zb.real)
    np.add.at(zi0, ib, zb.imag)
    np.add.at(sc0, ib, scb)

    N1, N0 = max(n1.sum(), 1.0), max(n0.sum(), 1.0)
    obs_s1 = (zr1.sum(0) / N1) ** 2 + (zi1.sum(0) / N1) ** 2 - (zr0.sum(0) / N0) ** 2 - (zi0.sum(0) / N0) ** 2
    obs_sc = (sc1.sum(0) / N1) - (sc0.sum(0) / N0)

    def _nb_batch(arr_2d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        m_on = arr_2d[:, :N_ON].max(axis=1)
        m_sb = np.abs(arr_2d[:, N_ON:]).max(axis=1)
        r_nb = np.where((m_on > 0.0) & (m_sb > 0.0), m_on / np.maximum(m_sb, 1e-30), 0.0)
        return r_nb, m_on - m_sb

    obs_r_s1, obs_d_s1 = _nb_batch(obs_s1[None, :])
    obs_r_sc, obs_d_sc = _nb_batch(obs_sc[None, :])
    obs_s1_one = float(obs_s1[:N_ON].max())
    obs_sc_one = float(obs_sc[:N_ON].max())
    obs_s1_two = float(np.abs(obs_s1[:N_ON]).max())
    obs_sc_two = float(np.abs(obs_sc[:N_ON]).max())

    pure = bool(np.all((n1 == 0) | (n0 == 0)))
    # 1. Permutation (pure block label permutation or within-block Rademacher flip)
    if pure:
        nb = n1 + n0
        zrb = zr1 + zr0
        zib = zi1 + zi0
        scb_b = sc1 + sc0
        b1_cnt = int(np.sum(n1 > 0))
        # Build (n_perm, B) indicator matrix
        M = np.zeros((n_perm, B), dtype=np.float64)
        for pi in range(n_perm):
            M[pi, rng.choice(B, size=b1_cnt, replace=False)] = 1.0
        M0 = 1.0 - M
        pn1 = np.maximum(M @ nb, 1.0)[:, None]
        pn0 = np.maximum(M0 @ nb, 1.0)[:, None]
        p_s1 = ((M @ zrb[:, :N_ON]) / pn1) ** 2 + ((M @ zib[:, :N_ON]) / pn1) ** 2 - ((M0 @ zrb[:, :N_ON]) / pn0) ** 2 - ((M0 @ zib[:, :N_ON]) / pn0) ** 2
        p_sc = (M @ scb_b[:, :N_ON]) / pn1 - (M0 @ scb_b[:, :N_ON]) / pn0
    else:
        fl = (rng.random((n_perm, B)) < 0.5).astype(np.float64)
        nf = 1.0 - fl
        pn1 = np.maximum(nf @ n1 + fl @ n0, 1.0)[:, None]
        pn0 = np.maximum(nf @ n0 + fl @ n1, 1.0)[:, None]
        p_s1 = (
            ((nf @ zr1[:, :N_ON] + fl @ zr0[:, :N_ON]) / pn1) ** 2
            + ((nf @ zi1[:, :N_ON] + fl @ zi0[:, :N_ON]) / pn1) ** 2
            - ((nf @ zr0[:, :N_ON] + fl @ zr1[:, :N_ON]) / pn0) ** 2
            - ((nf @ zi0[:, :N_ON] + fl @ zi1[:, :N_ON]) / pn0) ** 2
        )
        p_sc = (nf @ sc1[:, :N_ON] + fl @ sc0[:, :N_ON]) / pn1 - (nf @ sc0[:, :N_ON] + fl @ sc1[:, :N_ON]) / pn0

    p_s1_one = float((np.sum(p_s1.max(axis=1) >= obs_s1_one) + 1) / (n_perm + 1))
    p_sc_one = float((np.sum(p_sc.max(axis=1) >= obs_sc_one) + 1) / (n_perm + 1))
    p_s1_two = float((np.sum(np.abs(p_s1).max(axis=1) >= obs_s1_two) + 1) / (n_perm + 1))
    p_sc_two = float((np.sum(np.abs(p_sc).max(axis=1) >= obs_sc_two) + 1) / (n_perm + 1))

    # 2. Vectorized 1,000-resample macro-block bootstrap for Delta_nb(T_diff) (Condition 2!)
    if pure:
        i1 = np.flatnonzero(n1 > 0)
        i0 = np.flatnonzero(n0 > 0)
        W1 = rng.multinomial(i1.size, np.full(i1.size, 1.0 / i1.size), size=n_boot).astype(np.float64)
        W0 = rng.multinomial(i0.size, np.full(i0.size, 1.0 / i0.size), size=n_boot).astype(np.float64)
        bn1 = np.maximum(W1 @ n1[i1], 1.0)[:, None]
        bn0 = np.maximum(W0 @ n0[i0], 1.0)[:, None]
        bs1 = ((W1 @ zr1[i1]) / bn1) ** 2 + ((W1 @ zi1[i1]) / bn1) ** 2 - ((W0 @ zr0[i0]) / bn0) ** 2 - ((W0 @ zi0[i0]) / bn0) ** 2
        bsc = (W1 @ sc1[i1]) / bn1 - (W0 @ sc0[i0]) / bn0
    else:
        Wb = rng.multinomial(B, np.full(B, 1.0 / B), size=n_boot).astype(np.float64)
        bn1 = np.maximum(Wb @ n1, 1.0)[:, None]
        bn0 = np.maximum(Wb @ n0, 1.0)[:, None]
        bs1 = ((Wb @ zr1) / bn1) ** 2 + ((Wb @ zi1) / bn1) ** 2 - ((Wb @ zr0) / bn0) ** 2 - ((Wb @ zi0) / bn0) ** 2
        bsc = (Wb @ sc1) / bn1 - (Wb @ sc0) / bn0

    _, bd_s1 = _nb_batch(bs1)
    _, bd_sc = _nb_batch(bsc)
    d_s1_lo = float(np.percentile(bd_s1, 2.5))
    d_sc_lo = float(np.percentile(bd_sc, 2.5))

    return {
        "p_s1_one": p_s1_one,
        "p_sc_one": p_sc_one,
        "p_s1_two": p_s1_two,
        "p_sc_two": p_sc_two,
        "r_s1": float(obs_r_s1[0]),
        "r_sc": float(obs_r_sc[0]),
        "d_s1_lo95": d_s1_lo,
        "d_sc_lo95": d_sc_lo,
    }


def _worker_arm_a(tasks: list[tuple[int, int, int]]) -> list[dict]:
    cid, pos, feat, mb = _G["cid"], _G["pos"], _G["feat"], _G["mb"]
    z_d, sc_d = _G["z"], _G["sc"]
    out = []
    for rep_id, ci, st_bp in tasks:
        rng = np.random.default_rng([2026, 12, 3, 211, rep_id])
        sel = np.flatnonzero((cid == ci) & (pos >= st_bp) & (pos < st_bp + 2_000_000))
        if sel.size < 200:
            continue
        seg = (pos[sel] - st_bp) // 1_000_000
        ia = sel[seg == 0]
        ib = sel[seg == 1]
        if ia.size < 60 or ib.size < 60:
            continue
        ma, mb_i = match_1to1_composition(feat[ia].astype(np.float64), feat[ib].astype(np.float64), caliper=0.50)
        if ma.size < 60:
            continue
        ia, ib = ia[ma], ib[mb_i]
        row = {}
        for ch in CHANNELS:
            row[ch] = _eval_one_channel_fast(
                z_d[ch][ia].astype(np.complex128),
                z_d[ch][ib].astype(np.complex128),
                sc_d[ch][ia].astype(np.float64),
                sc_d[ch][ib].astype(np.float64),
                mb[ia],
                mb[ib],
                n_perm=400,
                n_boot=1000,
                rng=rng,
            )
        out.append(row)
    return out


def _worker_arm_b(tasks: list[int]) -> list[dict]:
    feat, mb = _G["feat"], _G["mb"]
    z_d, sc_d = _G["z"], _G["sc"]
    top_b, bot_b, mb_idx = _G["top_b"], _G["bot_b"], _G["mb_idx"]
    out = []
    for rep_id in tasks:
        rng = np.random.default_rng([2026, 12, 3, 212, rep_id])
        b1 = rng.choice(top_b, size=150, replace=False)
        b0 = rng.choice(bot_b, size=150, replace=False)
        ia = np.concatenate([mb_idx[int(b)] for b in b1])
        ib = np.concatenate([mb_idx[int(b)] for b in b0])
        ma, mb_i = match_1to1_composition(feat[ia].astype(np.float64), feat[ib].astype(np.float64), caliper=0.50)
        if ma.size < 60:
            continue
        ia, ib = ia[ma], ib[mb_i]
        row = {}
        for ch in CHANNELS:
            row[ch] = _eval_one_channel_fast(
                z_d[ch][ia].astype(np.complex128),
                z_d[ch][ib].astype(np.complex128),
                sc_d[ch][ia].astype(np.float64),
                sc_d[ch][ib].astype(np.float64),
                mb[ia],
                mb[ib],
                n_perm=400,
                n_boot=1000,
                rng=rng,
            )
        out.append(row)
    return out


def _summarize_arm(reps: list[dict]) -> dict:
    n = len(reps)
    res = {"n_reps": n, "channels": {}}
    for ch in CHANNELS:
        p1_o = np.array([r[ch]["p_s1_one"] for r in reps])
        pc_o = np.array([r[ch]["p_sc_one"] for r in reps])
        p1_t = np.array([r[ch]["p_s1_two"] for r in reps])
        pc_t = np.array([r[ch]["p_sc_two"] for r in reps])
        r1 = np.array([r[ch]["r_s1"] for r in reps])
        rc = np.array([r[ch]["r_sc"] for r in reps])
        d1 = np.array([r[ch]["d_s1_lo95"] for r in reps])
        dc = np.array([r[ch]["d_sc_lo95"] for r in reps])
        res["channels"][ch] = {
            "fwer_S1_one": round(float(np.mean(p1_o <= 0.05)), 4),
            "fwer_S1_two": round(float(np.mean(p1_t <= 0.05)), 4),
            "fwer_Scross_one": round(float(np.mean(pc_o <= 0.05)), 4),
            "fwer_Scross_two": round(float(np.mean(pc_t <= 0.05)), 4),
            "fp_Rnb_ge2_S1": round(float(np.mean(r1 >= 2.0)), 4),
            "fp_Rnb_ge2_Scross": round(float(np.mean(rc >= 2.0)), 4),
            "fp_DeltaNb_lo95_gt0_S1_1000boot": round(float(np.mean(d1 > 0.0)), 4),
            "fp_DeltaNb_lo95_gt0_Scross_1000boot": round(float(np.mean(dc > 0.0)), 4),
            "fp_joint_gate_S1": round(float(np.mean((p1_o <= 0.05) & (r1 >= 2.0) & (d1 > 0.0))), 4),
            "fp_joint_gate_Scross": round(float(np.mean((pc_o <= 0.05) & (rc >= 2.0) & (dc > 0.0))), 4),
        }
    return res


def main() -> None:
    print("1. Extracting 4-channel x 63-freq control pool on 8 human DEV chroms (ZERO dyads/mutations)...", flush=True)
    pool = _extract_pool(PRECHECK_CHROMS, d_min=200)
    order = np.argsort(pool["mb"], kind="mergesort")
    mb_s = pool["mb"][order]
    uniq_mb, starts, counts = np.unique(mb_s, return_index=True, return_counts=True)
    keep_b = counts >= 5
    uniq_mb, starts, counts = uniq_mb[keep_b], starts[keep_b], counts[keep_b]
    mb_idx = {}
    mb_gc = np.empty(uniq_mb.size, dtype=np.float64)
    gc_all = pool["feat"][:, 0]
    for i, (b, st, cnt) in enumerate(zip(uniq_mb, starts, counts)):
        idxs = order[st : st + cnt]
        mb_idx[int(b)] = idxs
        mb_gc[i] = float(gc_all[idxs].mean())
    q33, q67 = float(np.percentile(mb_gc, 33.333)), float(np.percentile(mb_gc, 66.667))
    top_b = uniq_mb[mb_gc >= q67]
    bot_b = uniq_mb[mb_gc <= q33]

    global _G
    _G = {**pool, "top_b": top_b, "bot_b": bot_b, "mb_idx": mb_idx}

    disjoint_2mb = []
    ri = 0
    for ci, L in enumerate(pool["chr_lens"]):
        for st_bp in range(0, int(L) - 2_000_000, 2_000_000):
            disjoint_2mb.append((ri, ci, st_bp))
            ri += 1

    n_w = 8
    chunks = lambda lst: [lst[i::n_w] for i in range(n_w)]

    out: dict = {
        "note": "Claude Fable Pass 5 Conditions 1 & 2 pre-check across all 4 channels (W-S, WW-SS, TA-AT, YR-RY), R_nb, and 1,000-resample Delta_nb macro-block bootstrap CI, run BEFORE reading any real dyad contrast.",
        "chroms": list(PRECHECK_CHROMS),
        "n_control_windows": int(pool["pos"].size),
        "n_valid_10kb_macroblocks": int(uniq_mb.size),
    }
    with ProcessPoolExecutor(max_workers=n_w) as ex:
        print(f"2. Running Arm (a) Disjoint 1-Mb vs 1-Mb 1:1 matched ({len(disjoint_2mb)} stretches, 4 ch, 1000-boot)...", flush=True)
        reps_a = [x for sub in ex.map(_worker_arm_a, chunks(disjoint_2mb)) for x in sub]
        out["arm_a_disjoint_1mb_matched_1to1"] = _summarize_arm(reps_a)
        print(json.dumps(out["arm_a_disjoint_1mb_matched_1to1"], indent=2), flush=True)

        print("3. Running Arm (b) Top vs Bottom GC-tercile 1:1 matched (500 reps, 4 ch, 1000-boot)...", flush=True)
        reps_b = [x for sub in ex.map(_worker_arm_b, chunks(list(range(500)))) for x in sub]
        out["arm_b_gc_tercile_matched_1to1"] = _summarize_arm(reps_b)
        print(json.dumps(out["arm_b_gc_tercile_matched_1to1"], indent=2), flush=True)

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
