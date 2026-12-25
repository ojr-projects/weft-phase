#!/usr/bin/env python3
"""Auditor check, Pass 8 (read-only; DEV chromosomes only; writes nothing).

Question: the builder's Steer 21 pseudo-event null (pilot/sandbox_v07_null_and_power_audit.py)
uses 200 replicates of ~450-700 pseudo-events (A1) and ~240 in-window events (A2). Real arms have
30,000-115,000 A1 pairs and 10,000-1,200,000 A2 events. A selection or control bias too small to see
at N~500 could dominate at N~100,000. This script pools the same kind of pseudo-events into a few
large groups and runs the same statistics.

It imports the builder's frozen functions and re-implements only the short projection / counting
loops of v0.7 (copied logic, no changes to the statistic).

Run from the repo root:
  /home/oliver/micromamba/envs/chimera/bin/python docs/audit/pass8_null_pooled_check.py
"""
from __future__ import annotations

import gc
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "pilot"))

from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes  # noqa: E402
from cp1_g10_positive_control import load_staged_tsv  # noqa: E402
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks  # noqa: E402
from dsp_core import ALL_FREQS, DEV_SETS, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs  # noqa: E402
from sandbox_phase_mc import (  # noqa: E402
    DPSS0_COS_NORM_147, F0_IDX, T_BASE_147, T_STEP_146, ExactOEShiftNullCache,
    build_masked_gls_matrix, dinuc16_gls_batch, filter_dyads_whole_window, is_held_out,
)
from sandbox_v03_retroviral_causal import fit_universal_mouse_templates  # noqa: E402
from sandbox_v07_null_and_power_audit import sample_disjoint_dev_pseudo_events  # noqa: E402

DATA = REPO / "data"
F = ALL_FREQS.size


def a1_stat(Z: np.ndarray, mb: np.ndarray, rng, n_perm: int = 1000) -> dict:
    """Macro-block sign-flip A1 statistic, as in v0.7 _run_reps_macroblock."""
    n = Z.shape[0]
    u, inv = np.unique(mb, return_inverse=True)
    mz = np.zeros((u.size, F), dtype=np.complex128)
    np.add.at(mz, inv, Z.astype(np.complex128))
    zb = mz.sum(axis=0) / n
    s1 = np.abs(zb) ** 2
    rnb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, u.size))
    ps1 = np.abs((signs @ mz) / n) ** 2
    p_fw = (1 + np.sum(ps1[:, :N_ON].max(axis=1) >= s1[:N_ON].max())) / (n_perm + 1)
    p_f0 = (1 + np.sum(ps1[:, F0_IDX] >= s1[F0_IDX])) / (n_perm + 1)
    var = float(np.sum(np.abs(mz[:, F0_IDX]) ** 2)) / n ** 2
    return dict(n=n, z=abs(zb[F0_IDX]) / np.sqrt(var), amp=abs(zb[F0_IDX]), phi=float(np.degrees(np.angle(zb[F0_IDX]))),
                R_nb=rnb, p_fwer=p_fw, p_f0=p_f0)


def fmt(d: dict) -> str:
    return (f"n={d['n']:>7,} z={d['z']:5.2f} amp={d['amp']:.5f} phi={d['phi']:+7.1f} "
            f"R_nb={d['R_nb']:6.2f} p_FWER={d['p_fwer']:.4f} p_f0={d['p_f0']:.4f}")


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(88001)
    tm = fit_universal_mouse_templates((5.0, 6.0, 12.0))
    dev = set(DEV_SETS["human"])
    assert not any(is_held_out("human", c) for c in dev)
    hg, lens = load_hg_autosomes(DATA / "shared" / "hg38.fa.gz", keep_chroms=dev)
    assert set(hg) <= dev, "non-DEV chromosome loaded"
    trf = DATA / "ref" / "hg38_simpleRepeat.txt.gz"
    base = build_chrom_mask_arrays({c: lens[c] for c in dev}, DATA / "ref" / "hg38_k50.umap.bed.gz",
                                   DATA / "shared" / "hg38_rmsk.txt.gz", trf if trf.exists() else None)
    win = build_whole_window_masks(hg, base)
    del base
    gc.collect()
    dy_raw = load_staged_tsv(DATA / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy, qc = filter_dyads_whole_window(dy_raw, win, organism="human")
    print("dyad mask qc", qc, flush=True)
    # How many staged dyads fail the whole-window mask at the dyad itself (is the filter a no-op because
    # the staged table was already filtered?)
    n_fail = sum(int((~win[c][d[(d >= 80) & (d < win[c].size - 80)]]).sum()) for c, d in dy_raw.items() if c in win)
    print("staged dyads failing win_ok at dyad:", n_fail, flush=True)

    per_chrom, meta = sample_disjoint_dev_pseudo_events(hg, win, dy, n_total=1_800_000, seed=88002)
    print("pool", meta, f"[{time.time()-t0:.0f}s]", flush=True)
    del win
    gc.collect()

    # ---------- A1 ----------
    Ps = {M: build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=M, taper="dpss") for M in (5.0, 6.0, 12.0)}
    keys = [("m", 5.0, "w12"), ("m", 5.0, "w_ww"), ("u", 5.0, "w12"), ("m", 6.0, "w12"), ("m", 12.0, "w12")]
    acc = {k: [] for k in keys}
    mb_l, off_l = [], []
    for ci, (c, sel, cm, cu, off) in enumerate(per_chrom):
        if is_held_out("human", c):
            continue
        s = hg[c]
        mb_l.append(ci * 1_000_000 + sel // 10_000)
        off_l.append(off)
        for st in range(0, sel.size, 20000):
            en = min(st + 20000, sel.size)
            ev = encode_seqs([s[int(p) - 73: int(p) + 74] for p in sel[st:en]])
            km = encode_seqs([s[int(p) - 73: int(p) + 74] for p in cm[st:en]])
            ku = encode_seqs([s[int(p) - 73: int(p) + 74] for p in cu[st:en]])
            for M in (5.0, 6.0, 12.0):
                ze = dinuc16_gls_batch(ev, Ps[M])
                zd = ze - dinuc16_gls_batch(km, Ps[M])
                for k in keys:
                    if k[0] == "m" and k[1] == M:
                        acc[k].append(np.tensordot(zd, tm[M][k[2]].conj(), axes=([1], [0])).astype(np.complex64))
                if M == 5.0:
                    zu = ze - dinuc16_gls_batch(ku, Ps[M])
                    acc[("u", 5.0, "w12")].append(np.tensordot(zu, tm[M]["w12"].conj(), axes=([1], [0])).astype(np.complex64))
    mb = np.concatenate(mb_l)
    off = np.concatenate(off_l)
    Z = {k: np.vstack(v) for k, v in acc.items()}
    del acc
    N = mb.size
    print(f"A1 projections done, N={N:,}, off-dyad={int(off.sum()):,} [{time.time()-t0:.0f}s]", flush=True)
    perm = rng.permutation(N)
    names = {("m", 5.0, "w12"): "M5 rank12 masked-ctrl", ("m", 5.0, "w_ww"): "M5 WW-SS masked-ctrl",
             ("u", 5.0, "w12"): "M5 rank12 UNMASKED-ctrl (legacy)", ("m", 6.0, "w12"): "M6 rank12 masked-ctrl",
             ("m", 12.0, "w12"): "M12 rank12 masked-ctrl"}
    for k in keys:
        for sub_name, sub in (("all", np.ones(N, bool)), ("off-dyad>73", off), ("on-dyad<=73", ~off)):
            for g in (1, 4):
                for gi, sl in enumerate(np.array_split(perm, g)):
                    sl = sl[sub[sl]]
                    print(f"A1 {names[k]:34s} {sub_name:12s} group {gi+1}/{g}: {fmt(a1_stat(Z[k][sl], mb[sl], rng))}", flush=True)
    del Z
    gc.collect()

    # ---------- A2 ----------
    sb = {c: np.frombuffer(hg[c].encode("ascii"), dtype=np.uint8) for c in hg}
    for kmer in (4, 3):
        cache = ExactOEShiftNullCache(hg, dy, organism="human", k_mer=kmer, is_half=False, k_shifts=16,
                                      block_bp=5_000_000, seed=88003 + kmer)
        print(f"A2 cache k={kmer} ready B={cache.B} [{time.time()-t0:.0f}s]", flush=True)
        for g in (1, 4):
            assign = {c: rng.integers(0, g, size=sel.size) for c, sel, *_ in per_chrom}
            for gi in range(g):
                pts_c = {c: sel[assign[c] == gi] for c, sel, *_ in per_chrom}
                O = np.zeros(147)
                obs = np.zeros(4 ** kmer)
                for c in cache.chroms:
                    pts = pts_c.get(c)
                    if pts is None or pts.size == 0:
                        continue
                    d_c = dy[c]
                    ix = np.searchsorted(d_c, pts)
                    for ca in (ix - 1, ix):
                        ok = (ca >= 0) & (ca < d_c.size)
                        pv = pts[ok]
                        di = pv - d_c[ca[ok]]
                        inw = (di >= -73) & (di <= 73)
                        O += np.bincount(di[inw] + 73, minlength=147)
                        ph = pv[inw]
                        bb = [BASE_ENC[sb[c][ph + j]] for j in range(-1, kmer - 1)]
                        o = np.all([b < 4 for b in bb], axis=0)
                        code = np.zeros(int(o.sum()), dtype=np.int64)
                        for b in bb:
                            code = code * 4 + b[o].astype(np.int64)
                        obs += np.bincount(code, minlength=4 ** kmer)
                E = obs @ cache.P_obs
                r = O / np.maximum(E, 1e-9) - 1.0
                z = s1_coeffs(r[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
                s1 = np.abs(z) ** 2
                rnb, dnb = narrowband_metrics(s1[:N_ON], s1[N_ON:])
                sh = cache.run_exact_shift_perms(pts_c, obs, float(s1[:N_ON].max()), float(s1[F0_IDX]), n_perm=1000, seed=88100 + gi)
                print(f"A2 k={kmer} group {gi+1}/{g}: n_in={int(O.sum()):>7,} amp_f0={abs(z[F0_IDX])/DPSS0_COS_NORM_147:.5f} "
                      f"phi={float(-np.degrees(np.angle(z[F0_IDX]))):+7.1f} R_nb={rnb:6.2f} Delta_nb={dnb:+.4f} "
                      f"p_FWER={sh['p_FWER_shift_1000']:.4f} p_f0={sh['p_f0_shift_1000']:.4f} "
                      f"mean_shifted_n={sh['mean_shifted_in_win']:.0f} r_range=[{r.min():+.3f},{r.max():+.3f}]", flush=True)
        del cache
        gc.collect()
    print(f"done [{time.time()-t0:.0f}s]", flush=True)


if __name__ == "__main__":
    main()
