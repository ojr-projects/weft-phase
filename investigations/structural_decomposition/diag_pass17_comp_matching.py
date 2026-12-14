#!/usr/bin/env python3
"""Test 147-bp (GC_147, polyAT_147)-matched local 3-mer twins from [200, 1500] on chr22."""
from __future__ import annotations

import gzip
import sys
import time
from pathlib import Path

import numpy as np
from scipy.signal.windows import dpss

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks, load_track1_somatic, load_cfdna_ih02_split
from weft_phase.dsp import load_mouse_templates

STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")


def build_147_projectors(mask_r: int):
    t_steps = np.arange(-72.5, 73.0, 1.0)
    keep = np.abs(t_steps) > float(mask_r)
    t_k = t_steps[keep]
    w_full = dpss(146, 1.0)
    w_k = w_full[keep]
    w_k = w_k / np.linalg.norm(w_k)
    projs = []
    for f in (1.0 / 10.5, 1.0 / 7.5, 1.0 / 15.0):
        pr = w_k * np.exp(-2j * np.pi * f * t_k)
        pr = pr / np.linalg.norm(pr)
        projs.append(pr)
    return np.flatnonzero(keep), projs


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    seq22 = hg38_seqs["chr22"]
    w22 = corduroy.expand_win147_to_win501(win147_ok["chr22"].astype(np.uint8))
    rng = np.random.default_rng(4242)
    tmpls = load_mouse_templates()

    b_lut = np.full(256, -1, dtype=np.int16)
    for ch, v in [(ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)]:
        b_lut[ch] = v
    ba22 = b_lut[np.frombuffer(seq22.encode("ascii"), dtype=np.uint8)]
    gc_b = ((ba22 == 1) | (ba22 == 2)).astype(np.float64)
    cs_gc = np.concatenate(([0.0], np.cumsum(gc_b)))
    pat_b = np.zeros(len(seq22), dtype=np.float64)
    for base_val in (0, 3):
        is_b = (ba22 == base_val).astype(np.int8)
        d = np.diff(np.concatenate(([0], is_b, [0])))
        for st_i, en_i in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
            if en_i - st_i >= 4:
                pat_b[st_i:en_i] = 1.0
    cs_pat = np.concatenate(([0.0], np.cumsum(pat_b)))

    vp22 = np.flatnonzero(w22).astype(np.int64)
    vp22 = vp22[(vp22 >= 252) & (vp22 < len(seq22) - 252)]
    c3_22 = (ba22[vp22 - 1] << 4) | (ba22[vp22] << 2) | ba22[vp22 + 1]
    ok3 = (ba22[vp22 - 1] >= 0) & (ba22[vp22] >= 0) & (ba22[vp22 + 1] >= 0)
    vp22 = vp22[ok3]
    c3_22 = c3_22[ok3]
    by_code = [vp22[c3_22 == k] for k in range(64)]

    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    s17 = load_track1_somatic("DEV", hg38_seqs, win147_ok)["SBS17b"][0]["chr22"]
    _, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    dy_p = []
    with gzip.open(REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] == "chr22":
                dy_p.append(int(p[1]))
    dy22 = np.sort(np.asarray(dy_p, dtype=np.int64))

    def eval_q(pos_arr: np.ndarray, st_arr: np.ndarray, keep_i: np.ndarray, projs, w12_conj: np.ndarray):
        p0, p1, p2 = projs
        offs = np.arange(-73, 74, dtype=np.int64)[None, :]
        idx_mat = pos_arr[:, None] + offs * st_arr[:, None]
        b_mat = ba22[idx_mat]
        neg = st_arr < 0
        b_mat[neg] = np.where(b_mat[neg] < 4, 3 - b_mat[neg], 4)
        b0 = b_mat[:, keep_i]
        b1 = b_mat[:, keep_i + 1]
        ok = (b0 < 4) & (b1 < 4)
        din = np.where(ok, b0 * 4 + b1, 16)
        w17 = np.append(w12_conj, 0.0)
        wm = w17[din]
        z0, z1, z2 = wm @ p0, wm @ p1, wm @ p2
        return np.abs(z0) ** 2 - 0.5 * (np.abs(z1) ** 2 + np.abs(z2) ** 2)

    for name, pa, sa, mr in [
        ("chr22_Null", np.sort(rng.choice(vp22, 12_000, replace=False)), np.ones(12_000, dtype=np.int8), 1),
        ("XRseq_CSB_m12", xr["XRseq_CSB_GGNER__chr22__p"], xr["XRseq_CSB_GGNER__chr22__s"], 12),
        ("XRseq_CSB_m15", xr["XRseq_CSB_GGNER__chr22__p"], xr["XRseq_CSB_GGNER__chr22__s"], 15),
        ("SBS17b_m6", s17, np.ones(s17.size, dtype=np.int8), 6),
        ("SBS17b_m15", s17, np.ones(s17.size, dtype=np.int8), 15),
        ("GSE296340_m1", dy22, np.ones(dy22.size, dtype=np.int8), 1),
        ("cfDNA_Mono_m1", cf_mono["chr22"], np.ones(cf_mono["chr22"].size, dtype=np.int8), 1),
    ]:
        keep_m = (pa >= 252) & (pa < len(seq22) - 252) & (ba22[pa - 1] >= 0) & (ba22[pa] >= 0) & (ba22[pa + 1] >= 0)
        pa, sa = pa[keep_m], sa[keep_m]
        if pa.size > 12_000:
            sub = np.sort(rng.choice(pa.size, 12_000, replace=False))
            pa, sa = pa[sub], sa[sub]
        tw_rand, tw_comp, ev_keep = [], [], []
        for ii, (p, s) in enumerate(zip(pa, sa)):
            k = int((ba22[p - 1] << 4) | (ba22[p] << 2) | ba22[p + 1])
            ak = by_code[k]
            l_lo, l_hi = np.searchsorted(ak, p - 1500, "left"), np.searchsorted(ak, p - 200, "right")
            r_lo, r_hi = np.searchsorted(ak, p + 200, "left"), np.searchsorted(ak, p + 1500, "right")
            cands = np.concatenate((ak[l_lo:l_hi], ak[r_lo:r_hi]))
            if cands.size == 0:
                continue
            ev_keep.append(ii)
            if cands.size <= 4:
                tw_rand.append(cands)
                tw_comp.append(cands)
            else:
                tw_rand.append(rng.choice(cands, 4, replace=False))
                # Pick 4 closest in (gc_147, pat_147) among all cands in [200, 1500]!
                ev_gc = (cs_gc[p + 74] - cs_gc[p - 73]) / 147.0
                ev_pat = (cs_pat[p + 74] - cs_pat[p - 73]) / 147.0
                c_gc = (cs_gc[cands + 74] - cs_gc[cands - 73]) / 147.0
                c_pat = (cs_pat[cands + 74] - cs_pat[cands - 73]) / 147.0
                dist = (c_gc - ev_gc) ** 2 + 0.25 * (c_pat - ev_pat) ** 2
                best4 = np.argpartition(dist, 4)[:4]
                tw_comp.append(cands[best4])
        pa, sa = pa[ev_keep], sa[ev_keep]
        t_mr = min(tmpls.keys(), key=lambda m: abs(m - mr))
        w12_conj = np.conj(np.asarray(tmpls[t_mr]["w12"], dtype=np.complex128))
        keep_i, projs = build_147_projectors(mr)
        qev = eval_q(pa, sa, keep_i, projs, w12_conj)
        # Rand twins
        lens_r = np.array([x.size for x in tw_rand])
        qtw_r = eval_q(np.concatenate(tw_rand), np.repeat(sa, lens_r), keep_i, projs, w12_conj)
        dq_r = qev - np.add.reduceat(qtw_r, np.concatenate(([0], np.cumsum(lens_r)[:-1]))) / lens_r
        # Comp-matched twins
        lens_c = np.array([x.size for x in tw_comp])
        flat_c = np.concatenate(tw_comp)
        qtw_c = eval_q(flat_c, np.repeat(sa, lens_c), keep_i, projs, w12_conj)
        dq_c = qev - np.add.reduceat(qtw_c, np.concatenate(([0], np.cumsum(lens_c)[:-1]))) / lens_c
        dgc_r = float(np.mean((cs_gc[pa+74]-cs_gc[pa-73])/147.0) - np.mean((cs_gc[np.concatenate(tw_rand)+74]-cs_gc[np.concatenate(tw_rand)-73])/147.0))
        dgc_c = float(np.mean((cs_gc[pa+74]-cs_gc[pa-73])/147.0) - np.mean((cs_gc[flat_c+74]-cs_gc[flat_c-73])/147.0))
        print(
            f"  {name:14s}(n={pa.size:5d}): rand_q={np.mean(dq_r):+6.2f}(z={np.mean(dq_r)/(np.std(dq_r)/np.sqrt(pa.size)):+5.2f}, dGC={dgc_r:+.4f}) | "
            f"compMatch_q={np.mean(dq_c):+6.2f}(z={np.mean(dq_c)/(np.std(dq_c)/np.sqrt(pa.size)):+5.2f}, dGC={dgc_c:+.4f})",
            flush=True,
        )
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
