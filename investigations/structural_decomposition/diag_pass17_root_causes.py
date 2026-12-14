#!/usr/bin/env python3
"""Fast (<20s) Root-Cause Diagnostic for Pass 17 Steers 51d, 52b, 53c, 54b on hg38 DEV."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks, load_track1_somatic

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    win501_hg38 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    idx = corduroy.TranslationalIndex(hg38_seqs, win501_hg38)
    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    rng = np.random.default_rng(12345)

    # --- [1b] Test WHY z_gc < 0 on chr19+chr22 uniform draws (compare d_min/d_max, thin_bp=0 vs 200, 1/deg(tw) vs unweighted) ---
    print("=== [1b] z_gc bias root-cause on chr22 ===", flush=True)
    seq22 = hg38_seqs["chr22"]
    w22 = win501_hg38["chr22"]
    v22 = np.flatnonzero(w22).astype(np.int64)
    v22 = v22[(v22 >= 252) & (v22 < len(seq22) - 252)]
    # Check thin_bp=0 vs 200 and small subset idx_small
    idx22 = corduroy.TranslationalIndex({"chr22": seq22}, {"chr22": w22})
    for th in [0, 200]:
        for ktw in [1, 8]:
            zs, ds = [], []
            for r in range(60):
                pk = np.sort(rng.choice(v22, size=10_000, replace=False))
                res = idx22.scan({"chr22": pk}, template=tmpl, mask_radius=1, thin_bp=th, k_twins=ktw, d_min=600, d_max=2000, use_twins=True, n_perm=19, n_boot=10, seed=500 + r)
                zs.append(res["q1"]["delta_gc_core_minus_flank"]["z_score"])
                ds.append(res["q1"]["delta_gc_core_minus_flank"]["estimate"])
            print(f"  chr22 N=10k thin={th:3d} k={ktw}: mean(z_gc)={np.mean(zs):+.3f} (se={np.std(zs)/np.sqrt(len(zs)):.3f}) mean(d_gc)={np.mean(ds):+.6f}", flush=True)

    # Check degree asymmetry directly on chr22 using numpy
    lut = np.zeros(256, dtype=np.float32)
    lut[ord("G")] = 1.0
    lut[ord("C")] = 1.0
    cs22 = np.concatenate(([0.0], np.cumsum(lut[np.frombuffer(seq22.encode("ascii"), dtype=np.uint8)], dtype=np.float64)))
    b_lut = np.full(256, -1, dtype=np.int16)
    for ch, v in [(ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)]:
        b_lut[ch] = v
    ba22 = b_lut[np.frombuffer(seq22.encode("ascii"), dtype=np.uint8)]
    c3 = (ba22[v22 - 1] << 4) | (ba22[v22] << 2) | ba22[v22 + 1]
    ok3 = (ba22[v22 - 1] >= 0) & (ba22[v22] >= 0) & (ba22[v22 + 1] >= 0)
    vp = v22[ok3]
    c3 = c3[ok3]
    by_code = [vp[c3 == k] for k in range(64)]

    def gc_cmf(pos_arr: np.ndarray) -> np.ndarray:
        c_sum = (cs22[pos_arr + 66] - cs22[pos_arr + 2]) + (cs22[pos_arr - 1] - cs22[pos_arr - 65])
        f_sum = (cs22[pos_arr + 196] - cs22[pos_arr + 95]) + (cs22[pos_arr - 94] - cs22[pos_arr - 195])
        return (c_sum / 128.0) - (f_sum / 202.0)

    sample_p = np.sort(rng.choice(vp, size=10_000, replace=False))
    ev_g = gc_cmf(sample_p)
    tw_unw, tw_deg, ev_matched, deg_e, deg_t = [], [], [], [], []
    for i, p in enumerate(sample_p):
        k = int((ba22[p - 1] << 4) | (ba22[p] << 2) | ba22[p + 1])
        arr_k = by_code[k]
        l_lo = int(np.searchsorted(arr_k, p - 2000, side="left"))
        l_hi = int(np.searchsorted(arr_k, p - 600, side="right"))
        r_lo = int(np.searchsorted(arr_k, p + 600, side="left"))
        r_hi = int(np.searchsorted(arr_k, p + 2000, side="right"))
        cands = np.concatenate((arr_k[l_lo:l_hi], arr_k[r_lo:r_hi]))
        if cands.size == 0:
            continue
        picks = cands if cands.size <= 8 else rng.choice(cands, size=8, replace=False)
        gs = gc_cmf(picks)
        tw_unw.append(float(np.mean(gs)))
        ev_matched.append(float(ev_g[i]))
        deg_e.append(cands.size)
        d2s = np.empty(picks.size, dtype=np.float64)
        for j, tw in enumerate(picks):
            d2 = (int(np.searchsorted(arr_k, tw - 600, side="right")) - int(np.searchsorted(arr_k, tw - 2000, side="left"))) + \
                 (int(np.searchsorted(arr_k, tw + 2000, side="right")) - int(np.searchsorted(arr_k, tw + 600, side="left")))
            d2s[j] = max(d2, 1)
        deg_t.append(float(np.mean(d2s)))
        w_mh = cands.size / d2s
        tw_deg.append(float(np.sum(gs * w_mh) / np.sum(w_mh)))
    ev_m = np.asarray(ev_matched)
    tw_u = np.asarray(tw_unw)
    tw_d = np.asarray(tw_deg)
    print(f"  chr22 micro: deg_ev={np.mean(deg_e):.2f} vs deg_tw={np.mean(deg_t):.2f}", flush=True)
    print(f"  chr22 micro: ev-tw_unw={np.mean(ev_m - tw_u):+.6f} (z={np.mean(ev_m - tw_u)/(np.std(ev_m - tw_u)/np.sqrt(len(ev_m))):+.2f})", flush=True)
    print(f"  chr22 micro: ev-tw_deg_ratio={np.mean(ev_m - tw_d):+.6f} (z={np.mean(ev_m - tw_d)/(np.std(ev_m - tw_d)/np.sqrt(len(ev_m))):+.2f})", flush=True)

    # --- [2] Q4 s_coh complex-amplitude oracle check ---
    print("\n=== [2] STEER 52b: Q4 s_coh linear vs complex mixture check on chr22/hg38 DEV dyads ===", flush=True)
    # Load GSE296340 staged DEV
    dyad_path = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
    import gzip
    dy_p = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(dyad_path, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] in dy_p:
                dy_p[p[0]].append(int(p[1]))
    dy_arr = {c: np.sort(np.asarray(dy_p[c], dtype=np.int64))[:12_000] for c in HG38_DEV_CHROMS}
    for s_val in [0.0, 10.0, 20.0, 36.5, 50.0, 70.0]:
        ev_shl = {}
        for c in HG38_DEV_CHROMS:
            p = dy_arr[c]
            signs = rng.choice(np.array([-1, 1], dtype=np.int64), size=p.size)
            ev_shl[c] = p + np.round(signs * s_val).astype(np.int64)
        sc = idx.scan(ev_shl, template=tmpl, mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000, n_perm=199, n_boot=50, seed=42)
        q4 = sc["q4"]
        # Also test exact complex coherent amplitude mixture using sc['stft']['z_coh_re/im']? No, check what scan outputs for p_coh!
        print(f"  SHL +- {s_val:4.1f}: s_coh={q4['s_hat_coh_bp']} (r2={q4['r2_coh_best']:.3f}) | s_inc={q4['s_hat_incoh_bp']} (r2={q4['r2_incoh_best']:.3f}) | s_gc={q4['s_hat_gc_bp']} (r2={q4['r2_gc_best']:.3f})", flush=True)

    # --- [3] STEER 54b: XR-seq vs SBS17b q_147 ---
    print("\n=== [3] STEER 54b: XR-seq & SBS17b incoh_q ===", flush=True)
    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    xr_csb_p = {c: xr[f"XRseq_CSB_GGNER__{c}__p"] for c in HG38_DEV_CHROMS}
    xr_csb_s = {c: xr[f"XRseq_CSB_GGNER__{c}__s"] for c in HG38_DEV_CHROMS}
    dec_xr = idx.decompose(xr_csb_p, strands_by_c=xr_csb_s, mask_radius=12, thin_bp=200, max_events=60_000, k_twins=8, n_perm=99, n_perm_spatial=99, seed=42)
    print(f"  XRseq_CSB (n={dec_xr['rot_a1']['n_events']}): incoh_q_mean={dec_xr['rot_cancellation']['incoh_q_mean']:+.4f}, incoh_q_z={dec_xr['rot_cancellation']['incoh_q_z']:+.2f}, c_gc={dec_xr['q1_gc']['pooled_mean']:+.5f}", flush=True)

    s17_pos, s17_grp = load_track1_somatic("DEV", hg38_seqs, win147_ok)["SBS17b"]
    dec_s17 = idx.decompose(s17_pos, strands_by_c=None, groups_by_c=s17_grp, mask_radius=6, thin_bp=200, max_events=60_000, k_twins=8, n_perm=99, n_perm_spatial=99, seed=42)
    print(f"  SBS17b    (n={dec_s17['rot_a1']['n_events']}): incoh_q_mean={dec_s17['rot_cancellation']['incoh_q_mean']:+.4f}, incoh_q_z={dec_s17['rot_cancellation']['incoh_q_z']:+.2f}, c_gc={dec_s17['q1_gc']['pooled_mean']:+.5f}", flush=True)
    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
