#!/usr/bin/env python3
"""SANDBOX v0.6 — Track 1 Higher-Order k-mer (3/5/7-mer) & Central Mask (M=5/10/15 bp) Robustness Audit (DEV Only).

Verifies that Track 1's newly discovered pan-cancer rotational phasing signals — especially SBS1
(5mC CpG>TpG deamination, A1 MC z=9.9), SBS5, SBS40, and SBS12, alongside canonical SBS7a, SBS17b,
SBS18, and SBS4_LungNonPCAWG — are genuine nucleosome rotational geometry and NOT local CpG-island,
pentamer (5-mer), or heptamer (7-mer) sequence-composition artifacts:

  1. Map-Free A1 Central Mask Stress Test (M = 5, 10, 15 bp):
     Uses 100% human-map-free mouse GSE82127 universal templates at M=5, 10, and 15 bp (masking up to
     the entire +/-15 bp = 31-bp central region around the mutated base!). Any local 5-mer/7-mer
     motif leakage MUST vanish by M=10..15 bp; genuine 147-bp nucleosome phasing persists!
  2. Physical A2 Higher-Order k-mer Conditioning (k = 3, 5, 7-mer):
     Overlays DEV SNVs on symmetry-corrected HeLa S3 chemical dyads (GSE296340, -1 bp) and compares
     exact O/E narrowband R_nb and phase under 3-mer (64), 5-mer (1,024), and 7-mer (16,384) exact
     context expectation!

STRICT INVARIANTS:
- is_held_out("human", chrom) blocks BOTH VAL_DEV and VAULT_FINAL as line 1 of every loop.
- ZERO VAL_DEV or VAULT_FINAL data touched.

Writes:
  - results/sandbox_v06_kmer_mask_robustness.json
"""
from __future__ import annotations

import json
import time
import zlib
from pathlib import Path
import numpy as np

from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs
from sandbox_phase_mc import F0_IDX, T_STEP_146, build_masked_gls_matrix, is_held_out, wrap_deg
from sandbox_v01_pancancer_atlas import (
    FastChainLiftOver,
    build_signature_lookups,
    fit_universal_mouse_template,
    parse_all_dev_mutations,
    run_a1_mapfree_mc,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"

TEST_ARMS = [
    "SBS1",
    "SBS7a",
    "SBS4_LungNonPCAWG",
    "SBS17b",
    "SBS18",
    "SBS12",
    "SBS5",
    "SBS40",
]


def precompute_dyad_kmer_mats(
    hg38_dev: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    ks: tuple[int, ...] = (3, 5, 7),
) -> dict[int, np.ndarray]:
    """Exact (4^k, 147) nucleotide context count matrix across all DEV HeLa chemical dyads."""
    mats = {k: np.zeros((4 ** k, 147), dtype=np.int64) for k in ks}
    max_r = max(ks) // 2
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        s = hg38_dev[c]
        L_c = len(s)
        dy = dy[(dy >= 73 + max_r + 1) & (dy < L_c - 73 - max_r - 1)]
        if dy.size == 0:
            continue
        # Extract (N, 147 + 2*max_r) around each dyad in chunks
        w_len = 147 + 2 * max_r
        bs = 40000
        for st in range(0, dy.size, bs):
            sub = dy[st : st + bs]
            codes = encode_seqs([s[int(p) - 73 - max_r : int(p) + 74 + max_r] for p in sub])  # (B, w_len)
            for k in ks:
                rk = k // 2
                off = max_r - rk
                # Rolling base-4 code for all 147 positions
                idx = np.zeros((codes.shape[0], 147), dtype=np.int32)
                ok = np.ones((codes.shape[0], 147), dtype=np.bool_)
                for j in range(k):
                    bj = codes[:, off + j : off + j + 147]
                    ok &= (bj < 4)
                    idx = (idx << 2) | np.minimum(bj, 3).astype(np.int32)
                idx = np.where(ok, idx, -1)
                n_k = 4 ** k
                mk = mats[k]
                for d_i in range(147):
                    col = idx[:, d_i]
                    col = col[col >= 0]
                    if col.size:
                        mk[:, d_i] += np.bincount(col, minlength=n_k)
    return mats


def eval_a2_kmer_conditioning(
    arm_data: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    hg38_dev: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    kmer_probs: dict[int, np.ndarray],
    phi_pred_m10: float,
    ks: tuple[int, ...] = (3, 5, 7),
) -> dict:
    """Compute exact 3-mer, 5-mer, and 7-mer conditioned O/E R_nb and phase on HeLa chemical dyads."""
    O = np.zeros(147, dtype=np.float64)
    obs_k = {k: np.zeros(4 ** k, dtype=np.float64) for k in ks}
    max_r = max(ks) // 2
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        pts = arm_data[c][0]
        if dy.size == 0 or pts.size == 0:
            continue
        sb = np.frombuffer(hg38_dev[c].encode("ascii"), dtype=np.uint8)
        L_c = sb.size
        ix = np.searchsorted(dy, pts)
        for ci_a in (ix - 1, ix):
            ok = (ci_a >= 0) & (ci_a < dy.size)
            if not np.any(ok):
                continue
            p_v = pts[ok]
            diff = p_v - dy[ci_a[ok]]
            inw = (diff >= -73) & (diff <= 73)
            if not np.any(inw):
                continue
            O += np.bincount(diff[inw] + 73, minlength=147)
            ph = p_v[inw]
            ph = ph[(ph >= max_r) & (ph < L_c - max_r)]
            if ph.size == 0:
                continue
            for k in ks:
                rk = k // 2
                idx = np.zeros(ph.size, dtype=np.int64)
                ok_k = np.ones(ph.size, dtype=np.bool_)
                for j in range(-rk, rk + 1):
                    bj = BASE_ENC[sb[ph + j]]
                    ok_k &= (bj < 4)
                    idx = (idx << 2) | np.minimum(bj, 3).astype(np.int64)
                if np.any(ok_k):
                    obs_k[k] += np.bincount(idx[ok_k], minlength=4 ** k)

    d_coords = np.arange(-73.0, 74.0, 1.0)
    out = {"n_in_window": int(O.sum())}
    for k in ks:
        E_k = obs_k[k] @ kmer_probs[k]
        r_k = O / np.maximum(E_k, 1.0)
        z_k = s1_coeffs((r_k - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
        s1_k = np.abs(z_k) ** 2
        rnb_k, _ = narrowband_metrics(s1_k[:N_ON], s1_k[N_ON:])
        phi_k = wrap_deg(float(-np.degrees(np.angle(z_k[F0_IDX]))))
        amp_k = float(np.sqrt(np.max(s1_k[:N_ON])) / 5.7555)
        out[f"k{k}mer"] = {
            "R_nb": round(rnb_k, 3),
            "phi_rate_deg": round(phi_k, 2),
            "err_vs_A1_M10_deg": round(wrap_deg(phi_k - phi_pred_m10), 2),
            "approx_rel_amp": round(amp_k, 4),
        }
    return out


def main() -> None:
    t0 = time.time()
    print("1. Fitting universal MOUSE DEV templates at M=5, 10, 15 bp...", flush=True)
    mouse_tmpls = {M: fit_universal_mouse_template(mask_radius=M) for M in (5.0, 10.0, 15.0)}
    Ps_m = {M: build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=M, taper="dpss") for M in (5.0, 10.0, 15.0)}

    print("2. Loading hg19/hg38 DEV sequences, whole-147bp masks, LiftOver, and GSE296340 (-1 bp) dyads...", flush=True)
    dev_h = set(DEV_SETS["human"])
    hg19_dev, _ = load_hg_autosomes(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", keep_chroms=dev_h)
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_h)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_h = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_h},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_h = build_whole_window_masks(hg38_dev, base_h)
    lo_hg = FastChainLiftOver(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", dev_h)
    dy_h = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")

    print("3. Precomputing exact 3-mer, 5-mer, and 7-mer position matrices on DEV HeLa chemical dyads...", flush=True)
    k_mats = precompute_dyad_kmer_mats(hg38_dev, dy_h, ks=(3, 5, 7))
    k_probs = {k: m.astype(np.float64) / np.maximum(m.sum(axis=1, keepdims=True), 1.0) for k, m in k_mats.items()}

    print("4. Loading PCAWG + deduplicated nonPCAWG DEV SNVs...", flush=True)
    pcawg_lut, nonp_lut, _, aliquot_to_sp = build_signature_lookups()
    all_muts = parse_all_dev_mutations(hg19_dev, hg38_dev, base_h, lo_hg, pcawg_lut, nonp_lut, aliquot_to_sp)

    print("5. Running M=5/10/15 bp A1 mask stress test + 3/5/7-mer A2 conditioning across 8 key signatures...", flush=True)
    res_arms = {}
    for ai, arm in enumerate(TEST_ARMS):
        arm_d = all_muts[arm]
        # Apply strict whole-147bp mask filter before A1/A2
        arm_filt = {}
        n_tot = 0
        for c in sorted(dev_h):
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            p, d, t = arm_d[c]
            ok = (p >= 80) & (p < hg38_lens[c] - 80)
            p, d, t = p[ok], d[ok], t[ok]
            wm = win_h[c][p]
            p, d, t = p[wm], d[wm], t[wm]
            arm_filt[c] = (p, d, t)
            n_tot += int(p.size)

        a1_by_m = {}
        for M in (5.0, 10.0, 15.0):
            a1_by_m[f"M{int(M)}"] = run_a1_mapfree_mc(
                arm, hg38_dev, arm_filt, dy_h, mouse_tmpls[M], Ps_m[M],
                max_n_a1=120000, seed=7000 + ai * 20 + int(M),
            )
        phi_m10 = a1_by_m["M10"].get("rank12", {}).get("phi_pred_rate_deg", 0.0)
        a2_km = eval_a2_kmer_conditioning(arm_filt, hg38_dev, dy_h, k_probs, phi_m10, ks=(3, 5, 7))
        res_arms[arm] = {
            "n_dev_whole147_thinned": n_tot,
            "A1_mask_sensitivity": a1_by_m,
            "A2_kmer_conditioning": a2_km,
        }
        z5 = a1_by_m["M5"]["rank12"]["snr_z_f0"]
        z10 = a1_by_m["M10"]["rank12"]["snr_z_f0"]
        z15 = a1_by_m["M15"]["rank12"]["snr_z_f0"]
        p15 = a1_by_m["M15"]["rank12"]["p_FWER_donor_flip_1000"]
        ph10 = a1_by_m["M10"]["rank12"]["phi_pred_rate_deg"]
        r3, r5, r7 = a2_km["k3mer"]["R_nb"], a2_km["k5mer"]["R_nb"], a2_km["k7mer"]["R_nb"]
        ph7 = a2_km["k7mer"]["phi_rate_deg"]
        print(
            f"   [{arm:18s}] N={n_tot:7,d} | A1 MC z(M5={z5:5.1f}, M10={z10:5.1f}, M15={z15:5.1f}, p15={p15:.3f}) φ10={ph10:+6.1f}° | "
            f"A2 R_nb(3m={r3:5.1f}, 5m={r5:5.1f}, 7m={r7:5.1f}) φ7={ph7:+6.1f}° (err={wrap_deg(ph7-ph10):+5.1f}°)",
            flush=True,
        )

    out_obj = {
        "experiment": "SANDBOX_v06_Track1_kmer_3_5_7_and_Mask_5_10_15_Robustness",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed)",
        "runtime_sec": round(time.time() - t0, 1),
        "arms": res_arms,
    }
    out_json = RES_DIR / "sandbox_v06_kmer_mask_robustness.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
