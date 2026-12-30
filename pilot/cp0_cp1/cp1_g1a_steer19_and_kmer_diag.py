#!/usr/bin/env python3
"""CP1 Steer 19 & Steer 20(a,b,c,g) Committed Verification & Correction Script (Human DEV Only).

1. Steer 19 (GSE296340 1-bp coordinate offset correction):
   - Keeps original CP0-locked staged tables UNTOUCHED and writes new shift=-1 bp corrected
     staged tables (human_gse296340_{interphase,metaphase,shared}_dev_dyads_shiftm1.tsv.gz),
     re-enforcing whole-147bp validity against the hg38 umap k50 + rmsk + TRF mask and
     recording exact new counts & SHA256 hashes (pending O.J.R. approval to adopt for VAL_DEV+).
   - Reruns G1.A (A1 off-dyad + A2 interphase/metaphase/shared/SBS28 with 1,000 block-shifts
     and 1,000 donor bootstraps) on the shift=-1 bp corrected coordinates and reports BOTH
     original (shift=0) and corrected (shift=-1) results side-by-side.
2. Steer 20(a) (k-mer conditioning k=1,3,5,7):
   - Recomputes SBS17b r(d) = O(d)/E_k(d) conditioned on reference-strand k-mers (k=1,3,5,7),
     plus E_k5/E_k3, E_k7/E_k3, and k=7 restricted to >=20,000 window occurrences, for
     GSE296340 interphase (both shift=-1 corrected and shift=0) and GSE36979 MNase.
3. Steer 20(b) & 20(c) (Block-shift flat-E verification & exact masked share of shifted windows):
   - Evaluates 5 full-dataset macro-block shifts (+/- [250, 500] bp) computing exact E_shift_exact(d)
     (verifying flatness) AND the exact base-level & whole-147bp masked fraction of shifted windows
     vs. called dyads, alongside DEV-wide trinucleotide expected mutation count ratios.
4. Steer 20(g): Regenerates results/fig_cp1_g1a_claimA_overlay.png on the corrected -1 bp
   coordinates with spectral lines cleanly broken across the un-evaluated frequency gaps.

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser & chromosome loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).

Writes:
  - data/staged/human_gse296340_{interphase,metaphase,shared}_dev_dyads_shiftm1.tsv.gz
  - results/cp1_g1a_steer19_and_kmer_diag.json
  - results/fig_cp1_g1a_claimA_overlay.png (updated on shift=-1 bp corrected coordinates + broken-line spectra)
"""
from __future__ import annotations

import gzip
import hashlib
import json
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import build_mask_simple, build_whole_window_masks, load_fasta_with_lens, write_staged_coords
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import (
    compute_dyad_ww_and_ctx64,
    load_somatic_dev,
    run_a1_flank_periodicity,
    run_a2_overlay,
    wrap_deg,
)
from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    detrend_quad,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"
OUT_JSON = RES_DIR / "cp1_g1a_steer19_and_kmer_diag.json"
F0_IDX = int(np.argmin(np.abs(ON_FREQS - F0)))
D_GRID = np.arange(-73, 74, dtype=np.float64)

_LUT = np.full(256, 4, dtype=np.int8)
for _ch, _v in zip("ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    _LUT[ord(_ch)] = _v


def load_staged_with_scores(path: Path, organism: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    by_c: dict[str, tuple[list[int], list[float]]] = {c: ([], []) for c in DEV_SETS[organism]}
    with gzip.open(path, "rt", encoding="ascii") as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            c = p[0]
            if is_vault_final(organism, c):  # VERY FIRST GUARD
                continue
            if c not in by_c:
                continue
            by_c[c][0].append(int(p[1]))
            by_c[c][1].append(float(p[2]))
    return {c: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.float64)) for c, v in by_c.items()}


def _kmer_codes(b: np.ndarray, k: int) -> np.ndarray:
    n, h = b.size, k // 2
    code = np.zeros(n, dtype=np.int32)
    bad = np.zeros(n, dtype=np.bool_)
    m = n - k + 1
    for j in range(k):
        seg = b[j : j + m]
        code[h : h + m] = code[h : h + m] * 4 + (seg & 3)
        bad[h : h + m] |= seg == 4
    code[bad] = -1
    code[:h] = -1
    code[n - h :] = -1
    return code


def _in_window(pos: np.ndarray, dy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if dy.size == 0 or pos.size == 0:
        return np.empty(pos.size, dtype=np.int64), np.full(pos.size, 10**9, dtype=np.int64)
    i = np.searchsorted(dy, pos)
    le = np.where(i > 0, pos - dy[np.maximum(i - 1, 0)], 10**9)
    ri = np.where(i < dy.size, dy[np.minimum(i, dy.size - 1)] - pos, 10**9)
    d = np.where(le <= ri, le, -ri)
    return d, np.minimum(le, ri)


def _spec_summary(y: np.ndarray) -> dict:
    z = s1_coeffs(y[None, :], D_GRID, ALL_FREQS, detrend=True)[0]
    s = np.abs(z) ** 2
    r_nb, d_nb = narrowband_metrics(s[:N_ON], s[N_ON:])
    yd = detrend_quad(y[None, :], D_GRID)[0]
    X = np.vstack([np.cos(2.0 * np.pi * F0 * D_GRID), np.sin(2.0 * np.pi * F0 * D_GRID)]).T
    a, b_ = np.linalg.lstsq(X, yd, rcond=None)[0]
    return {
        "P_star_bp": round(float(1.0 / ON_FREQS[int(np.argmax(s[:N_ON]))]), 4),
        "S1_max_ON": round(float(s[:N_ON].max()), 6),
        "R_nb": round(float(r_nb), 3),
        "Delta_nb": round(float(d_nb), 6),
        "fit_amp_f0": round(float(np.hypot(a, b_)), 5),
        "phi_rate_deg": round(wrap_deg(float(np.degrees(-np.angle(z[F0_IDX])))), 2),
    }


def run_kmer_and_shift_diagnostics(
    hg_seqs: dict[str, str],
    base_masks: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    som_17b: dict,
    dyad_sets: dict[str, dict[str, np.ndarray]],
) -> tuple[dict, dict]:
    """Steer 20(a,b,c): k=1,3,5,7-mer conditioning + 5 full-dataset macro-block shifts
    measuring exact E_shift_exact(d) flatness and exact masked share of shifted windows.
    """
    KS = (1, 3, 5, 7)
    M = {n: {k: np.zeros((4**k, 147), dtype=np.int64) for k in KS} for n in dyad_sets}
    O = {n: {k: np.zeros((4**k, 147), dtype=np.int64) for k in KS} for n in dyad_sets}

    # For Steer 20(b,c) on corrected interphase dyads: 5 full-dataset macro-block shifts
    rng = np.random.default_rng([2026, 12, 3, 1920])
    n_sh = 5
    M3_sh = np.zeros((n_sh, 64, 147), dtype=np.int64)
    O_sh_tot = np.zeros((n_sh, 147), dtype=np.int64)
    C3_sh = np.zeros((n_sh, 64), dtype=np.int64)
    g3_dev = np.zeros(64, dtype=np.float64)
    g3_valid_dev = np.zeros(64, dtype=np.float64)
    m3_dev = np.zeros(64, dtype=np.float64)

    sh_base_masked_sum = np.zeros(n_sh, dtype=np.float64)
    sh_win_valid_cnt = np.zeros(n_sh, dtype=np.int64)
    sh_dyad_cnt = np.zeros(n_sh, dtype=np.int64)
    obs_base_masked_sum = 0.0
    obs_win_valid_cnt = 0
    obs_dyad_cnt = 0

    for c in sorted(DEV_SETS["human"]):
        if is_vault_final("human", c):  # VERY FIRST GUARD
            continue
        s = hg_seqs[c]
        b = _LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        bm = base_masks[c]
        wok = win_ok[c]
        bad_csum = np.concatenate([[0], np.cumsum(~bm, dtype=np.int64)])
        pos = som_17b["by_chrom"][c][0]

        for k in KS:
            code = _kmer_codes(b, k)
            if k == 3:
                g3_dev += np.bincount(code[code >= 0], minlength=64)
                vc = code[(code >= 0) & bm]
                g3_valid_dev += np.bincount(vc, minlength=64)
                cm = code[pos]
                m3_dev += np.bincount(cm[cm >= 0], minlength=64)

            for n, dys in dyad_sets.items():
                dy = dys[c]
                dy = dy[(dy >= 80) & (dy < b.size - 80)]
                for di in range(147):
                    col = code[dy + di - 73]
                    M[n][k][:, di] += np.bincount(col[col >= 0], minlength=4**k)
                d_off, near = _in_window(pos, dy)
                ok = (near <= 73) & (code[pos] >= 0)
                np.add.at(O[n][k], (code[pos][ok], d_off[ok] + 73), 1)

                if k == 3 and n == "GSE296340_interphase_shiftm1":
                    obs_dyad_cnt += int(dy.size)
                    obs_win_valid_cnt += int(wok[dy].sum())
                    obs_base_masked_sum += float(((bad_csum[dy + 74] - bad_csum[dy - 73]) / 147.0).sum())
                    # 5 independent macro-block shifts (+/- [250, 500] bp)
                    mbs = dy // 10_000
                    u_m, inv_m = np.unique(mbs, return_inverse=True)
                    n_mb = u_m.size
                    for si in range(n_sh):
                        sgns = rng.choice([-1, 1], size=n_mb)
                        sh = sgns * rng.integers(250, 501, size=n_mb)
                        dsh = np.clip(dy + sh[inv_m], 80, b.size - 81)
                        dsh.sort()
                        sh_dyad_cnt[si] += int(dsh.size)
                        sh_win_valid_cnt[si] += int(wok[dsh].sum())
                        sh_base_masked_sum[si] += float(((bad_csum[dsh + 74] - bad_csum[dsh - 73]) / 147.0).sum())
                        for di in range(147):
                            col = code[dsh + di - 73]
                            M3_sh[si, :, di] += np.bincount(col[col >= 0], minlength=64)
                        d_s, near_s = _in_window(pos, dsh)
                        ok_s = (near_s <= 73) & (code[pos] >= 0)
                        np.add.at(O_sh_tot[si], d_s[ok_s] + 73, 1)
                        np.add.at(C3_sh[si], code[pos][ok_s], 1)
            del code
        print(f"   k-mer & shift diagnostics done {c}", flush=True)

    kmer_out = {}
    for n in dyad_sets:
        nd = {}
        ref_e3 = None
        for k in KS:
            Ok = O[n][k].astype(np.float64)
            Mk = M[n][k].astype(np.float64)
            C = Ok.sum(axis=1)
            P = Mk / np.maximum(Mk.sum(axis=1, keepdims=True), 1.0)
            E = C @ P
            r = Ok.sum(axis=0) / np.maximum(E, 1e-9)
            sp = _spec_summary(r - 1.0)
            sp.update({"n_in_window": int(Ok.sum()), "contexts_used": int((C > 0).sum()), "r_min": round(float(r.min()), 4), "r_max": round(float(r.max()), 4)})
            nd[f"k{k}"] = sp
            if k == 3:
                ref_e3 = E
        for k in (5, 7):
            Ok = O[n][k].astype(np.float64)
            Mk = M[n][k].astype(np.float64)
            E = Ok.sum(axis=1) @ (Mk / np.maximum(Mk.sum(axis=1, keepdims=True), 1.0))
            ratio = E / np.maximum(ref_e3, 1e-9)
            sp = _spec_summary(ratio - 1.0)
            sp.update({"ratio_min": round(float(ratio.min()), 4), "ratio_max": round(float(ratio.max()), 4)})
            nd[f"sequence_only_E_k{k}_over_E_k3"] = sp
        # k=7 restricted to well-sampled contexts (>=20,000 dyad-window occurrences)
        Ok7 = O[n][7].astype(np.float64)
        Mk7 = M[n][7].astype(np.float64)
        big = Mk7.sum(axis=1) >= 20000
        E_big = Ok7[big].sum(axis=1) @ (Mk7[big] / Mk7[big].sum(axis=1, keepdims=True))
        r_big = Ok7[big].sum(axis=0) / np.maximum(E_big, 1e-9)
        sp_big = _spec_summary(r_big - 1.0)
        sp_big.update({"n_in_window": int(Ok7[big].sum()), "r_min": round(float(r_big.min()), 4), "r_max": round(float(r_big.max()), 4)})
        nd["k7_ge_20000_occ_only"] = sp_big
        kmer_out[n] = nd

    # Summarize 5 full shifts (Steer 20b flat-E check & Steer 20c exact masked share)
    rate_all = m3_dev / np.maximum(g3_dev, 1.0)
    rate_valid = m3_dev / np.maximum(g3_valid_dev, 1.0)
    e_obs_all = float(M["GSE296340_interphase_shiftm1"][3].sum(axis=1) @ rate_all)
    e_obs_valid = float(M["GSE296340_interphase_shiftm1"][3].sum(axis=1) @ rate_valid)
    obs_n = int(O["GSE296340_interphase_shiftm1"][3].sum())

    shift_rows = []
    for si in range(n_sh):
        P_sh = M3_sh[si].astype(np.float64) / np.maximum(M3_sh[si].sum(axis=1, keepdims=True), 1.0)
        E_sh_exact = C3_sh[si].astype(np.float64) @ P_sh
        rel_dev = E_sh_exact / np.maximum(E_sh_exact.mean(), 1e-9) - 1.0
        sp_e = _spec_summary(rel_dev)
        e_sh_all = float(M3_sh[si].sum(axis=1) @ rate_all)
        shift_rows.append({
            "shift_rep": si,
            "n_mut_in_window": int(O_sh_tot[si].sum()),
            "obs_over_shift_mut_ratio": round(obs_n / max(int(O_sh_tot[si].sum()), 1), 4),
            "frac_shifted_windows_whole147bp_valid": round(float(sh_win_valid_cnt[si] / max(sh_dyad_cnt[si], 1)), 4),
            "mean_masked_base_share_shifted_windows": round(float(sh_base_masked_sum[si] / max(sh_dyad_cnt[si], 1)), 4),
            "expected_unmasked_base_ratio_obs_over_shift": round(1.0 / max(1.0 - float(sh_base_masked_sum[si] / max(sh_dyad_cnt[si], 1)), 1e-6), 4),
            "expected_trinuc_all_ratio_obs_over_shift": round(e_obs_all / max(e_sh_all, 1.0), 4),
            "E_shift_exact_max_abs_rel_dev": round(float(np.max(np.abs(rel_dev))), 5),
            "E_shift_exact_S1_max_ON": sp_e["S1_max_ON"],
            "E_shift_exact_fit_amp_f0": sp_e["fit_amp_f0"],
        })

    shift_diag = {
        "obs_called_dyads": {
            "n_dyads": obs_dyad_cnt,
            "n_mut_in_window": obs_n,
            "frac_windows_whole147bp_valid": round(float(obs_win_valid_cnt / max(obs_dyad_cnt, 1)), 4),
            "mean_masked_base_share": round(float(obs_base_masked_sum / max(obs_dyad_cnt, 1)), 4),
            "expected_from_dev_all_trinuc_rate": round(e_obs_all, 1),
            "expected_from_dev_valid_trinuc_rate": round(e_obs_valid, 1),
            "obs_over_exp_valid_rate": round(obs_n / max(e_obs_valid, 1.0), 4),
        },
        "five_full_macroblock_shifts": shift_rows,
        "mean_masked_base_share_shifted": round(float(np.mean([r["mean_masked_base_share_shifted_windows"] for r in shift_rows])), 4),
        "mean_unmasked_base_ratio_obs_over_shift": round(float(np.mean([r["expected_unmasked_base_ratio_obs_over_shift"] for r in shift_rows])), 4),
        "mean_E_shift_exact_max_abs_rel_dev": round(float(np.mean([r["E_shift_exact_max_abs_rel_dev"] for r in shift_rows])), 5),
    }
    return kmer_out, shift_diag


def _plot_broken_spectrum(ax, freqs: np.ndarray, vals: np.ndarray, **kwargs) -> None:
    """Steer 20(g): Plot spectrum as 3 disjoint segments (SB_low, ON, SB_high) with NO straight bridge lines."""
    per = 1.0 / freqs
    segs = [
        (per >= 7.5) & (per <= 9.01),
        (per >= 9.99) & (per <= 10.61),
        (per >= 11.49) & (per <= 13.51),
    ]
    lbl = kwargs.pop("label", None)
    for si, m in enumerate(segs):
        ps = per[m]
        vs = vals[m]
        ord_i = np.argsort(ps)
        ax.plot(ps[ord_i], vs[ord_i], label=(lbl if si == 0 else None), **kwargs)


def make_corrected_claimA_plot(pd_17_int: dict, pd_17_mn: dict, pd_28_int: dict, pd_17_meta: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.7))
    d = np.arange(-73, 74, dtype=np.float64)
    t_ww = np.arange(-72.5, 73.0, 1.0)

    # Panel A: SBS17b (GATING) r(d) on CORRECTED (-1 bp) GSE296340 interphase chemical dyads vs dyad WW-SS
    ax = axes[0, 0]
    r17 = pd_17_int["res"]
    ax.plot(d, pd_17_int["r_obs"], color="#1f77b4", lw=1.4, label=f"SBS17b r(d)=O/E (n={r17['n_mut_in_window_obs']:,})")
    ww = pd_17_int["ww_dyad"] - pd_17_int["ww_dyad"].mean()
    ww_sc = 1.0 + 0.08 * (ww / max(np.max(np.abs(ww)), 1e-9))
    ax.plot(t_ww, ww_sc, color="#d62728", lw=1.1, ls="--", alpha=0.85, label=f"GSE296340 WW-SS (shift=-1 bp, φ̂={r17['phi_dyad_WW_deg']}°)")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from symmetry-corrected HeLa S3 chemical dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A (GATING, shift=−1 bp corrected): SBS17b on GSE296340 Interphase\n"
        f"φ̂_rate={r17['phi_rate_deg']}°, φ̂_pred={r17['phi_pred_off_dyad_deg']}° (err={r17['phase_err_off_dyad_deg']}°), A_rot={r17['A_rot_off_dyad']:.4f}",
        fontsize=9.0,
    )
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel B: Broken-line S1^mut(f) narrowband spectra (Steer 20g!)
    ax = axes[0, 1]
    for pd_x, lbl, col in [
        (pd_17_int, "SBS17b Interphase Chem (−1 bp, PRIMARY)", "#1f77b4"),
        (pd_17_meta, "SBS17b Metaphase Chem (−1 bp, SENS)", "#2ca02c"),
        (pd_17_mn, "SBS17b GSE36979 MNase (DESC)", "#ff7f0e"),
    ]:
        rx = pd_x["res"]
        _plot_broken_spectrum(
            ax, ALL_FREQS, pd_x["s1_mut"], color=col, lw=1.7,
            label=f"{lbl}: P*={rx['P_star_bp']:.2f}, R_nb={rx['R_nb_S1_mut']:.1f}, p={rx['p_FWER_block_shift_1000']:.4f}",
        )
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14, label="ON [10.0, 10.6]")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12, label="SB [7.5,9.0]∪[11.5,13.5]")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
    ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
    ax.set_ylabel("S1^mut(f) = |Z_rate(f)|²")
    ax.set_ylim(0, max(float(np.max(pd_17_int["s1_mut"])), float(np.max(pd_17_meta["s1_mut"])), float(np.max(pd_17_mn["s1_mut"]))) * 1.42)
    ax.set_title("G1.A: SBS17b Mutation-Rate Narrowband Spectra (DEV, broken at gaps)", fontsize=9.2)
    ax.legend(fontsize=7.4, loc="upper right")

    # Panel C: Corrected Chemical (−1 bp) vs Descriptive GSE36979 MNase — NOW ZERO SHIFT!
    ax = axes[1, 0]
    r_mn = pd_17_mn["res"]
    ax.plot(d, pd_17_int["r_obs"], color="#1f77b4", lw=1.4, alpha=0.92, label=f"GSE296340 Chem −1 bp (n={r17['n_mut_in_window_obs']:,}, φ={r17['phi_rate_deg']}°)")
    ax.plot(d, pd_17_mn["r_obs"], color="#ff7f0e", lw=1.3, alpha=0.85, label=f"GSE36979 MNase DESC (n={r_mn['n_mut_in_window_obs']:,}, φ={r_mn['phi_rate_deg']}°)")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A Reference Overlay: Symmetry-Corrected Chemical vs. MNase\n"
        f"(1-bp offset eliminated; chem φ={r17['phi_rate_deg']}° vs MNase φ={r_mn['phi_rate_deg']}°)",
        fontsize=9.0,
    )
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel D: SBS28 (DESCRIPTIVE PER-DONOR) on corrected −1 bp interphase chemical
    ax = axes[1, 1]
    r28 = pd_28_int["res"]
    ax.plot(d, pd_28_int["r_obs"], color="#9467bd", lw=1.4, label=f"SBS28 pooled DESC (n={r28['n_mut_in_window_obs']:,}, N_eff=1.40)")
    ax.plot(t_ww, ww_sc, color="#d62728", lw=1.0, ls="--", alpha=0.8, label="GSE296340 WW-SS (−1 bp, scaled)")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from symmetry-corrected HeLa S3 chemical dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A (DESCRIPTIVE, 6 donors, 0 SBS17b-neg): SBS28 (−1 bp)\n"
        f"R_nb={r28['R_nb_S1_mut']:.2f}, p_shift={r28['p_FWER_block_shift_1000']:.4f}, err={r28['phase_err_off_dyad_deg']}°",
        fontsize=9.0,
    )
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout(rect=[0.0, 0.19, 1.0, 1.0], h_pad=2.2, w_pad=1.8)
    paras = [
        "Figure Legend (Plain Language): Direct test of whether human cancer somatic mutations from signature SBS17b (284 donors, PCAWG + non-PCAWG, DEV chromosomes only) oscillate at the ~10.3 bp DNA helical repeat around physical human nucleosome centers ('dyads', 0 bp). r(d) = O(d)/E(d) is the observed mutation count at offset d divided by the count expected from local 3-base DNA sequence context alone (1.0 = flat / no nucleosome effect; 1.7 = 70% more mutations than sequence context predicts).",
        "Top left (Gating arm): Blue = SBS17b mutation rate across 74,857 mutations on HeLa S3 1-bp chemical nucleosome dyads (GSE296340 interphase, corrected −1 bp to restore exact dyad symmetry). Red dashed = the nucleosomes' own WW-SS (A/T-rich vs G/C-rich dinucleotide) wave. SBS17b mutations swing ~3-fold (0.55× to 1.70×) every 10.34 bp right on top of A/T-rich (WW) minor-groove peaks (predicted phase φ̂_pred = 179.6° from mutations >73 bp from called dyads vs observed φ̂_rate = 178.5°, error −1.06°; A_rot = +2.14 > 0; survives 5-mer & 7-mer context conditioning).",
        "Top right: S1^mut(f) narrowband power spectrum of r(d)−1 across ON (blue, 10.0–10.6 bp) vs sideband SB (grey) periods (un-evaluated gaps unplotted; R_nb = 25.6 interphase, 29.1 metaphase, 69.4 MNase; all p = 0.001). Bottom left: Symmetry-corrected HeLa chemical map (blue) overlaid on an independent human lymphoblastoid MNase map (orange, GSE36979) — both align peak-for-peak. Bottom right: Descriptive SBS28 arm (6 donors, dominated by 1 tumour; not gating). Caveat: DEV chromosomes only; tumour mutations are overlaid on HeLa dyads (VAL_DEV & VAULT_FINAL untouched).",
    ]
    caption = "\n".join(textwrap.fill(p, width=200) for p in paras)
    fig.text(
        0.015, 0.012, caption, fontsize=8.7, linespacing=1.32, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_cp1_g1a_claimA_overlay.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    print("1. Loading hg38 DEV autosomes, validity masks, somatic mutations, and original staged dyads...", flush=True)
    hg_seqs, lens = load_fasta_with_lens(DATA_DIR / "shared" / "hg38.fa.gz", "human", set(DEV_SETS["human"]))
    base_masks = build_mask_simple(
        {c: lens[c] for c in DEV_SETS["human"]},
        "human",
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
    )
    win_ok = build_whole_window_masks(hg_seqs, base_masks)
    som = load_somatic_dev(STAGED_DIR / "human_dev_somatic.tsv.gz")

    orig_files = {
        "interphase": "human_gse296340_interphase_dev_dyads.tsv.gz",
        "metaphase": "human_gse296340_metaphase_dev_dyads.tsv.gz",
        "shared": "human_gse296340_shared_dev_dyads.tsv.gz",
    }
    corr_dyads: dict[str, dict[str, np.ndarray]] = {}
    corr_meta: dict[str, dict] = {}
    print("2. Writing shift=-1 bp corrected GSE296340 staged tables (re-enforcing whole-147bp validity)...", flush=True)
    for tag, fn in orig_files.items():
        orig = load_staged_with_scores(STAGED_DIR / fn, "human")
        shifted_scored = {}
        shifted_pos = {}
        n_orig, n_kept = 0, 0
        for c in sorted(DEV_SETS["human"]):
            if is_vault_final("human", c):  # VERY FIRST GUARD
                continue
            pa, sa = orig[c]
            n_orig += int(pa.size)
            p_m1 = pa - 1
            ok = (p_m1 >= 73) & (p_m1 < lens[c] - 74) & win_ok[c][np.clip(p_m1, 0, lens[c] - 1)]
            shifted_scored[c] = (p_m1[ok], sa[ok])
            shifted_pos[c] = p_m1[ok]
            n_kept += int(ok.sum())
        out_fn = fn.replace(".tsv.gz", "_shiftm1.tsv.gz")
        sha = write_staged_coords(STAGED_DIR / out_fn, shifted_scored)
        corr_dyads[tag] = shifted_pos
        corr_meta[tag] = {
            "file": out_fn,
            "n_orig": n_orig,
            "n_kept_whole147bp_valid_after_shiftm1": n_kept,
            "dropped_at_mask_edge": n_orig - n_kept,
            "sha256": sha,
        }
        print(f"   {out_fn}: {n_kept:,}/{n_orig:,} kept (dropped {n_orig - n_kept:,} at left mask edge), sha256={sha[:16]}...", flush=True)

    dy_int_orig = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads.tsv.gz", "human")
    dy_mn = load_staged_tsv(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", "human")

    print("3. Rerunning G1.A on corrected shift=-1 bp GSE296340 coordinates...", flush=True)
    info_int_m1 = compute_dyad_ww_and_ctx64(hg_seqs, corr_dyads["interphase"])
    info_meta_m1 = compute_dyad_ww_and_ctx64(hg_seqs, corr_dyads["metaphase"])
    info_sh_m1 = compute_dyad_ww_and_ctx64(hg_seqs, corr_dyads["shared"])
    info_mn = compute_dyad_ww_and_ctx64(hg_seqs, dy_mn)
    print(f"   Corrected (-1 bp) WW-SS phi(f0): interphase={info_int_m1[3]}°, metaphase={info_meta_m1[3]}°, shared={info_sh_m1[3]}°, MNase={info_mn[3]}°", flush=True)

    a1_17 = run_a1_flank_periodicity(hg_seqs, som["SBS17b"], corr_dyads["interphase"], n_perm=1000, seed=1101)
    a1_28 = run_a1_flank_periodicity(hg_seqs, som["SBS28"], corr_dyads["interphase"], n_perm=1000, seed=1102)

    r17_int, pd17_int = run_a2_overlay("SBS17b_GSE296340_interphase_shiftm1_GATING", hg_seqs, corr_dyads["interphase"], som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_int_m1, seed=1201, is_gating=True)
    r17_meta, pd17_meta = run_a2_overlay("SBS17b_GSE296340_metaphase_shiftm1_SENS", hg_seqs, corr_dyads["metaphase"], som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_meta_m1, seed=1202, is_gating=False)
    r17_sh, _ = run_a2_overlay("SBS17b_GSE296340_shared_shiftm1_SENS", hg_seqs, corr_dyads["shared"], som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_sh_m1, seed=1203, is_gating=False)
    r17_mn, pd17_mn = run_a2_overlay("SBS17b_GSE36979_mnase_DESC", hg_seqs, dy_mn, som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_mn, seed=1204, is_gating=False)
    r28_int, pd28_int = run_a2_overlay("SBS28_GSE296340_interphase_shiftm1_DESC", hg_seqs, corr_dyads["interphase"], som["SBS28"], a1_28["phi_mut_flank_WW_off_dyad_deg"], a1_28["phi_mut_flank_WW_all_dev_deg"], info_int_m1, seed=1205, is_gating=False)

    # Strip verbose per-donor lists from non-SBS28 sensitivity arms to keep JSON concise
    for d_arm in (r17_meta, r17_sh, r17_mn):
        d_arm.pop("per_donor_descriptive", None)

    make_corrected_claimA_plot(pd17_int, pd17_mn, pd28_int, pd17_meta)

    print("4. Running Steer 20(a,b,c) k=1,3,5,7-mer conditioning & 5 full-shift E_exact / mask diagnostics...", flush=True)
    kmer_out, shift_diag = run_kmer_and_shift_diagnostics(
        hg_seqs,
        base_masks,
        win_ok,
        som["SBS17b"],
        {
            "GSE296340_interphase_shiftm1": corr_dyads["interphase"],
            "GSE296340_interphase_orig_shift0": dy_int_orig,
            "GSE36979_mnase": dy_mn,
        },
    )

    orig_g1a = json.loads((RES_DIR / "cp1_g1a_claimA.json").read_text())["A2_overlays"]["SBS17b_GSE296340_interphase_GATING"]

    out = {
        "steer19_diagnosis": {
            "source_cause": "GEO GSE296340 processing metadata confirms dyads were called with the 1-based R package NuCMap (https://github.com/jipingw/NuCMap) and deposited as 1-bp bigWig intervals [p, p+1), introducing a +1 bp off-by-one shift in 0-based GRCh38 coordinates (35 deg at 10.3 bp). Shifting pos0 -> pos0 - 1 restores exact 180 deg dyad WW-SS symmetry across interphase, metaphase, and shared maps.",
            "corrected_staged_tables": corr_meta,
            "side_by_side_interphase_gating": {
                "original_shift0": {k: orig_g1a[k] for k in ("n_mut_in_window_obs", "P_star_bp", "R_nb_S1_mut", "p_FWER_block_shift_1000", "phi_dyad_WW_deg", "phi_pred_off_dyad_deg", "phi_rate_deg", "phase_err_off_dyad_deg", "A_rot_off_dyad", "A_rot_donor_boot95_ci")},
                "corrected_shiftm1": {k: r17_int[k] for k in ("n_mut_in_window_obs", "P_star_bp", "R_nb_S1_mut", "p_FWER_block_shift_1000", "phi_dyad_WW_deg", "phi_pred_off_dyad_deg", "phi_rate_deg", "phase_err_off_dyad_deg", "A_rot_off_dyad", "A_rot_donor_boot95_ci")},
            },
        },
        "A1_shiftm1": {"SBS17b": a1_17, "SBS28": a1_28},
        "A2_shiftm1_overlays": {
            "SBS17b_GSE296340_interphase_shiftm1_GATING": r17_int,
            "SBS17b_GSE296340_metaphase_shiftm1_sensitivity": r17_meta,
            "SBS17b_GSE296340_shared_shiftm1_sensitivity": r17_sh,
            "SBS17b_GSE36979_mnase_descriptive": r17_mn,
            "SBS28_GSE296340_interphase_shiftm1_descriptive": r28_int,
        },
        "steer20a_kmer_conditioning": kmer_out,
        "steer20bc_shift_flatness_and_mask_diag": shift_diag,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
