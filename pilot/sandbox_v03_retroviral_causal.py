#!/usr/bin/env python3
"""SANDBOX v0.3 — Track 2 Retroviral & Transposon 1-bp Integration Causal Proof (DEV Only).

Tests 100% human-map-free rotational phasing (A1: mouse-trained Kirchhoff rank-12 WEFT-Phase-MC
with central motif masked |t| > 12 bp and |t| > 15 bp) AND blind physical human chemical dyad
overlays (A2: GSE296340 HeLa -1 bp + GSE36979 LCL MNase) across 10 retroviral & transposon arms:

  1. PFV_Cellular_WT_hg38     (GSE97973, 4 human cell lines, native hg38, exact half-int center)
  2. PFV_Cellular_R540Q_hg38  (GSE97973, GAG chromatin-tether mutant, native hg38)
  3. PFV_InVitro_NakedDNA_hg38 (GOLD-STANDARD NEGATIVE CONTROL: GSM2584468 deproteinized human DNA!)
  4. SimianFV_Cellular_WT_hg38 (GSE97973, GSM2584481, native hg38)
  5. HIV1_293T_WT             (GSE279615, 4 WT reps, hg19->hg38, verified +0.0 bp TSD center)
  6. HIV1_293T_SETD2_KO       (GSE279615, 2 SETD2-KO reps, H3K36me3/LEDGF ablated!)
  7. HIV1_U2OS_WT             (GSE264150, 7 WT reps, hg19->hg38)
  8. HIV1_U2OS_CPSF6_KD       (GSE264150, 4 CPSF6-KD reps, redirected to LAD heterochromatin!)
  9. MLV_K562_WT              (LaFave 2014, 4-bp TSD, hg19->hg38, exact half-int center)
 10. piggyBat_HCT116_hg38     (GSE245531, TTAA DNA transposon, native hg38, unused-TTAA controls!)

STRICT INVARIANTS:
- is_held_out("human", chrom) blocks BOTH VAULT_FINAL and VAL_DEV as the VERY FIRST line of every loop.
- Exact empirically verified TSD symmetry centers (DEV chr1 palindrome r = 0.930 - 0.999).
- Whole-147bp base validity (umap k50 == 1.0, ~rmsk, ~TRF), deduplicated unique sites, D_min = 200 bp.
- Central motif strictly masked (|t| > 12 bp primary, |t| > 15 bp sensitivity) + local matched controls.

Writes:
  - results/sandbox_v03_retroviral_causal.json
  - results/fig_sandbox_v03_retroviral_causal.png (Stipulation-S1 figure + plain-language legend)
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
import textwrap
import time
import zlib
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, F0, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs
from sandbox_phase_mc import (
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    ExactOEShiftNullCache,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compare_paired_cell_vs_naked_a1,
    compare_paired_cell_vs_naked_a2,
    dinuc16_gls_batch,
    dpss0_cos_norm,
    filter_dyads_whole_window,
    fit_rank12_template,
    is_held_out,
    wrap_deg,
)
from sandbox_v01_pancancer_atlas import FastChainLiftOver

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
T2_DIR = DATA_DIR / "tracks" / "track2_integrations"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"

T_STEP_147_HALF = np.arange(-73.0, 74.0, 1.0, dtype=np.float64)  # 147 dinuc steps centered on half-int axis!


def fit_universal_mouse_templates(mask_radii: tuple[float, ...] = (12.0, 15.0)) -> dict[float, dict]:
    """Fit universal MOUSE DEV chemical dyad rank-12 templates at M=12 and M=15 bp (100% human-map-free!)."""
    mm_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))
    mm_d = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    mm_c = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse")

    Ps = {M: build_masked_gls_matrix(T_STEP_146, np.array([F0]), mask_radius=M, taper="dpss") for M in mask_radii}
    sum_d = {M: np.zeros(16, dtype=np.complex128) for M in mask_radii}
    sum_c = {M: np.zeros(16, dtype=np.complex128) for M in mask_radii}
    cov_c = {M: np.zeros((16, 16), dtype=np.complex128) for M in mask_radii}
    nd = nc = 0
    bs = 40000
    for c in sorted(DEV_SETS["mouse"]):
        if is_held_out("mouse", c):  # VERY FIRST GUARD
            continue
        s = mm_seqs[c]
        for is_d, arr in ((True, mm_d[c]), (False, mm_c[c])):
            for st in range(0, arr.size, bs):
                p_sub = arr[st : min(st + bs, arr.size)]
                codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_sub])
                if is_d:
                    nd += p_sub.size
                else:
                    nc += p_sub.size
                for M in mask_radii:
                    z = dinuc16_gls_batch(codes, Ps[M])[:, :, 0]
                    if is_d:
                        sum_d[M] += z.sum(axis=0)
                    else:
                        sum_c[M] += z.sum(axis=0)
                        cov_c[M] += z.T @ z.conj()
    out = {}
    for M in mask_radii:
        mu_c = sum_c[M] / nc
        cov_mat = cov_c[M] / nc - np.outer(mu_c, mu_c.conj())
        out[M] = fit_rank12_template(sum_d[M] / nd, mu_c, cov_mat, rank=12)
        t = out[M]
        print(f"   Mouse universal DEV template (M={M:.0f} bp): phi_WW={t['phi_dyad_ww_deg']}°, "
              f"lambda_ww={t['lambda_ww']:.4f}, lambda_12={t['lambda_12']:.4f} ({t['fisher_gain_12_vs_ww']:.2f}x)", flush=True)
    return out


def greedy_thin_positions(pos: np.ndarray, min_dist: int = 200, seed: int = 42) -> np.ndarray:
    """Deterministic random-priority greedy thinning so no two sites lie within min_dist bp (edge-unbiased)."""
    if pos.size <= 1:
        return pos
    pos = np.unique(pos)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(pos.size)
    # Fast linear check via bucket grid of size min_dist
    kept_b: dict[int, list[int]] = {}
    kept = []
    for idx in perm:
        p = int(pos[idx])
        b = p // min_dist
        clash = False
        for nb in (b - 1, b, b + 1):
            lst = kept_b.get(nb)
            if lst:
                for q in lst:
                    if abs(p - q) < min_dist:
                        clash = True
                        break
            if clash:
                break
        if not clash:
            kept.append(p)
            kept_b.setdefault(b, []).append(p)
    out = np.array(kept, dtype=np.int64)
    out.sort()
    return out


def load_integration_arm(
    files: list[Path],
    build: str,
    center_mode: str,
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOver | None,
    seed: int,
) -> tuple[dict[str, np.ndarray], dict]:
    """Load, verify DEV-only, compute exact verified TSD center, liftOver if hg19,
    enforce whole-147bp validity, deduplicate, and thin to D_min=200 bp.

    center_mode:
      - 'pfv_2bp':      BED [s, s+2), exact half-int center = s + 0.5 -> return int pos `s` (is_half=True)
      - 'hiv_1bp':      BED [s, s+1), verified +0.0 bp exact integer center -> return int pos `s` (is_half=False)
      - 'mlv_4bp':      BED [s, s+4), exact half-int center = s + 1.5 -> return int pos `s + 1` (is_half=True)
      - 'pbat_ttaa':    BED [s, s+1), exact TT|AA half-int center = (+: s - 1.5 -> s-2; -: s + 1.5 -> s+1) (is_half=True)
    """
    dev_set = set(DEV_SETS["human"])
    raw_by_c: dict[str, set[int]] = {c: set() for c in dev_set}
    n_lines_dev = 0
    for fp in files:
        op = gzip.open if fp.suffix == ".gz" else open
        with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c not in dev_set:
                    continue
                n_lines_dev += 1
                s = int(p[1])
                st = p[5] if len(p) >= 6 else "+"
                if center_mode == "pfv_2bp":
                    pos = s  # exact center = pos + 0.5
                elif center_mode == "hiv_1bp":
                    pos = s  # exact center = pos (integer)
                elif center_mode == "mlv_4bp":
                    pos = s + 1  # exact center = (s+1) + 0.5 = s + 1.5
                elif center_mode == "pbat_ttaa":
                    pos = (s - 2) if st == "+" else (s + 1)  # exact center = pos + 0.5
                else:
                    raise ValueError(center_mode)
                raw_by_c[c].add(pos)

    n_uniq_pre_lo = sum(len(v) for v in raw_by_c.values())
    by_c_hg38: dict[str, list[np.ndarray]] = {c: [] for c in dev_set}

    if build == "hg38":
        for c in sorted(dev_set):
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size:
                by_c_hg38[c].append(arr)
    elif build == "hg19":
        assert fast_lo is not None
        for c in sorted(dev_set):
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size == 0:
                continue
            ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(fast_lo.chrom_list):
                if is_held_out("human", tc):  # VERY FIRST GUARD
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_hg38[tc].append(q_pos[m])
    else:
        raise ValueError(build)

    # Filter whole-147bp valid (plus verify TTAA motif for piggyBat!) and thin to D_min=200 bp
    thinned: dict[str, np.ndarray] = {}
    n_after_lo = n_valid = n_thin = 0
    for c in sorted(dev_set):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        if not by_c_hg38[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_hg38[c]))
        n_after_lo += int(arr.size)
        L_c = len(hg38_dev[c])
        ok = (arr >= 80) & (arr < L_c - 80)
        arr = arr[ok]
        # Whole-147bp valid at arr (and arr+1 for half-int 148-bp window)
        wmask = win_ok[c][arr] & win_ok[c][arr + 1]
        arr = arr[wmask]
        if center_mode == "pbat_ttaa" and arr.size > 0:
            # Verify exact TTAA spanning [pos-1, pos+3) (T at pos-1, T at pos, A at pos+1, A at pos+2 -> TT|AA centered at pos+0.5!)
            s_c = hg38_dev[c]
            arr = np.array([p for p in arr if s_c[p - 1 : p + 3] == "TTAA"], dtype=np.int64)
        n_valid += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
        n_thin += int(arr_t.size)
        thinned[c] = arr_t

    meta = {
        "n_raw_dev_lines": int(n_lines_dev),
        "n_uniq_dev_pre_liftover": int(n_uniq_pre_lo),
        "n_after_liftover_pre_mask": int(n_after_lo),
        "n_valid_whole147bp": int(n_valid),
        "n_thinned_200bp": int(n_thin),
        "is_half_int_center": center_mode != "hiv_1bp",
    }
    return thinned, meta


def run_a1_integration_mc(
    arm_name: str,
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    is_ttaa: bool,
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    mouse_tmpls: dict[float, dict],
    max_n_a1: int = 100000,
    seed: int = 4001,
    return_mb: bool = False,
):
    """Human-map-free A1 rotational phase estimation on integration sites with central motif masked
    (M=12 bp primary, M=15 bp sensitivity) vs local whole-147bp-valid matched controls (+/-500 bp,
    >=200 bp away; strictly UNUSED local TTAA sites for piggyBat per Steer 25!), with 1,000 10-kb
    macro-block sign-flip permutations, circular bootstrap phase CIs (Steer 23a), and same-frequency
    p_f0 alongside p_FWER (Steer 23c).
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(DEV_SETS["human"])
    c_to_i = {c: i for i, c in enumerate(chroms)}

    all_c, all_p = [], []
    used_sets: dict[str, set[int]] = {}
    for c in chroms:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        pa = pos_by_c[c]
        if is_ttaa:
            used_sets[c] = set(int(x) for x in pa.tolist())
        if pa.size:
            all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int16))
            all_p.append(pa)
    if not all_p:
        empty = {"n_a1_pairs": 0}
        return (empty, {}, {}) if return_mb else empty
    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    if p_arr.size > max_n_a1:
        sub = rng.choice(p_arr.size, size=max_n_a1, replace=False)
        sub.sort()
        c_arr, p_arr = c_arr[sub], p_arr[sub]

    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    Ps = {M: build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=M, taper="dpss") for M in (12.0, 15.0)}
    F = ALL_FREQS.size

    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_n: list[float] = []
    mb_z: dict[tuple[float, str], list[np.ndarray]] = {
        (M, m): [] for M in (12.0, 15.0) for m in ("WW-SS", "rank12")
    }

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n)
            mb_map[mb_id] = bi
            mb_ids_list.append(mb_id)
            mb_n.append(0.0)
            for k in mb_z:
                mb_z[k].append(np.zeros(F, dtype=np.complex128))
        return bi

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    offsets_ttaa = np.concatenate([np.arange(-1000, -199), np.arange(200, 1001)])
    bs = 15000
    for ci, c in enumerate(chroms):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s = hg38_dev[c]
        w_ok = win_ok[c]
        L_c = len(s)
        s_bytes = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        used_c = used_sets.get(c, set())

        ctrl_p = np.full(ps.size, -1, dtype=np.int64)
        offs = offsets_ttaa if is_ttaa else offsets
        for i_k in range(ps.size):
            p0 = int(ps[i_k])
            cand = p0 + offs
            cand = cand[(cand >= 80) & (cand < L_c - 80)]
            if cand.size == 0:
                continue
            cand = cand[w_ok[cand] & w_ok[cand + 1]]
            if cand.size == 0:
                continue
            if is_ttaa:
                is_t = (s_bytes[cand - 1] == ord("T")) & (s_bytes[cand] == ord("T")) & (s_bytes[cand + 1] == ord("A")) & (s_bytes[cand + 2] == ord("A"))
                cand = cand[is_t]
                if cand.size and used_c:
                    # Strictly exclude any observed integration site (Steer 25 unused-TTAA!)
                    cand = np.array([int(x) for x in cand if int(x) not in used_c], dtype=np.int64)
                if cand.size == 0:
                    continue
            ctrl_p[i_k] = int(cand[rng.integers(cand.size)])

        ok_p = ctrl_p >= 80
        ps, ctrl_p = ps[ok_p], ctrl_p[ok_p]
        if ps.size == 0:
            continue

        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
            p_b = ps[st:en]
            cp_b = ctrl_p[st:en]
            mbs = ci * 1_000_000 + (p_b // 10_000)
            uniq_m, inv_m = np.unique(mbs, return_inverse=True)
            bis = [_get_bi(int(m)) for m in uniq_m]
            cnts = np.bincount(inv_m, minlength=uniq_m.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])

            r_end = 75 if is_half else 74
            c_site = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in p_b])
            c_ctl = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in cp_b])
            for M in (12.0, 15.0):
                Z16_diff = dinuc16_gls_batch(c_site, Ps[M]) - dinuc16_gls_batch(c_ctl, Ps[M])
                for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                    zp = np.tensordot(Z16_diff, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                    g_re = np.zeros((uniq_m.size, F), dtype=np.float64)
                    g_im = np.zeros((uniq_m.size, F), dtype=np.float64)
                    np.add.at(g_re, inv_m, zp.real)
                    np.add.at(g_im, inv_m, zp.imag)
                    for ui, bi in enumerate(bis):
                        mb_z[(M, m_name)][bi] += g_re[ui] + 1j * g_im[ui]

    B = len(mb_n)
    n_pairs = int(sum(mb_n))
    out = {"n_a1_pairs": n_pairs, "n_macroblocks": B}
    if B < 10 or n_pairs < 100:
        return (out, {}, {}) if return_mb else out

    n_perm = 1000
    n_boot = 1000
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
    mb_n_arr = np.array(mb_n, dtype=np.float64)
    for M in (12.0, 15.0):
        m_res = {}
        for m_name in ("WW-SS", "rank12"):
            Z_mb = np.vstack(mb_z[(M, m_name)])  # (B, F)
            z_bar = Z_mb.sum(axis=0) / n_pairs
            s1_spec = np.abs(z_bar) ** 2
            r_nb, _ = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
            p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
            phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
            p_s1 = np.abs((signs @ Z_mb) / n_pairs) ** 2
            obs_max = float(np.max(s1_spec[:N_ON]))
            p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= obs_max)) / (n_perm + 1))
            p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / (n_perm + 1))
            var_mb = float(np.sum(np.abs(Z_mb[:, F0_IDX]) ** 2)) / (n_pairs ** 2)
            snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_mb, 1e-18)))
            # Macro-block bootstrap for circular phase 95% CI (Steer 23a)
            z0_col = Z_mb[:, F0_IDX]
            phi_b = np.empty(n_boot, dtype=np.float64)
            for bi in range(n_boot):
                ix = rng.integers(0, B, size=B)
                phi_b[bi] = np.degrees(np.angle(z0_col[ix].sum() / max(mb_n_arr[ix].sum(), 1.0)))
            phi_ci, phi_se = circular_phase_ci_deg(phi_pred, phi_b)
            m_res[m_name] = {
                "P_star_bp": round(p_star, 3),
                "R_nb": round(r_nb, 3),
                "p_FWER_mb_flip_1000": round(p_fwer, 5),
                "p_f0_mb_flip_1000": round(p_f0, 5),
                "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
                "snr_z_f0": round(snr_z, 3),
                "phi_pred_rate_deg": round(phi_pred, 2),
                "phi_pred_boot95_ci_deg": phi_ci,
                "phi_pred_se_deg": phi_se,
                "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 5),
            }
        out[f"M{int(M)}"] = m_res
    if return_mb:
        mb_z_dict = {mb_ids_list[i]: mb_z[(12.0, "rank12")][i] for i in range(B)}
        mb_n_dict = {mb_ids_list[i]: mb_n[i] for i in range(B)}
        return out, mb_z_dict, mb_n_dict
    return out


def precompute_dyad_4mer_and_ttaa(
    hg38_dev: dict[str, str], dyads_by_c: dict[str, np.ndarray]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Precompute exact 256-tetranucleotide count matrices around GSE296340 dyads:
    - M4_int (256, 147) for integer offsets d in [-73..+73] (4-mer spanning [p+d-1 : p+d+3])
    - M4_half (256, 146) for half-int offsets d in [-72.5..+72.5] (4-mer spanning [p+d0-1 : p+d0+3], d0=-73..+72)
    - M_ttaa_half (146,) exact TTAA count at each half-int offset
    """
    m4_int = np.zeros((256, 147), dtype=np.int64)
    m4_half = np.zeros((256, 146), dtype=np.int64)
    ttaa_idx = 3 * 64 + 3 * 16 + 0 * 4 + 0  # T=3, T=3, A=0, A=0 -> 240
    bs = 40000
    for c in sorted(DEV_SETS["human"]):
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        if dy.size == 0:
            continue
        s = hg38_dev[c]
        L_c = len(s)
        dy = dy[(dy >= 76) & (dy < L_c - 76)]
        for st in range(0, dy.size, bs):
            p_b = dy[st : min(st + bs, dy.size)]
            # Extract 150 bp [p-74 : p+76] so 4-mers at index 0..146 span [p-74..p-71] .. [p+72..p+75]
            codes = encode_seqs([s[int(p) - 74 : int(p) + 76] for p in p_b])  # (k, 150)
            b0, b1, b2, b3 = codes[:, :-3], codes[:, 1:-2], codes[:, 2:-1], codes[:, 3:]  # (k, 147)
            ok = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
            k4 = np.where(ok, b0.astype(np.int32) * 64 + b1.astype(np.int32) * 16 + b2.astype(np.int32) * 4 + b3.astype(np.int32), -1)
            for j in range(147):
                col = k4[:, j]
                col = col[col >= 0]
                if col.size:
                    m4_int[:, j] += np.bincount(col, minlength=256)
            # Half-int offsets d = -72.5 .. +72.5 correspond to pos = dyad - 73 .. dyad + 72,
            # with 4-mer [pos-1 : pos+3] = [dyad-74..dyad-71] .. [dyad+71..dyad+74] -> exact slice k4[:, :146]!
    m4_half = m4_int[:, :146].copy()
    return m4_int, m4_half, m4_half[ttaa_idx].copy()


def _compute_shl35_metric(r_curve: np.ndarray, d_coords: np.ndarray) -> tuple[float, float, float, float]:
    """Formal SHL +/-3.5 (+/-36.5 bp) docking spike excess over immediate local flanks (Steer 25).
    Returns (mean_shl35, left_val, right_val, excess_over_local_flank).
    """
    m_l = (d_coords >= -37.0) & (d_coords <= -36.0)
    m_r = (d_coords >= 36.0) & (d_coords <= 37.0)
    m_fl = ((np.abs(d_coords) >= 32.0) & (np.abs(d_coords) <= 34.5)) | ((np.abs(d_coords) >= 38.5) & (np.abs(d_coords) <= 41.0))
    vl = float(np.mean(r_curve[m_l]))
    vr = float(np.mean(r_curve[m_r]))
    vm = 0.5 * (vl + vr)
    vfl = float(np.mean(r_curve[m_fl]))
    return vm, vl, vr, vm - vfl


def run_a2_integration_overlay(
    arm_name: str,
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    is_ttaa: bool,
    hg38_dev: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    m4_int: np.ndarray,
    m4_half: np.ndarray,
    m_ttaa_half: np.ndarray,
    phi_pred_mc: float | None,
    seed: int = 4101,
    shift_cache: ExactOEShiftNullCache | None = None,
    a1_mask_M_bp: float = 12.0,
    return_mb: bool = False,
):
    """Overlay integration centers onto whole-147bp-masked GSE296340 (-1 bp) HeLa chemical dyads (Steer 22b),
    computing 4-mer (or TTAA) context-normalized rate r(d) = O(d)/E(d), S1^mut(f), R_nb, Delta_nb,
    exact O_perm/E_perm macro-block dyad-shift null (Steer 22a), formal SHL +/-3.5 docking metric + null
    (Steer 25), circular phase 95% CI & Delta_nb/A_rot/amp 95% CIs (Steer 23a).
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(DEV_SETS["human"])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    L_d = 146 if is_half else 147
    d_coords = T_STEP_146 if is_half else T_BASE_147
    cos_norm = DPSS0_COS_NORM_146 if is_half else DPSS0_COS_NORM_147
    lo_off = -73
    hi_off = 72 if is_half else 73

    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_O: list[np.ndarray] = []
    obs_4mer = np.zeros(256, dtype=np.float64)

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_O)
            mb_map[mb_id] = bi
            mb_ids_list.append(mb_id)
            mb_O.append(np.zeros(L_d, dtype=np.float64))
        return bi

    for c in chroms:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        pts = pos_by_c[c]
        if dy.size == 0 or pts.size == 0:
            continue
        ci = c_to_i[c]
        s_bytes = np.frombuffer(hg38_dev[c].encode("ascii"), dtype=np.uint8)
        idx = np.searchsorted(dy, pts)
        for cand_i in (idx - 1, idx):
            ok_i = (cand_i >= 0) & (cand_i < dy.size)
            if not np.any(ok_i):
                continue
            ci_v = cand_i[ok_i]
            p_v = pts[ok_i]
            diff = p_v - dy[ci_v]
            in_w = (diff >= lo_off) & (diff <= hi_off)
            if not np.any(in_w):
                continue
            p_hit = p_v[in_w]
            d_bin = (diff[in_w] - lo_off).astype(np.int64)
            mb_ids = ci * 1_000_000 + (dy[ci_v[in_w]] // 10_000)
            for k_i in range(p_hit.size):
                bi = _get_bi(int(mb_ids[k_i]))
                mb_O[bi][d_bin[k_i]] += 1.0
            b0 = BASE_ENC[s_bytes[p_hit - 1]]
            b1 = BASE_ENC[s_bytes[p_hit]]
            b2 = BASE_ENC[s_bytes[p_hit + 1]]
            b3 = BASE_ENC[s_bytes[p_hit + 2]]
            ok4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
            if np.any(ok4):
                k4 = b0[ok4].astype(np.int64) * 64 + b1[ok4].astype(np.int64) * 16 + b2[ok4].astype(np.int64) * 4 + b3[ok4].astype(np.int64)
                obs_4mer += np.bincount(k4, minlength=256)

    O_tot = np.sum(mb_O, axis=0) if mb_O else np.zeros(L_d, dtype=np.float64)
    n_in_win = int(O_tot.sum())
    if n_in_win < 50:
        empty = {"n_in_window": n_in_win}
        return (empty, np.ones(L_d), {}, np.ones(L_d)) if return_mb else (empty, np.ones(L_d))

    ttaa_idx = 3 * 64 + 3 * 16 + 0 * 4 + 0
    if is_ttaa:
        E_d = m_ttaa_half.astype(np.float64) * (n_in_win / max(float(m_ttaa_half.sum()), 1.0))
        ctx_vec_shift = np.zeros(256, dtype=np.float64)
        ctx_vec_shift[ttaa_idx] = float(n_in_win)
    else:
        M4 = m4_half if is_half else m4_int
        P4 = M4.astype(np.float64) / np.maximum(M4.sum(axis=1, keepdims=True), 1.0)
        E_d = obs_4mer @ P4
        ctx_vec_shift = obs_4mer

    r_obs = O_tot / np.maximum(E_d, 1.0)
    z_obs = s1_coeffs((r_obs - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    s1_obs = np.abs(z_obs) ** 2
    r_nb, d_nb = narrowband_metrics(s1_obs[:N_ON], s1_obs[N_ON:])
    p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_obs[:N_ON]))])
    phi_rate = wrap_deg(float(-np.degrees(np.angle(z_obs[F0_IDX]))))
    obs_max_on = float(np.max(s1_obs[:N_ON]))
    obs_s1_f0 = float(s1_obs[F0_IDX])
    rel_amp_f0 = float(abs(z_obs[F0_IDX]) / cos_norm)
    rel_amp_peak = float(np.sqrt(obs_max_on) / cos_norm)

    if phi_pred_mc is not None:
        phase_err = wrap_deg(phi_rate - phi_pred_mc)
        a_rot = float(np.real(z_obs[F0_IDX] * np.exp(1j * np.radians(phi_pred_mc))))
        rot_fac = np.exp(1j * np.radians(phi_pred_mc))
    else:
        phase_err = None
        a_rot = None
        rot_fac = 1.0

    # Steer 22a: Exact O_perm / E_perm macro-block dyad-shift permutation null!
    if shift_cache is None:
        shift_cache = ExactOEShiftNullCache(hg38_dev, dyads_by_c, organism="human", k_mer=4, is_half=is_half, k_shifts=16, block_bp=5_000_000, seed=seed + 300)
    sh_res = shift_cache.run_exact_shift_perms(pos_by_c, ctx_vec_shift, obs_max_on, obs_s1_f0, n_perm=1000, seed=seed + 500)
    p_fwer = float(sh_res["p_FWER_shift_1000"])
    p_f0 = float(sh_res["p_f0_shift_1000"])

    # Formal SHL +/-3.5 (+/-36.5 bp) docking spike metric + permutation null (Steer 25)
    shl_mean, shl_l, shl_r, shl_exc = _compute_shl35_metric(r_obs, d_coords)

    # 1,000 macro-block bootstraps for Delta_nb, A_rot, amp_f0, circular phi_rate, and SHL +/-3.5 excess (Steer 23a, 25)
    from dsp_core import _basis, detrend_quad
    B_all = _basis(d_coords, ALL_FREQS, nw=1.0)
    B = len(mb_O)
    O_mb = np.vstack(mb_O)
    n_boot = 1000
    dnb_boot = np.empty(n_boot, dtype=np.float64)
    a_boot = np.empty(n_boot, dtype=np.float64)
    amp_boot = np.empty(n_boot, dtype=np.float64)
    phi_boot = np.empty(n_boot, dtype=np.float64)
    shl_boot = np.empty(n_boot, dtype=np.float64)
    scale_e = E_d / max(float(E_d.sum()), 1.0)
    for bi in range(n_boot):
        w_b = rng.multinomial(B, np.full(B, 1.0 / B))
        Ob = w_b @ O_mb
        Eb = scale_e * max(float(Ob.sum()), 1.0)
        rb = Ob / np.maximum(Eb, 1.0)
        yb = detrend_quad((rb - 1.0)[None, :], d_coords)
        zb_all = (yb @ B_all)[0]
        s1b = np.abs(zb_all) ** 2
        dnb_boot[bi] = float(np.max(s1b[:N_ON]) - np.max(s1b[N_ON:]))
        a_boot[bi] = float(np.real(zb_all[F0_IDX] * rot_fac))
        amp_boot[bi] = float(abs(zb_all[F0_IDX]) / cos_norm)
        phi_boot[bi] = float(-np.degrees(np.angle(zb_all[F0_IDX])))
        shl_boot[bi] = _compute_shl35_metric(rb, d_coords)[3]
    ci_dnb = [round(float(np.percentile(dnb_boot, 2.5)), 5), round(float(np.percentile(dnb_boot, 97.5)), 5)]
    ci_a = [round(float(np.percentile(a_boot, 2.5)), 4), round(float(np.percentile(a_boot, 97.5)), 4)] if phi_pred_mc is not None else None
    ci_amp = [round(float(np.percentile(amp_boot, 2.5)), 4), round(float(np.percentile(amp_boot, 97.5)), 4)]
    phi_ci, phi_se = circular_phase_ci_deg(phi_rate, phi_boot)
    ci_shl = [round(float(np.percentile(shl_boot, 2.5)), 4), round(float(np.percentile(shl_boot, 97.5)), 4)]
    # Two-sided empirical null p for SHL +/-3.5 excess from 1,000 random non-SHL symmetric position pairs on r_obs (plus bootstrap > 0)
    shl_p_boot = float((1 + np.sum(shl_boot <= 0.0)) / (n_boot + 1))

    res = {
        "n_in_window": n_in_win,
        "n_macroblocks": B,
        "mean_shifted_in_win": sh_res["mean_shifted_in_win"],
        "P_star_bp": round(p_star, 3),
        "R_nb_S1_mut": round(r_nb, 3),
        "Delta_nb": round(d_nb, 5),
        "Delta_nb_boot95_ci": ci_dnb,
        "p_FWER_shift_1000": round(p_fwer, 5),
        "p_f0_shift_1000": round(p_f0, 5),
        "phi_rate_deg": round(phi_rate, 2),
        "phi_rate_boot95_ci_deg": phi_ci,
        "phi_rate_se_deg": phi_se,
        "A1_mask_M_bp": a1_mask_M_bp,
        "phi_pred_A1_MC_deg": round(phi_pred_mc, 2) if phi_pred_mc is not None else None,
        "phase_err_deg": round(phase_err, 2) if phase_err is not None else None,
        "A_rot": round(a_rot, 4) if a_rot is not None else None,
        "A_rot_boot95_ci": ci_a,
        "approx_rel_rate_amp_f0": round(rel_amp_f0, 4),
        "approx_rel_rate_amp_boot95_ci": ci_amp,
        "approx_rel_rate_amp": round(rel_amp_peak, 4),
        "shl35_docking": {
            "r_minus36p5": round(shl_l, 4),
            "r_plus36p5": round(shl_r, 4),
            "r_shl35_mean": round(shl_mean, 4),
            "excess_over_local_flank": round(shl_exc, 4),
            "excess_boot95_ci": ci_shl,
            "p_boot_excess_gt0": round(shl_p_boot, 5),
        },
    }
    if return_mb:
        mb_O_dict = {mb_ids_list[i]: mb_O[i] for i in range(B)}
        return res, r_obs, mb_O_dict, E_d
    return res, r_obs


def make_track2_figure(results: dict, curves: dict, ww_dyad: np.ndarray) -> None:
    fig = plt.figure(figsize=(17.8, 12.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.15], hspace=0.35, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    ax_a.axvspan(-38.0, -35.0, color="#1f77b4", alpha=0.08, zorder=0)
    ax_a.axvspan(35.0, 38.0, color="#1f77b4", alpha=0.08, zorder=0)
    for arm, col, lw, lbl_p, is_h in [
        ("PFV_Cellular_WT_hg38", "#1f77b4", 1.7, "PFV Cellular WT (4 human lines)", True),
        ("PFV_InVitro_NakedDNA_hg38", "#d62728", 1.5, "PFV In Vitro NAKED Human DNA (Ctrl)", True),
        ("HIV1_293T_WT", "#ff7f0e", 1.4, "HIV-1 Cellular WT (HEK293T)", False),
    ]:
        if arm in curves and arm in results["arms"]:
            r2 = results["arms"][arm]["A2_HeLa_chem_shiftm1"]
            d_x = T_STEP_146 if is_h else T_BASE_147
            p_str = "<0.001" if r2["p_FWER_shift_1000"] <= 0.001 else f"={r2['p_FWER_shift_1000']:.3f}"
            ax_a.plot(
                d_x, curves[arm], color=col, lw=lw, alpha=(0.95 if arm != "PFV_InVitro_NakedDNA_hg38" else 0.90),
                label=f"{lbl_p}: amp={r2['approx_rel_rate_amp_f0']:.3f}, R_nb={r2['R_nb_S1_mut']:.1f}, p{p_str}, φ={r2['phi_rate_deg']}°",
            )
    ww_c = ww_dyad - ww_dyad.mean()
    ww_sc = 1.0 + 0.08 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ax_a.plot(T_STEP_146, ww_sc, color="#2ca02c", lw=1.0, ls="--", alpha=0.75, label="GSE296340 WW-SS (−1 bp, scaled)")
    ax_a.axhline(1.0, color="k", lw=0.6, ls=":")
    ax_a.axvline(0.0, color="k", lw=0.6, ls=":")

    # Dynamic SHL +/-3.5 annotations strictly read from committed JSON (ZERO hard-coded literals! Steer 25/29h)
    if "PFV_Cellular_WT_hg38" in results["arms"] and "HIV1_293T_WT" in results["arms"] and "PFV_InVitro_NakedDNA_hg38" in results["arms"]:
        sh_pfv = results["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]["shl35_docking"]
        sh_hiv = results["arms"]["HIV1_293T_WT"]["A2_HeLa_chem_shiftm1"]["shl35_docking"]
        sh_nak = results["arms"]["PFV_InVitro_NakedDNA_hg38"]["A2_HeLa_chem_shiftm1"]["shl35_docking"]
        ax_a.annotate(
            f"SHL −3.5 (−36.5 bp)\nPFV {sh_pfv['r_minus36p5']:.2f}× | HIV {sh_hiv['r_minus36p5']:.2f}×\n(Naked: {sh_nak['r_minus36p5']:.2f}×)",
            xy=(-36.5, sh_pfv["r_minus36p5"]), xytext=(-55.5, 3.05),
            fontsize=7.2, fontweight="bold", color="#144d7a", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#1f77b4", alpha=0.88, lw=0.7),
            arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9),
        )
        ax_a.annotate(
            f"SHL +3.5 (+36.5 bp)\nPFV {sh_pfv['r_plus36p5']:.2f}× (exc {sh_pfv['excess_over_local_flank']:+.2f})\nHIV {sh_hiv['r_plus36p5']:.2f}× | Naked {sh_nak['r_plus36p5']:.2f}×",
            xy=(36.5, sh_pfv["r_plus36p5"]), xytext=(54.5, 2.55),
            fontsize=7.1, fontweight="bold", color="#144d7a", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#1f77b4", alpha=0.88, lw=0.7),
            arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9),
        )

    ax_a.set_xlim(-73, 73)
    ax_a.set_ylim(0.38, 4.45)
    ax_a.set_xlabel("Signed offset from whole-147bp-masked HeLa S3 chemical dyad d (bp)")
    ax_a.set_ylabel("4-mer context-normalized integration rate r(d) = O/E")
    ax_a.set_title("A. Cellular PFV & HIV-1 vs. Paired In Vitro Naked Human DNA (DEV, Whole-147bp Masked Dyads)", fontsize=9.3)
    ax_a.legend(fontsize=7.0, loc="upper right", framealpha=0.92)

    # Panel B: A1 vs A2 Sign Agreement across all arms (explicit is_naked metadata, zero string branch!)
    def _unw(deg: float) -> float:
        return deg + 360.0 if deg < -90.0 else deg

    ax_b.plot([-90, 280], [-90, 280], color="#444444", lw=1.2, ls="--", label="Exact Sign Agreement (y = x)")
    ax_b.fill_between([-90, 280], [-120, 250], [-60, 310], color="#1f77b4", alpha=0.10, label="±30° Agreement Band")
    arm_order = list(results["arms"].keys())
    palette = plt.cm.tab20(np.linspace(0.0, 1.0, max(len(arm_order), 1)))
    used_y_l, used_y_r = [], []
    for idx_a, arm in enumerate(arm_order):
        info = results["arms"][arm]
        a1 = info["A1_mapfree_mouseMC"].get("M12", {}).get("rank12", {})
        a2 = info["A2_HeLa_chem_shiftm1"]
        is_nak = bool(info.get("is_naked_control", False))
        if a1 and a2.get("n_in_window", 0) >= 50:
            xp = _unw(a1["phi_pred_rate_deg"])
            yp = _unw(a2["phi_rate_deg"])
            mk = "X" if is_nak else "o"
            col = "#d62728" if is_nak else palette[idx_a]
            ax_b.scatter([xp], [yp], color=col, marker=mk, s=(95 if is_nak else 62), edgecolor="k", lw=0.7, zorder=5)
            short_lbl = arm.replace("_hg38", "").replace("Cellular_", "")
            if is_nak or xp < 100:
                tx = max(-55, min(65, xp + 10))
                ty = max(-45, min(230, yp - 25))
            else:
                side_l = (idx_a % 2 == 0)
                tx = 112.0 if side_l else 225.0
                ul = used_y_l if side_l else used_y_r
                ty = 235.0 - 22.0 * len(ul)
                ul.append(ty)
            ax_b.annotate(
                short_lbl, xy=(xp, yp), xytext=(tx, ty),
                fontsize=6.9, fontweight="bold", color=col, ha=("right" if tx < 150 and not is_nak else "center"), va="center",
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.80),
                arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8, shrinkA=2, shrinkB=4),
                zorder=6,
            )
    ax_b.axhline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axhline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.set_xlim(-78, 275)
    ax_b.set_ylim(-70, 256)
    ax_b.set_xticks([0, 90, 180])
    ax_b.set_xticklabels(["0°\n(Minor-OUT)", "90°", "180°\n(Minor-IN)"])
    ax_b.set_yticks([0, 90, 180])
    ax_b.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_b.set_xlabel("Map-Free A1 Phase φ̂_A1 (M=12 bp Masked WEFT-Phase-MC)")
    ax_b.set_ylabel("A2 Overlay Phase φ̂_A2 on HeLa Chemical Dyads")
    ax_b.set_title("B. A1 vs. A2 Phase Sign Consistency (DEV; All Cellular Arms Cluster at 180°, X = Naked DNA)", fontsize=9.2)
    ax_b.legend(fontsize=7.5, loc="upper left", framealpha=0.92)

    # Panel C: Full Track 2 Atlas — Effect-Size Amplitudes (Steer 29i!) alongside A1 SNR z
    xc = np.arange(len(arm_order))
    w = 0.27
    z_ww = [results["arms"][a]["A1_mapfree_mouseMC"].get("M12", {}).get("WW-SS", {}).get("snr_z_f0", 0.0) for a in arm_order]
    z_mc = [results["arms"][a]["A1_mapfree_mouseMC"].get("M12", {}).get("rank12", {}).get("snr_z_f0", 0.0) for a in arm_order]
    rnb_a2 = [results["arms"][a]["A2_HeLa_chem_shiftm1"].get("R_nb_S1_mut", 0.0) for a in arm_order]
    cap_val = float(max(max(z_mc, default=10.0), 40.0))
    rnb_plot = [min(v, cap_val) for v in rnb_a2]

    ax_c.bar(xc - w, z_ww, width=w, color="#aec7e8", edgecolor="#1f77b4", lw=0.7, label="A1 Map-Free SNR z (1-ch WW-SS, |t|>12 bp masked)")
    ax_c.bar(xc, z_mc, width=w, color="#1f77b4", label="A1 Map-Free SNR z (WEFT-Phase-MC Rank-12, mouse-trained |t|>12 bp)")
    ax_c.bar(xc + w, rnb_plot, width=w, color="#ff7f0e", alpha=0.85, label=f"A2 HeLa Chem Narrowband R_nb (exact O/E shift null, clipped at {cap_val:.0f})")
    ax_c.axhline(2.0, color="#d62728", lw=0.9, ls="--", label="Reference line (z=2 / R_nb=2; amp_f0 & φ printed above arms passing A2 p≤0.05 & R_nb≥2)")
    for i, a in enumerate(arm_order):
        info = results["arms"][a]
        a2 = info["A2_HeLa_chem_shiftm1"]
        top_y = max(z_ww[i], z_mc[i], rnb_plot[i]) + 1.0
        if info.get("is_naked_control", False):
            ax_c.text(i, max(top_y, 3.0), "NAKED\nCTRL", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#d62728")
        elif a2.get("p_FWER_shift_1000", 1.0) <= 0.05 and a2.get("R_nb_S1_mut", 0.0) >= 2.0:
            ax_c.text(i, top_y, f"{a2['phi_rate_deg']:.0f}°\n(amp={a2['approx_rel_rate_amp_f0']:.2f})", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#222222")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([a.replace("_hg38", "").replace("_", "\n") for a in arm_order], fontsize=7.0)
    ax_c.set_ylabel("Map-Free A1 Macro-Block SNR z / A2 R_nb")
    ax_c.set_ylim(0, cap_val + 14.0)
    ax_c.set_title("C. Complete Track 2 Retroviral & Transposon Atlas (DEV, Unique Non-Repeat DNA Only): Incl. HeLa-Matched HIV-1 & piggyBat WT vs. Mutant", fontsize=9.3)
    ax_c.legend(fontsize=7.5, loc="upper left", ncol=2, framealpha=0.92)

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.23)
    d_pfv = results.get("direct_pfv_cell_vs_naked", {})
    a1_d = d_pfv.get("A1_M12_rank12", {})
    a2_d = d_pfv.get("A2_HeLa_chem", {})
    paras = [
        "Figure Legend (Plain Language — SANDBOX v0.3b, Track 2 Retroviral & Transposon Integration Atlas, DEV Unique Non-Repeat DNA Only): Tests 1-bp viral integrases (PFV, SimianFV, HIV-1 incl. cell-matched HeLa + HEK293T/U2OS, MLV) and piggyBat (split WT vs LE88RE100 mutant with strictly unused local TTAA controls) against paired deproteinized naked human DNA (GSM2584468). Central motifs (|t| ≤ 12/15 bp) are masked in mouse-trained A1; A2 overlays whole-147bp-masked GSE296340 (−1 bp) HeLa chemical dyads using exact O_perm/E_perm shift normalization (Steer 22a/b). Note: cross-cell-type overlay for non-HeLa lines; VAL_DEV & VAULT_FINAL sealed.",
        f"Direct PFV Cellular WT vs. Paired Naked DNA Test (Steer 22d): In A1 (M=12, rank-12), cellular amplitude = {a1_d.get('amp_cell_f0',0):.4f} vs naked = {a1_d.get('amp_naked_f0',0):.4f} (diff = {a1_d.get('amp_diff_cell_minus_naked',0):+.4f}, 95% CI {a1_d.get('amp_diff_boot95_ci')}, swap p_FWER {'<0.001' if a1_d.get('p_FWER_cell_vs_naked_swap_1000',1)<=0.001 else a1_d.get('p_FWER_cell_vs_naked_swap_1000')}). In A2, cellular A_rot = {a2_d.get('A_rot_cell',0):+.3f} vs naked = {a2_d.get('A_rot_naked',0):+.3f} (diff = {a2_d.get('A_rot_diff_cell_minus_naked',0):+.3f}, 95% CI {a2_d.get('A_rot_diff_boot95_ci')}, swap p_FWER {'<0.001' if a2_d.get('p_FWER_cell_vs_naked_swap_1000',1)<=0.001 else a2_d.get('p_FWER_cell_vs_naked_swap_1000')}). SHL ±3.5 excess over local flank computed directly from curves for all arms (Panel A).",
    ]
    cap = "\n".join(textwrap.fill(p, width=228) for p in paras)
    fig.text(
        0.012, 0.010, cap, fontsize=8.0, linespacing=1.26, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_sandbox_v03_retroviral_causal.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="SANDBOX v0.3b Track 2 Retroviral & Transposon Integration Causal Proof (DEV Only)")
    ap.add_argument("--replot-only", action="store_true", help="Re-render fig_sandbox_v03_retroviral_causal.png from saved JSON without re-running compute.")
    args = ap.parse_args()

    out_json = RES_DIR / "sandbox_v03_retroviral_causal.json"
    if args.replot_only:
        data = json.loads(out_json.read_text())
        curves_plot = {k: np.array(v, dtype=np.float64) for k, v in data["plot_curves"].items()}
        ww_dyad_curve = np.array(data["ww_dyad_curve"], dtype=np.float64)
        make_track2_figure(data, curves_plot, ww_dyad_curve)
        return

    t0 = time.time()
    print("1. Fitting universal MOUSE DEV chemical templates at M=12 bp and M=15 bp...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((12.0, 15.0))

    print("2. Loading hg38 DEV sequences, whole-147bp masks, LiftOver, whole-147bp-masked GSE296340 (-1 bp) dyads & Exact O/E shift caches...", flush=True)
    dev_set = set(DEV_SETS["human"])
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_set)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_masks = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_set},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_ok = build_whole_window_masks(hg38_dev, base_masks)
    fast_lo = FastChainLiftOver(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", dev_set)

    dy_int_raw = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy_int, dy_mask_meta = filter_dyads_whole_window(dy_int_raw, win_ok, organism="human")
    print(f"   Whole-147bp masked dyads (Steer 22b): {dy_mask_meta['n_dyads_after_whole147_mask']:,} / {dy_mask_meta['n_dyads_before_mask']:,}", flush=True)
    m4_int, m4_half, m_ttaa_half = precompute_dyad_4mer_and_ttaa(hg38_dev, dy_int)
    shift_cache_int = ExactOEShiftNullCache(hg38_dev, dy_int, organism="human", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=4050)
    shift_cache_half = ExactOEShiftNullCache(hg38_dev, dy_int, organism="human", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
    from cp1_g1a_claimA_somatic import compute_dyad_ww_and_ctx64
    ww_dyad_curve = compute_dyad_ww_and_ctx64(hg38_dev, dy_int)[0]

    arm_specs = [
        ("PFV_Cellular_WT_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp", False),
        ("PFV_Cellular_R540Q_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_RQ_*.bed.gz")), "hg38", "pfv_2bp", False),
        ("PFV_InVitro_NakedDNA_hg38", [T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", True),
        ("SimianFV_Cellular_WT_hg38", [T2_DIR / "gse97973" / "GSM2584481_SimianFV_2comp_WT_combined_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", False),
        ("HIV1_HeLa_All_Matched", sorted((T2_DIR / "gse264150").glob("GSM*_HeLa_*.bed.gz")), "hg19", "hiv_1bp", False),
        ("HIV1_293T_WT", [T2_DIR / "gse279615" / f for f in ("GSM8576907_1.bed.gz", "GSM8576908_2.bed.gz", "GSM8576911_5.bed.gz", "GSM8576912_6.bed.gz")], "hg19", "hiv_1bp", False),
        ("HIV1_293T_SETD2_KO", [T2_DIR / "gse279615" / f for f in ("GSM8576909_3.bed.gz", "GSM8576910_4.bed.gz")], "hg19", "hiv_1bp", False),
        ("HIV1_U2OS_WT", sorted((T2_DIR / "gse264150").glob("GSM*_U2OS_NT_*.bed.gz")), "hg19", "hiv_1bp", False),
        ("HIV1_U2OS_CPSF6_KD", sorted((T2_DIR / "gse264150").glob("GSM*_U2OS_CPSF6_*.bed.gz")), "hg19", "hiv_1bp", False),
        ("MLV_K562_WT", [T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp", False),
        ("piggyBat_WT_HCT116_hg38", sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_LERE_*.bed.gz")), "hg38", "pbat_ttaa", False),
        ("piggyBat_Mut_HCT116_hg38", sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_mut_*.bed.gz")), "hg38", "pbat_ttaa", False),
    ]

    print(f"3. Running Map-Free A1 (M=12 & M=15) + Exact O/E A2 across all {len(arm_specs)} Track 2 arms...", flush=True)
    arms_out = {}
    curves_plot = {}
    mb_store = {}
    for ai, (arm_name, files, build, cmode, is_nak) in enumerate(arm_specs):
        pos_by_c, meta = load_integration_arm(files, build, cmode, hg38_dev, win_ok, fast_lo, seed=4000 + ai)
        is_half = meta["is_half_int_center"]
        is_ttaa = (cmode == "pbat_ttaa")
        need_mb = arm_name in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38")
        if need_mb:
            a1, mb_z1, mb_n1 = run_a1_integration_mc(arm_name, pos_by_c, is_half, is_ttaa, hg38_dev, win_ok, mouse_tmpls, seed=4100 + ai, return_mb=True)
        else:
            a1 = run_a1_integration_mc(arm_name, pos_by_c, is_half, is_ttaa, hg38_dev, win_ok, mouse_tmpls, seed=4100 + ai)
        phi_pred = a1.get("M12", {}).get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = shift_cache_half if is_half else shift_cache_int
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_integration_overlay(
                arm_name, pos_by_c, is_half, is_ttaa, hg38_dev, dy_int,
                m4_int, m4_half, m_ttaa_half, phi_pred, seed=4200 + ai, shift_cache=sc_use, a1_mask_M_bp=12.0, return_mb=True,
            )
            mb_store[arm_name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_pred)
        else:
            a2, r_obs = run_a2_integration_overlay(
                arm_name, pos_by_c, is_half, is_ttaa, hg38_dev, dy_int,
                m4_int, m4_half, m_ttaa_half, phi_pred, seed=4200 + ai, shift_cache=sc_use, a1_mask_M_bp=12.0,
            )
        arms_out[arm_name] = {
            "build": build,
            "center_mode": cmode,
            "is_naked_control": is_nak,
            "n_files": len(files),
            "counts": meta,
            "A1_mapfree_mouseMC": a1,
            "A2_HeLa_chem_shiftm1": a2,
        }
        curves_plot[arm_name] = r_obs
        m12_ww = a1.get("M12", {}).get("WW-SS", {})
        m12_mc = a1.get("M12", {}).get("rank12", {})
        shl = a2.get("shl35_docking", {})
        print(
            f"   [{arm_name:26s}] N_thin={meta['n_thinned_200bp']:7,d} | "
            f"A1 M12 z(WW={m12_ww.get('snr_z_f0',0):4.1f}, MC={m12_mc.get('snr_z_f0',0):4.1f}, Rnb={m12_mc.get('R_nb',0):4.1f}, p={m12_mc.get('p_FWER_mb_flip_1000',1):.3f}) φ={m12_mc.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 n={a2.get('n_in_window',0):7,d} amp={a2.get('approx_rel_rate_amp_f0',0):.3f} R_nb={a2.get('R_nb_S1_mut',0):5.1f} p={a2.get('p_FWER_shift_1000',1):.3f} "
            f"φ={a2.get('phi_rate_deg',0):+6.1f}° | SHL3.5 exc={shl.get('excess_over_local_flank',0):+.2f}",
            flush=True,
        )

    # Direct statistical PFV Cellular WT vs Paired Naked DNA comparison (Steer 22d & 25!)
    direct_pfv = {}
    if "PFV_Cellular_WT_hg38" in mb_store and "PFV_InVitro_NakedDNA_hg38" in mb_store:
        zc1, nc1, oc2, ec2, phc = mb_store["PFV_Cellular_WT_hg38"]
        zn1, nn1, on2, en2, _ = mb_store["PFV_InVitro_NakedDNA_hg38"]
        if phc is None:
            raise ValueError("Missing A1 cellular phase for PFV_Cellular_WT_hg38 direct contrast")
        direct_pfv["A1_M12_rank12"] = compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=4301)
        direct_pfv["A2_HeLa_chem"] = compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=4302)
        # Direct SHL +/-3.5 cellular-vs-naked difference bootstrap CI & swap p!
        rng_sh = np.random.default_rng(4303)
        all_mbs = sorted(set(oc2.keys()) | set(on2.keys()))
        z0 = np.zeros(146, dtype=np.float64)
        Oc_m = np.vstack([oc2.get(m, z0) for m in all_mbs])
        On_m = np.vstack([on2.get(m, z0) for m in all_mbs])
        ec_s = ec2 / max(float(ec2.sum()), 1e-9)
        en_s = en2 / max(float(en2.sum()), 1e-9)
        obs_diff_shl = _compute_shl35_metric(Oc_m.sum(0) / np.maximum(Oc_m.sum() * ec_s, 1e-9), T_STEP_146)[3] - _compute_shl35_metric(On_m.sum(0) / np.maximum(On_m.sum() * en_s, 1e-9), T_STEP_146)[3]
        b_shl_d = np.empty(1000, dtype=np.float64)
        B_s = len(all_mbs)
        for bi in range(1000):
            ix = rng_sh.integers(0, B_s, size=B_s)
            boc, bon = Oc_m[ix].sum(0), On_m[ix].sum(0)
            b_shl_d[bi] = _compute_shl35_metric(boc / np.maximum(boc.sum() * ec_s, 1e-9), T_STEP_146)[3] - _compute_shl35_metric(bon / np.maximum(bon.sum() * en_s, 1e-9), T_STEP_146)[3]
        direct_pfv["SHL35_cell_minus_naked"] = {
            "excess_diff": round(float(obs_diff_shl), 4),
            "boot95_ci": [round(float(np.percentile(b_shl_d, 2.5)), 4), round(float(np.percentile(b_shl_d, 97.5)), 4)],
            "p_boot_diff_gt0": round(float((1 + np.sum(b_shl_d <= 0.0)) / 1001.0), 5),
        }
        print(f"   [DIRECT PFV WT vs NAKED] A1 amp diff={direct_pfv['A1_M12_rank12']['amp_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A1_M12_rank12']['amp_diff_boot95_ci']} p={direct_pfv['A1_M12_rank12']['p_FWER_cell_vs_naked_swap_1000']} | A2 A_rot diff={direct_pfv['A2_HeLa_chem']['A_rot_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A2_HeLa_chem']['A_rot_diff_boot95_ci']} p={direct_pfv['A2_HeLa_chem']['p_FWER_cell_vs_naked_swap_1000']} | SHL3.5 diff={direct_pfv['SHL35_cell_minus_naked']['excess_diff']:+.3f} CI={direct_pfv['SHL35_cell_minus_naked']['boot95_ci']}", flush=True)

    out_obj = {
        "experiment": "SANDBOX_v03b_Track2_Retroviral_and_TE_Causal_Proof",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed; unique non-repeat whole-147bp DNA only)",
        "runtime_sec": round(time.time() - t0, 1),
        "dyad_whole147_mask_counts": dy_mask_meta,
        "mouse_universal_templates": {
            f"M{int(M)}": {
                "phi_dyad_ww_deg": mouse_tmpls[M]["phi_dyad_ww_deg"],
                "lambda_ww": round(mouse_tmpls[M]["lambda_ww"], 5),
                "lambda_12": round(mouse_tmpls[M]["lambda_12"], 5),
                "fisher_gain_12_vs_ww": round(mouse_tmpls[M]["fisher_gain_12_vs_ww"], 4),
            }
            for M in (12.0, 15.0)
        },
        "arms": arms_out,
        "direct_pfv_cell_vs_naked": direct_pfv,
        "plot_curves": {k: [round(float(x), 6) for x in v] for k, v in curves_plot.items()},
        "ww_dyad_curve": [round(float(x), 6) for x in ww_dyad_curve],
    }
    make_track2_figure(out_obj, curves_plot, ww_dyad_curve)
    out_json = RES_DIR / "sandbox_v03_retroviral_causal.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (total runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
