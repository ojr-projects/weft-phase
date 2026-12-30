#!/usr/bin/env python3
"""WEFT-Phase-MC (v0.1 SANDBOX Core): Information-Theoretic Multi-Dinucleotide & Masked-GLS Engine.

Implements the first-principles optimal estimators derived in docs/SANDBOX_DATA_AND_THEORY_PLAN.md:
1. 16-dinucleotide indicator extraction (L_step = 146 on L = 147 windows).
2. Exact 2x2 masked-support weighted GLS on |t| > M (eliminates 2*f0 orthogonality bias for
   M = 0, 5, 7, 10, 12, 15 bp motif masks; supports both boxcar and DPSS-0 tapers).
3. Exact Kirchhoff rank-12 spectral covariance projection:
     Z_opt(f) = (mu_nuc^H Sigma_12^+ Z_16(f)) / (mu_nuc^H Sigma_12^+ mu_nuc)
   boosting set-wise map-free rotational Fisher information by ~1.63x-1.79x over 1-ch WW-SS.
4. Built-in synthetic phase/mask oracle AND DEV-only chr22 real-genome exchangeable null check.

STRICT INVARIANTS:
- VAULT_FINAL and VAL_DEV exclusion guard is the VERY FIRST statement in every genomic loop.
- SANDBOX DEV ONLY (VAL_DEV and VAULT_FINAL are NEVER touched).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.signal.windows import dpss

from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    SB_FREQS,
    VAL_DEV_SETS,
    VAULT_FINAL_SETS,
    _BASE_LUT as BASE_ENC,
    channel_signals,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RES_DIR = REPO_ROOT / "results"

DINUC_NAMES = tuple(a + b for a in "ACGT" for b in "ACGT")
F0_IDX = int(np.argmin(np.abs(ALL_FREQS - F0)))
T_STEP_146 = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
T_BASE_147 = np.arange(-73.0, 74.0, 1.0, dtype=np.float64)


def dpss0_cos_norm(t: np.ndarray, freq: float = F0) -> float:
    """Exact DPSS-0 (NW=1.0, K=1) quadratic-detrended complex response amplitude to a unit cosine
    cos(2*pi*freq*t) on grid t (Steer 29e). Dividing |Z_rate(f0)| by this derived constant gives
    the exact equivalent cosine amplitude (~5.7297 for L=146, ~5.7485 for L=147).
    """
    c = np.cos(2.0 * np.pi * freq * t)[None, :]
    return float(np.abs(s1_coeffs(c, t, np.array([freq]), detrend=True)[0, 0]))


DPSS0_COS_NORM_146 = dpss0_cos_norm(T_STEP_146, F0)
DPSS0_COS_NORM_147 = dpss0_cos_norm(T_BASE_147, F0)


def is_held_out(organism: str, chrom: str) -> bool:
    """SANDBOX / AUDIT 1 strict guard: blocks BOTH VAULT_FINAL and VAL_DEV."""
    if is_vault_final(organism, chrom):
        return True
    return chrom in VAL_DEV_SETS[organism]


def wrap_deg(deg: float) -> float:
    return float((deg + 180.0) % 360.0 - 180.0)


def circular_phase_ci_deg(phi_hat_deg: float, phi_boot_deg: np.ndarray) -> tuple[list[float], float]:
    """95% circular bootstrap CI [lo, hi] around phi_hat_deg and wrapped circular SE (deg) (Steer 23a)."""
    if phi_boot_deg.size < 10:
        return [round(wrap_deg(phi_hat_deg - 180.0), 2), round(wrap_deg(phi_hat_deg + 180.0), 2)], 180.0
    deltas = (phi_boot_deg - phi_hat_deg + 180.0) % 360.0 - 180.0
    lo_d = float(np.percentile(deltas, 2.5))
    hi_d = float(np.percentile(deltas, 97.5))
    se_d = float(np.std(deltas))
    return [round(wrap_deg(phi_hat_deg + lo_d), 2), round(wrap_deg(phi_hat_deg + hi_d), 2)], round(se_d, 2)


def filter_dyads_whole_window(
    dyads_by_c: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    organism: str = "human",
    pad: int = 80,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Filter dyads by the EXACT same whole-147bp validity mask applied to events (Steer 22b)."""
    out: dict[str, np.ndarray] = {}
    n_before = n_after = 0
    for c in sorted(dyads_by_c.keys()):
        if is_held_out(organism, c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        n_before += int(dy.size)
        if dy.size == 0 or c not in win_ok or win_ok[c].size == 0:
            out[c] = np.empty(0, dtype=np.int64)
            continue
        wm = win_ok[c]
        L_c = wm.size
        ok = (dy >= pad) & (dy < L_c - pad)
        dy = dy[ok]
        if dy.size:
            dy = dy[wm[dy] & wm[dy + 1]]
        n_after += int(dy.size)
        out[c] = dy
    return out, {"n_dyads_before_mask": n_before, "n_dyads_after_whole147_mask": n_after}


class ExactOEShiftNullCache:
    """Fast, 100%-exact O_perm[r] / E_perm[r] macro-block dyad-shift null cache (Steer 22a & 22b).

    Precomputes K independent random block shifts (delta in +/-[250, 500] bp) over whole-147bp-valid
    dyads, storing exact per-block k-mer count tensors M_blk (B, K, 4^k, L_d) in uint16/int32 so that
    EVERY permutation r = 0..n_perm-1 evaluates:
        r_perm[r, d] = O_perm[r, d] / E_perm[r, d] - 1.0
    using the EXACT same k-mer context expectation E_perm[r] = obs_k @ P_kmer(dy_shift[r]) as observed!
    """

    def __init__(
        self,
        seqs_dev: dict[str, str],
        dyads_masked_by_c: dict[str, np.ndarray],
        organism: str = "human",
        k_mer: int = 4,
        is_half: bool = False,
        k_shifts: int = 16,
        block_bp: int = 5_000_000,
        seed: int = 2201,
    ):
        self.organism = organism
        self.k_mer = k_mer
        self.is_half = is_half
        self.k_shifts = k_shifts
        self.block_bp = block_bp
        self.n_ctx = 4 ** k_mer
        self.L_d = 146 if is_half else 147
        self.d_coords = T_STEP_146 if is_half else T_BASE_147
        rng = np.random.default_rng([2026, 12, 4, seed])

        # Enumerate active super-blocks across loaded DEV chroms
        chroms = sorted(c for c in dyads_masked_by_c if not is_held_out(organism, c) and dyads_masked_by_c[c].size > 0)
        self.chroms = chroms
        blk_keys: list[tuple[str, int]] = []
        self.dy_sh: dict[str, list[np.ndarray]] = {}
        self.dy_sh_bidx: dict[str, list[np.ndarray]] = {}
        blk_to_i: dict[tuple[str, int], int] = {}

        for c in chroms:
            if is_held_out(organism, c):  # VERY FIRST GUARD
                continue
            dy = dyads_masked_by_c[c]
            L_c = len(seqs_dev[c])
            b_ids = dy // block_bp
            u_b, inv_b = np.unique(b_ids, return_inverse=True)
            local_to_global = np.empty(u_b.size, dtype=np.int32)
            for li, bid in enumerate(u_b):
                key = (c, int(bid))
                gi = blk_to_i.get(key)
                if gi is None:
                    gi = len(blk_keys)
                    blk_to_i[key] = gi
                    blk_keys.append(key)
                local_to_global[li] = gi
            g_bidx = local_to_global[inv_b]

            # Generate K independent shifts per 10-kb sub-block within each super-block
            mb_ids = dy // 10_000
            u_mb, inv_mb = np.unique(mb_ids, return_inverse=True)
            sh_list = []
            bi_list = []
            for ki in range(k_shifts):
                sgns = rng.choice(np.array([-1, 1], dtype=np.int64), size=u_mb.size)
                offs = sgns * rng.integers(250, 501, size=u_mb.size)
                dy_s = np.clip(dy + offs[inv_mb], 80, L_c - 81)
                ord_s = np.argsort(dy_s)
                sh_list.append(dy_s[ord_s])
                bi_list.append(g_bidx[ord_s])
            self.dy_sh[c] = sh_list
            self.dy_sh_bidx[c] = bi_list

        self.B = len(blk_keys)
        # Precompute exact observed M_obs (n_ctx, L_d) AND per-(block, shift) M_blk (B, K, n_ctx, L_d)
        self.M_obs = np.zeros((self.n_ctx, self.L_d), dtype=np.int64)
        self.M_blk = np.zeros((self.B, k_shifts, self.n_ctx, self.L_d), dtype=np.uint16)

        # Offset span for k-mer extraction around dyad:
        # - int (is_half=False, L_d=147): offset d in [-73..+73]; for 3-mer [d-1..d+1], for 4-mer [d-1..d+2]
        # - half (is_half=True, L_d=146): offset d in [-72.5..+72.5], pos0 = dy + int(d - 0.5) in [dy-73..dy+72],
        #   4-mer around pos0+0.5 is [pos0-1..pos0+2] = [dy-74..dy+74] (len 149)
        left_pad = 74  # covers -73 - 1 = -74 for both 3-mer & 4-mer
        right_pad = (75 if is_half else 76) if k_mer == 4 else (74 if is_half else 75)
        w_len = left_pad + right_pad

        def _extract_kmer_mat(s_c: str, pos_arr: np.ndarray) -> np.ndarray:
            codes = encode_seqs([s_c[int(p) - left_pad : int(p) + right_pad] for p in pos_arr])
            idx = np.zeros((codes.shape[0], self.L_d), dtype=np.int32)
            ok = np.ones((codes.shape[0], self.L_d), dtype=np.bool_)
            for j in range(k_mer):
                bj = codes[:, j : j + self.L_d]
                ok &= (bj < 4)
                idx = (idx << 2) | np.minimum(bj, 3).astype(np.int32)
            return np.where(ok, idx, -1)

        bs = 25000
        for c in chroms:
            if is_held_out(organism, c):  # VERY FIRST GUARD
                continue
            s_c = seqs_dev[c]
            # 1. Observed masked dyads
            dy_o = dyads_masked_by_c[c]
            for st in range(0, dy_o.size, bs):
                km = _extract_kmer_mat(s_c, dy_o[st : st + bs])
                for j in range(self.L_d):
                    col = km[:, j]
                    col = col[col >= 0]
                    if col.size:
                        self.M_obs[:, j] += np.bincount(col, minlength=self.n_ctx)
            # 2. K shifted dyad sets per block
            for ki in range(k_shifts):
                dy_k = self.dy_sh[c][ki]
                bi_k = self.dy_sh_bidx[c][ki]
                for st in range(0, dy_k.size, bs):
                    km = _extract_kmer_mat(s_c, dy_k[st : st + bs])
                    bi_sub = bi_k[st : st + bs]
                    u_bi = np.unique(bi_sub)
                    for b_val in u_bi:
                        m_b = (bi_sub == b_val)
                        km_b = km[m_b]
                        for j in range(self.L_d):
                            col = km_b[:, j]
                            col = col[col >= 0]
                            if col.size:
                                cnt = np.bincount(col, minlength=self.n_ctx)
                                self.M_blk[b_val, ki, :, j] += cnt.astype(np.uint16)

        self.P_obs = self.M_obs.astype(np.float64) / np.maximum(self.M_obs.sum(axis=1, keepdims=True), 1.0)
        # Precompute total per-ctx count across shifted dyads (mean over K shifts) for fast block E scaling
        self.M_sh_row_tot = np.maximum(self.M_blk.astype(np.float64).sum(axis=(0, 3)).mean(axis=0), 1.0)  # (n_ctx,)

    def run_exact_shift_perms(
        self,
        pts_by_c: dict[str, np.ndarray],
        obs_kmer_counts: np.ndarray,
        obs_max_on: float,
        obs_s1_f0: float,
        n_perm: int = 1000,
        seed: int = 2299,
    ) -> dict:
        """Compute exact O_perm[r] / E_perm[r] across n_perm block-shift permutations!
        Returns p_FWER_shift_1000 (ON-band max) AND p_f0_shift_1000 (at exact F0) + mean shifted counts.
        """
        if self.B < 5:
            return {"p_FWER_shift_1000": 1.0, "p_f0_shift_1000": 1.0, "mean_shifted_in_win": 0.0}
        rng = np.random.default_rng([2026, 12, 4, seed])
        O_blk = np.zeros((self.B, self.k_shifts, self.L_d), dtype=np.float64)
        # Compute O_blk[b, k, d] across K shifts
        for c in self.chroms:
            if is_held_out(self.organism, c):  # VERY FIRST GUARD
                continue
            pts = pts_by_c.get(c)
            if pts is None or pts.size == 0:
                continue
            for ki in range(self.k_shifts):
                dy_k = self.dy_sh[c][ki]
                bi_k = self.dy_sh_bidx[c][ki]
                ix = np.searchsorted(dy_k, pts)
                for ci_a in (ix - 1, ix):
                    ok = (ci_a >= 0) & (ci_a < dy_k.size)
                    if not np.any(ok):
                        continue
                    ci_v = ci_a[ok]
                    p_v = pts[ok]
                    if self.is_half:
                        df = (p_v.astype(np.float64) + 0.5) - dy_k[ci_v].astype(np.float64)
                        inw = (df >= -72.5) & (df <= 72.5)
                        if not np.any(inw):
                            continue
                        db = np.rint(df[inw] + 72.5).astype(np.int64)
                    else:
                        di = p_v - dy_k[ci_v]
                        inw = (di >= -73) & (di <= 73)
                        if not np.any(inw):
                            continue
                        db = (di[inw] + 73).astype(np.int64)
                    bs_hit = bi_k[ci_v[inw]]
                    np.add.at(O_blk[:, ki, :], (bs_hit, db), 1.0)

        # Compute exact E_blk[b, k, d] = sum_ctx (obs_kmer[ctx] / M_sh_row_tot[ctx]) * M_blk[b, k, ctx, d]
        w_ctx = obs_kmer_counts.astype(np.float64) / self.M_sh_row_tot  # (n_ctx,)
        E_blk = np.tensordot(self.M_blk.astype(np.float64), w_ctx, axes=([2], [0]))  # (B, K, L_d)

        # Draw n_perm random shift assignments k(r, b) in {0..K-1} independently per block b
        choices = rng.integers(0, self.k_shifts, size=(n_perm, self.B))
        b_idx = np.arange(self.B)[None, :]
        O_perm = O_blk[b_idx, choices].sum(axis=1)  # (n_perm, L_d)
        E_perm = E_blk[b_idx, choices].sum(axis=1)  # (n_perm, L_d)
        # Scale E_perm per permutation so sum_d E_perm[r, d] == sum_d O_perm[r, d] (exact match to observed!)
        o_tot = O_perm.sum(axis=1, keepdims=True)
        e_tot = np.maximum(E_perm.sum(axis=1, keepdims=True), 1e-9)
        E_perm_sc = E_perm * (o_tot / e_tot)
        r_perm = np.where(o_tot > 0, O_perm / np.maximum(E_perm_sc, 1e-9) - 1.0, 0.0)

        z_perm = s1_coeffs(r_perm, self.d_coords, ALL_FREQS, detrend=True)
        s1_perm = np.abs(z_perm) ** 2
        p_fwer = float((1 + np.sum(np.max(s1_perm[:, :N_ON], axis=1) >= obs_max_on)) / (n_perm + 1))
        p_f0 = float((1 + np.sum(s1_perm[:, F0_IDX] >= obs_s1_f0)) / (n_perm + 1))
        return {
            "p_FWER_shift_1000": round(p_fwer, 5),
            "p_f0_shift_1000": round(p_f0, 5),
            "mean_shifted_in_win": round(float(o_tot.mean()), 1),
            "n_shift_superblocks": self.B,
            "k_shifts_per_block": self.k_shifts,
        }


def compare_paired_cell_vs_naked_a1(
    mb_z_cell: dict[int, np.ndarray],
    mb_n_cell: dict[int, float],
    mb_z_nak: dict[int, np.ndarray],
    mb_n_nak: dict[int, float],
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 2301,
) -> dict:
    """Direct macro-block statistical test of Cellular vs. Paired Naked DNA in A1 (Steer 22d).
    Reports amplitude difference + 95% bootstrap CI, projected difference along cellular phase + CI,
    and variance-stabilized macro-block label-swap permutation p-value (ON-band max & F0).
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    all_mbs = sorted(set(mb_n_cell.keys()) | set(mb_n_nak.keys()))
    B = len(all_mbs)
    if B < 20:
        return {"n_macroblocks": B}
    F = ALL_FREQS.size
    z0 = np.zeros(F, dtype=np.complex128)
    Zc = np.vstack([mb_z_cell.get(m, z0) for m in all_mbs])  # (B, F)
    Zn = np.vstack([mb_z_nak.get(m, z0) for m in all_mbs])   # (B, F)
    nc = np.array([mb_n_cell.get(m, 0.0) for m in all_mbs], dtype=np.float64)
    nn = np.array([mb_n_nak.get(m, 0.0) for m in all_mbs], dtype=np.float64)
    nc_tot = max(float(nc.sum()), 1.0)
    nn_tot = max(float(nn.sum()), 1.0)

    zc_bar = Zc.sum(axis=0) / nc_tot
    zn_bar = Zn.sum(axis=0) / nn_tot
    z_diff = zc_bar - zn_bar
    amp_c = float(abs(zc_bar[F0_IDX]))
    amp_n = float(abs(zn_bar[F0_IDX]))
    amp_diff = amp_c - amp_n
    u_c = zc_bar[F0_IDX] / max(amp_c, 1e-18)
    proj_diff = float(np.real(z_diff[F0_IDX] * np.conj(u_c)))

    # Variance-stabilized macro-block swap permutations
    sw = rng.integers(0, 2, size=(n_perm, B)).astype(np.float64)
    p_nc = np.maximum((1.0 - sw) @ nc + sw @ nn, 1.0)
    p_nn = np.maximum((1.0 - sw) @ nn + sw @ nc, 1.0)
    p_zc = ((1.0 - sw) @ Zc + sw @ Zn) / p_nc[:, None]
    p_zn = ((1.0 - sw) @ Zn + sw @ Zc) / p_nn[:, None]
    v_scale = (1.0 / nc_tot + 1.0 / nn_tot) / (1.0 / p_nc + 1.0 / p_nn)
    p_s1 = (np.abs(p_zc - p_zn) ** 2) * v_scale[:, None]
    obs_s1 = np.abs(z_diff) ** 2
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(obs_s1[:N_ON])))) / (n_perm + 1))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(obs_s1[F0_IDX]))) / (n_perm + 1))

    # 1,000 macro-block bootstraps for 95% CIs on amp_diff & proj_diff
    idx_b = rng.integers(0, B, size=(n_boot, B))
    b_amp_diff = np.empty(n_boot, dtype=np.float64)
    b_proj_diff = np.empty(n_boot, dtype=np.float64)
    zc0, zn0 = Zc[:, F0_IDX], Zn[:, F0_IDX]
    for bi in range(n_boot):
        ix = idx_b[bi]
        bc = zc0[ix].sum() / max(nc[ix].sum(), 1.0)
        bn = zn0[ix].sum() / max(nn[ix].sum(), 1.0)
        b_amp_diff[bi] = abs(bc) - abs(bn)
        b_proj_diff[bi] = float(np.real((bc - bn) * np.conj(u_c)))

    return {
        "n_macroblocks": B,
        "n_pairs_cell": int(nc_tot),
        "n_pairs_naked": int(nn_tot),
        "amp_cell_f0": round(amp_c, 5),
        "amp_naked_f0": round(amp_n, 5),
        "amp_diff_cell_minus_naked": round(amp_diff, 5),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_amp_diff, 2.5)), 5), round(float(np.percentile(b_amp_diff, 97.5)), 5)],
        "proj_diff_along_cell_phase": round(proj_diff, 5),
        "proj_diff_boot95_ci": [round(float(np.percentile(b_proj_diff, 2.5)), 5), round(float(np.percentile(b_proj_diff, 97.5)), 5)],
        "p_FWER_cell_vs_naked_swap_1000": round(p_fwer, 5),
        "p_f0_cell_vs_naked_swap_1000": round(p_f0, 5),
    }


def compare_paired_cell_vs_naked_a2(
    mb_O_cell: dict[int, np.ndarray],
    E_cell: np.ndarray,
    mb_O_nak: dict[int, np.ndarray],
    E_nak: np.ndarray,
    d_coords: np.ndarray,
    phi_pred_cell_deg: float,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 2302,
) -> dict:
    """Direct macro-block statistical test of Cellular vs. Paired Naked DNA in A2 (Steer 22d).
    Compares context-normalized r_cell(d) = O_c/E_c vs r_nak(d) = O_n/E_n via variance-stabilized
    macro-block swaps + 1,000 macro-block bootstraps for 95% CIs on A_rot_diff and amp_diff!
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    all_mbs = sorted(set(mb_O_cell.keys()) | set(mb_O_nak.keys()))
    B = len(all_mbs)
    L_d = d_coords.size
    if B < 20:
        return {"n_macroblocks": B}
    cos_norm = dpss0_cos_norm(d_coords, F0)
    z0 = np.zeros(L_d, dtype=np.float64)
    Oc_m = np.vstack([mb_O_cell.get(m, z0) for m in all_mbs])  # (B, L_d)
    On_m = np.vstack([mb_O_nak.get(m, z0) for m in all_mbs])   # (B, L_d)
    Oc_tot = Oc_m.sum(axis=0)
    On_tot = On_m.sum(axis=0)
    nc_tot = max(float(Oc_tot.sum()), 1.0)
    nn_tot = max(float(On_tot.sum()), 1.0)
    # Unit-sum normalized expected shape e_c(d), e_n(d)
    ec_shape = E_cell / max(float(E_cell.sum()), 1e-9)
    en_shape = E_nak / max(float(E_nak.sum()), 1e-9)
    rc = Oc_tot / np.maximum(nc_tot * ec_shape, 1e-9)
    rn = On_tot / np.maximum(nn_tot * en_shape, 1e-9)
    r_diff = rc - rn

    zc = s1_coeffs((rc - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    zn = s1_coeffs((rn - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    zd = zc - zn
    s1_d = np.abs(zd) ** 2
    r_nb_d, _ = narrowband_metrics(s1_d[:N_ON], s1_d[N_ON:])
    phi_d = wrap_deg(float(-np.degrees(np.angle(zd[F0_IDX]))))
    rot_fac = np.exp(1j * np.radians(phi_pred_cell_deg))
    arot_c = float(np.real(zc[F0_IDX] * rot_fac))
    arot_n = float(np.real(zn[F0_IDX] * rot_fac))
    arot_diff = arot_c - arot_n
    amp_c = float(abs(zc[F0_IDX]) / cos_norm)
    amp_n = float(abs(zn[F0_IDX]) / cos_norm)
    amp_diff = amp_c - amp_n

    # Macro-block label-swap permutation (normalizing each swapped arm by its own total * pooled E shape)
    sw = rng.integers(0, 2, size=(n_perm, B)).astype(np.float64)
    Pc = (1.0 - sw) @ Oc_m + sw @ On_m
    Pn = (1.0 - sw) @ On_m + sw @ Oc_m
    p_nc = np.maximum(Pc.sum(axis=1, keepdims=True), 1.0)
    p_nn = np.maximum(Pn.sum(axis=1, keepdims=True), 1.0)
    e_pool = 0.5 * (ec_shape + en_shape)
    p_rdiff = (Pc / np.maximum(p_nc * e_pool[None, :], 1e-9)) - (Pn / np.maximum(p_nn * e_pool[None, :], 1e-9))
    v_scale = (1.0 / nc_tot + 1.0 / nn_tot) / (1.0 / p_nc[:, 0] + 1.0 / p_nn[:, 0])
    p_s1 = (np.abs(s1_coeffs(p_rdiff, d_coords, ALL_FREQS, detrend=True)) ** 2) * v_scale[:, None]
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_d[:N_ON])))) / (n_perm + 1))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_d[F0_IDX]))) / (n_perm + 1))

    # 1,000 macro-block bootstraps for 95% CIs on A_rot_diff and amp_diff (vectorized BLAS W @ O)
    from dsp_core import _basis, detrend_quad
    b_f0 = _basis(d_coords, np.array([F0]), nw=1.0)[:, 0]
    W_b = np.zeros((n_boot, B), dtype=np.float64)
    idx_mat = rng.integers(0, B, size=(n_boot, B))
    for bi in range(n_boot):
        W_b[bi] = np.bincount(idx_mat[bi], minlength=B)
    Boc = W_b @ Oc_m
    Bon = W_b @ On_m
    Brc = Boc / np.maximum(Boc.sum(axis=1, keepdims=True) * ec_shape[None, :], 1e-9) - 1.0
    Brn = Bon / np.maximum(Bon.sum(axis=1, keepdims=True) * en_shape[None, :], 1e-9) - 1.0
    bzc = detrend_quad(Brc, d_coords) @ b_f0
    bzn = detrend_quad(Brn, d_coords) @ b_f0
    b_arot_d = np.real((bzc - bzn) * rot_fac)
    b_amp_d = (np.abs(bzc) - np.abs(bzn)) / cos_norm

    return {
        "n_macroblocks": B,
        "n_in_win_cell": int(nc_tot),
        "n_in_win_naked": int(nn_tot),
        "R_nb_diff_curve": round(r_nb_d, 3),
        "phi_diff_deg": round(phi_d, 2),
        "amp_cell_f0": round(amp_c, 4),
        "amp_naked_f0": round(amp_n, 4),
        "amp_diff_cell_minus_naked": round(amp_diff, 4),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_amp_d, 2.5)), 4), round(float(np.percentile(b_amp_d, 97.5)), 4)],
        "A_rot_cell": round(arot_c, 4),
        "A_rot_naked": round(arot_n, 4),
        "A_rot_diff_cell_minus_naked": round(arot_diff, 4),
        "A_rot_diff_boot95_ci": [round(float(np.percentile(b_arot_d, 2.5)), 4), round(float(np.percentile(b_arot_d, 97.5)), 4)],
        "p_FWER_cell_vs_naked_swap_1000": round(p_fwer, 5),
        "p_f0_cell_vs_naked_swap_1000": round(p_f0, 5),
    }


def build_masked_gls_matrix(
    t: np.ndarray,
    freqs: np.ndarray = ALL_FREQS,
    mask_radius: float = 0.0,
    taper: str = "boxcar",
    nw: float = 1.0,
) -> np.ndarray:
    """Return linear complex projection matrix P of shape (len(t), len(freqs)) such that
    for any (N, len(t)) signal matrix X, Z = X @ P gives exact detrended weighted-GLS
    complex harmonic coefficients (a_hat - i * b_hat) strictly on |t| > mask_radius.

    Sign convention matches dsp_core.s1_coeffs identically:
      For x(t) = A * cos(2*pi*f*t - phi_peak), -angle(Z) == +phi_peak.
    """
    L = t.size
    keep = np.abs(t) > float(mask_radius)
    t_m = t[keep]
    m_len = int(t_m.size)
    if m_len < 16:
        raise ValueError(f"mask_radius={mask_radius} leaves too few points ({m_len})")

    # Taper weights on full support (restricted to unmasked positions).
    # In WLS normal equations (C^T W x), the diagonal weight W = diag(w_norm) multiplies x(t) directly;
    # using linear DPSS-0 weights (w_norm = w_m / sum(w_m), sqw = sqrt(w_norm)) preserves the exact
    # DPSS-0 linear taper matching dsp_core.s1_coeffs (instead of squaring h(t) -> h(t)^2).
    if taper == "boxcar":
        w_full = np.ones(L, dtype=np.float64)
    elif taper == "dpss":
        w_full = dpss(L, nw, 1)[0]
    else:
        raise ValueError(f"Unknown taper: {taper}")
    w_m = w_full[keep]
    if np.any(w_m <= 0.0):
        raise ValueError(f"Non-positive taper weights encountered for taper={taper}, nw={nw}")
    w_norm = w_m / np.sum(w_m)

    # Weighted quadratic detrending basis [1, u, u^2] strictly on unmasked support
    u = t_m / max(float(np.max(np.abs(t))), 1.0)
    X0 = np.vstack([np.ones_like(u), u, u * u]).T  # (m_len, 3)
    sqw = np.sqrt(w_norm)
    Xw = X0 * sqw[:, None]
    Q, _ = np.linalg.qr(Xw)  # orthonormal columns under W = diag(w_norm)

    P = np.zeros((L, freqs.size), dtype=np.complex128)
    for fi, f in enumerate(freqs):
        C = np.vstack([np.cos(2.0 * np.pi * f * t_m), np.sin(2.0 * np.pi * f * t_m)]).T  # (m_len, 2)
        Cw = C * sqw[:, None]
        # Weighted projection orthogonal to quadratic trend: C_tilde_w = (I - Q Q^T) Cw
        Ctw = Cw - Q @ (Q.T @ Cw)
        # Solve (Ctw^T Ctw) [a; b] = Ctw^T (sqw * x_m)
        G = Ctw.T @ Ctw
        # Row vector applied to x_m -> [a_hat; b_hat] = G^{-1} Ctw^T diag(sqw) x_m
        M2 = np.linalg.solve(G, Ctw.T) * sqw[None, :]  # (2, m_len)
        P[keep, fi] = M2[0] - 1j * M2[1]
    return P


def dinuc16_gls_batch(
    codes: np.ndarray,
    P: np.ndarray,
) -> np.ndarray:
    """Compute per-sequence 16-dinucleotide GLS complex coefficients Z_m(d, f).

    Parameters
    ----------
    codes : (N, 147) uint8 array (A=0, C=1, G=2, T=3, N=4)
    P : (146, F) complex128 projection matrix from build_masked_gls_matrix

    Returns
    -------
    Z : (N, 16, F) complex128 array
    """
    n = codes.shape[0]
    d0, d1 = codes[:, :-1], codes[:, 1:]
    valid = (d0 < 4) & (d1 < 4)
    di = np.where(valid, d0 * 4 + d1, 16)
    F = P.shape[1]
    Z = np.empty((n, 16, F), dtype=np.complex128)
    Pr = np.ascontiguousarray(P.real)
    Pi = np.ascontiguousarray(P.imag)
    for k in range(16):
        mask_k = (di == k).astype(np.float64)
        Z[:, k, :] = (mask_k @ Pr) + 1j * (mask_k @ Pi)
    return Z


def dinuc16_mean_profile(codes: np.ndarray) -> np.ndarray:
    """Return exact empirical (16, 146) mean dinucleotide frequencies across N windows."""
    d0, d1 = codes[:, :-1], codes[:, 1:]
    valid = (d0 < 4) & (d1 < 4)
    di = np.where(valid, d0 * 4 + d1, 16)
    out = np.zeros((16, codes.shape[1] - 1), dtype=np.float64)
    denom = max(float(codes.shape[0]), 1.0)
    for k in range(16):
        out[k] = (di == k).sum(axis=0) / denom
    return out


def fit_rank12_template(
    dyad_z16_mean: np.ndarray,
    ctrl_z16_mean: np.ndarray,
    ctrl_z16_cov: np.ndarray,
    rank: int = 12,
) -> dict:
    """Fit exact Kirchhoff rank-12 Fisher-optimal multi-dinucleotide rotational template at f0.

    Parameters
    ----------
    dyad_z16_mean : (16,) complex128 mean Z_16(f0) on nucleosome dyads (DEV)
    ctrl_z16_mean : (16,) complex128 mean Z_16(f0) on matched controls (DEV)
    ctrl_z16_cov  : (16, 16) complex128 Hermitian covariance E[(Z - mu)(Z - mu)^H] on controls
    rank : int (default 12 = 16 - 1 sum constraint - 3 Kirchhoff flow constraints)

    Returns
    -------
    dict with weights w12 (16,), mu_diff (16,), lambda_12, lambda_ww, fisher_gain,
    top_eigs, dropped_eigs, and phase-alignment diagnostics.
    """
    mu = dyad_z16_mean - ctrl_z16_mean
    # Enforce exact Hermitian symmetry
    S = 0.5 * (ctrl_z16_cov + ctrl_z16_cov.conj().T)
    evals, evecs = np.linalg.eigh(S)
    ord_i = np.argsort(evals)[::-1]
    evals = evals[ord_i]
    evecs = evecs[:, ord_i]

    U_r = evecs[:, :rank]
    lam_r = np.maximum(evals[:rank], 1e-12)
    S_pinv = (U_r * (1.0 / lam_r)[None, :]) @ U_r.conj().T

    # Fisher-optimal weight vector w_opt = Sigma_12^+ mu
    w_raw = S_pinv @ mu
    denom = float(np.real(np.vdot(mu, w_raw)))
    # Scale so w_opt^H mu == 1.0 (exact unbiased amplitude & zero phase offset for canonical dyads!)
    w_norm = w_raw / max(denom, 1e-18)
    # Single-window rotational noncentrality lambda_12 = 2 * mu^H Sigma_12^+ mu
    lambda_12 = 2.0 * denom

    # Compare against standard 1-channel WW-SS linear combination of 16 dinucs
    ww_vec = np.zeros(16, dtype=np.complex128)
    for i in (0, 3, 12, 15):
        ww_vec[i] = 1.0
    for i in (5, 6, 9, 10):
        ww_vec[i] = -1.0
    mu_ww = complex(np.vdot(ww_vec, mu))
    var_ww = float(np.real(np.vdot(ww_vec, S @ ww_vec)))
    lambda_ww = 2.0 * (abs(mu_ww) ** 2) / max(var_ww, 1e-18)

    # 3-channel physical subspace (WW-SS, TA-AT, YR-RY)
    ta_vec = np.zeros(16, dtype=np.complex128)
    ta_vec[12], ta_vec[3] = 1.0, -1.0
    yr_vec = np.zeros(16, dtype=np.complex128)
    for i in (4, 6, 12, 14):
        yr_vec[i] = 1.0
    for i in (1, 3, 9, 11):
        yr_vec[i] = -1.0
    B3 = np.column_stack([ww_vec, ta_vec, yr_vec])  # (16, 3)
    mu3 = B3.conj().T @ mu
    S3 = B3.conj().T @ S @ B3
    w3_sub = np.linalg.solve(S3, mu3)
    denom3 = float(np.real(np.vdot(mu3, w3_sub)))
    w3_full = (B3 @ w3_sub) / max(denom3, 1e-18)
    lambda_3 = 2.0 * denom3

    return {
        "w12": w_norm,
        "w3": w3_full,
        "w_ww": ww_vec / (np.conj(mu_ww) if abs(mu_ww) > 1e-18 else 1.0),
        "mu_diff": mu,
        "mu_ww": mu_ww,
        "phi_dyad_ww_deg": wrap_deg(float(-np.degrees(np.angle(mu_ww)))),
        "lambda_12": float(lambda_12),
        "lambda_3": float(lambda_3),
        "lambda_ww": float(lambda_ww),
        "fisher_gain_12_vs_ww": float(lambda_12 / max(lambda_ww, 1e-18)),
        "fisher_gain_3_vs_ww": float(lambda_3 / max(lambda_ww, 1e-18)),
        "top_12_eigs": [round(float(x), 6) for x in evals[:12]],
        "dropped_4_eigs": [round(float(x), 6) for x in evals[12:]],
    }


def run_synthetic_and_null_verification() -> dict:
    """Verify (1) exact synthetic phase recovery across arbitrary phases & central masks M=0..15,
    and (2) DEV-only human chr22 real-genome exchangeable null calibration for rank-12, 3-ch, WW-SS.
    """
    # Part A: Synthetic phase & mask-invariance oracle
    t = T_STEP_146
    phases_deg = [-135.0, -45.0, 0.0, 37.0, 120.0, 180.0]
    synth_max_err = {}
    for M in (0.0, 5.0, 10.0, 12.0, 15.0):
        P_box = build_masked_gls_matrix(t, np.array([F0]), mask_radius=M, taper="boxcar")
        P_dpss = build_masked_gls_matrix(t, np.array([F0]), mask_radius=M, taper="dpss")
        errs_box, errs_dpss, amp_box = [], [], []
        for phi in phases_deg:
            x = np.cos(2.0 * np.pi * F0 * t - np.radians(phi))[None, :]
            # Inject huge central motif spike inside |t| <= M if M > 0!
            if M > 0:
                x[0, np.abs(t) <= M] = 50.0
            zb = (x @ P_box)[0, 0]
            zd = (x @ P_dpss)[0, 0]
            errs_box.append(abs(wrap_deg(float(-np.degrees(np.angle(zb))) - phi)))
            errs_dpss.append(abs(wrap_deg(float(-np.degrees(np.angle(zd))) - phi)))
            amp_box.append(abs(zb))
        synth_max_err[f"M={int(M)}"] = {
            "max_phase_err_boxcar_deg": round(max(errs_box), 10),
            "max_phase_err_dpss_deg": round(max(errs_dpss), 10),
            "boxcar_amp_min": round(min(amp_box), 10),
            "boxcar_amp_max": round(max(amp_box), 10),
        }

    # Check exact agreement with dsp_core.s1_coeffs at M=0
    rng = np.random.default_rng(20261203)
    x_rand = rng.standard_normal((20, 146))
    z_s1 = s1_coeffs(x_rand, t, np.array([F0]), detrend=True)[:, 0]
    P_dpss0 = build_masked_gls_matrix(t, np.array([F0]), mask_radius=0.0, taper="dpss")
    z_gls0 = (x_rand @ P_dpss0)[:, 0]
    diffs_s1 = np.abs([wrap_deg(float(-np.degrees(np.angle(a))) - float(-np.degrees(np.angle(b)))) for a, b in zip(z_s1, z_gls0)])
    phase_diff_vs_s1 = float(np.max(diffs_s1))
    med_phase_diff_vs_s1 = float(np.median(diffs_s1))
    corr_vs_s1 = float(np.abs(np.corrcoef(z_s1, z_gls0)[0, 1]))

    # Check exact unit normalization w^H mu == 1.0+0j for w12, w3, w_ww on an arbitrary non-180 deg complex template
    A_chk = rng.standard_normal((16, 12)) + 1j * rng.standard_normal((16, 12))
    S_chk = (A_chk @ A_chk.conj().T) / 12.0
    U_chk, _, _ = np.linalg.svd(A_chk, full_matrices=False)
    mu_chk = U_chk @ (U_chk.conj().T @ (rng.standard_normal(16) + 1j * rng.standard_normal(16)))
    t_chk = fit_rank12_template(mu_chk, np.zeros(16, dtype=np.complex128), S_chk, rank=12)
    norm_errs = {
        k: float(abs(np.vdot(t_chk[k], mu_chk) - 1.0))
        for k in ("w12", "w3", "w_ww")
    }
    assert max(norm_errs.values()) < 1e-10, f"Template normalization failed: {norm_errs}"

    # Part B: Real-genome DEV human chr22 exchangeable split-half null calibration
    assert not is_held_out("human", "chr22"), "chr22 must be DEV!"
    from cp0_g03_dyads_and_acf import load_fasta_with_lens
    from cp1_g10_positive_control import load_staged_tsv

    hg_seqs, _ = load_fasta_with_lens(DATA_DIR / "shared" / "hg38.fa.gz", "human", {"chr22"})
    s22 = hg_seqs["chr22"]
    # Strictly non-overlapping tiled valid windows (stride=200 bp) on DEV chr22
    # Use staged GSE296340 shiftm1 interphase dyads on chr22 ONLY to get realistic weights for null test,
    # while null windows are strictly non-overlapping tiled chr22 ACGT-only windows!
    dy_int = load_staged_tsv(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    pos_dy22 = dy_int["chr22"]
    # Tiled non-overlapping chr22 windows (stride 200 bp, zero 'N')
    tile_pos = []
    for p in range(10_500_000, len(s22) - 200, 200):
        w = s22[p - 73 : p + 74]
        if "N" not in w:
            tile_pos.append(p)
            if len(tile_pos) >= 10000:
                break
    tile_pos = np.array(tile_pos, dtype=np.int64)
    tile_codes = encode_seqs([s22[int(p) - 73 : int(p) + 74] for p in tile_pos])
    dy_codes = encode_seqs([s22[int(p) - 73 : int(p) + 74] for p in pos_dy22[: min(20000, pos_dy22.size)]])

    null_res = {}
    for M in (0.0, 12.0):
        P_d = build_masked_gls_matrix(t, ALL_FREQS, mask_radius=M, taper="dpss")
        Z_tile = dinuc16_gls_batch(tile_codes, P_d)  # (N_tile, 16, F)
        Z_dy = dinuc16_gls_batch(dy_codes, P_d[:, [F0_IDX]])[:, :, 0]  # (N_dy, 16)
        Z_t0 = Z_tile[:, :, F0_IDX]
        mu_t0 = Z_t0.mean(axis=0)
        cov_t0 = ((Z_t0 - mu_t0).T @ (Z_t0 - mu_t0).conj()) / Z_t0.shape[0]
        tmpl = fit_rank12_template(Z_dy.mean(axis=0), mu_t0, cov_t0, rank=12)

        # Project all 10,000 tiled chr22 windows onto w12, w3, and w_ww across ALL_FREQS
        proj = {
            "rank12": np.tensordot(Z_tile, tmpl["w12"].conj(), axes=([1], [0])),  # (N, F)
            "3ch": np.tensordot(Z_tile, tmpl["w3"].conj(), axes=([1], [0])),
            "WW-SS": np.tensordot(Z_tile, tmpl["w_ww"].conj(), axes=([1], [0])),
        }
        # 1,000 random disjoint exchangeable half-splits (5,000 vs 5,000)
        n_rep = 1000
        N = tile_codes.shape[0]
        half = N // 2
        m_out = {
            "template_chr22_diag": {
                "lambda_12": round(tmpl["lambda_12"], 5),
                "lambda_3": round(tmpl["lambda_3"], 5),
                "lambda_ww": round(tmpl["lambda_ww"], 5),
                "fisher_gain_12_vs_ww": round(tmpl["fisher_gain_12_vs_ww"], 4),
                "fisher_gain_3_vs_ww": round(tmpl["fisher_gain_3_vs_ww"], 4),
            }
        }
        for name, Zp in proj.items():
            # Difference of half-means: D_r(f) = mean(A) - mean(B), exact null variance = (2/half)*Var(Zp) = (4/N)*Var(Zp)
            # Compute per-split empirical variance of Zp for exact complex Gaussian chi2_2 calibration
            z_centered = Zp - Zp.mean(axis=0, keepdims=True)
            var_f = np.mean(np.abs(z_centered) ** 2, axis=0)  # E|Z|^2
            # Expected E|mean_A - mean_B|^2 = (1/half + 1/half)*var_f = (4/N)*var_f (under with-replacement)
            # Under exact without-replacement split of N into N/2 + N/2:
            # mean_A - mean_B = (2/N) * sum_{i in A} 2*z_i_centered = (4/N)*sum_{i in A} z_c
            # Exact Var_wor(mean_A - mean_B) = (4 / (N - 1)) * var_f
            scale_f = (4.0 / (N - 1)) * var_f

            stats_f0 = np.empty(n_rep, dtype=np.float64)
            max_on = np.empty(n_rep, dtype=np.float64)
            for r in range(n_rep):
                idx = rng.permutation(N)
                diff = Zp[idx[:half]].mean(axis=0) - Zp[idx[half:]].mean(axis=0)
                t_norm = (np.abs(diff) ** 2) / np.maximum(scale_f, 1e-18)  # Exp(1) under H0!
                stats_f0[r] = t_norm[F0_IDX]
                max_on[r] = float(np.max(t_norm[:N_ON]))
            lam_s1 = float(np.median(stats_f0) / np.log(2.0))
            fwer_f0 = float(np.mean(stats_f0 > -np.log(0.05)))  # Exp(1) 95% quantile = -ln(0.05) = 2.9957
            # Empirical 95% threshold for max_on across 1,000 permutation draws (split half calibration)
            # Also report theoretical single-freq FWER & median calibration
            m_out[name] = {
                "lambda_S1_f0": round(lam_s1, 4),
                "single_freq_alpha05_fwer": round(fwer_f0, 4),
                "max_ON_95pct_crit": round(float(np.percentile(max_on, 95)), 4),
                "calibrated_ok": bool(0.92 <= lam_s1 <= 1.08 and fwer_f0 <= 0.068),
            }
        null_res[f"M={int(M)}"] = m_out

    return {
        "note_steer21e": (
            "Synthetic test is an algebraic unit test of masked GLS phase recovery; chr22 exchangeable split-half "
            "is an internal self-consistency check. Real-genome pseudo-event null calibration and injected-signal "
            "power curves across all DEV chromosomes are archived in results/sandbox_v07_null_and_power_audit.json."
        ),
        "algebraic_unit_test_phase_and_mask_oracle": synth_max_err,
        "synthetic_phase_and_mask_oracle": synth_max_err,
        "max_phase_diff_gls0_vs_dsp_s1_deg": round(phase_diff_vs_s1, 4),
        "median_phase_diff_gls0_vs_dsp_s1_deg": round(med_phase_diff_vs_s1, 4),
        "corr_gls0_vs_dsp_s1": round(corr_vs_s1, 6),
        "template_unit_norm_max_err": float(f"{max(norm_errs.values()):.3e}"),
        "dev_chr22_internal_self_consistency_1000rep": null_res,
        "dev_chr22_exchangeable_null_1000rep": null_res,
    }


def main() -> None:
    print("Running WEFT-Phase-MC algebraic unit test + DEV chr22 internal self-consistency check...", flush=True)
    res = run_synthetic_and_null_verification()
    out = RES_DIR / "sandbox_v01_mc_null_calibration.json"
    out.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2), flush=True)
    print(f"Wrote {out}", flush=True)


if __name__ == "__main__":
    main()
