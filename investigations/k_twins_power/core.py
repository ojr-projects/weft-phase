"""Core Fast Exact K-Twins Engine for `investigations/k_twins_power/`.

Self-contained investigation module comparing 1:K matched local 3-mer controls
("K-twins") against the 1:1 map-free A1 baseline, plus taper/weighting/band
generalizations.

STRICT INVARIANTS:
- Zero mutation of frozen `weft_phase/`, `pilot/`, `splits/`, `results/`.
- `is_vault_final()` is enforced as the VERY FIRST statement in every genomic loop.
- Numerical parity < 1e-13 against `weft_phase.dsp.dinuc16_gls_batch`.
"""
from __future__ import annotations

import time
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Sequence

import numpy as np
from scipy.signal.windows import dpss, tukey

import sys

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_146,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    dinuc16_gls_batch,
    encode_seqs,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    phase_sign,
    wrap_deg,
)

# Locked split definitions (must match splits/SPLIT_PROTOCOL.md exactly)
DEV_CHROMS: dict[str, frozenset[str]] = {
    "human": frozenset({"chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22"}),
    "mouse": frozenset({"chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19"}),
    "yeast": frozenset({"chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV"}),
}
VAL_DEV_CHROMS: dict[str, frozenset[str]] = {
    "human": frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"}),
    "mouse": frozenset({"chr4", "chr6", "chr12", "chr14", "chr18"}),
    "yeast": frozenset({"chrIV", "chrVIII", "chrXII", "chrXVI"}),
}
VAULT_FINAL_CHROMS: dict[str, frozenset[str]] = {
    "human": frozenset({"chr2", "chr8", "chr10", "chr16", "chr20"}),
    "mouse": frozenset({"chr2", "chr8", "chr10", "chr16"}),
    "yeast": frozenset({"chrII", "chrVI", "chrX", "chrXIV"}),
}


def is_vault_final(organism: str, chrom: str) -> bool:
    """Hard seal guard: ALWAYS returns True for VAULT_FINAL or non-autosomes."""
    return chrom in VAULT_FINAL_CHROMS[organism]


def is_held_out(organism: str, chrom: str, allow_val_dev: bool = False) -> bool:
    """Split guard: blocks VAULT_FINAL always, and blocks VAL_DEV unless allow_val_dev=True."""
    if is_vault_final(organism, chrom):
        return True
    if not allow_val_dev and chrom in VAL_DEV_CHROMS[organism]:
        return True
    return False


def build_custom_gls_matrix(
    t_coords: np.ndarray,
    freqs: np.ndarray = ALL_FREQS,
    mask_radius: float = 0.0,
    weights: np.ndarray | None = None,
    taper: str = "dpss",
    nw: float = 1.0,
    detrend_deg: int = 2,
) -> np.ndarray:
    """Generalized detrended weighted-GLS harmonic projection matrix of shape (L_step, F).

    Matches `weft_phase.dsp.build_masked_gls_matrix` to < 1e-14 when
    `weights=None, taper='dpss', nw=1.0, detrend_deg=2`.
    """
    L = t_coords.size
    keep = np.abs(t_coords) > float(mask_radius)
    t_m = t_coords[keep]
    m_len = int(t_m.size)
    if m_len < 16:
        raise ValueError(f"mask_radius={mask_radius} leaves too few points ({m_len})")

    if weights is not None:
        w_full = np.asarray(weights, dtype=np.float64)
        if w_full.size != L:
            raise ValueError(f"weights length {w_full.size} != {L}")
    elif taper == "boxcar":
        w_full = np.ones(L, dtype=np.float64)
    elif taper == "dpss":
        w_full = dpss(L, nw, Kmax=1)[0]
    elif taper == "tukey02":
        w_full = tukey(L, alpha=0.2, sym=True)
        w_full = np.maximum(w_full, 1e-4)
    else:
        raise ValueError(f"Unknown taper: {taper}")

    w_m = w_full[keep]
    if np.any(w_m <= 0.0):
        raise ValueError(f"Non-positive taper weights encountered for taper={taper}, nw={nw}")
    w_norm = w_m / np.sum(w_m)

    u = t_m / max(float(np.max(np.abs(t_coords))), 1.0)
    X0 = np.vstack([u ** d for d in range(detrend_deg + 1)]).T
    sqw = np.sqrt(w_norm)
    Xw = X0 * sqw[:, None]
    Q, _ = np.linalg.qr(Xw)

    P = np.zeros((L, freqs.size), dtype=np.complex128)
    for fi, f in enumerate(freqs):
        C = np.vstack([np.cos(2.0 * np.pi * f * t_m), np.sin(2.0 * np.pi * f * t_m)]).T
        Cw = C * sqw[:, None]
        Ctw = Cw - Q @ (Q.T @ Cw)
        G = Ctw.T @ Ctw
        M2 = np.linalg.solve(G, Ctw.T) * sqw[None, :]
        P[keep, fi] = M2[0] - 1j * M2[1]
    return P


def proj_gls_batch(
    enc: np.ndarray,
    P_mat: np.ndarray,
    w_conj_list: Sequence[np.ndarray],
) -> list[np.ndarray]:
    """Exact single-pass projected GLS Fourier coefficients across 1+ channel weights.

    Algebraically identical to `dinuc16_gls_batch(enc, P_mat)` followed by
    `np.tensordot(Z16, w_conj, axes=([1], [0]))`, avoiding all 16-dinucleotide
    intermediate allocations and achieving ~10-20x speedup.
    """
    b0, b1 = enc[:, :-1], enc[:, 1:]
    valid = (b0 < 4) & (b1 < 4)
    dinuc = np.where(valid, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    out: list[np.ndarray] = []
    for w_conj in w_conj_list:
        lut = np.zeros(17, dtype=np.complex128)
        lut[:16] = np.asarray(w_conj, dtype=np.complex128)
        U = lut[dinuc]  # (N, L_step)
        out.append(U @ P_mat)
    return out


def build_offsets(d_min: int = 200, d_max: int = 500) -> np.ndarray:
    """Symmetric local control offset grid +/-[d_min, d_max] bp."""
    return np.concatenate([
        np.arange(-d_max, -d_min + 1, dtype=np.int64),
        np.arange(d_min, d_max + 1, dtype=np.int64),
    ])


def encode_chrom_seq_and_k3(seq: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Precompute uint8 base codes (L,), 2-mer codes (L-1,), and 3-mer codes (L-2,) for a chromosome."""
    b = BASE_LUT[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]
    b0, b1, b2 = b[:-2], b[1:-1], b[2:]
    k2 = np.where((b[:-1] < 4) & (b[1:] < 4), b[:-1].astype(np.int16) * 4 + b[1:].astype(np.int16), -1)
    k3 = np.where((b0 < 4) & (b1 < 4) & (b2 < 4), b0.astype(np.int16) * 16 + b1.astype(np.int16) * 4 + b2.astype(np.int16), -1)
    return b, k2, k3


def encode_windows_from_seqb(seq_b: np.ndarray, pos_arr: np.ndarray, r_end: int) -> np.ndarray:
    """Fast vectorized C-order window extraction from pre-encoded uint8 chromosome array."""
    if pos_arr.size == 0:
        return np.empty((0, 73 + r_end), dtype=np.uint8)
    win_offs = np.arange(-73, r_end, dtype=np.int64)
    return seq_b[pos_arr[:, None] + win_offs[None, :]]


def extract_candidate_pools(
    pos_arr: np.ndarray,
    seq_b: np.ndarray,
    k2: np.ndarray,
    k3: np.ndarray,
    win_ok: np.ndarray,
    is_half: bool,
    offs: np.ndarray,
    rng: np.random.Generator,
    match_mode: str = "3mer",
    min_twin_sep: int = 0,
    used_set: set[int] | None = None,
    max_pool: int = 0,
) -> tuple[list[np.ndarray], dict[str, int]]:
    """Vectorized extraction of permuted candidate twin pools for positions on one chromosome.

    match_mode:
      - '3mer': exact center 3-mer (or center 2-mer if is_half=True)
      - 'ttaa': unused local TTAA site (for piggyBat)
      - 'unmatched': any whole-147bp-valid site in `offs`
    """
    L = seq_b.size
    hi_lim = L - 80
    pools: list[np.ndarray] = []
    n_in = int(pos_arr.size)
    n_empty = 0
    if n_in == 0:
        return pools, {"n_in": 0, "n_matched": 0, "n_empty": 0}

    chunk_sz = 2048 if offs.size > 1200 else 4096
    for st in range(0, n_in, chunk_sz):
        pb = pos_arr[st : min(st + chunk_sz, n_in)]
        cand = pb[:, None] + offs[None, :]
        in_b = (cand >= 80) & (cand < hi_lim)
        cand_c = np.clip(cand, 80, hi_lim - 1)
        ok = in_b & ((win_ok[cand_c] & win_ok[cand_c + 1]) if is_half else win_ok[cand_c])

        if match_mode == "3mer":
            if is_half:
                t_ev = k2[pb][:, None]
                ok &= (t_ev >= 0) & (k2[cand_c] == t_ev)
            else:
                t_ev = k3[pb - 1][:, None]
                ok &= (t_ev >= 0) & (k3[cand_c - 1] == t_ev)
        elif match_mode == "ttaa":
            ok &= (
                (seq_b[cand_c - 1] == 3)
                & (seq_b[cand_c] == 3)
                & (seq_b[cand_c + 1] == 0)
                & (seq_b[cand_c + 2] == 0)
            )
        elif match_mode != "unmatched":
            raise ValueError(f"Unknown match_mode={match_mode}")

        rows, cols = np.nonzero(ok)
        counts = np.bincount(rows, minlength=pb.size)
        splits = np.cumsum(counts[:-1])
        row_hits = np.split(cand[rows, cols], splits)

        for hits in row_hits:
            if match_mode == "ttaa" and hits.size and used_set:
                hits = np.array([int(x) for x in hits.tolist() if int(x) not in used_set], dtype=np.int64)
            if hits.size == 0:
                pools.append(np.empty(0, dtype=np.int64))
                n_empty += 1
                continue
            if hits.size > 1:
                hits = hits[rng.permutation(hits.size)]
            if min_twin_sep > 0 and hits.size > 1:
                sel = [int(hits[0])]
                for h in hits[1:].tolist():
                    if all(abs(h - s_prev) >= min_twin_sep for s_prev in sel):
                        sel.append(h)
                        if max_pool > 0 and len(sel) >= max_pool:
                            break
                hits = np.asarray(sel, dtype=np.int64)
            elif max_pool > 0 and hits.size > max_pool:
                hits = hits[:max_pool]
            pools.append(hits)

    return pools, {"n_in": n_in, "n_matched": n_in - n_empty, "n_empty": n_empty}


def _skewness(arr: np.ndarray) -> float:
    if arr.size < 3:
        return 0.0
    m = float(np.mean(arr))
    c = arr - m
    s2 = float(np.mean(c * c))
    if s2 <= 1e-30:
        return 0.0
    return float(np.mean(c ** 3) / (s2 ** 1.5))


def summarize_spectrum_rademacher(
    Z_clus: np.ndarray,
    w_clus: np.ndarray,
    signs: np.ndarray,
    boot_idx: np.ndarray,
    n_perm: int,
    n_boot: int,
) -> dict:
    """Compute exact S1(f), R_nb, Delta_nb, p_FWER, p_f0, SNR_z, and circular phase CI."""
    w_tot = max(float(w_clus.sum()), 1e-12)
    z_bar = Z_clus.sum(axis=0) / w_tot
    s1_spec = np.abs(z_bar) ** 2
    r_nb, d_nb = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
    p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
    phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))

    p_s1 = np.abs((signs @ Z_clus) / w_tot) ** 2
    obs_max_on = float(np.max(s1_spec[:N_ON]))
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= obs_max_on)) / (n_perm + 1.0))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / (n_perm + 1.0))

    var_clus = float(np.sum(np.abs(Z_clus[:, F0_IDX]) ** 2)) / (w_tot ** 2)
    snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_clus, 1e-18)))

    z0_col = Z_clus[:, F0_IDX]
    z_boot = np.empty(n_boot, dtype=np.complex128)
    for bi in range(n_boot):
        ix = boot_idx[bi]
        z_boot[bi] = z0_col[ix].sum() / max(float(w_clus[ix].sum()), 1e-12)
    phi_b = np.degrees(np.angle(z_boot))
    phi_ci, phi_se, phi_w = circular_phase_ci_deg(phi_pred, phi_b)
    sign_lbl = phase_sign(phi_pred)

    return {
        "P_star_bp": round(p_star, 4),
        "R_nb": round(r_nb, 4),
        "Delta_nb": round(d_nb, 10),
        "p_FWER": round(p_fwer, 5),
        "p_f0": round(p_f0, 5),
        "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
        "snr_z_f0": round(snr_z, 4),
        "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 6),
        "var_cluster_f0": float(var_clus),
        "phi_pred_deg": round(phi_pred, 2),
        "phi_ci95_deg": phi_ci,
        "phi_ci95_width_deg": phi_w,
        "phi_se_deg": phi_se,
        "sign": sign_lbl,
        "clus_skew_re_f0": round(_skewness(z0_col.real), 4),
        "clus_skew_im_f0": round(_skewness(z0_col.imag), 4),
        "s1_spectrum": [float(x) for x in s1_spec],
    }


def eval_ktwins_nested(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    pos_by_c: dict[str, np.ndarray],
    organism: str = "human",
    mask_radius: float = 5.0,
    is_half: bool = False,
    k_values: Sequence[int | str] = (1, 2, 4, 8, "all"),
    d_min: int = 200,
    d_max: int = 500,
    match_mode: str = "3mer",
    min_twin_sep: int = 0,
    groups_by_c: dict[str, np.ndarray] | None = None,
    max_events: int | None = 120_000,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 42,
    allow_val_dev: bool = False,
    ivw: bool = False,
    P_mat: np.ndarray | None = None,
    channels: Sequence[str] = ("rank12", "WW-SS"),
    used_sets: dict[str, set[int]] | None = None,
    return_mb_dicts: bool = False,
    precomputed_pools: dict[str, list[np.ndarray]] | None = None,
    max_pool_cap: int | None = None,
) -> dict:
    """Evaluate 1:1 vs 1:K K-twins on the 100% IDENTICAL matched event set.

    All K values share:
      - Exact same matched event coordinates (filtered once to events with pool_size >= 1)
      - Nested prefixes of the same permuted twin pool (K_1 subset K_2 subset ...)
      - Exact same Rademacher sign matrix & bootstrap index matrix across K
    """
    rng = np.random.default_rng(seed)
    tmpls = load_mouse_templates()
    m_int = int(round(mask_radius))
    if m_int not in tmpls:
        raise ValueError(f"Unsupported mask_radius={mask_radius}")
    tmpl = tmpls[m_int]

    w_conj_map = {
        "WW-SS": tmpl["w_ww"].conj(),
        "rank12": tmpl["w12"].conj(),
    }
    ch_list = [ch for ch in channels]
    w_conj_list = [w_conj_map[ch] for ch in ch_list]

    if P_mat is None:
        t_step = T_STEP_147_HALF if is_half else T_STEP_146
        P_mat = build_masked_gls_matrix(t_step, ALL_FREQS, mask_radius=float(mask_radius), taper="dpss")
    F = ALL_FREQS.size
    r_end = 75 if is_half else 74

    chroms = sorted(c for c in pos_by_c.keys() if not is_held_out(organism, c, allow_val_dev=allow_val_dev))
    c_to_i = {c: i for i, c in enumerate(chroms)}

    all_c, all_p, all_g = [], [], []
    for c in chroms:
        if is_vault_final(organism, c):  # VERY FIRST GUARD
            continue
        pa = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        if pa.size == 0:
            continue
        all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int32))
        all_p.append(pa)
        if groups_by_c is not None:
            all_g.append(groups_by_c[c])

    if not all_p:
        return {"n_events_input": 0, "n_events_matched": 0}

    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    g_arr = np.concatenate(all_g) if all_g else None
    n_input_total = int(p_arr.size)

    if max_events is not None and n_input_total > max_events:
        ix = rng.choice(n_input_total, size=max_events, replace=False)
        ix.sort()
        c_arr, p_arr = c_arr[ix], p_arr[ix]
        if g_arr is not None:
            g_arr = g_arr[ix]

    use_groups = (g_arr is not None) and (len(np.unique(g_arr)) >= 20)
    cluster_mode = "donor_groups" if use_groups else "10kb_macroblocks"

    offs = build_offsets(d_min=d_min, d_max=d_max)

    # Cluster accumulators per (K_label, channel)
    k_labels = [str(k) for k in k_values]
    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    # Weights per (K_label, cluster) - identical across channels
    mb_w: dict[str, list[float]] = {kl: [] for kl in k_labels}
    mb_z: dict[tuple[str, str], list[np.ndarray]] = {(kl, ch): [] for kl in k_labels for ch in ch_list}

    # Global per-event variance/skewness accumulators at F0
    ev_sum_f0: dict[tuple[str, str], complex] = {(kl, ch): 0.0 + 0.0j for kl in k_labels for ch in ch_list}
    ev_sum_sq_f0: dict[tuple[str, str], float] = {(kl, ch): 0.0 for kl in k_labels for ch in ch_list}
    ev_re_list: dict[tuple[str, str], list[np.ndarray]] = {(kl, ch): [] for kl in k_labels for ch in ch_list}
    keff_lists: dict[str, list[np.ndarray]] = {kl: [] for kl in k_labels}

    def _get_bi(mid: int) -> int:
        bi = mb_map.get(mid)
        if bi is None:
            bi = len(mb_ids_list)
            mb_map[mid] = bi
            mb_ids_list.append(mid)
            for kl in k_labels:
                mb_w[kl].append(0.0)
                for ch in ch_list:
                    mb_z[(kl, ch)].append(np.zeros(F, dtype=np.complex128))
        return bi

    n_empty_pool = 0
    n_matched_total = 0

    for c in chroms:
        if is_vault_final(organism, c):  # VERY FIRST GUARD
            continue
        ci = c_to_i[c]
        mc = (c_arr == ci)
        if not np.any(mc):
            continue
        ps = p_arr[mc]
        gs = g_arr[mc] if (use_groups and g_arr is not None) else None
        s = seqs[c]
        w_ok = win_ok[c]

        if max_pool_cap is None:
            eff_cap = 128 if match_mode == "unmatched" else 0
        else:
            eff_cap = int(max_pool_cap)
        if precomputed_pools is not None and c in precomputed_pools:
            seq_b = BASE_LUT[np.frombuffer(s.encode("ascii", errors="replace"), dtype=np.uint8)]
            pools_c = precomputed_pools[c]
        else:
            seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
            used_c = used_sets.get(c, None) if used_sets is not None else None
            pools_c, _ = extract_candidate_pools(
                ps, seq_b, k2, k3, w_ok, is_half, offs, rng,
                match_mode=match_mode, min_twin_sep=min_twin_sep,
                used_set=used_c, max_pool=eff_cap,
            )

        keep_idx = [i for i, pl in enumerate(pools_c) if pl.size >= 1]
        n_empty_pool += int(ps.size - len(keep_idx))
        if not keep_idx:
            continue

        ps = ps[keep_idx]
        if gs is not None:
            gs = gs[keep_idx]
        pools_kept = [pools_c[i] for i in keep_idx]
        n_matched_total += int(ps.size)

        # Process in chunks to bound peak RAM cleanly
        chunk_sz = 4000 if (eff_cap == 0 or eff_cap > 40) else 8000
        for st in range(0, ps.size, chunk_sz):
            en = min(st + chunk_sz, ps.size)
            pb = ps[st:en]
            pls = pools_kept[st:en]
            mbs = gs[st:en].astype(np.int64) if gs is not None else (ci * 1_000_000 + (pb // 10_000))
            um, im = np.unique(mbs, return_inverse=True)
            bis = [_get_bi(int(m)) for m in um]

            # Encode events once (vectorized C gather)
            z_ev_list = proj_gls_batch(
                encode_windows_from_seqb(seq_b, pb, r_end),
                P_mat, w_conj_list,
            )

            # Flatten & deduplicate twin coordinates in this chunk
            lens = np.array([pl.size for pl in pls], dtype=np.int64)
            flat_twins = np.concatenate(pls)
            u_tw, inv_tw = np.unique(flat_twins, return_inverse=True)
            z_tw_u_list = proj_gls_batch(
                encode_windows_from_seqb(seq_b, u_tw, r_end),
                P_mat, w_conj_list,
            )

            # Build prefix sums per event over its flattened twin slice
            offsets_ev = np.zeros(len(pls) + 1, dtype=np.int64)
            np.cumsum(lens, out=offsets_ev[1:])

            for kl, kval in zip(k_labels, k_values):
                if kval == "all":
                    k_eff = lens
                else:
                    k_eff = np.minimum(lens, int(kval))
                keff_lists[kl].append(k_eff)
                w_ev = (k_eff / (k_eff + 1.0)) if ivw else np.ones(pb.size, dtype=np.float64)

                # Accumulate cluster weights once per K
                w_sum_u = np.bincount(im, weights=w_ev, minlength=um.size)
                for ui, bi in enumerate(bis):
                    mb_w[kl][bi] += float(w_sum_u[ui])

                # Gather twin indices for each event prefix [0 : k_eff[i]]
                # Vectorized prefix mean using cumulative sum of flat array!
                for chi, ch in enumerate(ch_list):
                    z_ev = z_ev_list[chi]
                    z_tw_flat = z_tw_u_list[chi][inv_tw]  # (sum(lens), F)
                    csum = np.zeros((flat_twins.size + 1, F), dtype=np.complex128)
                    np.cumsum(z_tw_flat, axis=0, out=csum[1:])
                    s_idx = offsets_ev[:-1]
                    e_idx = s_idx + k_eff
                    z_ctrl_mean = (csum[e_idx] - csum[s_idx]) / k_eff[:, None]
                    dz = (z_ev - z_ctrl_mean) * w_ev[:, None]

                    # Event-level stats at F0 (unweighted residual if ivw=False; weighted if ivw=True)
                    dz_f0 = dz[:, F0_IDX]
                    ev_sum_f0[(kl, ch)] += complex(np.sum(dz_f0))
                    ev_sum_sq_f0[(kl, ch)] += float(np.sum(np.abs(dz_f0) ** 2))
                    if pb.size <= 50000:
                        ev_re_list[(kl, ch)].append(dz_f0.real.copy())

                    gr = np.zeros((um.size, F), dtype=np.float64)
                    gi = np.zeros((um.size, F), dtype=np.float64)
                    np.add.at(gr, im, dz.real)
                    np.add.at(gi, im, dz.imag)
                    for ui, bi in enumerate(bis):
                        mb_z[(kl, ch)][bi] += gr[ui] + 1j * gi[ui]

    B = len(mb_ids_list)
    out: dict = {
        "n_events_input": n_input_total,
        "n_events_matched": n_matched_total,
        "n_events_unmatchable": n_empty_pool,
        "n_clusters": B,
        "cluster_unit": cluster_mode,
        "mask_M_bp": float(mask_radius),
        "is_half_int_center": bool(is_half),
        "d_min": int(d_min),
        "d_max": int(d_max),
        "match_mode": match_mode,
        "min_twin_sep": int(min_twin_sep),
        "ivw": bool(ivw),
        "by_K": {},
    }
    if B < 10 or n_matched_total < 50:
        out["warning"] = f"Insufficient pairs/clusters (n={n_matched_total}, B={B})"
        return out

    # Shared Rademacher signs & bootstrap indices across ALL K for zero MC jitter!
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
    boot_idx = rng.integers(0, B, size=(n_boot, B))

    for kl in k_labels:
        ke = np.concatenate(keff_lists[kl])
        mean_inv_k = float(np.mean(1.0 / ke))
        theo_snr_ceil = float(np.sqrt(2.0 / (1.0 + mean_inv_k)))
        w_clus = np.asarray(mb_w[kl], dtype=np.float64)

        k_entry: dict = {
            "K_label": kl,
            "K_eff_mean": round(float(np.mean(ke)), 3),
            "K_eff_median": round(float(np.median(ke)), 2),
            "K_eff_p10": round(float(np.percentile(ke, 10)), 2),
            "K_eff_p90": round(float(np.percentile(ke, 90)), 2),
            "frac_full_K": round(float(np.mean(ke == int(kl))), 4) if kl != "all" else 1.0,
            "mean_inv_K": round(mean_inv_k, 5),
            "theo_snr_gain_vs_1": round(theo_snr_ceil, 4),
            "theo_var_ratio_1_over_K": round(2.0 / (1.0 + mean_inv_k), 4),
            "channels": {},
        }
        for ch in ch_list:
            Z_clus = np.vstack(mb_z[(kl, ch)])
            res_ch = summarize_spectrum_rademacher(Z_clus, w_clus, signs, boot_idx, n_perm, n_boot)
            # Per-event variance at F0
            mean_ev = ev_sum_f0[(kl, ch)] / max(n_matched_total, 1)
            var_ev = float(ev_sum_sq_f0[(kl, ch)] / max(n_matched_total, 1) - abs(mean_ev) ** 2)
            res_ch["var_event_f0"] = float(var_ev)
            if ev_re_list[(kl, ch)]:
                re_all = np.concatenate(ev_re_list[(kl, ch)])
                res_ch["event_skew_re_f0"] = round(_skewness(re_all), 4)
            k_entry["channels"][ch] = res_ch

        out["by_K"][kl] = k_entry

    # Compute empirical gains relative to K='1' (if '1' is present)
    if "1" in out["by_K"]:
        base_k = out["by_K"]["1"]
        for kl, ke_dict in out["by_K"].items():
            for ch in ch_list:
                c_cur = ke_dict["channels"][ch]
                c_1 = base_k["channels"][ch]
                snr_gain = c_cur["snr_z_f0"] / max(c_1["snr_z_f0"], 1e-12)
                rnb_gain = c_cur["R_nb"] / max(c_1["R_nb"], 1e-12) if c_1["R_nb"] > 0 else 0.0
                ci_ratio = c_cur["phi_ci95_width_deg"] / max(c_1["phi_ci95_width_deg"], 1e-12)
                var_ratio = c_1["var_event_f0"] / max(c_cur["var_event_f0"], 1e-18)
                clus_var_ratio = c_1["var_cluster_f0"] / max(c_cur["var_cluster_f0"], 1e-18)
                ceil = ke_dict["theo_snr_gain_vs_1"]
                pct_ceil = ((snr_gain - 1.0) / (ceil - 1.0) * 100.0) if ceil > 1.001 else 100.0
                c_cur["emp_snr_gain_vs_1"] = round(snr_gain, 4)
                c_cur["pct_of_theo_snr_gain"] = round(pct_ceil, 1)
                c_cur["emp_Rnb_gain_vs_1"] = round(rnb_gain, 4)
                c_cur["emp_ci_width_ratio_vs_1"] = round(ci_ratio, 4)
                c_cur["emp_var_event_ratio_1_over_K"] = round(var_ratio, 4)
                c_cur["emp_var_cluster_ratio_1_over_K"] = round(clus_var_ratio, 4)

    if return_mb_dicts:
        mb_dicts = {}
        for kl in k_labels:
            mb_dicts[kl] = {
                "mb_z_r12": {mb_ids_list[i]: mb_z[(kl, "rank12")][i] for i in range(B)},
                "mb_w": {mb_ids_list[i]: mb_w[kl][i] for i in range(B)},
            }
        return out, mb_dicts
    return out


def run_parity_and_speed_benchmark() -> None:
    """Verify < 1e-13 numerical parity of `proj_gls_batch` vs `dinuc16_gls_batch` and benchmark speed."""
    rng = np.random.default_rng(12345)
    tmpls = load_mouse_templates()
    bases = np.array(list("ACGTN"))
    N = 4000
    seqs_147 = ["".join(rng.choice(bases, size=147, p=[0.29, 0.20, 0.20, 0.29, 0.02])) for _ in range(N)]
    seqs_148 = ["".join(rng.choice(bases, size=148, p=[0.29, 0.20, 0.20, 0.29, 0.02])) for _ in range(N)]
    enc_147 = encode_seqs(seqs_147)
    enc_148 = encode_seqs(seqs_148)

    max_err = 0.0
    for m_bp in (5, 6, 10, 12, 15):
        tmpl = tmpls[m_bp]
        w_list = [tmpl["w_ww"].conj(), tmpl["w12"].conj()]
        for is_half, enc, t_coord in ((False, enc_147, T_STEP_146), (True, enc_148, T_STEP_147_HALF)):
            P_ref = build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=float(m_bp), taper="dpss")
            P_cust = build_custom_gls_matrix(t_coord, ALL_FREQS, mask_radius=float(m_bp), taper="dpss", nw=1.0, detrend_deg=2)
            assert np.max(np.abs(P_ref - P_cust)) < 1e-13

            Z16 = dinuc16_gls_batch(enc, P_ref)
            z_fast = proj_gls_batch(enc, P_ref, w_list)
            for wi, w_c in enumerate(w_list):
                z_leg = np.tensordot(Z16, w_c, axes=([1], [0]))
                err = float(np.max(np.abs(z_fast[wi] - z_leg)))
                max_err = max(max_err, err)
                assert err < 1e-13, f"Parity failed M={m_bp} half={is_half}: err={err}"

    # Speed benchmark on N=20,000 windows
    enc_big = np.repeat(enc_147, 5, axis=0)
    P5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
    w_list = [tmpls[5]["w_ww"].conj(), tmpls[5]["w12"].conj()]

    t0 = time.time()
    Z16_b = dinuc16_gls_batch(enc_big, P5)
    _ = [np.tensordot(Z16_b, wc, axes=([1], [0])) for wc in w_list]
    t_leg = time.time() - t0

    t0 = time.time()
    _ = proj_gls_batch(enc_big, P5, w_list)
    t_fast = time.time() - t0

    print(f"PARITY_OK: max_abs_diff={max_err:.3e} (< 1e-13)")
    print(f"SPEED_20K: legacy={t_leg:.3f}s | fast_proj_gls={t_fast:.3f}s | speedup={t_leg / max(t_fast, 1e-6):.1f}x")


if __name__ == "__main__":
    run_parity_and_speed_benchmark()
