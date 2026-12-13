"""Core High-Level Analysis Workflows for WEFT-Phase (`scan`, `overlay`, `check-dyads`, `demo`).

Implements exact map-free A1 rotational phasing (bundled mouse ESC Kirchhoff rank-12
and WW-SS templates, zero external training downloads), expectation-normalized A2
physical dyad overlay (O_perm / E_perm shift null + SHL +/-3.5 docking), paired
cellular-vs-naked swap contrasts, dyad WW-SS symmetry audit, and a <3s synthetic demo.
"""
from __future__ import annotations

import zlib
from collections import defaultdict
import numpy as np

from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0,
    F0_IDX,
    N_ON,
    T_BASE_147,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compute_shl35_metric,
    detrend_quad,
    dinuc16_gls_batch,
    encode_seqs,
    format_p_bound,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    phase_sign,
    proj_gls_batch,
    s1_coeffs,
    wrap_deg,
)
from scipy.signal.windows import dpss


def _filter_and_thin(
    events_by_c: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    groups_by_c: dict[str, np.ndarray] | None = None,
    thin_bp: int = 200,
    is_half: bool = False,
    seed: int = 42,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray] | None, dict[str, int]]:
    out_p: dict[str, np.ndarray] = {}
    out_g: dict[str, np.ndarray] | None = ({} if groups_by_c is not None else None)
    n_in = n_valid = n_thin = 0
    for c in sorted(win_ok.keys()):
        raw = events_by_c.get(c, np.empty(0, dtype=np.int64))
        n_in += int(raw.size)
        if raw.size == 0:
            out_p[c] = np.empty(0, dtype=np.int64)
            if out_g is not None:
                out_g[c] = np.empty(0, dtype=np.int32)
            continue
        w = win_ok[c]
        L = w.size
        hi_lim = L - 80 if is_half else L - 76
        in_b = (raw >= 80) & (raw < hi_lim)
        p_ok = raw[in_b]
        g_ok = groups_by_c[c][in_b] if (groups_by_c is not None and c in groups_by_c) else None
        if p_ok.size == 0:
            out_p[c] = np.empty(0, dtype=np.int64)
            if out_g is not None:
                out_g[c] = np.empty(0, dtype=np.int32)
            continue
        m_ok = (w[p_ok] & w[p_ok + 1]) if is_half else w[p_ok]
        p_ok = p_ok[m_ok]
        if g_ok is not None:
            g_ok = g_ok[m_ok]
        n_valid += int(p_ok.size)

        if g_ok is None:
            pt = greedy_thin_positions(p_ok, min_dist=thin_bp, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
            out_p[c] = pt
            n_thin += int(pt.size)
        else:
            # Within-group thinning (identical to Track 1 donor-clustered protocol)
            by_g: dict[int, list[int]] = defaultdict(list)
            for pv, gv in zip(p_ok.tolist(), g_ok.tolist()):
                by_g[gv].append(pv)
            kp_l, kg_l = [], []
            for gv, p_list in sorted(by_g.items()):
                pt = greedy_thin_positions(np.asarray(p_list, dtype=np.int64), min_dist=thin_bp, seed=seed + gv)
                kp_l.append(pt)
                kg_l.append(np.full(pt.size, gv, dtype=np.int32))
            if kp_l:
                cat_p = np.concatenate(kp_l)
                cat_g = np.concatenate(kg_l)
                ord_i = np.argsort(cat_p, kind="mergesort")
                out_p[c] = cat_p[ord_i]
                out_g[c] = cat_g[ord_i]
                n_thin += int(cat_p.size)
            else:
                out_p[c] = np.empty(0, dtype=np.int64)
                out_g[c] = np.empty(0, dtype=np.int32)

    return out_p, out_g, {"n_input": n_in, "n_valid_whole147bp": n_valid, "n_thinned": n_thin}


def _encode_chrom_seq_and_kmers(seq: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Encode a chromosome sequence into uint8 bases (L,), 2-mer codes (L-1,), and 3-mer codes (L-2,)."""
    seq_b = BASE_LUT[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]
    if seq_b.size < 3:
        return seq_b, np.empty(0, dtype=np.int16), np.empty(0, dtype=np.int16)
    k2 = np.where(
        (seq_b[:-1] < 4) & (seq_b[1:] < 4),
        seq_b[:-1].astype(np.int16) * 4 + seq_b[1:].astype(np.int16),
        -1,
    )
    b0, b1, b2 = seq_b[:-2], seq_b[1:-1], seq_b[2:]
    k3 = np.where(
        (b0 < 4) & (b1 < 4) & (b2 < 4),
        b0.astype(np.int16) * 16 + b1.astype(np.int16) * 4 + b2.astype(np.int16),
        -1,
    )
    return seq_b, k2, k3


def _encode_windows_from_seqb(seq_b: np.ndarray, positions: np.ndarray, r_end: int) -> np.ndarray:
    """Gather (N, 73 + r_end) uint8 windows directly from pre-encoded chromosome array."""
    if positions.size == 0:
        return np.empty((0, 73 + r_end), dtype=np.uint8)
    win_offs = np.arange(-73, r_end, dtype=np.int64)
    return seq_b[positions[:, None] + win_offs[None, :]]


def _extract_local_twin_pools(
    positions: np.ndarray,
    seq_b: np.ndarray,
    k2: np.ndarray,
    k3: np.ndarray,
    w_ok: np.ndarray,
    is_half: bool,
    offs: np.ndarray,
    rng: np.random.Generator,
    max_pool: int,
) -> list[np.ndarray]:
    """Sample up to `max_pool` local exact-2mer/3mer matched twins per event without replacement."""
    L = seq_b.size
    hi_lim = L - 80 if is_half else L - 76
    if positions.size == 0 or hi_lim <= 80:
        return [np.empty(0, dtype=np.int64) for _ in range(int(positions.size))]

    pools: list[np.ndarray] = []
    chunk_sz = 2048 if offs.size > 1200 else 4096
    for st in range(0, positions.size, chunk_sz):
        pb = positions[st : min(st + chunk_sz, positions.size)]
        cand = pb[:, None] + offs[None, :]
        in_b = (cand >= 80) & (cand < hi_lim)
        cand_c = np.clip(cand, 80, hi_lim - 1)
        ok = in_b & ((w_ok[cand_c] & w_ok[cand_c + 1]) if is_half else w_ok[cand_c])
        if is_half:
            t_ev = k2[pb][:, None]
            ok &= (t_ev >= 0) & (k2[cand_c] == t_ev)
        else:
            t_ev = k3[pb - 1][:, None]
            ok &= (t_ev >= 0) & (k3[cand_c - 1] == t_ev)

        rows, cols = np.nonzero(ok)
        counts = np.bincount(rows, minlength=pb.size)
        splits = np.cumsum(counts[:-1])
        for hits in np.split(cand[rows, cols], splits):
            if hits.size > max_pool:
                hits = hits[rng.choice(hits.size, size=max_pool, replace=False)]
            pools.append(hits.astype(np.int64, copy=False))
    return pools


def _collect_local_pools_across_chroms(
    chroms: list[str],
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    sub_pos: dict[str, np.ndarray],
    sub_grp: dict[str, np.ndarray] | None,
    use_groups: bool,
    is_half: bool,
    d_min: int,
    d_max: int,
    k_twins: int,
    rng: np.random.Generator,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray | None], dict[str, list[np.ndarray]], np.ndarray, int]:
    """Extract matched local K-twin pools across chromosomes without caching 2-mer/3-mer arrays globally."""
    offs = np.concatenate([
        np.arange(-d_max, -d_min + 1, dtype=np.int64),
        np.arange(d_min, d_max + 1, dtype=np.int64),
    ])
    kept_pos: dict[str, np.ndarray] = {}
    kept_grp: dict[str, np.ndarray | None] = {}
    kept_pools: dict[str, list[np.ndarray]] = {}
    ke_parts: list[np.ndarray] = []
    n_unmatchable = 0

    for c in chroms:
        ps = sub_pos[c]
        if ps.size == 0:
            continue
        seq_b, k2, k3 = _encode_chrom_seq_and_kmers(seqs[c])
        pls = _extract_local_twin_pools(ps, seq_b, k2, k3, win_ok[c], is_half, offs, rng, max_pool=k_twins)
        keep_idx = [i for i, pl in enumerate(pls) if pl.size >= 1]
        n_unmatchable += ps.size - len(keep_idx)
        if not keep_idx:
            continue
        idx_arr = np.asarray(keep_idx, dtype=np.int64)
        kept_pos[c] = ps[idx_arr]
        kept_grp[c] = (sub_grp[c][idx_arr] if (use_groups and sub_grp is not None) else None)
        c_pools = [pls[i] for i in keep_idx]
        kept_pools[c] = c_pools
        ke_parts.append(np.asarray([pl.size for pl in c_pools], dtype=np.int64))

    ke_all = np.concatenate(ke_parts) if ke_parts else np.empty(0, dtype=np.int64)
    return kept_pos, kept_grp, kept_pools, ke_all, n_unmatchable


def _run_single_a1(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    pos_by_c: dict[str, np.ndarray],
    groups_by_c: dict[str, np.ndarray] | None,
    controls_by_c: dict[str, np.ndarray] | None,
    mask_radius: int,
    is_half: bool,
    max_events: int | None,
    n_perm: int,
    n_boot: int,
    seed: int,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 500,
    band_fallback: bool = True,
    d_max_fallback: int = 1500,
    keff_fallback_thresh: float = 4.0,
) -> tuple[dict, dict[int, np.ndarray], dict[int, float]]:
    if k_twins < 1:
        raise ValueError(f"k_twins must be >= 1, got {k_twins}")
    if d_min < 1 or d_max < d_min:
        raise ValueError(f"Invalid control band [{d_min}, {d_max}]")

    rng = np.random.default_rng(seed)
    tmpls = load_mouse_templates()
    if mask_radius not in tmpls:
        raise ValueError(f"Unsupported mask_radius={mask_radius}; choose from {sorted(tmpls.keys())}.")
    tmpl = tmpls[mask_radius]

    chroms = sorted(seqs.keys())
    c_to_i = {c: i for i, c in enumerate(chroms)}

    # Optional deterministic subsample only when caller sets a positive max_events cap
    all_c, all_p, all_g = [], [], []
    for c in chroms:
        pa = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        if pa.size:
            all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int32))
            all_p.append(pa)
            if groups_by_c is not None:
                all_g.append(groups_by_c[c])
    if not all_p:
        return {"n_a1_pairs": 0, "n_clusters": 0}, {}, {}

    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    g_arr = np.concatenate(all_g) if all_g else None
    if max_events is not None and max_events > 0 and p_arr.size > max_events:
        ix = rng.choice(p_arr.size, size=max_events, replace=False)
        ix.sort()
        c_arr, p_arr = c_arr[ix], p_arr[ix]
        if g_arr is not None:
            g_arr = g_arr[ix]

    sub_pos = {c: p_arr[c_arr == c_to_i[c]] for c in chroms}
    sub_grp = ({c: g_arr[c_arr == c_to_i[c]] for c in chroms} if g_arr is not None else None)

    # Use user donor/group IDs if >= 20 clusters; otherwise 10-kb genomic macro-blocks
    use_groups = (sub_grp is not None) and (g_arr is not None) and (len(np.unique(g_arr)) >= 20)
    cluster_mode = "user_groups" if use_groups else "10kb_macroblocks"

    band_fallback_triggered = False
    active_d_max: int | None = d_max
    k_req = int(k_twins)

    if controls_by_c is None:
        kept_pos, kept_grp, kept_pools, ke_all, n_unmatchable = _collect_local_pools_across_chroms(
            chroms, seqs, win_ok, sub_pos, sub_grp, use_groups, is_half, d_min, d_max, k_req, rng,
        )
        mean_keff = float(np.mean(ke_all)) if ke_all.size else 0.0
        if (
            band_fallback
            and k_req > 1
            and d_max < d_max_fallback
            and (ke_all.size == 0 or mean_keff < keff_fallback_thresh)
        ):
            rng_fb = np.random.default_rng(int(rng.integers(0, 2**31 - 1)))
            kept_pos, kept_grp, kept_pools, ke_all, n_unmatchable = _collect_local_pools_across_chroms(
                chroms, seqs, win_ok, sub_pos, sub_grp, use_groups, is_half, d_min, d_max_fallback, k_req, rng_fb,
            )
            active_d_max = int(d_max_fallback)
            band_fallback_triggered = True
    else:
        k_req = 1
        active_d_max = None
        kept_pos = {}
        kept_grp = {}
        kept_pools = {}
        n_unmatchable = 0
        for c in chroms:
            ps = sub_pos[c]
            cs = controls_by_c.get(c, np.empty(0, dtype=np.int64))
            if ps.size == 0:
                continue
            if cs.size == 0:
                n_unmatchable += int(ps.size)
                continue
            cp = rng.choice(cs, size=ps.size, replace=(cs.size < ps.size))
            ok = cp >= 80
            n_unmatchable += int(ps.size - np.sum(ok))
            if not np.any(ok):
                continue
            kept_pos[c] = ps[ok]
            kept_grp[c] = (sub_grp[c][ok] if (use_groups and sub_grp is not None) else None)
            kept_pools[c] = [np.array([int(x)], dtype=np.int64) for x in cp[ok].tolist()]
        ke_all = np.ones(sum(p.size for p in kept_pos.values()), dtype=np.int64)

    # Re-check unique groups post matching so cluster_unit accurately reflects surviving clusters
    if use_groups:
        surv_grps = [g for g in kept_grp.values() if g is not None and g.size > 0]
        if not surv_grps or len(np.unique(np.concatenate(surv_grps))) < 20:
            use_groups = False
            cluster_mode = "10kb_macroblocks"

    # Build masked GLS projection matrix (exact parity with pilot/sandbox_phase_mc.py)
    t_step = np.arange(-73.0, 74.0, 1.0, dtype=np.float64) if is_half else T_STEP_146
    r_end = 75 if is_half else 74
    P_m = build_masked_gls_matrix(t_step, ALL_FREQS, mask_radius=float(mask_radius), taper="dpss")
    F = ALL_FREQS.size
    w_conj_list = [tmpl["w_ww"].conj(), tmpl["w12"].conj()]

    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_z: dict[str, list[np.ndarray]] = {"WW-SS": [], "rank12": []}
    mb_n: list[float] = []

    # Always maintain 10-kb genomic macro-block rank-12 sums for paired cell-vs-naked swaps
    # even when `use_groups=True` uses donor IDs for single-arm inference.
    gmb_map: dict[int, int] = {}
    gmb_ids_list: list[int] = []
    gmb_z_r12: list[np.ndarray] = []
    gmb_n: list[float] = []

    def _gbi(mid: int) -> int:
        bi = mb_map.get(mid)
        if bi is None:
            bi = len(mb_n)
            mb_map[mid] = bi
            mb_ids_list.append(mid)
            mb_n.append(0.0)
            mb_z["WW-SS"].append(np.zeros(F, dtype=np.complex128))
            mb_z["rank12"].append(np.zeros(F, dtype=np.complex128))
        return bi

    def _ggbi(mid: int) -> int:
        bi = gmb_map.get(mid)
        if bi is None:
            bi = len(gmb_n)
            gmb_map[mid] = bi
            gmb_ids_list.append(mid)
            gmb_n.append(0.0)
            gmb_z_r12.append(np.zeros(F, dtype=np.complex128))
        return bi

    for c in chroms:
        ps = kept_pos.get(c)
        if ps is None or ps.size == 0:
            continue
        pls = kept_pools[c]
        gs = kept_grp[c] if (use_groups and kept_grp.get(c) is not None) else None
        seq_b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        ci = c_to_i[c]
        for st in range(0, ps.size, 10000):
            en = min(st + 10000, ps.size)
            pb = ps[st:en]
            plb = pls[st:en]
            gen_mbs = ci * 1_000_000 + (pb // 10_000)
            mbs = gs[st:en].astype(np.int64) if gs is not None else gen_mbs
            um, im = np.unique(mbs, return_inverse=True)
            bis = [_gbi(int(m)) for m in um]
            cnts = np.bincount(im, minlength=um.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])

            z_ev_list = proj_gls_batch(_encode_windows_from_seqb(seq_b, pb, r_end), P_m, w_conj_list)
            lens = np.asarray([pl.size for pl in plb], dtype=np.int64)
            flat_tw = np.concatenate(plb)
            u_tw, inv_tw = np.unique(flat_tw, return_inverse=True)
            z_tw_u_list = proj_gls_batch(_encode_windows_from_seqb(seq_b, u_tw, r_end), P_m, w_conj_list)

            ends = np.cumsum(lens)
            starts = np.empty_like(ends)
            starts[0] = 0
            starts[1:] = ends[:-1]

            for chi, m_name in enumerate(("WW-SS", "rank12")):
                z_tw_flat = z_tw_u_list[chi][inv_tw]
                csum = np.zeros((flat_tw.size + 1, F), dtype=np.complex128)
                np.cumsum(z_tw_flat, axis=0, out=csum[1:])
                z_ctrl = (csum[ends] - csum[starts]) / lens[:, None]
                zp = z_ev_list[chi] - z_ctrl

                gr = np.zeros((um.size, F), dtype=np.float64)
                gi = np.zeros((um.size, F), dtype=np.float64)
                np.add.at(gr, im, zp.real)
                np.add.at(gi, im, zp.imag)
                for ui, bi in enumerate(bis):
                    mb_z[m_name][bi] += gr[ui] + 1j * gi[ui]
                if m_name == "rank12" and use_groups:
                    ug, ig = np.unique(gen_mbs, return_inverse=True)
                    gbis = [_ggbi(int(m)) for m in ug]
                    gcnts = np.bincount(ig, minlength=ug.size)
                    ggr = np.zeros((ug.size, F), dtype=np.float64)
                    ggi = np.zeros((ug.size, F), dtype=np.float64)
                    np.add.at(ggr, ig, zp.real)
                    np.add.at(ggi, ig, zp.imag)
                    for ui, bi in enumerate(gbis):
                        gmb_n[bi] += float(gcnts[ui])
                        gmb_z_r12[bi] += ggr[ui] + 1j * ggi[ui]

    B, n_pairs = len(mb_n), int(sum(mb_n))
    out: dict = {
        "n_a1_pairs": n_pairs,
        "n_events_unmatchable": int(n_unmatchable),
        "n_clusters": B,
        "cluster_unit": cluster_mode,
        "mask_M_bp": int(mask_radius),
        "is_half_int_center": bool(is_half),
        "k_twins_requested": int(k_req),
        "K_eff_mean": round(float(np.mean(ke_all)), 3) if ke_all.size else 0.0,
        "K_eff_median": round(float(np.median(ke_all)), 2) if ke_all.size else 0.0,
        "frac_full_K": round(float(np.mean(ke_all == k_req)), 4) if ke_all.size else 0.0,
        "control_band_bp": ([int(d_min), int(active_d_max)] if active_d_max is not None else None),
        "band_fallback_triggered": bool(band_fallback_triggered),
        "n_perm": int(n_perm),
        "n_boot": int(n_boot),
    }
    if B < 10 or n_pairs < 50:
        out["warning"] = f"Insufficient pairs/clusters for inference (n_pairs={n_pairs}, B={B}; need >=50 pairs and >=10 clusters)."
        return out, {}, {}

    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
    mb_n_arr = np.asarray(mb_n, dtype=np.float64)
    for m_name in ("WW-SS", "rank12"):
        Z_mb = np.vstack(mb_z[m_name])
        z_bar = Z_mb.sum(axis=0) / n_pairs
        s1_spec = np.abs(z_bar) ** 2
        r_nb, d_nb = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
        phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
        p_s1 = np.abs((signs @ Z_mb) / n_pairs) ** 2
        p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_spec[:N_ON])))) / (n_perm + 1.0))
        p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / (n_perm + 1.0))
        var_mb = float(np.sum(np.abs(Z_mb[:, F0_IDX]) ** 2)) / (n_pairs ** 2)
        snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_mb, 1e-18)))
        z0_col = Z_mb[:, F0_IDX]
        phi_b = np.empty(n_boot, dtype=np.float64)
        for bi in range(n_boot):
            ix = rng.integers(0, B, size=B)
            phi_b[bi] = np.degrees(np.angle(z0_col[ix].sum() / max(float(mb_n_arr[ix].sum()), 1.0)))
        phi_ci, phi_se, phi_w = circular_phase_ci_deg(phi_pred, phi_b)
        sign_lbl = phase_sign(phi_pred)
        out[m_name] = {
            "P_star_bp": round(p_star, 3),
            "R_nb": round(r_nb, 3),
            "Delta_nb": round(d_nb, 8),
            "p_FWER": round(p_fwer, 5),
            "p_FWER_str": format_p_bound(p_fwer, n_perm),
            "p_f0": round(p_f0, 5),
            "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
            "snr_z_f0": round(snr_z, 3),
            "phi_pred_deg": round(phi_pred, 2),
            "phi_ci95_deg": phi_ci,
            "phi_ci95_width_deg": phi_w,
            "phi_se_deg": phi_se,
            "orientation": "Minor-Groove-OUT (~0 deg)" if sign_lbl == "OUT" else "Minor-Groove-IN (~180 deg)",
            "sign": sign_lbl,
            "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 6),
            "s1_spectrum": [round(float(x), 8) for x in s1_spec],
            "all_freqs_bp_inv": [round(float(x), 7) for x in ALL_FREQS],
        }
    if use_groups:
        return (
            out,
            {gmb_ids_list[i]: gmb_z_r12[i] for i in range(len(gmb_ids_list))},
            {gmb_ids_list[i]: gmb_n[i] for i in range(len(gmb_ids_list))},
        )
    return out, {mb_ids_list[i]: mb_z["rank12"][i] for i in range(B)}, {mb_ids_list[i]: mb_n[i] for i in range(B)}


def _compare_paired_a1(
    z_cell: dict[int, np.ndarray],
    n_cell: dict[int, float],
    z_nak: dict[int, np.ndarray],
    n_nak: dict[int, float],
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 101,
) -> dict:
    """Variance-stabilized macro-block swap test of Cellular vs. Paired Naked DNA in A1.

    Exact mathematical parity with `pilot/sandbox_phase_mc.py:compare_paired_cell_vs_naked_a1`:
    tests the complex vector difference `zc_bar - zn_bar` across the 13-point ON band with
    sample-size variance stabilization `v_scale = (1/N_c + 1/N_n) / (1/N_c' + 1/N_n')` so
    imbalanced sample sizes (`N_cell != N_naked`) remain strictly calibrated under H0.
    """
    rng = np.random.default_rng(seed)
    all_mbs = sorted(set(z_cell.keys()) | set(z_nak.keys()))
    B = len(all_mbs)
    if B < 10:
        return {"n_clusters": B, "warning": "Too few clusters for paired swap test."}
    F = ALL_FREQS.size
    z0 = np.zeros(F, dtype=np.complex128)
    Zc = np.vstack([z_cell.get(m, z0) for m in all_mbs])
    Zn = np.vstack([z_nak.get(m, z0) for m in all_mbs])
    nc = np.array([n_cell.get(m, 0.0) for m in all_mbs], dtype=np.float64)
    nn = np.array([n_nak.get(m, 0.0) for m in all_mbs], dtype=np.float64)
    nc_tot = max(float(nc.sum()), 1.0)
    nn_tot = max(float(nn.sum()), 1.0)

    zc_bar = Zc.sum(axis=0) / nc_tot
    zn_bar = Zn.sum(axis=0) / nn_tot
    z_diff = zc_bar - zn_bar
    amp_c = float(abs(zc_bar[F0_IDX]))
    amp_n = float(abs(zn_bar[F0_IDX]))
    obs_diff = amp_c - amp_n
    u_c = zc_bar[F0_IDX] / max(amp_c, 1e-18)
    proj_diff = float(np.real(z_diff[F0_IDX] * np.conj(u_c)))

    sw = rng.integers(0, 2, size=(n_perm, B)).astype(np.float64)
    nc_p = np.maximum((1.0 - sw) @ nc + sw @ nn, 1.0)
    nn_p = np.maximum((1.0 - sw) @ nn + sw @ nc, 1.0)
    zc_p = ((1.0 - sw) @ Zc + sw @ Zn) / nc_p[:, None]
    zn_p = ((1.0 - sw) @ Zn + sw @ Zc) / nn_p[:, None]
    v_scale = (1.0 / nc_tot + 1.0 / nn_tot) / (1.0 / nc_p + 1.0 / nn_p)
    p_s1 = (np.abs(zc_p - zn_p) ** 2) * v_scale[:, None]
    obs_s1 = np.abs(z_diff) ** 2
    p_swap = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(obs_s1[:N_ON])))) / (n_perm + 1.0))
    p_f0_swap = float((1 + np.sum(p_s1[:, F0_IDX] >= float(obs_s1[F0_IDX]))) / (n_perm + 1.0))

    b_diffs = np.empty(n_boot, dtype=np.float64)
    b_proj = np.empty(n_boot, dtype=np.float64)
    zc0, zn0 = Zc[:, F0_IDX], Zn[:, F0_IDX]
    for bi in range(n_boot):
        ix = rng.integers(0, B, size=B)
        bc = zc0[ix].sum() / max(float(nc[ix].sum()), 1.0)
        bn = zn0[ix].sum() / max(float(nn[ix].sum()), 1.0)
        b_diffs[bi] = abs(bc) - abs(bn)
        b_proj[bi] = float(np.real((bc - bn) * np.conj(u_c)))
    return {
        "n_clusters": B,
        "amp_cell_f0": round(amp_c, 6),
        "amp_naked_f0": round(amp_n, 6),
        "amp_diff_cell_minus_naked": round(obs_diff, 6),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_diffs, 2.5)), 6), round(float(np.percentile(b_diffs, 97.5)), 6)],
        "proj_diff_along_cell_phase": round(proj_diff, 6),
        "proj_diff_boot95_ci": [round(float(np.percentile(b_proj, 2.5)), 6), round(float(np.percentile(b_proj, 97.5)), 6)],
        "p_swap": round(p_swap, 5),
        "p_f0_swap": round(p_f0_swap, 5),
        "p_swap_str": format_p_bound(p_swap, n_perm),
    }


def run_mapfree_scan(
    seqs: dict[str, str],
    events_by_c: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    mask_radius: int = 5,
    is_half: bool = False,
    thin_bp: int = 200,
    max_events: int | None = None,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 500,
    band_fallback: bool = True,
    d_max_fallback: int = 1500,
    keff_fallback_thresh: float = 4.0,
    groups_by_c: dict[str, np.ndarray] | None = None,
    controls_by_c: dict[str, np.ndarray] | None = None,
    naked_events_by_c: dict[str, np.ndarray] | None = None,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict:
    """Run map-free A1 rotational phasing scan with 1:K K-twins (default K=8) and optional paired naked-DNA control."""
    ev_t, gr_t, qc_ev = _filter_and_thin(events_by_c, win_ok, groups_by_c=groups_by_c, thin_bp=thin_bp, is_half=is_half, seed=seed)
    ctrl_t = None
    if controls_by_c is not None:
        ctrl_t, _, _ = _filter_and_thin(controls_by_c, win_ok, thin_bp=thin_bp, is_half=is_half, seed=seed + 11)

    a1_res, zc, nc = _run_single_a1(
        seqs, win_ok, ev_t, gr_t, ctrl_t, mask_radius, is_half, max_events, n_perm, n_boot, seed,
        k_twins=k_twins, d_min=d_min, d_max=d_max,
        band_fallback=band_fallback, d_max_fallback=d_max_fallback, keff_fallback_thresh=keff_fallback_thresh,
    )
    out: dict = {
        "mode": "mapfree_A1_scan",
        "template": f"Bundled mouse ESC H4S47C chemical Kirchhoff rank-12 & WW-SS (M={mask_radius} bp; zero target-species map used)",
        "event_qc": qc_ev,
        "A1": a1_res,
    }
    if naked_events_by_c is not None:
        nak_t, _, qc_nak = _filter_and_thin(naked_events_by_c, win_ok, thin_bp=thin_bp, is_half=is_half, seed=seed + 23)
        a1_nak, zn, nn = _run_single_a1(
            seqs, win_ok, nak_t, None, None, mask_radius, is_half, max_events, n_perm, n_boot, seed + 29,
            k_twins=k_twins, d_min=d_min, d_max=d_max,
            band_fallback=band_fallback, d_max_fallback=d_max_fallback, keff_fallback_thresh=keff_fallback_thresh,
        )
        out["naked_event_qc"] = qc_nak
        out["naked_A1"] = a1_nak
        if zc and zn:
            out["paired_cell_vs_naked_A1"] = _compare_paired_a1(zc, nc, zn, nn, n_perm=n_perm, n_boot=n_boot, seed=seed + 37)
    return out


def check_dyad_symmetry(
    seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    shifts: tuple[int, ...] = (-2, -1, 0, 1, 2),
    max_dyads: int = 200_000,
    seed: int = 42,
) -> dict:
    """Audit WW-SS palindrome symmetry and 10.3-bp phase across integer dyad shifts (-2..+2 bp).

    Catches silent +1 bp (35 deg) export offsets (e.g., 1-based R/NuCMap bigWig exports).
    True dyad centers exhibit WW-SS phase near +/-180 deg and peak palindrome correlation.
    """
    rng = np.random.default_rng(seed)
    chroms = sorted(seqs.keys())
    all_c, all_p = [], []
    for ci, c in enumerate(chroms):
        dy = dyads_by_c.get(c, np.empty(0, dtype=np.int64))
        L = len(seqs[c])
        dy = dy[(dy >= 80) & (dy < L - 80)]
        if dy.size:
            all_c.append(np.full(dy.size, ci, dtype=np.int32))
            all_p.append(dy)
    if not all_p:
        raise ValueError("No valid dyads inside FASTA boundaries.")
    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    n_tot = int(p_arr.size)
    if n_tot > max_dyads:
        ix = rng.choice(n_tot, size=max_dyads, replace=False)
        c_arr, p_arr = c_arr[ix], p_arr[ix]

    results = {}
    best_shift = 0
    best_dist = 999.0
    for sh in shifts:
        ww_sum = np.zeros(146, dtype=np.float64)
        n_used = 0
        for ci, c in enumerate(chroms):
            ps = p_arr[c_arr == ci] + sh
            if ps.size == 0:
                continue
            s = seqs[c]
            L = len(s)
            ps = ps[(ps >= 75) & (ps < L - 76)]
            for st in range(0, ps.size, 30000):
                sub = ps[st : min(st + 30000, ps.size)]
                enc = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in sub])
                b0, b1 = enc[:, :-1], enc[:, 1:]
                is_w0 = (b0 == 0) | (b0 == 3)
                is_w1 = (b1 == 0) | (b1 == 3)
                is_s0 = (b0 == 1) | (b0 == 2)
                is_s1 = (b1 == 1) | (b1 == 2)
                ww = (is_w0 & is_w1).astype(np.float64) - (is_s0 & is_s1).astype(np.float64)
                ww_sum += ww.sum(axis=0)
                n_used += int(sub.size)
        prof = ww_sum / max(n_used, 1)
        z = s1_coeffs(prof[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
        phi = wrap_deg(float(-np.degrees(np.angle(z[F0_IDX]))))
        pal_corr = float(np.corrcoef(prof, prof[::-1])[0, 1]) if np.std(prof) > 0 else 0.0
        dist_180 = abs(wrap_deg(phi - 180.0))
        results[f"shift_{sh:+d}"] = {
            "shift_bp": int(sh),
            "n_dyads_evaluated": int(n_used),
            "ww_ss_phi_deg": round(phi, 2),
            "dist_from_180_deg": round(dist_180, 2),
            "palindrome_corr": round(pal_corr, 5),
        }
        if dist_180 < best_dist:
            best_dist = dist_180
            best_shift = int(sh)

    return {
        "mode": "check_dyads_symmetry",
        "n_dyads_total": n_tot,
        "recommended_shift_bp": best_shift,
        "recommended_ww_ss_phi_deg": results[f"shift_{best_shift:+d}"]["ww_ss_phi_deg"],
        "recommended_palindrome_corr": results[f"shift_{best_shift:+d}"]["palindrome_corr"],
        "shifts": results,
    }


def _build_kmer_dyad_matrix(
    seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    k_mer: int,
    is_half: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Precompute context count matrix M (4^k, L_d) and WW-SS dyad profile."""
    L_d = 146 if is_half else 147
    K = 4 ** k_mer
    M = np.zeros((K, L_d), dtype=np.int64)
    ww_sum = np.zeros(146, dtype=np.float64)
    n_dy = 0
    for c in sorted(seqs.keys()):
        dy = dyads_by_c.get(c, np.empty(0, dtype=np.int64))
        if dy.size == 0:
            continue
        s = seqs[c]
        L = len(s)
        dy = dy[(dy >= 80) & (dy < L - 80)]
        for st in range(0, dy.size, 25000):
            sub = dy[st : min(st + 25000, dy.size)]
            # Extract [p-75 : p+76] (151 bp) so k=3/4 context around every offset is inside
            enc = encode_seqs([s[int(p) - 75 : int(p) + 76] for p in sub])  # (B, 151)
            # WW-SS on [p-73 : p+74] = enc[:, 2:149]
            e147 = enc[:, 2:149]
            b0, b1 = e147[:, :-1], e147[:, 1:]
            ww_sum += (((b0 == 0) | (b0 == 3)) & ((b1 == 0) | (b1 == 3))).sum(axis=0) - \
                      (((b0 == 1) | (b0 == 2)) & ((b1 == 1) | (b1 == 2))).sum(axis=0)
            n_dy += int(sub.size)
            # Offset j in 0..L_d-1 corresponds to base p + (-73 + j) -> index 75 + (-73 + j) = 2 + j in enc
            if k_mer == 3:
                c0 = enc[:, 1 : 1 + L_d]
                c1 = enc[:, 2 : 2 + L_d]
                c2 = enc[:, 3 : 3 + L_d]
                ok = (c0 < 4) & (c1 < 4) & (c2 < 4)
                code = c0.astype(np.int64) * 16 + c1.astype(np.int64) * 4 + c2.astype(np.int64)
            else:
                c0 = enc[:, 1 : 1 + L_d]
                c1 = enc[:, 2 : 2 + L_d]
                c2 = enc[:, 3 : 3 + L_d]
                c3 = enc[:, 4 : 4 + L_d]
                ok = (c0 < 4) & (c1 < 4) & (c2 < 4) & (c3 < 4)
                code = c0.astype(np.int64) * 64 + c1.astype(np.int64) * 16 + c2.astype(np.int64) * 4 + c3.astype(np.int64)
            for j in range(L_d):
                vj = code[ok[:, j], j]
                if vj.size:
                    M[:, j] += np.bincount(vj, minlength=K)
    return M, ww_sum / max(n_dy, 1)


def _overlay_single(
    seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    pos_by_c: dict[str, np.ndarray],
    M_ctx: np.ndarray,
    k_mer: int,
    is_half: bool,
    axis_deg: float | None,
    n_perm: int,
    n_boot: int,
    seed: int,
) -> tuple[dict, np.ndarray, dict[int, np.ndarray], np.ndarray]:
    rng = np.random.default_rng(seed)
    L_d = 146 if is_half else 147
    d_coords = T_STEP_146 if is_half else T_BASE_147
    cos_norm = DPSS0_COS_NORM_146 if is_half else DPSS0_COS_NORM_147
    lo_off = -73
    hi_off = 72 if is_half else 73
    K = 4 ** k_mer

    chroms = sorted(seqs.keys())
    c_to_i = {c: i for i, c in enumerate(chroms)}
    mb_map: dict[int, int] = {}
    mb_O: list[np.ndarray] = []
    obs_ctx = np.zeros(K, dtype=np.float64)

    def _gbi(mid: int) -> int:
        bi = mb_map.get(mid)
        if bi is None:
            bi = len(mb_O)
            mb_map[mid] = bi
            mb_O.append(np.zeros(L_d, dtype=np.float64))
        return bi

    for c in chroms:
        dy = dyads_by_c.get(c, np.empty(0, dtype=np.int64))
        pts = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        if dy.size == 0 or pts.size == 0:
            continue
        ci = c_to_i[c]
        s_b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        idx = np.searchsorted(dy, pts)
        for cand_i in (idx - 1, idx):
            ok = (cand_i >= 0) & (cand_i < dy.size)
            if not np.any(ok):
                continue
            ci_v, pv = cand_i[ok], pts[ok]
            diff = pv - dy[ci_v]
            in_w = (diff >= lo_off) & (diff <= hi_off)
            if not np.any(in_w):
                continue
            p_h = pv[in_w]
            d_bin = (diff[in_w] - lo_off).astype(np.int64)
            mbs = ci * 1_000_000 + (dy[ci_v[in_w]] // 10_000)
            for k_i in range(p_h.size):
                mb_O[_gbi(int(mbs[k_i]))][d_bin[k_i]] += 1.0
            if k_mer == 3:
                b0, b1, b2 = s_b[p_h - 1], s_b[p_h], s_b[p_h + 1]
                okc = (b0 < 4) & (b1 < 4) & (b2 < 4)
                if np.any(okc):
                    obs_ctx += np.bincount(b0[okc].astype(np.int64) * 16 + b1[okc].astype(np.int64) * 4 + b2[okc].astype(np.int64), minlength=K)
            else:
                b0, b1, b2, b3 = s_b[p_h - 1], s_b[p_h], s_b[p_h + 1], s_b[p_h + 2]
                okc = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
                if np.any(okc):
                    obs_ctx += np.bincount(
                        b0[okc].astype(np.int64) * 64 + b1[okc].astype(np.int64) * 16 + b2[okc].astype(np.int64) * 4 + b3[okc].astype(np.int64),
                        minlength=K,
                    )

    O_tot = np.sum(mb_O, axis=0) if mb_O else np.zeros(L_d, dtype=np.float64)
    n_in_win = int(O_tot.sum())
    if n_in_win < 50:
        return {"n_in_window": n_in_win, "warning": "Fewer than 50 events within +/-73 bp of dyads."}, np.ones(L_d), {}, np.ones(L_d)

    P_ctx = M_ctx.astype(np.float64) / np.maximum(M_ctx.sum(axis=1, keepdims=True), 1.0)
    E_d = obs_ctx @ P_ctx
    r_obs = O_tot / np.maximum(E_d, 1.0)
    z_obs = s1_coeffs((r_obs - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    s1_obs = np.abs(z_obs) ** 2
    r_nb, d_nb = narrowband_metrics(s1_obs[:N_ON], s1_obs[N_ON:])
    p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_obs[:N_ON]))])
    phi_rate = wrap_deg(float(-np.degrees(np.angle(z_obs[F0_IDX]))))
    obs_max_on = float(np.max(s1_obs[:N_ON]))
    obs_s1_f0 = float(s1_obs[F0_IDX])
    amp_f0 = float(abs(z_obs[F0_IDX]) / cos_norm)

    # Exact expectation-normalized (O_perm / E_perm) block displacement null (Steer 22a)
    # Exact parity with pilot/sandbox_phase_mc.py:ExactOEShiftNullCache (shifted-dyad k-mer totals).
    k_shifts = 16
    total_bp = sum(len(seqs[c]) for c in chroms)
    block_bp = 5_000_000 if total_bp >= 80_000_000 else max(20_000, total_bp // 20)
    o_blocks: list[np.ndarray] = []
    m_blocks: list[np.ndarray] = []
    m_sh_row_sum = np.zeros(K, dtype=np.float64)
    for c in chroms:
        dy = dyads_by_c.get(c, np.empty(0, dtype=np.int64))
        if dy.size == 0:
            continue
        L = len(seqs[c])
        s_b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        pts = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        blk_ids = dy // block_bp
        for ub in np.unique(blk_ids):
            dy_blk = dy[blk_ids == ub]
            # Split dense blocks at 40,000 dyads so uint16 counts can never overflow
            for sub_st in range(0, dy_blk.size, 40_000):
                dy_b = dy_blk[sub_st : min(sub_st + 40_000, dy_blk.size)]
                mb_ids = dy_b // 10_000
                u_mb, inv_mb = np.unique(mb_ids, return_inverse=True)
                M_sh = np.zeros((k_shifts, K, L_d), dtype=np.uint16)
                O_sh = np.zeros((k_shifts, L_d), dtype=np.float64)
                for ki in range(k_shifts):
                    sgns = rng.choice(np.array([-1, 1], dtype=np.int64), size=u_mb.size)
                    offs_mb = sgns * rng.integers(250, 501, size=u_mb.size)
                    ds = np.sort(np.clip(dy_b + offs_mb[inv_mb], 80, L - 81))
                    ds = ds[(ds >= 80) & (ds < L - 80)]
                    if ds.size == 0:
                        continue
                    idx_m = ds[:, None] + np.arange(-75, 76, dtype=np.int64)[None, :]
                    em = s_b[idx_m]
                    if k_mer == 3:
                        c0, c1, c2 = em[:, 1 : 1 + L_d], em[:, 2 : 2 + L_d], em[:, 3 : 3 + L_d]
                        ok = (c0 < 4) & (c1 < 4) & (c2 < 4)
                        cd = c0.astype(np.int64) * 16 + c1.astype(np.int64) * 4 + c2.astype(np.int64)
                    else:
                        c0, c1, c2, c3 = em[:, 1 : 1 + L_d], em[:, 2 : 2 + L_d], em[:, 3 : 3 + L_d], em[:, 4 : 4 + L_d]
                        ok = (c0 < 4) & (c1 < 4) & (c2 < 4) & (c3 < 4)
                        cd = c0.astype(np.int64) * 64 + c1.astype(np.int64) * 16 + c2.astype(np.int64) * 4 + c3.astype(np.int64)
                    for j in range(L_d):
                        vj = cd[ok[:, j], j]
                        if vj.size:
                            M_sh[ki, :, j] = np.bincount(vj, minlength=K).astype(np.uint16)
                    if pts.size:
                        ix = np.searchsorted(ds, pts)
                        for m_ok, j_dy in ((ix > 0, ix - 1), (ix < ds.size, ix)):
                            if not np.any(m_ok):
                                continue
                            df = pts[m_ok] - ds[j_dy[m_ok]]
                            hw = df[(df >= lo_off) & (df <= hi_off)]
                            if hw.size:
                                O_sh[ki] += np.bincount(hw - lo_off, minlength=L_d)
                m_sh_row_sum += M_sh.astype(np.float64).sum(axis=(0, 2))
                o_blocks.append(O_sh)
                m_blocks.append(M_sh)

    B_sh = len(o_blocks)
    if B_sh >= 1:
        m_sh_row_tot = np.maximum(m_sh_row_sum / float(k_shifts), 1.0)
        w_ctx = np.where(m_sh_row_sum > 0.0, obs_ctx / m_sh_row_tot, 0.0)
        O_blk = np.stack(o_blocks, axis=0)  # (B_sh, k_shifts, L_d)
        E_blk = np.stack([np.tensordot(mb.astype(np.float64), w_ctx, axes=([1], [0])) for mb in m_blocks], axis=0)
        picks = rng.integers(0, k_shifts, size=(n_perm, B_sh))
        b_idx = np.arange(B_sh)[None, :]
        O_p = O_blk[b_idx, picks].sum(axis=1)
        E_p = E_blk[b_idx, picks].sum(axis=1)
        E_p = E_p * (np.maximum(O_p.sum(axis=1, keepdims=True), 1.0) / np.maximum(E_p.sum(axis=1, keepdims=True), 1.0))
        r_p = O_p / np.maximum(E_p, 1.0) - 1.0
        s1_p = np.abs(s1_coeffs(r_p, d_coords, ALL_FREQS, detrend=True)) ** 2
        p_fwer = float((1 + np.sum(np.max(s1_p[:, :N_ON], axis=1) >= obs_max_on)) / (n_perm + 1.0))
        p_f0 = float((1 + np.sum(s1_p[:, F0_IDX] >= obs_s1_f0)) / (n_perm + 1.0))
    else:
        p_fwer = p_f0 = 1.0

    # Macro-block bootstraps for Delta_nb, amp_f0, circular phase CI, and A_rot
    B = len(mb_O)
    O_mb = np.vstack(mb_O)
    e_s = E_d / max(float(E_d.sum()), 1e-9)
    w_dpss = dpss(L_d, 1.0, Kmax=1)[0]
    basis = w_dpss[None, :] * np.exp(-2j * np.pi * ALL_FREQS[:, None] * d_coords[None, :])

    dnb_b = np.empty(n_boot, dtype=np.float64)
    amp_b = np.empty(n_boot, dtype=np.float64)
    phi_b = np.empty(n_boot, dtype=np.float64)
    arot0_b = np.empty(n_boot, dtype=np.float64)
    arot180_b = np.empty(n_boot, dtype=np.float64)
    ax_rad = np.radians(axis_deg) if axis_deg is not None else None
    arot_ax_b = np.empty(n_boot, dtype=np.float64) if ax_rad is not None else None

    for bi in range(n_boot):
        ix = rng.integers(0, B, size=B)
        ob = O_mb[ix].sum(axis=0)
        rb = ob / np.maximum(ob.sum() * e_s, 1e-9) - 1.0
        zb = detrend_quad(rb[None, :])[0] @ basis.T
        s1b = np.abs(zb) ** 2
        dnb_b[bi] = float(np.max(s1b[:N_ON]) - np.max(s1b[N_ON:]))
        amp_b[bi] = float(abs(zb[F0_IDX]) / cos_norm)
        phi_b[bi] = wrap_deg(float(-np.degrees(np.angle(zb[F0_IDX]))))
        arot0_b[bi] = float(np.real(zb[F0_IDX]))
        arot180_b[bi] = float(-np.real(zb[F0_IDX]))
        if arot_ax_b is not None and ax_rad is not None:
            arot_ax_b[bi] = float(np.real(zb[F0_IDX] * np.exp(1j * ax_rad)))

    phi_ci, phi_se, phi_w = circular_phase_ci_deg(phi_rate, phi_b)
    shl35 = compute_shl35_metric(r_obs, d_coords)
    sign_lbl = phase_sign(phi_rate)

    res = {
        "n_in_window": n_in_win,
        "n_macroblocks": B,
        "k_mer_conditioning": int(k_mer),
        "P_star_bp": round(p_star, 3),
        "R_nb": round(r_nb, 3),
        "Delta_nb": round(d_nb, 6),
        "Delta_nb_boot95_ci": [round(float(np.percentile(dnb_b, 2.5)), 6), round(float(np.percentile(dnb_b, 97.5)), 6)],
        "p_FWER": round(p_fwer, 5),
        "p_FWER_str": format_p_bound(p_fwer, n_perm),
        "p_f0": round(p_f0, 5),
        "amp_f0": round(amp_f0, 4),
        "amp_f0_boot95_ci": [round(float(np.percentile(amp_b, 2.5)), 4), round(float(np.percentile(amp_b, 97.5)), 4)],
        "phi_rate_deg": round(phi_rate, 2),
        "phi_ci95_deg": phi_ci,
        "phi_ci95_width_deg": phi_w,
        "phi_se_deg": phi_se,
        "orientation": "Minor-Groove-OUT (~0 deg)" if sign_lbl == "OUT" else "Minor-Groove-IN (~180 deg)",
        "sign": sign_lbl,
        "A_rot_OUT_0deg_raw": round(float(np.real(z_obs[F0_IDX])), 4),
        "A_rot_OUT_0deg_boot95_ci": [round(float(np.percentile(arot0_b, 2.5)), 4), round(float(np.percentile(arot0_b, 97.5)), 4)],
        "A_rot_IN_180deg_raw": round(float(-np.real(z_obs[F0_IDX])), 4),
        "A_rot_IN_180deg_boot95_ci": [round(float(np.percentile(arot180_b, 2.5)), 4), round(float(np.percentile(arot180_b, 97.5)), 4)],
        "shl35_docking": shl35,
        "passes_A2_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0 and float(np.percentile(dnb_b, 2.5)) > 0.0),
    }
    if arot_ax_b is not None and ax_rad is not None and axis_deg is not None:
        res["A_rot_custom_axis_deg"] = round(float(axis_deg), 2)
        res["A_rot_custom_raw"] = round(float(np.real(z_obs[F0_IDX] * np.exp(1j * ax_rad))), 4)
        res["A_rot_custom_boot95_ci"] = [round(float(np.percentile(arot_ax_b, 2.5)), 4), round(float(np.percentile(arot_ax_b, 97.5)), 4)]
    return res, r_obs, {m: mb_O[bi] for m, bi in mb_map.items()}, E_d


def _compare_paired_a2(
    mb_cell: dict[int, np.ndarray],
    e_cell: np.ndarray,
    mb_nak: dict[int, np.ndarray],
    e_nak: np.ndarray,
    d_coords: np.ndarray,
    axis_deg: float,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 202,
) -> dict:
    """Variance-stabilized macro-block swap test of Cellular vs. Paired Naked DNA in A2.

    Exact mathematical parity with `pilot/sandbox_phase_mc.py:compare_paired_cell_vs_naked_a2`:
    tests the full-spectrum complex difference `z_cell - z_naked` across the 13-point ON band
    with variance stabilization `v_scale = (1/N_c + 1/N_n) / (1/N_c' + 1/N_n')`, avoiding both
    sample-size-imbalance inflation and post-hoc sign-picking bias.
    """
    rng = np.random.default_rng(seed)
    all_mbs = sorted(set(mb_cell.keys()) | set(mb_nak.keys()))
    B = len(all_mbs)
    L_d = d_coords.size
    if B < 10:
        return {"n_macroblocks": B, "warning": "Too few macro-blocks for paired A2 swap test."}
    cos_norm = DPSS0_COS_NORM_146 if L_d == 146 else DPSS0_COS_NORM_147
    z0 = np.zeros(L_d, dtype=np.float64)
    Oc = np.vstack([mb_cell.get(m, z0) for m in all_mbs])
    On = np.vstack([mb_nak.get(m, z0) for m in all_mbs])
    Oc_tot = Oc.sum(axis=0)
    On_tot = On.sum(axis=0)
    nc_tot = max(float(Oc_tot.sum()), 1.0)
    nn_tot = max(float(On_tot.sum()), 1.0)
    ec = e_cell / max(float(e_cell.sum()), 1e-9)
    en = e_nak / max(float(e_nak.sum()), 1e-9)
    ep = 0.5 * (ec + en)
    w = dpss(L_d, 1.0, Kmax=1)[0]
    b0 = w * np.exp(-2j * np.pi * F0 * d_coords)
    rot = np.exp(1j * np.radians(axis_deg))

    rc_obs = Oc_tot / np.maximum(nc_tot * ec, 1e-9)
    rn_obs = On_tot / np.maximum(nn_tot * en, 1e-9)
    zc_obs = s1_coeffs((rc_obs - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    zn_obs = s1_coeffs((rn_obs - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    zd_obs = zc_obs - zn_obs
    s1_d = np.abs(zd_obs) ** 2

    ac_obs = float(np.real(zc_obs[F0_IDX] * rot))
    an_obs = float(np.real(zn_obs[F0_IDX] * rot))
    obs_diff = ac_obs - an_obs
    amp_c = float(abs(zc_obs[F0_IDX]) / cos_norm)
    amp_n = float(abs(zn_obs[F0_IDX]) / cos_norm)
    amp_diff = amp_c - amp_n

    sw = rng.integers(0, 2, size=(n_perm, B)).astype(np.float64)
    Oc_p = (1.0 - sw) @ Oc + sw @ On
    On_p = (1.0 - sw) @ On + sw @ Oc
    p_nc = np.maximum(Oc_p.sum(axis=1, keepdims=True), 1.0)
    p_nn = np.maximum(On_p.sum(axis=1, keepdims=True), 1.0)
    p_rdiff = (Oc_p / np.maximum(p_nc * ep[None, :], 1e-9)) - (On_p / np.maximum(p_nn * ep[None, :], 1e-9))
    v_scale = (1.0 / nc_tot + 1.0 / nn_tot) / (1.0 / p_nc[:, 0] + 1.0 / p_nn[:, 0])
    p_s1 = (np.abs(s1_coeffs(p_rdiff, d_coords, ALL_FREQS, detrend=True)) ** 2) * v_scale[:, None]
    p_swap = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_d[:N_ON])))) / (n_perm + 1.0))
    p_f0_swap = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_d[F0_IDX]))) / (n_perm + 1.0))

    b_diff = np.empty(n_boot, dtype=np.float64)
    b_amp = np.empty(n_boot, dtype=np.float64)
    b_shl = np.empty(n_boot, dtype=np.float64)
    obs_shl = compute_shl35_metric(rc_obs, d_coords)["excess_over_local_flank"] - \
              compute_shl35_metric(rn_obs, d_coords)["excess_over_local_flank"]
    for bi in range(n_boot):
        ix = rng.integers(0, B, size=B)
        oc_b, on_b = Oc[ix].sum(axis=0), On[ix].sum(axis=0)
        rc_b = oc_b / np.maximum(oc_b.sum() * ec, 1e-9)
        rn_b = on_b / np.maximum(on_b.sum() * en, 1e-9)
        zc_b = detrend_quad((rc_b - 1.0)[None, :])[0] @ b0
        zn_b = detrend_quad((rn_b - 1.0)[None, :])[0] @ b0
        b_diff[bi] = float(np.real((zc_b - zn_b) * rot))
        b_amp[bi] = float((abs(zc_b) - abs(zn_b)) / cos_norm)
        b_shl[bi] = compute_shl35_metric(rc_b, d_coords)["excess_over_local_flank"] - \
                    compute_shl35_metric(rn_b, d_coords)["excess_over_local_flank"]
    return {
        "n_macroblocks": B,
        "axis_deg": round(float(axis_deg), 2),
        "amp_cell_f0": round(amp_c, 4),
        "amp_naked_f0": round(amp_n, 4),
        "amp_diff_cell_minus_naked": round(amp_diff, 4),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_amp, 2.5)), 4), round(float(np.percentile(b_amp, 97.5)), 4)],
        "A_rot_cell_raw": round(ac_obs, 4),
        "A_rot_naked_raw": round(an_obs, 4),
        "A_rot_diff_cell_minus_naked": round(obs_diff, 4),
        "A_rot_diff_boot95_ci": [round(float(np.percentile(b_diff, 2.5)), 4), round(float(np.percentile(b_diff, 97.5)), 4)],
        "p_swap": round(p_swap, 5),
        "p_f0_swap": round(p_f0_swap, 5),
        "p_swap_str": format_p_bound(p_swap, n_perm),
        "SHL35_diff_cell_minus_naked": round(float(obs_shl), 4),
        "SHL35_diff_boot95_ci": [round(float(np.percentile(b_shl, 2.5)), 4), round(float(np.percentile(b_shl, 97.5)), 4)],
    }


def run_dyad_overlay(
    seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    events_by_c: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    k_mer: int = 3,
    is_half: bool = False,
    thin_bp: int = 200,
    axis_deg: float | None = None,
    naked_events_by_c: dict[str, np.ndarray] | None = None,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict:
    """Run expectation-normalized A2 physical dyad overlay (with optional paired naked-DNA control)."""
    if k_mer not in (3, 4):
        raise ValueError("k_mer must be 3 or 4.")
    dy_t, _, qc_dy = _filter_and_thin(dyads_by_c, win_ok, thin_bp=0, is_half=is_half, seed=seed)
    ev_t, _, qc_ev = _filter_and_thin(events_by_c, win_ok, thin_bp=thin_bp, is_half=is_half, seed=seed + 5)

    M_ctx, ww_curve = _build_kmer_dyad_matrix(seqs, dy_t, k_mer=k_mer, is_half=is_half)
    z_ww = s1_coeffs(ww_curve[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
    ww_phi = wrap_deg(float(-np.degrees(np.angle(z_ww[F0_IDX]))))

    a2_res, r_obs, mb_c, e_c = _overlay_single(seqs, dy_t, ev_t, M_ctx, k_mer, is_half, axis_deg, n_perm, n_boot, seed + 13)
    out: dict = {
        "mode": "physical_A2_dyad_overlay",
        "claim_scope": (
            "Paired cellular-vs-naked chromatin specificity contrast"
            if naked_events_by_c is not None
            else "Unpaired A2 overlay (consistent with nucleosome rotational phasing; supply --naked for a direct chromatin-vs-naked control per F3 rule)"
        ),
        "dyad_qc": {
            "n_dyads_valid_whole147bp": qc_dy["n_valid_whole147bp"],
            "ww_ss_phi_deg": round(ww_phi, 2),
            "symmetry_warning": (
                None if abs(wrap_deg(ww_phi - 180.0)) <= 15.0
                else f"Dyad WW-SS phase is {ww_phi:+.2f} deg (expected near +/-180 deg). Run `weft-phase check-dyads` to check for a +/-1 bp export shift!"
            ),
        },
        "event_qc": qc_ev,
        "A2": a2_res,
        "curve_r_obs": [round(float(x), 6) for x in r_obs],
        "ww_dyad_curve": [round(float(x), 6) for x in ww_curve],
    }
    if naked_events_by_c is not None:
        nak_t, _, qc_nak = _filter_and_thin(naked_events_by_c, win_ok, thin_bp=thin_bp, is_half=is_half, seed=seed + 19)
        a2_nak, r_nak, mb_n, e_n = _overlay_single(seqs, dy_t, nak_t, M_ctx, k_mer, is_half, axis_deg, n_perm, n_boot, seed + 29)
        out["naked_event_qc"] = qc_nak
        out["naked_A2"] = a2_nak
        out["naked_curve_r_obs"] = [round(float(x), 6) for x in r_nak]
        use_axis = float(axis_deg) if axis_deg is not None else (0.0 if a2_res.get("sign") == "OUT" else 180.0)
        d_coords = T_STEP_146 if is_half else T_BASE_147
        if mb_c and mb_n:
            out["paired_cell_vs_naked_A2"] = _compare_paired_a2(mb_c, e_c, mb_n, e_n, d_coords, use_axis, n_perm=n_perm, n_boot=n_boot, seed=seed + 41)
    return out


def run_demo(seed: int = 2026) -> dict:
    """Zero-download <3s end-to-end synthetic demonstration of check-dyads, scan (A1), and overlay (A2).

    Generates a 550-kb synthetic chromosome with 1,800 planted 10.3-bp WW-SS nucleosome cores
    and three event sets:
      1. Minor-Groove-OUT (0 deg, e.g. UV / cfDNA 5'-end-like)
      2. Minor-Groove-IN (180 deg, e.g. SBS17b / retroviral-like)
      3. Random Null (uniform background — verifies calibrated negative result)
    """
    rng = np.random.default_rng(seed)
    L = 550_000
    # Start with balanced random DNA
    bases_idx = rng.integers(0, 4, size=L, dtype=np.uint8)
    dyads = np.arange(500, L - 500, 300, dtype=np.int64)  # 1,830 well-spaced dyads

    # Imprint realistic 10.3-bp WW-SS rotational periodicity around every dyad (W at d = +/-5.15, +/-15.45 ... -> WW-SS phase = 180 deg!)
    offs_147 = np.arange(-73, 74, dtype=np.int64)
    p_at_base = 0.50 - 0.22 * np.cos(2.0 * np.pi * F0 * offs_147)  # AT peaks at d = +/-5.15 (WW-SS = 180 deg, minor-IN!)
    for d0 in dyads.tolist():
        u = rng.random(147)
        want_at = u < p_at_base
        at_pick = rng.choice(np.array([0, 3], dtype=np.uint8), size=147)
        gc_pick = rng.choice(np.array([1, 2], dtype=np.uint8), size=147)
        bases_idx[d0 - 73 : d0 + 74] = np.where(want_at, at_pick, gc_pick)

    lut_ch = np.array(["A", "C", "G", "T"])
    seq = "".join(lut_ch[bases_idx].tolist())
    seqs = {"chrDemo": seq}
    win_ok = {"chrDemo": np.ones(L, dtype=bool)}
    win_ok["chrDemo"][:80] = False
    win_ok["chrDemo"][-80:] = False
    dy_by_c = {"chrDemo": dyads}

    # Plant 3 event sets (4 events per dyad region, thinned at 200 bp -> ~1,800 events each)
    def _sample_phased_events(phase_deg: float, amp: float) -> dict[str, np.ndarray]:
        w = 1.0 + amp * np.cos(2.0 * np.pi * F0 * offs_147 - np.radians(phase_deg))
        w = w / w.sum()
        ev = []
        for d0 in dyads.tolist():
            chosen = rng.choice(offs_147, size=3, replace=False, p=w)
            ev.extend((d0 + chosen).tolist())
        return {"chrDemo": np.asarray(ev, dtype=np.int64)}

    ev_out = _sample_phased_events(0.0, 0.45)
    ev_in = _sample_phased_events(180.0, 0.45)
    ev_null = {"chrDemo": rng.integers(100, L - 100, size=2500, dtype=np.int64)}

    sym = check_dyad_symmetry(seqs, dy_by_c, seed=seed)
    scan_out = run_mapfree_scan(seqs, ev_out, win_ok, mask_radius=5, n_perm=500, n_boot=300, seed=seed + 1)
    scan_in = run_mapfree_scan(seqs, ev_in, win_ok, mask_radius=5, n_perm=500, n_boot=300, seed=seed + 2)
    scan_null = run_mapfree_scan(seqs, ev_null, win_ok, mask_radius=5, n_perm=500, n_boot=300, seed=seed + 3)

    ov_out = run_dyad_overlay(seqs, dy_by_c, ev_out, win_ok, k_mer=3, n_perm=500, n_boot=300, seed=seed + 4)
    ov_in = run_dyad_overlay(seqs, dy_by_c, ev_in, win_ok, k_mer=3, n_perm=500, n_boot=300, seed=seed + 5)
    ov_null = run_dyad_overlay(seqs, dy_by_c, ev_null, win_ok, k_mer=3, n_perm=500, n_boot=300, seed=seed + 6)

    return {
        "mode": "synthetic_demo",
        "check_dyads": sym,
        "OUT_0deg": {"A1": scan_out["A1"], "A2": ov_out["A2"], "curve_r_obs": ov_out["curve_r_obs"]},
        "IN_180deg": {"A1": scan_in["A1"], "A2": ov_in["A2"], "curve_r_obs": ov_in["curve_r_obs"]},
        "Null_Control": {"A1": scan_null["A1"], "A2": ov_null["A2"], "curve_r_obs": ov_null["curve_r_obs"]},
    }
