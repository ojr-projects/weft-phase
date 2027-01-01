"""Wave-2 Arms W2-B (Interphase vs Mitosis Override) & W2-C (Splice Locking & Decoy Gate)."""
from __future__ import annotations

import argparse, concurrent.futures as cf, gc, json, math, multiprocessing as mp, os, sys, time
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
from collections import defaultdict
from pathlib import Path
from typing import Any
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
from scipy.stats import chi2, f as f_dist, norm

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.circular_queries import berger_iut_disk_tost, block_hotelling_t2_test, recompute_common_hole_field
from investigations.latent_nucleosome.conditional_fit import TileBatch, build_buffered_block_folds, build_tiles_from_chrom_field, fit_conditional_model, forward_tile_log_probs
from investigations.latent_nucleosome.coordinates import OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import project_sequence_field
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, check_path_allowed
from investigations.latent_nucleosome.oracles_and_nulls import DEFAULT_91_PERIODS_BP, _distant_gc_derangement
from investigations.tree_of_life.pos_lab.inference_bounds import fieller_phase_ci

CACHE_DIR, RESULTS_DIR = Path("/home/oliver/data/weft_phase_ext/latent_nucleosome_cache"), REPO_ROOT / "results" / "latent_nucleosome"
WAVE1_FIELD_JSON, EXPR_NPZ = RESULTS_DIR / "wave1_physical_field_benchmark.json", CACHE_DIR / "human_dev_gse296336_expr.npz"
HALO_BP, TILE_BP, PAD_BP, _FCTX = 28, 512, 256, {}
TIER_NAMES = ("Distal_Noncoding", "Silent_Genic", "Low_TPM_Genic", "Mid_TPM_Genic", "High_TPM_Genic")
_RC_ASCII = np.arange(256, dtype=np.uint8)
for _a, _b in ((ord("A"), ord("T")), (ord("C"), ord("G")), (ord("G"), ord("C")), (ord("T"), ord("A"))): _RC_ASCII[_a] = _b


def _revcomp(arr: np.ndarray) -> np.ndarray: return _RC_ASCII[arr[::-1]]

def _load_frozen_yeast_beta_r() -> float:
    d = json.loads(check_path_allowed(WAVE1_FIELD_JSON).read_text(encoding="utf-8"))
    val = float(d["yeast_saccer3_gse97290"]["model_ladder_oof"]["R_pure"]["fitted_beta_R"])
    if not math.isfinite(val) or val <= 0.0: raise ValueError(f"Invalid frozen yeast beta_R: {val!r}")
    return val

def _load_mitotic_chrom(ch: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV chromosome: {ch!r}")
    with np.load(check_path_allowed(CACHE_DIR / f"human_dev_mitotic_{ch}.npz"), allow_pickle=False) as z:
        return z["m_rep1_pos0"].astype(np.int64), z["m_rep1_weight"].astype(np.float64), z["m_rep2_pos0"].astype(np.int64), z["m_rep2_weight"].astype(np.float64)

def _load_dev_gene_spans_and_mane_exons(human_chroms: tuple[str, ...]) -> tuple[dict[str, list[tuple[int, int, int]]], list[tuple[str, int, int, int, int]], dict[str, Any]]:
    check_path_allowed(EXPR_NPZ); ch_set = frozenset(c for c in human_chroms if c in HUMAN_DEV_SET)
    gene_spans: dict[str, list[tuple[int, int, int]]] = {c: [] for c in ch_set}
    t_names = ("Silent", "Low_TPM", "Mid_TPM", "High_TPM"); tier_cnts = {k: 0 for k in t_names}
    with np.load(EXPR_NPZ, allow_pickle=False) as ez, np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False) as az:
        g_ch, g_s0, g_e0, g_tr = ez["gene_chrom"], ez["gene_start0"], ez["gene_end0"], ez["gene_expr_tier"]
        for i in range(int(g_ch.size)):
            ch = str(g_ch[i])
            if ch not in HUMAN_DEV_SET: continue
            tc = int(g_tr[i])
            if 0 <= tc <= 3: tier_cnts[t_names[tc]] += 1
            if ch in ch_set and 0 <= tc <= 3 and int(g_e0[i]) > int(g_s0[i]): gene_spans[ch].append((int(g_s0[i]), int(g_e0[i]), tc + 1))
        ex_ch, ex_s0, ex_e0, ex_st, ex_fr, ex_mn = az["exon_chrom"], az["exon_start0"], az["exon_end0"], az["exon_strand"], az["exon_frame"], az["exon_is_mane"]
        ex_ns, ex_dist = ez["exon_ns_count"], ez["exon_dist_tss_tes_bp"]
        mane_rows = [(str(ex_ch[i]), int(ex_s0[i]), int(ex_e0[i]), int(ex_st[i]), int(ex_fr[i])) for i in range(int(ex_ch.size)) if str(ex_ch[i]) in HUMAN_DEV_SET and str(ex_ch[i]) in ch_set and int(ex_mn[i]) == 1 and int(ex_ns[i]) > 0 and int(ex_dist[i]) > 500 and (int(ex_e0[i]) - int(ex_s0[i])) >= 154]
        cutoffs = [float(v) for v in ez["ns_tpm_tertile_cutoffs"].tolist()]
    mane_rows.sort()
    return gene_spans, mane_rows, {"expr_npz": str(EXPR_NPZ), "ns_tpm_tertile_cutoffs": cutoffs, "gene_tier_counts": tier_cnts, "n_mane_expressed_exons": len(mane_rows)}


# ---------------- Arm W2-B: Interphase vs Mitosis Transcriptional Override ----------------

def _plan_arm_b_chrom_tasks(human_chroms: tuple[str, ...], gene_spans: dict[str, list[tuple[int, int, int]]], smoke: bool) -> tuple[list[tuple[str, np.ndarray, list[str], np.ndarray]], dict[str, int]]:
    h_annot = np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False)
    cap_tier = 1_200 if smoke else 4_000
    raw_by_tier: dict[str, list[tuple[str, int, int]]] = {t: [] for t in TIER_NAMES}
    raw_counts = {t: 0 for t in TIER_NAMES}
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET: continue
        with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
            n = int(z["chrom_len"])
            hm, gpad = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool), np.unpackbits(h_annot[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool)
            ns1_p, ns1_w, ns2_p, ns2_w = z["rep1_pos0"], z["rep1_weight"], z["rep2_pos0"], z["rep2_weight"]
        m1_p, m1_w, m2_p, m2_w = _load_mitotic_chrom(ch)
        d_ns, d_m = np.zeros(n, dtype=np.float32), np.zeros(n, dtype=np.float32)
        np.add.at(d_ns, ns1_p, ns1_w); np.add.at(d_ns, ns2_p, ns2_w); np.add.at(d_m, m1_p, m1_w); np.add.at(d_m, m2_p, m2_w)
        tier_arr, ex_m = np.zeros(n, dtype=np.uint8), np.zeros(n, dtype=bool)
        for gs0, ge0, tc in gene_spans.get(ch, ()):
            lo, hi = max(0, gs0), min(n, ge0)
            if hi > lo: np.maximum(tier_arr[lo:hi], np.uint8(tc), out=tier_arr[lo:hi])
        sel_ex = h_annot["exon_chrom"] == ch
        for es0, ee0 in zip(h_annot["exon_start0"][sel_ex], h_annot["exon_end0"][sel_ex]): ex_m[int(es0) : int(ee0)] = True
        starts = np.arange(max(HALO_BP, 74), n - 74 - HALO_BP - TILE_BP + 1, TILE_BP, dtype=np.int64)
        s0, s_end = int(starts[0]), int(starts[0]) + starts.size * TILE_BP
        td_ns, td_m = d_ns[s0:s_end].reshape(starts.size, TILE_BP).sum(axis=1, dtype=np.float64), d_m[s0:s_end].reshape(starts.size, TILE_BP).sum(axis=1, dtype=np.float64)
        del d_ns, d_m
        tval, tgp = (~hm[s0:s_end]).reshape(starts.size, TILE_BP).sum(axis=1), gpad[s0:s_end].reshape(starts.size, TILE_BP).sum(axis=1)
        tmax_t, tex = tier_arr[s0:s_end].reshape(starts.size, TILE_BP).max(axis=1), ex_m[s0:s_end].reshape(starts.size, TILE_BP).sum(axis=1)
        ok = (td_ns >= 20.0) & (td_m >= 20.0) & (tval >= 128)
        for tname, m_arr in (("Distal_Noncoding", ok & (tgp == 0) & (tval >= 256)), ("Silent_Genic", ok & (tmax_t == 1)), ("Low_TPM_Genic", ok & (tmax_t == 2)), ("Mid_TPM_Genic", ok & (tmax_t == 3)), ("High_TPM_Genic", ok & (tmax_t == 4))):
            idx_t = np.flatnonzero(m_arr); raw_counts[tname] += int(idx_t.size)
            for ii in idx_t.tolist(): raw_by_tier[tname].append((ch, int(starts[ii]), int(tex[ii] > 0)))

    per_ch_sel: dict[str, list[tuple[int, str, int]]] = defaultdict(list)
    for tname in TIER_NAMES:
        rows = raw_by_tier[tname]
        if len(rows) > cap_tier:
            if tname == "High_TPM_Genic":
                ex_r, non_r = [r for r in rows if r[2] == 1], [r for r in rows if r[2] == 0]
                ex_k = ex_r if len(ex_r) <= cap_tier // 2 else [ex_r[i] for i in np.linspace(0, len(ex_r) - 1, cap_tier // 2, dtype=np.int64)]
                rem = cap_tier - len(ex_k)
                rows = ex_k + (non_r if len(non_r) <= rem else [non_r[i] for i in np.linspace(0, len(non_r) - 1, rem, dtype=np.int64)])
            else: rows = [rows[i] for i in np.linspace(0, len(rows) - 1, cap_tier, dtype=np.int64)]
        for ch, st, is_ex in rows: per_ch_sel[ch].append((st, tname, is_ex))
    tasks = []
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET or ch not in per_ch_sel: continue
        recs = sorted(per_ch_sel[ch], key=lambda x: x[0])
        tasks.append((ch, np.asarray([r[0] for r in recs], dtype=np.int64), [r[1] for r in recs], np.asarray([r[2] for r in recs], dtype=np.uint8)))
    return tasks, raw_counts

def _arm_b_chrom_worker(args: tuple[str, np.ndarray, list[str], np.ndarray]) -> dict[str, Any] | None:
    ch, all_starts, all_tiers, all_isex = args
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV chrom: {ch}")
    with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
        n, seq = int(z["chrom_len"]), z["seq_ascii"]
        hm = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool)
        ns1_p, ns1_w, ns2_p, ns2_w = z["rep1_pos0"].astype(np.int64), z["rep1_weight"].astype(np.float64), z["rep2_pos0"].astype(np.int64), z["rep2_weight"].astype(np.float64)
    m1_p, m1_w, m2_p, m2_w = _load_mitotic_chrom(ch)
    def _sort_pw(p: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if p.size > 1 and bool(np.any(p[1:] < p[:-1])):
            ord_i = np.argsort(p, kind="mergesort"); return p[ord_i], w[ord_i]
        return p, w
    ns1_p, ns1_w = _sort_pw(ns1_p, ns1_w); ns2_p, ns2_w = _sort_pw(ns2_p, ns2_w)
    m1_p, m1_w = _sort_pw(m1_p, m1_w); m2_p, m2_w = _sort_pw(m2_p, m2_w)
    kern = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP)
    clusters: list[tuple[int, int, list[int]]] = []
    for idx, s in enumerate(all_starts.tolist()):
        lo, hi = max(0, s - PAD_BP), min(n, s + TILE_BP + PAD_BP)
        if clusters and lo <= clusters[-1][1] + 2048 and (hi - clusters[-1][0]) <= 262_144:
            clusters[-1] = (clusters[-1][0], max(clusters[-1][1], hi), clusters[-1][2] + [idx])
        else: clusters.append((lo, hi, [idx]))
    ns_parts, m_parts, isex_parts, cn1_p, cn2_p, cm1_p, cm2_p, sh0_p = ([] for _ in range(8))
    offs = np.arange(TILE_BP, dtype=np.int64)
    for e0, e1, idxs in clusters:
        sl_len = e1 - e0; fld = project_sequence_field(seq[e0:e1], hard_mask=hm[e0:e1])
        c_st, c_tr, c_ix = all_starts[idxs], [all_tiers[i] for i in idxs], all_isex[idxs]
        def _slice_dense(pa: np.ndarray, wa: np.ndarray) -> np.ndarray:
            arr = np.zeros(sl_len, dtype=np.float32); a0, a1 = int(np.searchsorted(pa, e0)), int(np.searchsorted(pa, e1))
            if a1 > a0: np.add.at(arr, pa[a0:a1] - e0, wa[a0:a1])
            return arr
        ln1, ln2, lm1, lm2 = _slice_dense(ns1_p, ns1_w), _slice_dense(ns2_p, ns2_w), _slice_dense(m1_p, m1_w), _slice_dense(m2_p, m2_w)
        l_ns, l_m = ln1 + ln2, lm1 + lm2; p_ns_c, p_m_c = np.flatnonzero(l_ns > 0.0), np.flatnonzero(l_m > 0.0)
        tb_ns_r = build_tiles_from_chrom_field(ch, fld, p_ns_c, l_ns[p_ns_c], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=20.0, min_callable_centers=32, tile_starts_override=(c_st - e0), stratum=c_tr, kernel=kern)
        tb_m_r = build_tiles_from_chrom_field(ch, fld, p_m_c, l_m[p_m_c], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=20.0, min_callable_centers=32, tile_starts_override=(c_st - e0), stratum=c_tr, kernel=kern)
        if tb_ns_r is None or tb_m_r is None: continue
        common_rel, ins, im = np.intersect1d(tb_ns_r.starts_bp, tb_m_r.starts_bp, return_indices=True)
        if common_rel.size == 0: continue
        tnk, tmk, abs_s = tb_ns_r.subset(ins), tb_m_r.subset(im), common_rel + e0
        blks = [f"{ch}:{int(a) // 100_000}" for a in abs_s]
        ns_parts.append(TileBatch(chroms=tnk.chroms, starts_bp=abs_s, ends_bp=abs_s + TILE_BP, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=tnk.counts_y, X_B_ext=tnk.X_B_ext, re_z_ext=tnk.re_z_ext, im_z_ext=tnk.im_z_ext, exposure_ext=tnk.exposure_ext, block_ids=blks, strata=tnk.strata))
        m_parts.append(TileBatch(chroms=tmk.chroms, starts_bp=abs_s, ends_bp=abs_s + TILE_BP, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=tmk.counts_y, X_B_ext=tmk.X_B_ext, re_z_ext=tmk.re_z_ext, im_z_ext=tmk.im_z_ext, exposure_ext=tmk.exposure_ext, block_ids=blks, strata=tmk.strata))
        lkp = {int(s): int(x) for s, x in zip(c_st.tolist(), c_ix.tolist())}
        isex_parts.append(np.asarray([lkp[int(a)] for a in abs_s.tolist()], dtype=np.uint8))
        idx_r = common_rel[:, None] + offs[None, :]
        cn1_p.append(ln1[idx_r]); cn2_p.append(ln2[idx_r]); cm1_p.append(lm1[idx_r]); cm2_p.append(lm2[idx_r])
        if ch == "chr22":
            r0 = build_tiles_from_chrom_field(ch, fld, p_m_c + 1, l_m[p_m_c], tile_bp=TILE_BP, halo_bp=HALO_BP, min_tile_dyads=10.0, min_callable_centers=32, tile_starts_override=common_rel, stratum=tmk.strata, kernel=kern)
            if r0 is not None:
                a0 = r0.starts_bp + e0
                sh0_p.append(TileBatch(chroms=r0.chroms, starts_bp=a0, ends_bp=a0 + TILE_BP, tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=r0.counts_y, X_B_ext=r0.X_B_ext, re_z_ext=r0.re_z_ext, im_z_ext=r0.im_z_ext, exposure_ext=r0.exposure_ext, block_ids=[f"{ch}:{int(a) // 100_000}" for a in a0], strata=r0.strata))
    if not ns_parts: return None
    return {"tb_ns": TileBatch.concat(ns_parts), "tb_m": TileBatch.concat(m_parts), "isex": np.concatenate(isex_parts), "c_n1": np.concatenate(cn1_p, axis=0), "c_n2": np.concatenate(cn2_p, axis=0), "c_m1": np.concatenate(cm1_p, axis=0), "c_m2": np.concatenate(cm2_p, axis=0), "tb_sh0": TileBatch.concat(sh0_p) if sh0_p else None}

def _block_ratio_influence(delta_tile: np.ndarray, weights: np.ndarray, block_ids: np.ndarray) -> tuple[float, float, dict[str, float]]:
    uniq_b, inv_b = np.unique(block_ids, return_inverse=True); nb = uniq_b.size
    bd, bw = np.bincount(inv_b, weights=delta_tile, minlength=nb), np.bincount(inv_b, weights=weights, minlength=nb)
    tot_w = max(float(np.sum(bw)), 1e-15); mu = float(np.sum(bd) / tot_w); infl = (bd - mu * bw) / tot_w
    se = float(math.sqrt((nb / max(1.0, nb - 1.0)) * float(infl @ infl))) if nb >= 2 else 0.0
    return mu, se, {str(uniq_b[i]): float(infl[i]) for i in range(nb)}

def _block_diff_from_influences(mu_a: float, infl_a: dict[str, float], mu_b: float, infl_b: dict[str, float]) -> dict[str, Any]:
    keys = sorted(set(infl_a) | set(infl_b)); nb = len(keys)
    diffs = np.asarray([infl_a.get(k, 0.0) - infl_b.get(k, 0.0) for k in keys], dtype=np.float64)
    est = float(mu_a - mu_b); se = float(math.sqrt((nb / max(1.0, nb - 1.0)) * float(diffs @ diffs))) if nb >= 2 else 0.0
    z = est / se if se > 1e-15 else 0.0
    return {"estimate": est, "block_se": se, "z_score": z, "p_value_two_sided": float(2.0 * norm.sf(abs(z))), "ci95": [est - 1.959964 * se, est + 1.959964 * se], "n_union_blocks": nb}

def _js_divergence_rows(a: np.ndarray, b: np.ndarray, sigma: float = 1.0) -> np.ndarray:
    pa = gaussian_filter1d(a.astype(np.float64), sigma=sigma, axis=1, mode="nearest") + 1e-6
    pb = gaussian_filter1d(b.astype(np.float64), sigma=sigma, axis=1, mode="nearest") + 1e-6
    pa /= np.sum(pa, axis=1, keepdims=True); pb /= np.sum(pb, axis=1, keepdims=True); pm = 0.5 * (pa + pb)
    return 0.5 * np.sum(pa * np.log(pa / pm) + pb * np.log(pb / pm), axis=1)

def _w2b_fold_worker(args: tuple[str, int, bool]) -> dict[str, Any]:
    st_name, slot, fast_null = args
    tb, kern, folds, ybr = _FCTX[st_name], _FCTX["kern"], _FCTX["folds"], _FCTX["ybr"]
    if slot < 0:
        fb = fit_conditional_model(tb, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
        frp = fit_conditional_model(tb, kern, "R_pure", warm_start_B=fb, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
        fr2 = fit_conditional_model(tb, kern, "R_2df", warm_start_B=fb, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
        return {"st": st_name, "slot": -1, "beta_R": frp.beta_R, "beta_c": fr2.beta_c, "beta_s": fr2.beta_s}
    tr_i, te_i = folds[slot]; tr_b, te_b = tb.subset(tr_i), tb.subset(te_i)
    fb = fit_conditional_model(tr_b, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
    sb = forward_tile_log_probs(fb, te_b, "B", kern)
    szs = forward_tile_log_probs(np.concatenate([fb.theta_B, [ybr]]), te_b, "R_pure", kern, feature_mean_B=fb.feature_mean_B, feature_sd_B=fb.feature_sd_B)
    frp = fit_conditional_model(tr_b, kern, "R_pure", warm_start_B=fb, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
    srp = forward_tile_log_probs(frp, te_b, "R_pure", kern)
    if fast_null:
        return {"st": st_name, "slot": slot, "ob": sb.tile_ll_nats, "ozs": szs.tile_ll_nats, "orp": srp.tile_ll_nats, "or2": srp.tile_ll_nats, "pb": sb.probs_y, "pzs": szs.probs_y, "beta_R": frp.beta_R}
    fr2 = fit_conditional_model(tr_b, kern, "R_2df", warm_start_B=fb, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
    sr2 = forward_tile_log_probs(fr2, te_b, "R_2df", kern)
    return {"st": st_name, "slot": slot, "ob": sb.tile_ll_nats, "ozs": szs.tile_ll_nats, "orp": srp.tile_ll_nats, "or2": sr2.tile_ll_nats, "pb": sb.probs_y, "pzs": szs.probs_y, "beta_R": frp.beta_R}

def _eval_paired_tier_w2b(tb_ns: TileBatch, tb_m: TileBatch, c_n1: np.ndarray, c_n2: np.ndarray, c_m1: np.ndarray, c_m2: np.ndarray, kern: AssayKernel, yeast_beta_r: float, buf_bp: int, max_workers: int, fast_null: bool = False) -> tuple[dict[str, Any], dict[str, float], dict[str, float]]:
    folds = build_buffered_block_folds(tb_ns, n_folds=5, buffer_bp=buf_bp)
    n_t, n_obs = tb_ns.n_tiles, tb_ns.n_obs; res_st, oof_st = {}, {}
    phasor_y = np.exp(1j * OMEGA_10P3 * np.arange(n_obs, dtype=np.float64))
    _FCTX.clear(); _FCTX.update({"NS": tb_ns, "M": tb_m, "kern": kern, "folds": folds, "ybr": yeast_beta_r})
    slots = list(range(len(folds))) if fast_null else ([-1] + list(range(len(folds))))
    jobs = [(st, sl, fast_null) for st in ("NS", "M") for sl in slots]
    with cf.ProcessPoolExecutor(max_workers=min(4, max_workers), mp_context=mp.get_context("fork")) as pool:
        outs = list(pool.map(_w2b_fold_worker, jobs))
    _FCTX.clear()
    for st_name, tb in (("NS", tb_ns), ("M", tb_m)):
        ob, ozs, orp, or2 = (np.zeros(n_t) for _ in range(4)); pb, pzs = np.zeros((n_t, n_obs)), np.zeros((n_t, n_obs)); betas_rp = []
        full_rec = None
        for r in outs:
            if r["st"] != st_name: continue
            if r["slot"] < 0: full_rec = r
            else:
                te_i = folds[r["slot"]][1]
                ob[te_i], ozs[te_i], orp[te_i], or2[te_i], pb[te_i], pzs[te_i] = r["ob"], r["ozs"], r["orp"], r["or2"], r["pb"], r["pzs"]
                betas_rp.append(r["beta_R"])
        r1_b = pb @ phasor_y; dr1_p, dr1_o = (pzs @ phasor_y) - r1_b, ((tb.counts_y @ phasor_y) / tb.tile_totals) - r1_b
        u_p = np.where(np.abs(dr1_p) > 1e-15, dr1_p / np.maximum(np.abs(dr1_p), 1e-15), 1.0 + 0.0j)
        in_ph, abs_r1 = np.real(dr1_o * np.conj(u_p)), np.abs(dr1_o)
        mu_zs, se_zs, infl_zs = _block_ratio_influence(ozs - ob, tb.tile_totals, tb.block_ids)
        mu_rp, se_rp, infl_rp = _block_ratio_influence(orp - ob, tb.tile_totals, tb.block_ids)
        mu_r2, se_r2, _ = _block_ratio_influence(or2 - ob, tb.tile_totals, tb.block_ids)
        mu_ip, se_ip, infl_ip = _block_ratio_influence(in_ph * tb.tile_totals, tb.tile_totals, tb.block_ids)
        mu_ab, se_ab, _ = _block_ratio_influence(abs_r1, np.ones(n_t), tb.block_ids)
        se_b = float(np.std(betas_rp, ddof=1) * math.sqrt(max(1, len(betas_rp) - 1))) if len(betas_rp) >= 2 else 0.0
        b_f = float(full_rec["beta_R"]) if full_rec else float(np.mean(betas_rp))
        bc_f, bs_f = (float(full_rec["beta_c"]), float(full_rec["beta_s"])) if full_rec else (b_f, 0.0)
        res_st[st_name] = {"total_dyads": float(tb.total_dyads), "zero_shot_R_pure_delta_ll": mu_zs, "zero_shot_R_pure_se": se_zs, "zero_shot_R_pure_z": mu_zs / se_zs if se_zs > 1e-15 else 0.0, "fitted_R_pure_delta_ll": mu_rp, "fitted_R_pure_se": se_rp, "fitted_R_pure_z": mu_rp / se_rp if se_rp > 1e-15 else 0.0, "fitted_R_2df_delta_ll": mu_r2, "fitted_R_2df_se": se_r2, "fitted_beta_R": b_f, "fitted_beta_R_fold_se": se_b, "fold_beta_R": [float(v) for v in betas_rp], "r2df_beta_c": bc_f, "r2df_beta_s": bs_f, "r2df_phase_eff_rad": float(math.pi + math.atan2(bs_f, bc_f)), "in_phase_dr1_proj": mu_ip, "in_phase_dr1_se": se_ip, "abs_dr1_obs": mu_ab, "abs_dr1_obs_se": se_ab}
        oof_st[st_name] = {"infl_zs": infl_zs, "infl_rp": infl_rp, "infl_ip": infl_ip, "tile_zs": (ozs - ob) / tb.tile_totals, "abs_r1": abs_r1}

    p_zs = _block_diff_from_influences(res_st["M"]["zero_shot_R_pure_delta_ll"], oof_st["M"]["infl_zs"], res_st["NS"]["zero_shot_R_pure_delta_ll"], oof_st["NS"]["infl_zs"])
    p_rp = _block_diff_from_influences(res_st["M"]["fitted_R_pure_delta_ll"], oof_st["M"]["infl_rp"], res_st["NS"]["fitted_R_pure_delta_ll"], oof_st["NS"]["infl_rp"])
    eq_mu, eq_se, eq_infl = _block_ratio_influence(oof_st["M"]["tile_zs"] - oof_st["NS"]["tile_zs"], np.ones(n_t), tb_ns.block_ids)
    ip_diff = _block_diff_from_influences(res_st["M"]["in_phase_dr1_proj"], oof_st["M"]["infl_ip"], res_st["NS"]["in_phase_dr1_proj"], oof_st["NS"]["infl_ip"])
    ab_mu, ab_se, _ = _block_ratio_influence(oof_st["M"]["abs_r1"] - oof_st["NS"]["abs_r1"], np.ones(n_t), tb_ns.block_ids)
    f_db = np.asarray(res_st["M"]["fold_beta_R"]) - np.asarray(res_st["NS"]["fold_beta_R"])
    dbeta, dbeta_se = float(res_st["M"]["fitted_beta_R"] - res_st["NS"]["fitted_beta_R"]), float(np.std(f_db, ddof=1) * math.sqrt(max(1, f_db.size - 1))) if f_db.size >= 2 else 0.0
    ok_js = (np.sum(c_n1, axis=1) >= 8.0) & (np.sum(c_n2, axis=1) >= 8.0) & (np.sum(c_m1, axis=1) >= 8.0) & (np.sum(c_m2, axis=1) >= 8.0)
    if not fast_null and int(np.sum(ok_js)) >= 20:
        js_nm, js_n12, js_m12 = _js_divergence_rows(tb_ns.counts_y[ok_js], tb_m.counts_y[ok_js]), _js_divergence_rows(c_n1[ok_js], c_n2[ok_js]), _js_divergence_rows(c_m1[ok_js], c_m2[ok_js])
        js_xr, js_wr = 0.5 * (_js_divergence_rows(c_n1[ok_js], c_m1[ok_js]) + _js_divergence_rows(c_n2[ok_js], c_m2[ok_js])), 0.5 * (js_n12 + js_m12)
        ex_mu, ex_se, _ = _block_ratio_influence(js_xr - js_wr, np.ones(int(np.sum(ok_js))), tb_ns.block_ids[ok_js])
        js_s = {"n_tiles_all4reps_ge8": int(np.sum(ok_js)), "djs_pooled_NS_vs_M_nats": float(np.mean(js_nm)), "djs_rep_NS1_vs_NS2_nats": float(np.mean(js_n12)), "djs_rep_M1_vs_M2_nats": float(np.mean(js_m12)), "djs_cross_single_rep_nats": float(np.mean(js_xr)), "djs_excess_cross_minus_within_nats": ex_mu, "djs_excess_block_se": ex_se, "djs_excess_z": ex_mu / ex_se if ex_se > 1e-15 else 0.0, "djs_cross_to_within_ratio": float(np.mean(js_xr) / max(float(np.mean(js_wr)), 1e-12))}
    else: js_s = {"n_tiles_all4reps_ge8": int(np.sum(ok_js))}
    all_blks = sorted(set(oof_st["M"]["infl_zs"]) | set(oof_st["NS"]["infl_zs"]))
    p_zs_infl = {b: oof_st["M"]["infl_zs"].get(b, 0.0) - oof_st["NS"]["infl_zs"].get(b, 0.0) for b in all_blks}
    return {"n_tiles": n_t, "n_blocks": len(all_blks), "NS": res_st["NS"], "M": res_st["M"], "paired_zero_shot_delta_gain_M_minus_NS": p_zs, "paired_equal_tile_zero_shot_delta_gain_M_minus_NS": {"estimate": eq_mu, "block_se": eq_se, "z_score": eq_mu / eq_se if eq_se > 1e-15 else 0.0}, "paired_fitted_R_pure_delta_gain_M_minus_NS": p_rp, "coupling_shift_delta_beta_R_M_minus_NS": {"estimate": dbeta, "fold_se": dbeta_se, "z_score": dbeta / dbeta_se if dbeta_se > 1e-15 else 0.0}, "in_phase_dr1_shift_M_minus_NS": ip_diff, "abs_dr1_obs_shift_M_minus_NS": {"estimate": ab_mu, "block_se": ab_se, "z_score": ab_mu / ab_se if ab_se > 1e-15 else 0.0}, "jensen_shannon_divergence": js_s}, p_zs_infl, eq_infl

def run_arm_w2b(human_chroms: tuple[str, ...], gene_spans: dict[str, list[tuple[int, int, int]]], expr_meta: dict[str, Any], yeast_beta_r: float, max_workers: int, smoke: bool) -> dict[str, Any]:
    t0 = time.time(); tasks, raw_counts = _plan_arm_b_chrom_tasks(human_chroms, gene_spans, smoke)
    with cf.ProcessPoolExecutor(max_workers=min(2, max_workers), mp_context=mp.get_context("fork")) as pool:
        parts = [r for r in pool.map(_arm_b_chrom_worker, tasks) if r is not None]
    tb_ns_all, tb_m_all = TileBatch.concat([p["tb_ns"] for p in parts]), TileBatch.concat([p["tb_m"] for p in parts])
    isex_all = np.concatenate([p["isex"] for p in parts])
    c_n1, c_n2, c_m1, c_m2 = (np.concatenate([p[k] for p in parts], axis=0) for k in ("c_n1", "c_n2", "c_m1", "c_m2"))
    sh0_p = [p["tb_sh0"] for p in parts if p["tb_sh0"] is not None]; tb_m_sh0 = TileBatch.concat(sh0_p) if sh0_p else None
    del parts, sh0_p; gc.collect(); print(f"[W2-B] projected {tb_ns_all.n_tiles} paired tiles in {round(time.time() - t0, 1)}s", flush=True)
    kern, buf_bp = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=TILE_BP, halo_bp=HALO_BP), (50_000 if smoke else 100_000)
    tiers_out, infl_zs_m, infl_eq_m = {}, {}, {}
    for tn, mask in [(tn, tb_ns_all.strata == tn) for tn in TIER_NAMES] + [("High_TPM_Coding_Exon", (tb_ns_all.strata == "High_TPM_Genic") & (isex_all == 1))]:
        if int(np.sum(mask)) < 20: continue
        rt, iz, ie = _eval_paired_tier_w2b(tb_ns_all.subset(mask), tb_m_all.subset(mask), c_n1[mask], c_n2[mask], c_m1[mask], c_m2[mask], kern, yeast_beta_r, buf_bp, max_workers)
        tiers_out[tn], infl_zs_m[tn], infl_eq_m[tn] = rt, iz, ie
        print(f"[W2-B {tn}] n={rt['n_tiles']} NS_zs={1e3*rt['NS']['zero_shot_R_pure_delta_ll']:.2f} M_zs={1e3*rt['M']['zero_shot_R_pure_delta_ll']:.2f} dG={1e3*rt['paired_zero_shot_delta_gain_M_minus_NS']['estimate']:+.2f} dBeta={rt['coupling_shift_delta_beta_R_M_minus_NS']['estimate']:+.3f} t={round(time.time()-t0,1)}s", flush=True)

    did_out = {}
    for hk in ("High_TPM_Genic", "High_TPM_Coding_Exon"):
        for rk in ("Distal_Noncoding", "Silent_Genic"):
            if hk in tiers_out and rk in tiers_out:
                did_out[f"{hk}_minus_{rk}"] = {
                    "per_dyad_zero_shot_DiD": _block_diff_from_influences(tiers_out[hk]["paired_zero_shot_delta_gain_M_minus_NS"]["estimate"], infl_zs_m[hk], tiers_out[rk]["paired_zero_shot_delta_gain_M_minus_NS"]["estimate"], infl_zs_m[rk]),
                    "equal_tile_zero_shot_DiD": _block_diff_from_influences(tiers_out[hk]["paired_equal_tile_zero_shot_delta_gain_M_minus_NS"]["estimate"], infl_eq_m[hk], tiers_out[rk]["paired_equal_tile_zero_shot_delta_gain_M_minus_NS"]["estimate"], infl_eq_m[rk]),
                    "delta_beta_R_DiD": float(tiers_out[hk]["coupling_shift_delta_beta_R_M_minus_NS"]["estimate"] - tiers_out[rk]["coupling_shift_delta_beta_R_M_minus_NS"]["estimate"]),
                }
    rng, null_res, k_mat = np.random.default_rng(20270201), {}, kern.matrix_for_tile(TILE_BP, HALO_BP)[0]
    for tn in ("Distal_Noncoding", "High_TPM_Genic"):
        if tn not in tiers_out: continue
        mt = tb_ns_all.strata == tn; sns, sm = tb_ns_all.subset(mt), tb_m_all.subset(mt)
        if sns.n_tiles > 2_500: st_i = np.arange(0, sns.n_tiles, max(1, sns.n_tiles // 2_500)); sns, sm = sns.subset(st_i), sm.subset(st_i)
        don = _distant_gc_derangement(sns.chroms, sns.starts_bp, np.mean(sns.X_B_ext[:, HALO_BP : HALO_BP + TILE_BP, 0], axis=1), buf_bp, 3 if smoke else 5, rng)
        reach = (sns.exposure_ext @ k_mat.T) > 0.0; cns_s, cm_s = np.where(reach, sns.counts_y[don], 0.0), np.where(reach, sm.counts_y[don], 0.0)
        kp = (np.sum(cns_s, axis=1) >= 5.0) & (np.sum(cm_s, axis=1) >= 5.0)
        tbn_s = TileBatch(chroms=sns.chroms[kp], starts_bp=sns.starts_bp[kp], ends_bp=sns.ends_bp[kp], tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cns_s[kp], X_B_ext=sns.X_B_ext[kp], re_z_ext=sns.re_z_ext[kp], im_z_ext=sns.im_z_ext[kp], exposure_ext=sns.exposure_ext[kp], block_ids=sns.block_ids[kp], strata=sns.strata[kp])
        tbm_s = TileBatch(chroms=sm.chroms[kp], starts_bp=sm.starts_bp[kp], ends_bp=sm.ends_bp[kp], tile_bp=TILE_BP, halo_bp=HALO_BP, counts_y=cm_s[kp], X_B_ext=sm.X_B_ext[kp], re_z_ext=sm.re_z_ext[kp], im_z_ext=sm.im_z_ext[kp], exposure_ext=sm.exposure_ext[kp], block_ids=sm.block_ids[kp], strata=sm.strata[kp])
        zd = np.zeros((tbn_s.n_tiles, TILE_BP), dtype=np.float32)
        nr, niz, _ = _eval_paired_tier_w2b(tbn_s, tbm_s, zd, zd, zd, zd, kern, yeast_beta_r, buf_bp, max_workers, fast_null=True)
        null_res[tn] = {"NS_fitted_R_pure_delta_ll": nr["NS"]["fitted_R_pure_delta_ll"], "M_fitted_R_pure_delta_ll": nr["M"]["fitted_R_pure_delta_ll"], "NS_zs_delta_ll": nr["NS"]["zero_shot_R_pure_delta_ll"], "M_zs_delta_ll": nr["M"]["zero_shot_R_pure_delta_ll"], "paired_delta_gain": nr["paired_zero_shot_delta_gain_M_minus_NS"], "_infl": niz}
    null_did = _block_diff_from_influences(null_res["High_TPM_Genic"]["paired_delta_gain"]["estimate"], null_res["High_TPM_Genic"].pop("_infl"), null_res["Distal_Noncoding"]["paired_delta_gain"]["estimate"], null_res["Distal_Noncoding"].pop("_infl")) if ("High_TPM_Genic" in null_res and "Distal_Noncoding" in null_res) else {}
    for v in null_res.values(): v.pop("_infl", None)
    broken_sh0: dict[str, Any] = {}
    if tb_m_sh0 is not None and tb_m_sh0.n_tiles >= 20:
        if tb_m_sh0.n_tiles > 600: tb_m_sh0 = tb_m_sh0.subset(np.arange(0, tb_m_sh0.n_tiles, max(1, tb_m_sh0.n_tiles // 600))[:600])
        folds0 = build_buffered_block_folds(tb_m_sh0, n_folds=5, buffer_bp=50_000); ob0, oz0 = np.zeros(tb_m_sh0.n_tiles), np.zeros(tb_m_sh0.n_tiles)
        for tr_i, te_i in folds0:
            fb0 = fit_conditional_model(tb_m_sh0.subset(tr_i), kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
            ob0[te_i] = forward_tile_log_probs(fb0, tb_m_sh0.subset(te_i), "B", kern).tile_ll_nats
            oz0[te_i] = forward_tile_log_probs(np.concatenate([fb0.theta_B, [yeast_beta_r]]), tb_m_sh0.subset(te_i), "R_pure", kern, feature_mean_B=fb0.feature_mean_B, feature_sd_B=fb0.feature_sd_B).tile_ll_nats
        mu0, se0, _ = _block_ratio_influence(oz0 - ob0, tb_m_sh0.tile_totals, tb_m_sh0.block_ids)
        fb_f = fit_conditional_model(tb_m_sh0, kern, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=1)
        fr2_f = fit_conditional_model(tb_m_sh0, kern, "R_2df", warm_start_B=fb_f, ridge_l2=1e-4, n_fisher_steps=2, max_lbfgs_iter=1)
        broken_sh0 = {"chrom": "chr22", "n_tiles": tb_m_sh0.n_tiles, "zero_shot_R_pure_delta_ll": mu0, "zero_shot_R_pure_se": se0, "r2df_beta_c": fr2_f.beta_c, "r2df_beta_s": fr2_f.beta_s, "r2df_phase_delta_from_pi_rad": float(math.atan2(fr2_f.beta_s, fr2_f.beta_c)), "oracle_caught": bool(abs(math.atan2(fr2_f.beta_s, fr2_f.beta_c)) > 0.30)}
    return {"arm": "W2-B_Interphase_vs_Mitosis_Transcriptional_Override", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "frozen_yeast_beta_R": yeast_beta_r, "expression_staging": expr_meta, "raw_paired_tile_counts": raw_counts, "tiers": tiers_out, "difference_in_differences": did_out, "block_shift_null_ge100kb": {"by_tier": null_res, "null_DiD_High_minus_Noncoding": null_did}, "broken_unshifted_0bp_mitotic_oracle": broken_sh0, "elapsed_s": round(time.time() - t0, 2)}


# ---------------- Arm W2-C: 3'ss/5'ss Locking (C1) & Decoy Choice Gate (C2) ----------------

def _eval_phasor_block(c_net: np.ndarray, blks: np.ndarray, u_grid: np.ndarray, w_mat: np.ndarray, v_mat: np.ndarray, sigma_chem: float = 0.85) -> dict[str, Any]:
    ht = block_hotelling_t2_test(c_net, block_ids=blks)
    tost = berger_iut_disk_tost(ht["mean_re_im"], ht["block_cov_2x2"], delta_eq=0.025, df=float(ht["n_blocks"] - 1))
    amp = float(np.linalg.norm(ht["mean_re_im"]))
    sig_eff = float(math.sqrt(max(0.0, -2.0 * math.log(max(min(amp, 1.0), 1e-12)))) / OMEGA_10P3)
    diff_rows = (w_mat / np.maximum(np.sum(w_mat, axis=1, keepdims=True), 1e-12)) - (v_mat / np.maximum(np.sum(v_mat, axis=1, keepdims=True), 1.0))
    amp_91 = np.abs(np.mean(diff_rows @ np.exp(1j * (2.0 * math.pi / DEFAULT_91_PERIODS_BP)[:, None] * u_grid[None, :]).T, axis=0))
    pk_i = int(np.argmax(amp_91))
    return {"n_exons": int(c_net.size), "n_blocks": int(ht["n_blocks"]), "mean_re": float(ht["mean_re_im"][0]), "mean_im": float(ht["mean_re_im"][1]), "resultant_C": amp, "phase_rad": float(math.atan2(ht["mean_re_im"][1], ht["mean_re_im"][0])), "implied_total_jitter_sigma_bp": sig_eff, "implied_barrier_jitter_sigma_bp": float(math.sqrt(max(0.0, sig_eff * sig_eff - sigma_chem * sigma_chem))), "hotelling_t2": float(ht["t2_stat"]), "f_stat": float(ht["f_stat"]), "p_value": float(ht["p_value"]), "phase_identifiable": bool(ht["phase_identifiable"]), "disk_tost_0p025": {"delta_eq": tost.delta_eq, "p_tost": tost.p_tost, "equivalent_below_0p025": tost.equivalent_below_delta, "r_upper_95": tost.r_upper_95, "mde_80": tost.mde_80}, "period_scan_91": {"periods_bp": [round(float(p), 4) for p in DEFAULT_91_PERIODS_BP], "resultant_by_period": [round(float(a), 6) for a in amp_91], "peak_period_bp": float(DEFAULT_91_PERIODS_BP[pk_i]), "peak_resultant": float(amp_91[pk_i])}}

def _fit_cond_logit_core(x_mat: np.ndarray, set_starts: np.ndarray, set_counts: np.ndarray, block_ids: np.ndarray, l2: float = 1e-3) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    p_dim, win_x_sum = x_mat.shape[1], np.sum(x_mat[set_starts], axis=0)
    def _obj(beta: np.ndarray) -> tuple[float, np.ndarray]:
        eta = x_mat @ beta; mm = np.maximum.reduceat(eta, set_starts)
        ex = np.exp(eta - np.repeat(mm, set_counts)); se = np.add.reduceat(ex, set_starts); pr = ex / np.repeat(se, set_counts)
        return -float(np.sum(eta[set_starts] - (mm + np.log(se)))) + 0.5 * l2 * float(beta @ beta), (x_mat.T @ pr) - win_x_sum + l2 * beta
    beta = minimize(_obj, np.zeros(p_dim, dtype=np.float64), method="L-BFGS-B", jac=True, options={"maxiter": 80, "ftol": 1e-11}).x
    eta = x_mat @ beta; mm = np.maximum.reduceat(eta, set_starts); ex = np.exp(eta - np.repeat(mm, set_counts)); se = np.add.reduceat(ex, set_starts); pr = ex / np.repeat(se, set_counts)
    ll_i = eta[set_starts] - (mm + np.log(se))
    x_bar = np.add.reduceat(pr[:, None] * x_mat, set_starts, axis=0); scores = x_mat[set_starts] - x_bar
    x_c = x_mat - np.repeat(x_bar, set_counts, axis=0); hess = (x_c * pr[:, None]).T @ x_c + l2 * np.eye(p_dim)
    uniq_b, inv_b = np.unique(block_ids, return_inverse=True); nb = uniq_b.size
    g_blk = np.column_stack([np.bincount(inv_b, weights=scores[:, j], minlength=nb) for j in range(p_dim)])
    h_inv = np.linalg.solve(hess, np.eye(p_dim))
    return beta, h_inv @ ((nb / max(1.0, nb - 1.0)) * (g_blk.T @ g_blk)) @ h_inv, ll_i

def _score_pwm(motifs: np.ndarray, tr_w: np.ndarray, tr_d: np.ndarray) -> np.ndarray:
    l_m = motifs.shape[1]; cw, cd = np.ones((l_m, 4)), np.ones((l_m, 4))
    for pos in range(l_m):
        for b in range(4): cw[pos, b] += float(np.sum(motifs[tr_w, pos] == b)); cd[pos, b] += float(np.sum(motifs[tr_d, pos] == b))
    llr = np.log2((cw / np.sum(cw, axis=1, keepdims=True)) / (cd / np.sum(cd, axis=1, keepdims=True)))
    out = np.zeros(motifs.shape[0], dtype=np.float64)
    for pos in range(l_m):
        v = motifs[:, pos]; ok = v < 4; out[ok] += llr[pos, v[ok]]
    return out

def _eval_decoy_choice_sets(sets: list[dict[str, Any]], *, splice_kind: str, use_broken: bool = False, high_lev_only: bool = False, distant_null: bool = False, buf_bp: int = 100_000) -> dict[str, Any]:
    filt = []
    for s in sets:
        if high_lev_only:
            kd = [k for k in range(1, len(s["deltas"])) if 2.0 * abs(math.sin(math.pi * abs(s["deltas"][k]) / 10.3)) >= 1.2]
            if not kd: continue
            ik = [0] + kd
            filt.append({**s, "deltas": [s["deltas"][k] for k in ik], "gc": [s["gc"][k] for k in ik], "motifs": s["motifs"][ik], "z_hole": s["z_hole"][ik], "z_broken": s["z_broken"][ik]})
        else: filt.append(s)
    n_sets = len(filt)
    if n_sets < 20: return {"n_choice_sets": n_sets, "status": "INSUFFICIENT_SETS"}
    chroms, pos_arr, blks = np.asarray([s["chrom"] for s in filt], dtype=object), np.asarray([s["pos"] for s in filt], dtype=np.int64), np.asarray([s["block_id"] for s in filt], dtype=object)
    counts = np.asarray([len(s["deltas"]) for s in filt], dtype=np.int64); starts = np.concatenate(([0], np.cumsum(counts)[:-1]))
    set_of_c = np.repeat(np.arange(n_sets, dtype=np.int64), counts)
    pos_rel_l, up_most_l, dn_most_l = [], [], []
    for s in filt:
        da = np.asarray(s["deltas"], dtype=np.float64)
        pos_rel_l.append((da - float(np.mean(da))) / 25.0); up_most_l.append((da == float(np.min(da))).astype(np.float64)); dn_most_l.append((da == float(np.max(da))).astype(np.float64))
    pos_rel, up_most, dn_most = np.concatenate(pos_rel_l), np.concatenate(up_most_l), np.concatenate(dn_most_l)
    gcs, motifs = np.concatenate([np.asarray(s["gc"], dtype=np.float64) for s in filt]), np.concatenate([s["motifs"] for s in filt], axis=0)
    z_list = [s["z_broken" if use_broken else "z_hole"].copy() for s in filt]
    if distant_null:
        don = _distant_gc_derangement(chroms, pos_arr, np.asarray([s["gc"][0] for s in filt]), buf_bp, 4, np.random.default_rng(20270301 if splice_kind == "3ss" else 20270302))
        z_list = [z_list[di][0] * np.exp(1j * OMEGA_10P3 * np.asarray(filt[i]["deltas"], dtype=np.float64)) for i, di in enumerate(don.tolist())]
    z_all = np.concatenate(z_list); is_win = np.zeros(pos_rel.size, dtype=bool); is_win[starts] = True
    b_meta: dict[str, tuple[str, int]] = {}
    for i in range(n_sets):
        b = str(blks[i])
        if b not in b_meta or int(pos_arr[i]) < b_meta[b][1]: b_meta[b] = (str(chroms[i]), int(pos_arr[i]))
    s_blks = [b for b, _ in sorted(b_meta.items(), key=lambda kv: (kv[1][0], kv[1][1]))]
    k_f = min(5, max(2, len(s_blks))); f_sets: list[set[str]] = [set() for _ in range(k_f)]
    for ci, chnk in enumerate(np.array_split(np.arange(len(s_blks)), min(len(s_blks), 2 * k_f))):
        for bi in chnk: f_sets[ci % k_f].add(s_blks[int(bi)])
    def _build_xb(tr_w: np.ndarray, tr_d: np.ndarray) -> np.ndarray:
        pc = _score_pwm(motifs[:, -6:] if splice_kind == "3ss" else motifs, tr_w, tr_d)
        cols = [pc, _score_pwm(motifs[:, :-6], tr_w, tr_d)] if splice_kind == "3ss" else [pc]
        return np.column_stack(cols + [pos_rel, up_most, dn_most, gcs])
    oof_b, oof_r = np.zeros(n_sets), np.zeros(n_sets)
    for f_set in f_sets:
        te_s = np.array([str(b) in f_set for b in blks], dtype=bool); tr_s = ~te_s
        for ch in np.unique(chroms[te_s]):
            te_p, ci = pos_arr[te_s & (chroms == ch)], np.flatnonzero(tr_s & (chroms == ch))
            if ci.size: tr_s[ci[np.any(np.abs(pos_arr[ci][:, None] - te_p[None, :]) < buf_bp, axis=1)]] = False
        tr_c = tr_s[set_of_c]; raw_b = _build_xb(tr_c & is_win, tr_c & (~is_win))
        xb = (raw_b - np.mean(raw_b[tr_c], axis=0)) / np.maximum(np.std(raw_b[tr_c], axis=0), 1e-6)
        s_z = math.sqrt(max(float(np.mean(z_all[tr_c].real ** 2 + z_all[tr_c].imag ** 2)) * 0.5, 1e-12))
        xr = np.column_stack((xb, z_all.real / s_z, z_all.imag / s_z))
        tr_i, te_i = np.flatnonzero(tr_s), np.flatnonzero(te_s); tr_cnt, te_cnt = counts[tr_i], counts[te_i]
        tr_st, te_st = np.concatenate(([0], np.cumsum(tr_cnt)[:-1])), np.concatenate(([0], np.cumsum(te_cnt)[:-1]))
        tr_rw = np.concatenate([np.arange(starts[i], starts[i] + counts[i]) for i in tr_i.tolist()])
        te_rw = np.concatenate([np.arange(starts[i], starts[i] + counts[i]) for i in te_i.tolist()])
        bb, _, _ = _fit_cond_logit_core(xb[tr_rw], tr_st, tr_cnt, blks[tr_i]); br, _, _ = _fit_cond_logit_core(xr[tr_rw], tr_st, tr_cnt, blks[tr_i])
        for dst, xm, bv in ((oof_b, xb[te_rw], bb), (oof_r, xr[te_rw], br)):
            et = xm @ bv; mm = np.maximum.reduceat(et, te_st)
            dst[te_i] = et[te_st] - (mm + np.log(np.add.reduceat(np.exp(et - np.repeat(mm, te_cnt)), te_st)))
    raw_f = _build_xb(is_win, ~is_win); xb_f = (raw_f - np.mean(raw_f, axis=0)) / np.maximum(np.std(raw_f, axis=0), 1e-6)
    s_zf = math.sqrt(max(float(np.mean(z_all.real ** 2 + z_all.imag ** 2)) * 0.5, 1e-12))
    beta_f, cov_f, _ = _fit_cond_logit_core(np.column_stack((xb_f, z_all.real / s_zf, z_all.imag / s_zf)), starts, counts, blks)
    th2, cov2, nb_f = beta_f[-2:], cov_f[-2:, -2:], int(np.unique(blks).size)
    fiel = fieller_phase_ci(th2, cov2, df=float(nb_f - 1), alpha=0.05, method="hotelling")
    t2 = float(fiel.t2_stat); f_st = ((nb_f - 2.0) / (2.0 * (nb_f - 1.0))) * t2 if nb_f > 2 else 0.5 * t2
    p_2df = float(f_dist.sf(f_st, 2.0, float(nb_f - 2))) if nb_f > 2 else float(chi2.sf(t2, 2))
    tost = berger_iut_disk_tost(th2, cov2, delta_eq=math.log(1.05), df=float(nb_f - 1))
    dll_mu, dll_se, _ = _block_ratio_influence(oof_r - oof_b, np.ones(n_sets), blks)
    return {"n_choice_sets": n_sets, "n_total_candidates": int(pos_rel.size), "n_blocks": nb_f, "z_isotropic_sd": s_zf, "theta_re_std": float(th2[0]), "theta_im_std": float(th2[1]), "theta_norm_std": float(np.linalg.norm(th2)), "theta_re_raw": float(th2[0] / s_zf), "theta_im_raw": float(th2[1] / s_zf), "hotelling_t2": t2, "p_value_2df": p_2df, "phase_identifiable": bool(fiel.phase_identifiable), "oof_delta_ll_nats_per_set": dll_mu, "oof_delta_ll_block_se": dll_se, "oof_delta_ll_z": dll_mu / dll_se if dll_se > 1e-15 else 0.0, "disk_tost_log1p05": {"delta_eq": tost.delta_eq, "p_tost": tost.p_tost, "equivalent_below_5pct_odds": tost.equivalent_below_delta, "r_upper_95": tost.r_upper_95, "mde_80": tost.mde_80}}

def run_arm_w2c(human_chroms: tuple[str, ...], mane_rows: list[tuple[str, int, int, int, int]], smoke: bool) -> dict[str, Any]:
    t0 = time.time(); by_ch: dict[str, list[tuple[int, int, int, int]]] = defaultdict(list)
    for ch, s0, e0, ss, fr in mane_rows:
        if ch in HUMAN_DEV_SET: by_ch[ch].append((s0, e0, ss, fr))
    u_grid = np.arange(15, 136, dtype=np.float64); e_10p3 = np.exp(1j * OMEGA_10P3 * u_grid); prof_offs = np.arange(-150, 151, dtype=np.int64)
    profs, prof_cnt = {k: np.zeros(prof_offs.size) for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M")}, {k: np.zeros(prof_offs.size) for k in ("3ss", "5ss")}
    c1_st = {k: {"c_adj": [], "c_net": [], "c_sham": [], "blks": [], "w": [], "v": [], "sh_null": [[], [], []]} for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M")}
    decoy_sets: dict[str, list[dict[str, Any]]] = {"3ss": [], "5ss": []}
    n_tot_ex, n_c3, n_c5, rng = 0, 0, 0, np.random.default_rng(20270401)
    h_annot = np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False)
    for ch in human_chroms:
        if ch not in HUMAN_DEV_SET or ch not in by_ch: continue
        with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
            n, seq = int(z["chrom_len"]), z["seq_ascii"]
            hm, gpad = np.unpackbits(z["hard_mask_packed"])[:n].astype(bool), np.unpackbits(h_annot[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool)
            ns1_p, ns1_w, ns2_p, ns2_w = z["rep1_pos0"], z["rep1_weight"], z["rep2_pos0"], z["rep2_weight"]
        m1_p, m1_w, m2_p, m2_w = _load_mitotic_chrom(ch)
        d_ns, d_m = np.zeros(n, dtype=np.float32), np.zeros(n, dtype=np.float32)
        np.add.at(d_ns, ns1_p, ns1_w); np.add.at(d_ns, ns2_p, ns2_w); np.add.at(d_m, m1_p, m1_w); np.add.at(d_m, m2_p, m2_w)
        sp_all = np.flatnonzero((~hm) & (~gpad)); sp_all = sp_all[(sp_all >= 300) & (sp_all < n - 300)]
        sham_pool = sp_all[:: max(1, sp_all.size // 40_000)] if sp_all.size > 40_000 else sp_all
        for s0, e0, ss, _ in by_ch[ch]:
            if s0 < 200 or e0 + 200 >= n: continue
            n_tot_ex += 1
            if ss == 1:
                i3p, i5p, u3i, u5i = s0 + prof_offs, e0 + prof_offs, s0 + u_grid.astype(np.int64), (e0 - 1) - u_grid.astype(np.int64)
                w3s, w3h, w5s, w5h = seq[s0 - 160 : s0 + 161].copy(), hm[s0 - 160 : s0 + 161].copy(), seq[e0 - 160 : e0 + 161].copy(), hm[e0 - 160 : e0 + 161].copy()
            else:
                i3p, i5p, u3i, u5i = (e0 - 1) - prof_offs, (s0 - 1) - prof_offs, (e0 - 1) - u_grid.astype(np.int64), s0 + u_grid.astype(np.int64)
                w3s, w3h = _revcomp(seq[e0 - 161 : e0 + 160]), hm[e0 - 161 : e0 + 160][::-1].copy()
                w5s, w5h = _revcomp(seq[s0 - 161 : s0 + 160]), hm[s0 - 161 : s0 + 160][::-1].copy()
            c3, c5 = (w3s[158] == ord("A") and w3s[159] == ord("G")), (w5s[160] == ord("G") and w5s[161] == ord("T"))
            n_c3 += int(c3); n_c5 += int(c5)
            v3, v5 = (~hm[i3p]).astype(np.float64), (~hm[i5p]).astype(np.float64)
            profs["3ss_NS"] += d_ns[i3p] * v3; profs["3ss_M"] += d_m[i3p] * v3; prof_cnt["3ss"] += v3
            profs["5ss_NS"] += d_ns[i5p] * v5; profs["5ss_M"] += d_m[i5p] * v5; prof_cnt["5ss"] += v5
            sh_s = sham_pool[rng.integers(0, max(1, sham_pool.size), size=5)] if sham_pool.size >= 5 else np.array([max(200, s0 - 10_000)])
            for bl, ui in (("3ss", u3i), ("5ss", u5i)):
                vr = (~hm[ui]).astype(np.float64)
                if float(np.sum(vr)) < 60.0: continue
                csup = complex(np.dot(vr, e_10p3) / np.sum(vr))
                for sl, da in (("NS", d_ns), ("M", d_m)):
                    wr = da[ui].astype(np.float64) * vr
                    if float(np.sum(wr)) < 1.0: continue
                    cadj = complex(np.dot(wr, e_10p3) / np.sum(wr)) - csup
                    shv = [complex(np.dot(sw, e_10p3) / np.sum(sw)) - complex(np.dot(sv, e_10p3) / np.sum(sv)) for sha in sh_s.tolist() for su in (sha + u_grid.astype(np.int64),) for sv in ((~hm[su]).astype(np.float64),) for sw in (da[su].astype(np.float64) * sv,) if float(np.sum(sw)) >= 1.0 and float(np.sum(sv)) >= 60.0]
                    csh = complex(np.mean(shv)) if shv else 0.0j; sd = c1_st[f"{bl}_{sl}"]
                    sd["c_adj"].append(cadj); sd["c_sham"].append(csh); sd["c_net"].append(cadj - csh); sd["blks"].append(f"{ch}:{s0 // 100_000}"); sd["w"].append(wr); sd["v"].append(vr)
                    for ni, nsh in enumerate((150_000, 250_000, 350_000)):
                        for step_try in range(6):
                            nu = (ui + nsh + step_try * 1_024) % (n - 400) + 200
                            nv = (~hm[nu]).astype(np.float64); nw = da[nu].astype(np.float64) * nv
                            if float(np.sum(nw)) >= 1.0 and float(np.sum(nv)) >= 60.0:
                                sd["sh_null"][ni].append((complex(np.dot(nw, e_10p3) / np.sum(nw)) - complex(np.dot(nv, e_10p3) / np.sum(nv)), f"{ch}:{s0 // 100_000}")); break
            for kind, isc, ws, wh, pg in (("3ss", c3, w3s, w3h, s0 if ss == 1 else e0), ("5ss", c5, w5s, w5h, e0 if ss == 1 else s0)):
                if not isc: continue
                dds = [d for d in range(-25, 26) if abs(d) >= 3 and ((kind == "3ss" and ws[160 + d - 2] == ord("A") and ws[160 + d - 1] == ord("G")) or (kind == "5ss" and ws[160 + d] == ord("G") and ws[160 + d + 1] == ord("T")))]
                if not dds: continue
                ads = [0] + dds; cands = np.asarray([160 + d for d in ads], dtype=np.int64)
                cf_ok = recompute_common_hole_field(ws, [(int(c - 4), int(c + 5)) for c in cands.tolist()], candidate_centers=cands, hard_mask=wh, min_unmasked_bonds=72)
                if not bool(cf_ok.valid[0]) or int(np.sum(cf_ok.valid[1:])) == 0: continue
                br_hm = wh.copy()
                for c_d in cands[1:].tolist(): br_hm[max(0, c_d - 4) : min(ws.size, c_d + 5)] = True
                br_hm[154:166] = wh[154:166]
                fld_br = project_sequence_field(ws, hard_mask=br_hm, min_unmasked_bonds=72)
                kpi = [0] + [k for k in range(1, cands.size) if bool(cf_ok.valid[k]) and bool(fld_br.valid_center[cands[k]])]
                if len(kpi) < 2 or not bool(fld_br.valid_center[cands[0]]): continue
                ew = encode_dna_sequence(ws)
                decoy_sets[kind].append({"chrom": ch, "pos": int(pg), "block_id": f"{ch}:{int(pg) // 100_000}", "deltas": [int(ads[k]) for k in kpi], "gc": [float(cf_ok.X_B[k, 0]) for k in kpi], "motifs": np.stack([ew[cands[k] - 18 : cands[k] + 3] if kind == "3ss" else ew[cands[k] - 3 : cands[k] + 6] for k in kpi]), "z_hole": np.asarray([complex(float(cf_ok.re_z[k]), float(cf_ok.im_z[k])) for k in kpi], dtype=np.complex128), "z_broken": np.asarray([complex(float(fld_br.re_z[cands[k]]), float(fld_br.im_z[cands[k]])) for k in kpi], dtype=np.complex128)})  # type: ignore[index]

    c1_out = {}
    for k, sd in c1_st.items():
        if len(sd["c_net"]) < 20: continue
        blks = np.asarray(sd["blks"], dtype=object)
        ev = _eval_phasor_block(np.asarray(sd["c_net"]), blks, u_grid, np.asarray(sd["w"]), np.asarray(sd["v"]))
        ht_a, ht_s = block_hotelling_t2_test(np.asarray(sd["c_adj"]), block_ids=blks), block_hotelling_t2_test(np.asarray(sd["c_sham"]), block_ids=blks)
        ev["raw_support_adjusted_resultant_C"], ev["raw_support_adjusted_p_value"] = float(np.linalg.norm(ht_a["mean_re_im"])), float(ht_a["p_value"])
        ev["interior_sham_baseline_resultant_C"], ev["interior_sham_baseline_p_value"] = float(np.linalg.norm(ht_s["mean_re_im"])), float(ht_s["p_value"])
        ev["block_shifted_null_ge100kb"] = [{"n_exons": len(nr), "resultant_C": float(np.linalg.norm(htn["mean_re_im"])), "t2": float(htn["t2_stat"]), "p_value": float(htn["p_value"])} for nr in sd["sh_null"] if len(nr) >= 20 for htn in (block_hotelling_t2_test(np.asarray([x[0] for x in nr]), block_ids=np.asarray([x[1] for x in nr], dtype=object)),)]
        c1_out[k] = ev; print(f"[W2-C1 {k}] n={ev['n_exons']} |C|={ev['resultant_C']:.4f} p={ev['p_value']:.3g} tost_eq={ev['disk_tost_0p025']['equivalent_below_0p025']}", flush=True)
    buf_c, c2_out = (50_000 if smoke else 100_000), {}
    for kind in ("3ss", "5ss"):
        sl = decoy_sets[kind]
        c2_out[kind] = {"all_decoys_3_to_25bp": _eval_decoy_choice_sets(sl, splice_kind=kind, buf_bp=buf_c), "high_leverage_L_ge_1p2": _eval_decoy_choice_sets(sl, splice_kind=kind, high_lev_only=True, buf_bp=buf_c), "distant_block_null_ge100kb": _eval_decoy_choice_sets(sl, splice_kind=kind, distant_null=True, buf_bp=buf_c), "broken_unmasked_winner_oracle": _eval_decoy_choice_sets(sl, splice_kind=kind, use_broken=True, buf_bp=buf_c)}
        ar, br = c2_out[kind]["all_decoys_3_to_25bp"], c2_out[kind]["broken_unmasked_winner_oracle"]
        print(f"[W2-C2 {kind}] n={ar.get('n_choice_sets', 0)} |th|={ar.get('theta_norm_std', 0):.4f} p={ar.get('p_value_2df', 1):.3g} tost={ar.get('disk_tost_log1p05', {}).get('equivalent_below_5pct_odds')} oracle_t2={br.get('hotelling_t2', 0):.1f} oracle_z={br.get('oof_delta_ll_z', 0):.1f}", flush=True)
    coarse = {"offsets_bp": [int(x) for x in prof_offs], **{f"{k}_mean_dyads_per_exon": [round(float(v), 6) for v in profs[k] / np.maximum(prof_cnt[k[:3]], 1.0)] for k in ("3ss_NS", "3ss_M", "5ss_NS", "5ss_M")}}
    return {"arm": "W2-C_Splice_Boundary_Locking_and_Local_Decoy_Gate", "mode": "SMOKE_1CHR" if smoke else "FULL_DEV", "cohort_summary": {"n_mane_expressed_internal_exons_ge154_gt500bp_tss_tes": n_tot_ex, "canonical_3ss_AG_frac": n_c3 / max(1, n_tot_ex), "canonical_5ss_GT_frac": n_c5 / max(1, n_tot_ex)}, "coarse_translational_profiles": coarse, "test_c1_subturn_boundary_locking": c1_out, "test_c2_local_decoy_choice_gate": c2_out, "elapsed_s": round(time.time() - t0, 2)}


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Wave-2 Arms W2-B & W2-C on strictly DEV hg38.")
    ap.add_argument("--smoke", action="store_true"); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--out-suffix", type=str, default="")
    args = ap.parse_args(); guard = SplitGuard(); guard.check_path_allowed(CACHE_DIR); guard.check_path_allowed(RESULTS_DIR); RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    h_chroms = ("chr22",) if args.smoke else HUMAN_DEV_CHROMS
    for ch in h_chroms: guard.assert_dev_chrom("hg38", ch)
    suf, mw = (args.out_suffix or ("_smoke" if args.smoke else "")), min(4, max(1, int(args.workers)))
    yeast_beta_r = _load_frozen_yeast_beta_r()
    gene_spans, mane_rows, expr_meta = _load_dev_gene_spans_and_mane_exons(h_chroms)
    print(f"[W2-BC] loaded DEV expr ({expr_meta['gene_tier_counts']}), {len(mane_rows)} MANE exons, yeast_beta_R={yeast_beta_r:.4f}", flush=True)
    res_b = run_arm_w2b(h_chroms, gene_spans, expr_meta, yeast_beta_r, mw, args.smoke)
    check_path_allowed(RESULTS_DIR / f"wave2_arm_b_mitotic_override{suf}.json").write_text(json.dumps(res_b, indent=2), encoding="utf-8")
    del gene_spans; gc.collect()
    res_c = run_arm_w2c(h_chroms, mane_rows, args.smoke)
    check_path_allowed(RESULTS_DIR / f"wave2_arm_c_splice_locking_gate{suf}.json").write_text(json.dumps(res_c, indent=2), encoding="utf-8")
    print(f"[W2-BC] complete: W2-B={res_b['elapsed_s']}s, W2-C={res_c['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
