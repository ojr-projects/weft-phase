#!/usr/bin/env python3
"""Path B Follow-Up 2 (DEV Only): Independent Human PRO-seq (GSE144786, DLD-1) & Chromatin-Origin Diagnostics.

Strictly DEV chromosomes only; VAL_DEV and VAULT_FINAL remain sealed and untouched.
Tests:
1. Whether Exploratory Endpoint E replicates in an independent lab & cell line (Shilatifard lab,
   GSE144786 DLD-1 Parental_0h & NELFC_AID_0h PRO-seq) under the exact mr=20 Real - TxCtrl pipeline.
2. Direct Chromatin-Origin Diagnostics across BOTH GSE89230 (K562) and GSE144786 (DLD-1):
   (a) Strand-oriented physical HeLa GSE296340 dyad overlay r(d) = O(d)/E_txctrl(d), d in [-73, +73]
   (b) Dyad-proximal (<=73 bp) vs dyad-distal (>150 bp) Q1 stratification & compare_pair
   (c) Strand-oriented active-site sequence composition profile [-30, +30] vs mr=20 mask radius
"""
from __future__ import annotations

import argparse
import gc
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import DEV_CHROMS, is_held_out, is_vault_final
from data_loaders import FastChainLiftOverSplit, load_hg38_split_and_masks
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_np_load
from investigations.corduroy_valdev_runner import (
    GTF_PATH,
    STAGE2B_CACHE,
    STAGED_DIR,
    TMPL_PATH,
    _load_gencode_features_and_genebody,
    _load_staged_tsv_split,
    _outer_phi_15_65,
    _sample_tx_ctrl,
)
from investigations.stage_corduroy_split_assets import _load_gencode_tss_tes_split

RAW_DIR = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_raw")
RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"
OUT_JSON = RES_DIR / "pass22_proseq_independent_dev.json"
CHAIN_PATH = REPO_ROOT / "data" / "ref" / "hg19ToHg38.over.chain.gz"

LIBS_GSE144786 = {
    "DLD1_Parental_0h": (
        RAW_DIR / "GSM4296321_PRO-seq-08-Parental-0h.plus.bw",
        RAW_DIR / "GSM4296321_PRO-seq-08-Parental-0h.minus.bw",
    ),
    "DLD1_NELFC_0h": (
        RAW_DIR / "GSM4296314_PRO-seq-01-NELFC-AID-0h.plus.bw",
        RAW_DIR / "GSM4296314_PRO-seq-01-NELFC-AID-0h.minus.bw",
    ),
}
LIBS_GSE89230 = {
    "K562_NHS": (
        RAW_DIR / "GSE89230_Normalized_PRO-seq_K562_combined_replicates_NHS_plusStrand.bigWig",
        RAW_DIR / "GSE89230_Normalized_PRO-seq_K562_combined_replicates_NHS_minusStrand.bigWig",
    ),
    "K562_HS30": (
        RAW_DIR / "GSE89230_Normalized_PRO-seq_K562_combined_replicates_HS30_plusStrand.bigWig",
        RAW_DIR / "GSE89230_Normalized_PRO-seq_K562_combined_replicates_HS30_minusStrand.bigWig",
    ),
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def inspect_chr22_resolution() -> dict:
    """Audit interval widths, abs(val) quantiles, and sense/antisense gene-body orientation on DEV chr22."""
    # Unambiguous hg19 protein-coding gene-body strands on chr22? Check via hg38 DEV liftOver & GENCODE!
    lo = FastChainLiftOverSplit(CHAIN_PATH, split="DEV")
    hg38_seqs, _, win147_ok = load_hg38_split_and_masks("DEV")
    win501_22 = corduroy.expand_win147_to_win501(win147_ok["chr22"].astype(np.uint8))
    _, _, gb_masks = _load_gencode_features_and_genebody(("chr22",), {"chr22": win501_22})
    gb_plus_only = gb_masks[1]["chr22"] & (~gb_masks[-1]["chr22"])
    gb_minus_only = gb_masks[-1]["chr22"] & (~gb_masks[1]["chr22"])

    summary = {}
    for lib_name, (fp_p, fp_m) in {**LIBS_GSE89230, **LIBS_GSE144786}.items():
        lib_info = {}
        sense_hits = 0
        anti_hits = 0
        all_le4_av = []
        for s_lbl, fp, s_val in [("plus", fp_p, 1), ("minus", fp_m, -1)]:
            bw = pyBigWig.open(str(fp))
            ints = bw.intervals("chr22") or []
            bw.close()
            w = np.asarray([e - s for s, e, _ in ints], dtype=np.int64)
            vals = np.asarray([v for _, _, v in ints], dtype=np.float64)
            le4 = w <= 4
            av_le4 = np.abs(vals[le4])
            all_le4_av.append(av_le4)
            qs = [0.50, 0.75, 0.80, 0.85, 0.90, 0.95, 0.99]
            q_map = {f"p{int(q*100)}": float(np.quantile(av_le4, q)) for q in qs} if av_le4.size else {}
            # Lift top quartile & test sense vs antisense gene-body enrichment
            thr75 = float(np.quantile(av_le4, 0.75)) if av_le4.size else 0.0
            pts = np.asarray([s if (e - s == 1) else ((s + e) // 2) for (s, e, val) in ints if (e - s <= 4) and abs(val) >= thr75], dtype=np.int64)
            ok, q_ci, q_pos = lo.lift_batch("chr22", pts)
            idx22 = lo.c_to_i["chr22"]
            m22 = ok & (q_ci == idx22)
            pos38 = q_pos[m22]
            pos38 = pos38[(pos38 >= 252) & (pos38 < len(hg38_seqs["chr22"]) - 252)]
            if s_val > 0:
                sense_hits += int(np.sum(gb_plus_only[pos38]))
                anti_hits += int(np.sum(gb_minus_only[pos38]))
            else:
                sense_hits += int(np.sum(gb_minus_only[pos38]))
                anti_hits += int(np.sum(gb_plus_only[pos38]))
            lib_info[s_lbl] = {
                "n_intervals": int(len(ints)),
                "frac_1bp": float(np.mean(w == 1)) if w.size else 0.0,
                "frac_le4bp": float(np.mean(le4)) if w.size else 0.0,
                "max_width": int(w.max()) if w.size else 0,
                "val_min": float(vals.min()) if vals.size else 0.0,
                "val_max": float(vals.max()) if vals.size else 0.0,
                "frac_ge_2": float(np.mean(av_le4 >= 2.0)) if av_le4.size else 0.0,
                "quantiles_abs_le4": q_map,
            }
        comb_av = np.concatenate(all_le4_av)
        lib_info["combined_quantiles_abs_le4"] = {f"p{q}": float(np.quantile(comb_av, q / 100.0)) for q in (50, 75, 80, 85, 90, 95, 99)}
        lib_info["combined_frac_ge_2"] = float(np.mean(comb_av >= 2.0))
        lib_info["chr22_sense_to_antisense_ratio_p75"] = float(sense_hits / max(1, anti_hits))
        lib_info["chr22_sense_hits_p75"] = int(sense_hits)
        lib_info["chr22_antisense_hits_p75"] = int(anti_hits)
        summary[lib_name] = lib_info
        print(
            f"  [chr22] {lib_name}: 1bp={lib_info['plus']['frac_1bp']:.3f}/{lib_info['minus']['frac_1bp']:.3f}, "
            f"<=4bp={lib_info['plus']['frac_le4bp']:.3f}/{lib_info['minus']['frac_le4bp']:.3f}, "
            f"sense/anti={sense_hits}/{anti_hits} ({lib_info['chr22_sense_to_antisense_ratio_p75']:.2f}x), "
            f"p50/75/90={lib_info['combined_quantiles_abs_le4']['p50']:.3f}/{lib_info['combined_quantiles_abs_le4']['p75']:.3f}/{lib_info['combined_quantiles_abs_le4']['p90']:.3f}",
            flush=True,
        )
    return summary


def stage_gse144786_dev(
    target_chroms: tuple[str, ...],
    hg38_seqs: dict[str, str],
    win501: dict[str, np.ndarray],
    read_tiers: tuple[int, ...] = (1, 2, 3),
) -> tuple[dict[str, dict[int, tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray]]]], dict]:
    """Stage GSE144786 DLD-1 DEV sites at discrete read-multiplicity tiers (>=1, >=2 primary, >=3 reads)."""
    target_set = set(target_chroms)
    lo = FastChainLiftOverSplit(CHAIN_PATH, split="DEV")
    tx_s0, tx_e0, tx_tss, tx_st = _load_gencode_tss_tes_split("DEV", target_chroms)

    staged: dict[str, dict[int, tuple]] = {}
    thr_info: dict[str, dict] = {}
    for lib_name, (fp_p, fp_m) in LIBS_GSE144786.items():
        # Pass 1: collect chr-level intervals (<=4 bp, nonzero) strictly on DEV chroms
        vals_sample = []
        raw_p_all = {c: [] for c in target_chroms}
        raw_s_all = {c: [] for c in target_chroms}
        raw_v_all = {c: [] for c in target_chroms}
        for fp, s_val in ((fp_p, 1), (fp_m, -1)):
            bw = pyBigWig.open(str(fp))
            ch = bw.chroms()
            for c in target_chroms:
                if is_vault_final("human", c) or is_held_out("human", c) or c not in target_set:  # VERY FIRST GUARD
                    continue
                if c not in ch:
                    continue
                ints = bw.intervals(c)
                if not ints:
                    continue
                ps, avs = [], []
                for s, e, val in ints:
                    av = abs(val)
                    if (e - s <= 4) and av > 0.0:
                        ps.append(s if (e - s == 1) else ((s + e) // 2))
                        avs.append(av)
                if ps:
                    arr_p = np.asarray(ps, dtype=np.int64)
                    arr_v = np.asarray(avs, dtype=np.float64)
                    raw_p_all[c].append(arr_p)
                    raw_s_all[c].append(np.full(arr_p.size, s_val, dtype=np.int8))
                    raw_v_all[c].append(arr_v)
                    vals_sample.append(arr_v)
            bw.close()

        comb_v = np.concatenate(vals_sample)
        unit_1read = float(np.min(comb_v))
        tier_cutoffs = {k: (k - 0.5) * unit_1read for k in read_tiers}
        tier_fracs = {f"ge{k}_frac": float(np.mean(comb_v >= tier_cutoffs[k])) for k in read_tiers}
        del comb_v, vals_sample
        thr_info[lib_name] = {
            "plus_sha256": _sha256(fp_p),
            "minus_sha256": _sha256(fp_m),
            "plus_bytes": int(fp_p.stat().st_size),
            "minus_bytes": int(fp_m.stat().st_size),
            "unit_1read": unit_1read,
            "tier_cutoffs_abs": tier_cutoffs,
            "tier_survival_fracs": tier_fracs,
        }
        print(f"  [{lib_name}] unit_1read={unit_1read:.5f}, cutoffs={tier_cutoffs}, survival={tier_fracs}", flush=True)

        # Lift all nonzero <=4bp intervals once, then threshold at each quantile!
        by_p = {c: [] for c in target_chroms}
        by_s = {c: [] for c in target_chroms}
        by_v = {c: [] for c in target_chroms}
        for c in target_chroms:
            if not raw_p_all[c]:
                continue
            arr_p = np.concatenate(raw_p_all[c])
            arr_s = np.concatenate(raw_s_all[c])
            arr_v = np.concatenate(raw_v_all[c])
            ok, q_ci, q_pos = lo.lift_batch(c, arr_p)
            if not np.any(ok):
                continue
            q_ci, q_pos, arr_s, arr_v = q_ci[ok], q_pos[ok], arr_s[ok], arr_v[ok]
            for ti, tc in enumerate(lo.chrom_list):
                if is_vault_final("human", tc) or tc not in target_set:  # VERY FIRST GUARD
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_p[tc].append(q_pos[m])
                    by_s[tc].append(arr_s[m])
                    by_v[tc].append(arr_v[m])
        del raw_p_all, raw_s_all, raw_v_all
        gc.collect()

        # Filter hg38 bounds + win501 + sort ONCE
        all_p, all_s, all_v = {}, {}, {}
        for c in target_chroms:
            if not by_p[c]:
                all_p[c] = np.empty(0, dtype=np.int64)
                all_s[c] = np.empty(0, dtype=np.int8)
                all_v[c] = np.empty(0, dtype=np.float64)
                continue
            pa = np.concatenate(by_p[c])
            sa = np.concatenate(by_s[c])
            va = np.concatenate(by_v[c])
            l_c = len(hg38_seqs[c])
            valid = (pa >= 252) & (pa < l_c - 252)
            pa, sa, va = pa[valid], sa[valid], va[valid]
            wm = win501[c][pa]
            pa, sa, va = pa[wm], sa[wm], va[wm]
            oi = np.argsort(pa)
            all_p[c], all_s[c], all_v[c] = pa[oi], sa[oi], va[oi]
        del by_p, by_s, by_v
        gc.collect()

        # Precompute Paused / Elongating gene-body flags on sorted all_p[c]
        is_p_map, is_e_map = {}, {}
        for c in target_chroms:
            pa, sa = all_p[c], all_s[c]
            ts0, te0, tss, tst = tx_s0[c], tx_e0[c], tx_tss[c], tx_st[c]
            is_p = np.zeros(pa.size, dtype=bool)
            is_e = np.zeros(pa.size, dtype=bool)
            if pa.size > 0 and tss.size > 0:
                for idx_tx in range(tss.size):
                    s0, e0, st_tx, ts = int(ts0[idx_tx]), int(te0[idx_tx]), int(tst[idx_tx]), int(tss[idx_tx])
                    lo_i = int(np.searchsorted(pa, s0 - 100, side="left"))
                    hi_i = int(np.searchsorted(pa, e0 + 100, side="right"))
                    if hi_i <= lo_i:
                        continue
                    sub_p = pa[lo_i:hi_i]
                    sub_s = sa[lo_i:hi_i]
                    rel = (sub_p - ts) if st_tx > 0 else (ts - sub_p)
                    same = sub_s == st_tx
                    is_p[lo_i:hi_i] |= same & (rel >= 15) & (rel <= 100)
                    is_e[lo_i:hi_i] |= same & (rel >= 1000) & (sub_p >= s0 + 500) & (sub_p <= e0 - 500)
            is_p_map[c] = is_p
            is_e_map[c] = is_e & (~is_p)

        staged[lib_name] = {}
        for tier_k in read_tiers:
            cut = tier_cutoffs[tier_k]
            el_p, el_s, pa_p, pa_s = {}, {}, {}, {}
            n_el = n_pa = 0
            for c in target_chroms:
                km = all_v[c] >= cut
                me = km & is_e_map[c]
                mp = km & is_p_map[c]
                el_p[c], el_s[c] = all_p[c][me], all_s[c][me]
                pa_p[c], pa_s[c] = all_p[c][mp], all_s[c][mp]
                n_el += int(el_p[c].size)
                n_pa += int(pa_p[c].size)
            staged[lib_name][tier_k] = (el_p, el_s, pa_p, pa_s)
            thr_info[lib_name][f"n_sites_ge{tier_k}"] = {"elongating": n_el, "paused": n_pa}
            print(f"    [{lib_name} >={tier_k} reads] Elongating={n_el:,}, Paused={n_pa:,}", flush=True)
    return staged, thr_info


def _eval_endpoint_e_arm(
    idx: corduroy.TranslationalIndex,
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    gb_masks: dict[int, dict[str, np.ndarray]],
    tmpl: list[float],
    chroms: tuple[str, ...],
    rng_tx: np.random.Generator,
    mask_radius: int = 20,
    run_full: bool = True,
) -> dict:
    sc_real = idx.scan(
        pd_a, strands_by_c=sd_a, template=tmpl,
        mask_radius=mask_radius, thin_bp=200, max_events=150_000, k_twins=8,
        n_perm=999 if run_full else 199, n_boot=200, seed=42,
    )
    phi_orig = _outer_phi_15_65(sc_real)
    q1_r = sc_real["q1"]
    res = {
        "n_matched_real": int(sc_real["n_matched_pairs"]),
        "q1_p_coh_cmf": q1_r["p_coh_core_minus_flank"],
        "q1_coh_on_minus_sb": q1_r["coh_on_minus_sb_core"],
        "phi_outer_15_65_deg": phi_orig,
    }
    if run_full:
        tx_p, tx_s = _sample_tx_ctrl(pd_a, sd_a, gb_masks, chroms, rng_tx)
        sc_flip = idx.scan(
            pd_a, strands_by_c={c: (-sd_a[c]).astype(np.int8) for c in chroms}, template=tmpl,
            mask_radius=mask_radius, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
        )
        sc_ctrl = idx.scan(
            tx_p, strands_by_c=tx_s, template=tmpl,
            mask_radius=mask_radius, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
        )
        cmp_tx = idx.compare_pair(
            pd_a, tx_p, strands_a=sd_a, strands_b=tx_s, template=tmpl,
            mask_radius=mask_radius, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
        )
        phi_flip = _outer_phi_15_65(sc_flip)
        d_tx = cmp_tx["p_coh_cmf_diff"]
        arm_pass = bool(
            q1_r["p_coh_core_minus_flank"]["estimate"] > 0.0
            and q1_r["p_coh_core_minus_flank"]["p_two_sided"] <= 0.01
            and q1_r["coh_on_minus_sb_core"]["estimate"] > 0.0
            and q1_r["coh_on_minus_sb_core"]["p_two_sided"] <= 0.01
            and (-90.0 <= phi_orig <= -35.0)
            and (35.0 <= phi_flip <= 90.0)
            and d_tx["estimate"] > 0.0
            and d_tx["ci95"][0] > 0.0
            and d_tx["p_two_sided"] <= 0.01
        )
        res.update({
            "n_matched_tx_ctrl": int(sc_ctrl["n_matched_pairs"]),
            "phi_outer_15_65_flipped_deg": phi_flip,
            "tx_ctrl_p_coh_cmf": sc_ctrl["q1"]["p_coh_core_minus_flank"],
            "real_minus_tx_ctrl_compare_pair": d_tx,
            "exploratory_pass": arm_pass,
        })
    return res


def _dyad_overlay_diagnostic(
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    gse29_dyads: dict[str, np.ndarray],
    gb_masks: dict[int, dict[str, np.ndarray]],
    chroms: tuple[str, ...],
    rng: np.random.Generator,
) -> dict:
    """Strand-oriented A2-style overlay of elongating Pol II onto GSE296340 HeLa DEV dyads in gene bodies."""
    # Only use dyads strictly inside unambiguous (+ only or - only) elongating gene body regions
    # Wait: sample TxCtrl in the same gene-body mask, and orient d = strand_tx * (pol2 - dyad) in [-73, +73]
    tx_p, tx_s = _sample_tx_ctrl(pd_a, sd_a, gb_masks, chroms, rng)

    # Unambiguous strand-specific gene-body dyads
    dyad_by_c_st: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c in chroms:
        dy = gse29_dyads[c]
        if dy.size == 0:
            dyad_by_c_st[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int8))
            continue
        p_in = gb_masks[1][c][dy]
        m_in = gb_masks[-1][c][dy]
        ok = p_in ^ m_in
        dy_u = dy[ok]
        st_u = np.where(p_in[ok], 1, -1).astype(np.int8)
        dyad_by_c_st[c] = (dy_u, st_u)

    def _hist_around_dyads(pos_map: dict[str, np.ndarray], str_map: dict[str, np.ndarray], shift_map: dict[str, int] | None = None) -> tuple[np.ndarray, list[tuple[np.ndarray, np.ndarray, np.ndarray]]]:
        counts = np.zeros(147, dtype=np.float64)
        per_blk = []
        for c in chroms:
            dy_u, st_u = dyad_by_c_st[c]
            if dy_u.size == 0:
                continue
            pa, sa = pos_map[c], str_map[c]
            if pa.size == 0:
                continue
            sh = 0 if shift_map is None else shift_map[c]
            # Shift dyads within chrom? Wait: shift_map shifts dy_u by sh mod seqlen or linear within valid range
            if sh != 0:
                dy_use = dy_u + sh
                inb = (dy_use >= 200) & (dy_use < len(gb_masks[1][c]) - 200)
                dy_use = dy_use[inb]
                st_use = st_u[inb]
                oi = np.argsort(dy_use)
                dy_use, st_use = dy_use[oi], st_use[oi]
            else:
                dy_use, st_use = dy_u, st_u
            # Match Pol II sites on same strand within +/-73 bp of dy_use
            lo = np.searchsorted(pa, dy_use - 73, side="left")
            hi = np.searchsorted(pa, dy_use + 73, side="right")
            hit_idxs = np.flatnonzero(hi > lo)
            for idx_d in hit_idxs:
                dpos = int(dy_use[idx_d])
                dst = int(st_use[idx_d])
                l0, h0 = int(lo[idx_d]), int(hi[idx_d])
                sub_p = pa[l0:h0]
                sub_s = sa[l0:h0]
                same = sub_s == dst
                if not np.any(same):
                    continue
                rel = dst * (sub_p[same] - dpos)
                valid = (rel >= -73) & (rel <= 73)
                if np.any(valid):
                    np.add.at(counts, rel[valid] + 73, 1.0)
        return counts, per_blk

    obs_c, _ = _hist_around_dyads(pd_a, sd_a)
    exp_c, _ = _hist_around_dyads(tx_p, tx_s)
    obs_tot = max(1.0, float(obs_c.sum()))
    exp_tot = max(1.0, float(exp_c.sum()))
    # Rate normalized by total counts inside [-73, +73] AND raw ratio
    scale = exp_tot / obs_tot
    r_d = (obs_c / np.maximum(exp_c, 1.0)) * scale
    excess = r_d - 1.0

    # S1(f) on [-73, +73] (length 147, NW=1.0, K=1) matching ROADMAP §2
    from scipy.signal.windows import dpss
    taper = dpss(147, 1.0, Kmax=1)[0]
    t_arr = np.arange(-73, 74, dtype=np.float64)
    f_on = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
    f_sb = np.concatenate([np.linspace(1.0 / 9.0, 1.0 / 7.5, 25), np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)])
    # Quadratic detrend on excess
    poly_coef = np.polyfit(t_arr, excess, 2)
    ex_det = excess - np.polyval(poly_coef, t_arr)

    def _spec(sig: np.ndarray, freqs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        z = (taper * sig) @ np.exp(-2j * np.pi * np.outer(t_arr, freqs))
        return np.abs(z) ** 2, z

    s_on, z_on = _spec(ex_det, f_on)
    s_sb, _ = _spec(ex_det, f_sb)
    max_on = float(np.max(s_on))
    max_sb = float(np.max(s_sb))
    r_nb = float(max_on / max_sb) if max_sb > 0 else 0.0
    p_star = float(1.0 / f_on[int(np.argmax(s_on))])
    z_f0 = complex((taper * ex_det) @ np.exp(-2j * np.pi * t_arr / 10.3))
    phi_rate = float(np.rad2deg(np.angle(np.conj(z_f0))))  # -angle(Z) convention

    # 200 dyad shift permutations (delta in [250, 500] random sign) for p_FWER
    n_dyad_sh = 200
    cnt_ge = 0
    for _ in range(n_dyad_sh):
        sh_map = {c: int(rng.choice([-1, 1]) * rng.integers(250, 501)) for c in chroms}
        o_sh, _ = _hist_around_dyads(pd_a, sd_a, shift_map=sh_map)
        e_sh, _ = _hist_around_dyads(tx_p, tx_s, shift_map=sh_map)
        r_sh = (o_sh / np.maximum(e_sh, 1.0)) * (max(1.0, float(e_sh.sum())) / max(1.0, float(o_sh.sum()))) - 1.0
        r_sh = r_sh - np.polyval(np.polyfit(t_arr, r_sh, 2), t_arr)
        son_sh, _ = _spec(r_sh, f_on)
        if float(np.max(son_sh)) >= max_on - 1e-12:
            cnt_ge += 1
    p_fwer = float((cnt_ge + 1) / (n_dyad_sh + 1))

    # Upstream entry [-73, -1] vs downstream exit [+1, +73] asymmetry & correlation with expected
    entry_ratio = float(obs_c[:73].sum() / max(1.0, exp_c[:73].sum()) * scale)
    exit_ratio = float(obs_c[74:].sum() / max(1.0, exp_c[74:].sum()) * scale)
    dyad0_ratio = float(obs_c[73] / max(1.0, exp_c[73]) * scale)

    # Also compute S1(f) on raw obs_c and exp_c separately for transparency
    obs_det = obs_c / (obs_tot / 147.0) - 1.0
    obs_det -= np.polyval(np.polyfit(t_arr, obs_det, 2), t_arr)
    exp_det = exp_c / (exp_tot / 147.0) - 1.0
    exp_det -= np.polyval(np.polyfit(t_arr, exp_det, 2), t_arr)
    s_on_obs, _ = _spec(obs_det, f_on)
    s_sb_obs, _ = _spec(obs_det, f_sb)
    s_on_exp, _ = _spec(exp_det, f_on)
    s_sb_exp, _ = _spec(exp_det, f_sb)

    return {
        "n_unambiguous_genebody_dyads": int(sum(v[0].size for v in dyad_by_c_st.values())),
        "n_obs_in_dyad_window": int(obs_c.sum()),
        "n_txctrl_in_dyad_window": int(exp_c.sum()),
        "obs_rate_s1_r_nb": float(np.max(s_on_obs) / max(1e-12, np.max(s_sb_obs))),
        "txctrl_rate_s1_r_nb": float(np.max(s_on_exp) / max(1e-12, np.max(s_sb_exp))),
        "norm_r_s1_max_on": max_on,
        "norm_r_s1_r_nb": r_nb,
        "norm_r_p_star_bp": p_star,
        "norm_r_phi_rate_deg": phi_rate,
        "norm_r_dyad_shift_p_fwer_200": p_fwer,
        "entry_m73_m1_rel_rate": entry_ratio,
        "dyad_0_rel_rate": dyad0_ratio,
        "exit_p1_p73_rel_rate": exit_ratio,
        "r_d_147": [round(float(x), 4) for x in r_d],
    }


def _proximal_vs_distal_q1(
    idx: corduroy.TranslationalIndex,
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    gse29_dyads: dict[str, np.ndarray],
    tmpl: list[float],
    chroms: tuple[str, ...],
) -> dict:
    """Compare map-free Q1 (mr=20) on Pol II sites <=73 bp vs >150 bp from GSE296340 DEV dyads."""
    prox_p, prox_s, dist_p, dist_s = {}, {}, {}, {}
    n_prox = n_dist = n_tot = 0
    for c in chroms:
        pa, sa, dy = pd_a[c], sd_a[c], gse29_dyads[c]
        n_tot += int(pa.size)
        if pa.size == 0 or dy.size == 0:
            prox_p[c], prox_s[c] = np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int8)
            dist_p[c], dist_s[c] = pa, sa
            n_dist += int(pa.size)
            continue
        ii = np.searchsorted(dy, pa)
        d1 = np.where(ii < dy.size, np.abs(dy[np.minimum(ii, dy.size - 1)] - pa), 10**9)
        d0 = np.where(ii > 0, np.abs(pa - dy[np.maximum(ii - 1, 0)]), 10**9)
        d_min = np.minimum(d1, d0)
        mp = d_min <= 73
        md = d_min > 150
        prox_p[c], prox_s[c] = pa[mp], sa[mp]
        dist_p[c], dist_s[c] = pa[md], sa[md]
        n_prox += int(prox_p[c].size)
        n_dist += int(dist_p[c].size)

    sc_p = idx.scan(prox_p, strands_by_c=prox_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    sc_d = idx.scan(dist_p, strands_by_c=dist_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    cmp_pd = idx.compare_pair(prox_p, dist_p, strands_a=prox_s, strands_b=dist_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=499, n_boot=200, seed=42)
    return {
        "n_total_sites": n_tot,
        "n_proximal_le73bp": n_prox,
        "n_distal_gt150bp": n_dist,
        "proximal_n_matched": int(sc_p["n_matched_pairs"]),
        "distal_n_matched": int(sc_d["n_matched_pairs"]),
        "proximal_q1_p_coh_cmf": sc_p["q1"]["p_coh_core_minus_flank"],
        "proximal_on_sb": sc_p["q1"]["coh_on_minus_sb_core"],
        "proximal_phi_outer": _outer_phi_15_65(sc_p),
        "distal_q1_p_coh_cmf": sc_d["q1"]["p_coh_core_minus_flank"],
        "distal_on_sb": sc_d["q1"]["coh_on_minus_sb_core"],
        "distal_phi_outer": _outer_phi_15_65(sc_d),
        "proximal_minus_distal_p_coh_diff": cmp_pd["p_coh_cmf_diff"],
    }


def _active_site_seq_profile(
    pd_a: dict[str, np.ndarray],
    sd_a: dict[str, np.ndarray],
    hg38_seqs: dict[str, str],
    gb_masks: dict[int, dict[str, np.ndarray]],
    chroms: tuple[str, ...],
    rng: np.random.Generator,
) -> dict:
    """Measure strand-oriented A/C/G/T & WW-SS profile across [-30, +30] for Real vs TxCtrl."""
    tx_p, tx_s = _sample_tx_ctrl(pd_a, sd_a, gb_masks, chroms, rng)
    # Complement table for minus strand base mapping
    base_to_idx = np.full(256, -1, dtype=np.int8)
    for b, i in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)):
        base_to_idx[b] = i
    comp_idx = np.array([3, 2, 1, 0], dtype=np.int8)

    def _base_freqs(pmap: dict[str, np.ndarray], smap: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        # [-30, +30] -> 61 positions, plus [-31, +30] -> 61 dinucleotide steps (centered on d=0: [-30.5..+30.5])
        cnts = np.zeros((61, 4), dtype=np.float64)
        ww_ss = np.zeros(61, dtype=np.float64)
        tot = 0
        offs = np.arange(-30, 31, dtype=np.int64)
        for c in chroms:
            pa, sa = pmap[c], smap[c]
            if pa.size == 0:
                continue
            sb = np.frombuffer(hg38_seqs[c].encode("ascii"), dtype=np.uint8)
            for st in (1, -1):
                sub = pa[sa == st]
                if sub.size == 0:
                    continue
                if sub.size > 15_000:
                    sub = sub[:15_000]
                tot += int(sub.size)
                # Gather window [pos - 31 .. pos + 31] oriented by strand
                step_offs = offs * st
                idx_mat = sub[:, None] + step_offs[None, :]
                b_mat = base_to_idx[sb[idx_mat]]
                if st < 0:
                    b_mat = comp_idx[np.maximum(b_mat, 0)]
                for bi in range(4):
                    cnts[:, bi] += np.sum(b_mat == bi, axis=0)
                # Base at d vs base at d-1 on sense strand for WW-SS step ending at d
                prev_mat = base_to_idx[sb[sub[:, None] + (offs - 1)[None, :] * st]]
                if st < 0:
                    prev_mat = comp_idx[np.maximum(prev_mat, 0)]
                is_w_prev = (prev_mat == 0) | (prev_mat == 3)
                is_w_cur = (b_mat == 0) | (b_mat == 3)
                is_s_prev = (prev_mat == 1) | (prev_mat == 2)
                is_s_cur = (b_mat == 1) | (b_mat == 2)
                ww_ss += np.sum(is_w_prev & is_w_cur, axis=0) - np.sum(is_s_prev & is_s_cur, axis=0)
        return cnts / max(1, tot), ww_ss / max(1, tot)

    r_f, r_ws = _base_freqs(pd_a, sd_a)
    c_f, c_ws = _base_freqs(tx_p, tx_s)
    d_f = r_f - c_f
    d_ws = r_ws - c_ws
    # Report peak deviation inside |d| <= 10 vs outer 15 <= |d| <= 30
    inner = np.abs(np.arange(-30, 31)) <= 10
    outer = np.abs(np.arange(-30, 31)) >= 21
    return {
        "max_abs_base_diff_le10bp": float(np.max(np.abs(d_f[inner]))),
        "max_abs_base_diff_ge21bp": float(np.max(np.abs(d_f[outer]))),
        "max_abs_wwss_diff_le10bp": float(np.max(np.abs(d_ws[inner]))),
        "max_abs_wwss_diff_ge21bp": float(np.max(np.abs(d_ws[outer]))),
        "pos_m1_base_diff_ACGT": [round(float(x), 4) for x in d_f[29]],
        "pos_0_base_diff_ACGT": [round(float(x), 4) for x in d_f[30]],
        "pos_p1_base_diff_ACGT": [round(float(x), 4) for x in d_f[31]],
    }


def _run_phase_stage(chroms: tuple[str, ...]) -> tuple[dict, dict, dict]:
    """Phase 1 (isolated RAM): chr22 audit + GSE144786 DEV staging + active-site seq profiles, cached to NPZ."""
    cache_npz = STAGE2B_CACHE / "proseq_gse144786_dev.npz"
    cache_meta = STAGE2B_CACHE / "proseq_gse144786_dev_meta.json"
    chr22_audit = inspect_chr22_resolution()
    gc.collect()

    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}
    del win147_ok
    gc.collect()

    _tss_bins, _exon_bins, gb_masks = _load_gencode_features_and_genebody(chroms, win501)
    del _tss_bins, _exon_bins

    print("\n=== Staging GSE144786 DLD-1 DEV (read-multiplicity tiers >=1, >=2 primary, >=3) ===", flush=True)
    dld_staged, dld_stage_info = stage_gse144786_dev(chroms, hg38_seqs, win501, read_tiers=(1, 2, 3))

    z_89 = guarded_np_load(STAGE2B_CACHE / "proseq_gse89230_dev.npz", "DEV", caller_path=Path(__file__))
    rng = np.random.default_rng(20262202)
    seq_profiles = {}
    for arm_name, (pa, sa) in {
        "K562_NHS_Elongating": ({c: z_89[f"PROseq_NHS_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_NHS_Elongating__{c}__s"] for c in chroms}),
        "K562_HS30_Elongating": ({c: z_89[f"PROseq_HS30_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_HS30_Elongating__{c}__s"] for c in chroms}),
        "DLD1_Parental_0h_ge2r_Elongating": dld_staged["DLD1_Parental_0h"][2][:2],
        "DLD1_NELFC_0h_ge2r_Elongating": dld_staged["DLD1_NELFC_0h"][2][:2],
    }.items():
        seq_profiles[arm_name] = _active_site_seq_profile(pa, sa, hg38_seqs, gb_masks, chroms, rng)
    del z_89

    save_d = {}
    for lib_name, tiers in dld_staged.items():
        for tv, (el_p, el_s, pa_p, pa_s) in tiers.items():
            for c in chroms:
                save_d[f"{lib_name}__ge{tv}__el__{c}__p"] = el_p[c]
                save_d[f"{lib_name}__ge{tv}__el__{c}__s"] = el_s[c]
                if tv == 2:
                    save_d[f"{lib_name}__ge{tv}__pa__{c}__p"] = pa_p[c]
                    save_d[f"{lib_name}__ge{tv}__pa__{c}__s"] = pa_s[c]
    STAGE2B_CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_npz, **save_d)
    meta_obj = {"chr22_audit": chr22_audit, "dld_stage_info": dld_stage_info, "seq_profiles": seq_profiles}
    cache_meta.write_text(json.dumps(meta_obj, indent=2), encoding="utf-8")
    print(f"  [Phase 1] Cached {cache_npz} & {cache_meta.name}", flush=True)
    return chr22_audit, dld_stage_info, seq_profiles


def main() -> None:
    parser = argparse.ArgumentParser(description="Path B Follow-Up 2: Independent GSE144786 PRO-seq + chromatin diagnostics on DEV.")
    parser.add_argument("--inspect-chr22", action="store_true", help="Only inspect DEV chr22 resolution/quantiles/sense ratio and exit.")
    parser.add_argument("--phase-stage", action="store_true", help="Run Phase 1 staging/seq-profile cache only and exit.")
    args = parser.parse_args()

    lock_info = enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))
    t0 = time.time()
    chroms = tuple(sorted(DEV_CHROMS["human"]))
    print(f"[run_pass22_proseq_independent_dev] split=DEV ({len(chroms)} chroms)", flush=True)

    if args.inspect_chr22:
        chr22_audit = inspect_chr22_resolution()
        print(json.dumps(chr22_audit, indent=2), flush=True)
        return

    if args.phase_stage:
        _run_phase_stage(chroms)
        return

    cache_npz = STAGE2B_CACHE / "proseq_gse144786_dev.npz"
    cache_meta = STAGE2B_CACHE / "proseq_gse144786_dev_meta.json"
    if not (cache_npz.exists() and cache_meta.exists()):
        import subprocess

        subprocess.run([sys.executable, str(Path(__file__)), "--phase-stage"], check=True)

    stage_meta = json.loads(cache_meta.read_text(encoding="utf-8"))
    chr22_audit = stage_meta["chr22_audit"]
    dld_stage_info = stage_meta["dld_stage_info"]
    seq_profiles = stage_meta["seq_profiles"]

    # Phase 2: build TranslationalIndex FIRST and free hg38_seqs immediately before loading gb_masks
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}
    del win147_ok
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    _tss_bins, _exon_bins, gb_masks = _load_gencode_features_and_genebody(chroms, win501)
    del _tss_bins, _exon_bins
    gse29_dyads = _load_staged_tsv_split(
        STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz",
        "DEV", chroms, Path(__file__),
    )

    z_dld = guarded_np_load(cache_npz, "DEV", caller_path=Path(__file__))
    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    rng = np.random.default_rng(20262202)

    # 1. Primary Endpoint E test on GSE144786 (>=2 reads primary + >=1/>=3 sensitivity + Paused + mr=10/20/30)
    print("\n=== Independent Endpoint E Pipeline: GSE144786 DLD-1 (Primary >=2 reads, mr=20) ===", flush=True)
    ep_e_indep = {}
    for lib_name in ("DLD1_Parental_0h", "DLD1_NELFC_0h"):
        el_p2 = {c: z_dld[f"{lib_name}__ge2__el__{c}__p"] for c in chroms}
        el_s2 = {c: z_dld[f"{lib_name}__ge2__el__{c}__s"] for c in chroms}
        pa_p2 = {c: z_dld[f"{lib_name}__ge2__pa__{c}__p"] for c in chroms}
        pa_s2 = {c: z_dld[f"{lib_name}__ge2__pa__{c}__s"] for c in chroms}
        res_el = _eval_endpoint_e_arm(idx, el_p2, el_s2, gb_masks, tmpl, chroms, rng, mask_radius=20, run_full=True)
        res_pa = _eval_endpoint_e_arm(idx, pa_p2, pa_s2, gb_masks, tmpl, chroms, rng, mask_radius=20, run_full=False)
        d_tx = res_el["real_minus_tx_ctrl_compare_pair"]
        print(
            f"  {lib_name} (>=2r, mr=20): pCoh={res_el['q1_p_coh_cmf']['estimate']:+.5f} on_sb={res_el['q1_coh_on_minus_sb']['estimate']:+.5f} "
            f"phi={res_el['phi_outer_15_65_deg']:+.1f}->{res_el['phi_outer_15_65_flipped_deg']:+.1f} | "
            f"diff_TxCtrl={d_tx['estimate']:+.5f} CI={d_tx['ci95']} P={d_tx['p_two_sided']:.4f} PASS={res_el['exploratory_pass']}",
            flush=True,
        )
        mr_sens = {}
        for mr_v in (10, 30):
            mr_sens[f"mr_{mr_v}"] = _eval_endpoint_e_arm(idx, el_p2, el_s2, gb_masks, tmpl, chroms, rng, mask_radius=mr_v, run_full=False)
        tier_sens = {}
        for tv in (1, 3):
            et_p = {c: z_dld[f"{lib_name}__ge{tv}__el__{c}__p"] for c in chroms}
            et_s = {c: z_dld[f"{lib_name}__ge{tv}__el__{c}__s"] for c in chroms}
            tier_sens[f"ge{tv}_reads"] = _eval_endpoint_e_arm(idx, et_p, et_s, gb_masks, tmpl, chroms, rng, mask_radius=20, run_full=True)
            print(
                f"    {lib_name} (>={tv}r, mr=20): diff_TxCtrl={tier_sens[f'ge{tv}_reads']['real_minus_tx_ctrl_compare_pair']['estimate']:+.5f} "
                f"P={tier_sens[f'ge{tv}_reads']['real_minus_tx_ctrl_compare_pair']['p_two_sided']:.4f} PASS={tier_sens[f'ge{tv}_reads']['exploratory_pass']}",
                flush=True,
            )
            del et_p, et_s
        ep_e_indep[lib_name] = {
            "primary_ge2reads_elongating_mr20": res_el,
            "paused_ge2reads_mr20": res_pa,
            "mr_sensitivity_ge2reads": mr_sens,
            "read_tier_sensitivity_mr20": tier_sens,
        }

    # 2. Direct Chromatin-Origin Diagnostics across BOTH GSE89230 (K562) and GSE144786 (DLD-1 >=2 reads)
    print("\n=== Direct Chromatin-Origin Diagnostics (A2 Dyad Overlay + Prox/Dist + Seq Profile) ===", flush=True)
    z_89 = guarded_np_load(STAGE2B_CACHE / "proseq_gse89230_dev.npz", "DEV", caller_path=Path(__file__))
    arms_diag = {
        "K562_NHS_Elongating": ({c: z_89[f"PROseq_NHS_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_NHS_Elongating__{c}__s"] for c in chroms}),
        "K562_HS30_Elongating": ({c: z_89[f"PROseq_HS30_Elongating__{c}__p"] for c in chroms}, {c: z_89[f"PROseq_HS30_Elongating__{c}__s"] for c in chroms}),
        "DLD1_Parental_0h_ge2r_Elongating": ({c: z_dld[f"DLD1_Parental_0h__ge2__el__{c}__p"] for c in chroms}, {c: z_dld[f"DLD1_Parental_0h__ge2__el__{c}__s"] for c in chroms}),
        "DLD1_NELFC_0h_ge2r_Elongating": ({c: z_dld[f"DLD1_NELFC_0h__ge2__el__{c}__p"] for c in chroms}, {c: z_dld[f"DLD1_NELFC_0h__ge2__el__{c}__s"] for c in chroms}),
    }
    del z_89, z_dld
    chromatin_diags = {}
    for arm_name, (pa, sa) in arms_diag.items():
        dyad_ov = _dyad_overlay_diagnostic(pa, sa, gse29_dyads, gb_masks, chroms, rng)
        prox_dist = _proximal_vs_distal_q1(idx, pa, sa, gse29_dyads, tmpl, chroms)
        seq_prof = seq_profiles[arm_name]
        chromatin_diags[arm_name] = {
            "dyad_overlay": dyad_ov,
            "proximal_vs_distal_q1": prox_dist,
            "active_site_seq_profile": seq_prof,
        }
        print(
            f"  [Diag] {arm_name}: overlay R_nb={dyad_ov['norm_r_s1_r_nb']:.2f} P*={dyad_ov['norm_r_p_star_bp']:.2f} phi={dyad_ov['norm_r_phi_rate_deg']:+.1f} p_sh={dyad_ov['norm_r_dyad_shift_p_fwer_200']:.3f} | "
            f"entry/dyad0/exit={dyad_ov['entry_m73_m1_rel_rate']:.3f}/{dyad_ov['dyad_0_rel_rate']:.3f}/{dyad_ov['exit_p1_p73_rel_rate']:.3f} | "
            f"prox={prox_dist['proximal_q1_p_coh_cmf']['estimate']:+.5f} dist={prox_dist['distal_q1_p_coh_cmf']['estimate']:+.5f} (diff={prox_dist['proximal_minus_distal_p_coh_diff']['estimate']:+.5f} P={prox_dist['proximal_minus_distal_p_coh_diff']['p_two_sided']:.3f})",
            flush=True,
        )

    out = {
        "meta": {
            "split": "DEV",
            "chroms": list(chroms),
            "provenance": {"mode": lock_info.get("mode", "DEV_ONLY")},
            "elapsed_sec": time.time() - t0,
        },
        "chr22_resolution_audit": chr22_audit,
        "gse144786_staging": dld_stage_info,
        "independent_endpoint_e": ep_e_indep,
        "chromatin_origin_diagnostics": chromatin_diags,
    }
    RES_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[COMPLETE] Wrote {OUT_JSON} in {out['meta']['elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
