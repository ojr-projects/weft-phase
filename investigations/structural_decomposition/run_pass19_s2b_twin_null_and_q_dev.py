#!/usr/bin/env python3
"""Pass 19 Script B: DEV-Only Stage 2B Calibration, 200-Rep Twin Nulls, Complex Pair Diff,
SBS17b/XR-seq q_adj Mechanistic Sweeps, and Opposite-Phase + Jitter Oracles
(Steers 62a-f, 63a, 63c-d, 65d).

STRICT SPLIT GUARD:
- Enforces `splits/CORDUROY_DEV_LOCK.json` via `enforce_corduroy_split_lock("DEV")`.
- Uses ONLY `HG38_DEV_SET` chromosomes (`chr1,3,5,7,9,11,13,15,17,19,22`), checked FIRST in every parser loop.
- NEVER touches `VAL_DEV` or `VAULT_FINAL`.
"""
from __future__ import annotations

import gc
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
DYAD_PATH = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass19_s2b_twin_null_and_q_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def save_ckpt(data: dict) -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
    n_donors: int = 20,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    counts = rng.multinomial(n_total, probs)
    ev_out, grp_out = {}, {}
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            grp_out[c] = np.empty(0, dtype=np.int32)
            continue
        w = win501[c]
        lo, hi = 252, len(w) - 252
        p_ok = max(valid_fracs[c], 0.05)
        acc = []
        while True:
            cur_n = acc[0].size if acc else 0
            need = k_i - cur_n
            draw_n = min(int(need * 1.4 / p_ok) + 4096, 2_000_000)
            cand = rng.integers(lo, hi, size=draw_n, dtype=np.int64)
            cand = cand[w[cand] != 0]
            cand = np.unique(cand) if not acc else np.unique(np.concatenate([acc[0], cand]))
            acc = [cand]
            if cand.size >= k_i:
                picks = np.sort(rng.choice(cand, size=k_i, replace=False)).astype(np.int64)
                ev_out[c] = picks
                grp_out[c] = rng.integers(0, n_donors, size=k_i, dtype=np.int32)
                break
    return ev_out, grp_out


def fpr_stats(pvals: list[float], zvals: list[float] | None = None, ests: list[float] | None = None) -> dict:
    pa = np.asarray(pvals, dtype=np.float64)
    res: dict = {
        "n": int(pa.size),
        "fpr_p05": float(np.mean(pa <= 0.05)),
        "fpr_p01": float(np.mean(pa <= 0.01)),
    }
    if zvals is not None:
        za = np.asarray(zvals, dtype=np.float64)
        res["mean_z"] = float(np.mean(za))
        res["sd_z"] = float(np.std(za, ddof=1)) if za.size > 1 else 0.0
        res["fpr_z196"] = float(np.mean(np.abs(za) > 1.96))
    if ests is not None:
        ea = np.asarray(ests, dtype=np.float64)
        res["mean_est"] = float(np.mean(ea))
        res["sd_est"] = float(np.std(ea, ddof=1)) if ea.size > 1 else 0.0
    return res


def _max_homopolymer_run(sub: str, ch: str) -> int:
    best, cur = 0, 0
    for b in sub:
        if b == ch:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 0
    return best


def _sbs17b_sequence_context_diag(
    hg38_seqs: dict[str, str],
    win501: dict[str, np.ndarray],
    sbs17b_ev: dict[str, np.ndarray],
    sbs5_ev: dict[str, np.ndarray],
    rng: np.random.Generator,
) -> dict:
    """Measure local 3-mer, poly-T/A run length, and +/-10.5bp AT spacing around SBS17b vs matched twins & SBS5."""
    out = {}
    for arm_name, ev_d in [("SBS17b", sbs17b_ev), ("SBS5", sbs5_ev)]:
        ev_max_t, tw_max_t, ev_max_at, tw_max_at = [], [], [], []
        ev_at_prof = np.zeros(147, dtype=np.float64)
        tw_at_prof = np.zeros(147, dtype=np.float64)
        n_samp = 0
        for c in HG38_DEV_CHROMS:
            seq = hg38_seqs[c]
            w = win501[c]
            pts = ev_d[c]
            if pts.size == 0:
                continue
            if pts.size > 2000:
                pts = rng.choice(pts, size=2000, replace=False)
            for pos in pts.tolist():
                if pos < 600 or pos >= len(seq) - 600:
                    continue
                kmer = seq[pos - 1 : pos + 2]
                # Find 1 local matched-3mer twin in [200, 500] on either side
                tw = None
                for off in rng.permutation(301) + 200:
                    cand = pos + (int(off) if rng.random() < 0.5 else -int(off))
                    if 252 <= cand < len(seq) - 252 and w[cand] and seq[cand - 1 : cand + 2] == kmer:
                        tw = cand
                        break
                if tw is None:
                    continue
                s_ev = seq[pos - 73 : pos + 74]
                s_tw = seq[tw - 73 : tw + 74]
                ev_max_t.append(_max_homopolymer_run(s_ev[73 - 15 : 73 + 16], "T"))
                tw_max_t.append(_max_homopolymer_run(s_tw[73 - 15 : 73 + 16], "T"))
                ev_max_at.append(max(_max_homopolymer_run(s_ev[73 - 25 : 73 + 26], "T"), _max_homopolymer_run(s_ev[73 - 25 : 73 + 26], "A")))
                tw_max_at.append(max(_max_homopolymer_run(s_tw[73 - 25 : 73 + 26], "T"), _max_homopolymer_run(s_tw[73 - 25 : 73 + 26], "A")))
                a_e = np.frombuffer(s_ev.encode("ascii"), dtype=np.uint8)
                a_t = np.frombuffer(s_tw.encode("ascii"), dtype=np.uint8)
                ev_at_prof += ((a_e == ord("A")) | (a_e == ord("T"))).astype(np.float64)
                tw_at_prof += ((a_t == ord("A")) | (a_t == ord("T"))).astype(np.float64)
                n_samp += 1
        d_at = (ev_at_prof - tw_at_prof) / max(n_samp, 1)
        out[arm_name] = {
            "n_sampled": int(n_samp),
            "ev_mean_max_T_pm15bp": float(np.mean(ev_max_t)) if ev_max_t else None,
            "tw_mean_max_T_pm15bp": float(np.mean(tw_max_t)) if tw_max_t else None,
            "ev_frac_T_ge4_pm15bp": float(np.mean(np.asarray(ev_max_t) >= 4)) if ev_max_t else None,
            "tw_frac_T_ge4_pm15bp": float(np.mean(np.asarray(tw_max_t) >= 4)) if tw_max_t else None,
            "ev_mean_max_homAT_pm25bp": float(np.mean(ev_max_at)) if ev_max_at else None,
            "tw_mean_max_homAT_pm25bp": float(np.mean(tw_max_at)) if tw_max_at else None,
            "delta_at_center_pm5bp": float(np.mean(d_at[73 - 5 : 73 + 6])),
            "delta_at_flank_30_73bp": float(np.mean(np.concatenate([d_at[:43], d_at[104:]]))),
        }
    return out


def _within_domain_lag1_corr(macro_blocks: list[dict], field: str = "c_rot") -> float | None:
    dom_sbs: dict[tuple[str, int], list[tuple[int, float]]] = defaultdict(list)
    for mb in macro_blocks:
        bs = int(mb["block_start_bp"])
        dom_sbs[(mb["chrom"], (bs // 100_000) * 100_000)].append((bs, float(mb[field])))
    xs, ys = [], []
    for lst in dom_sbs.values():
        if len(lst) < 2:
            continue
        lst.sort(key=lambda t: t[0])
        for i in range(len(lst) - 1):
            if lst[i + 1][0] - lst[i][0] == 10_000:
                xs.append(lst[i][1])
                ys.append(lst[i + 1][1])
    if len(xs) < 10:
        return None
    xa, ya = np.asarray(xs), np.asarray(ys)
    if np.std(xa) < 1e-18 or np.std(ya) < 1e-18:
        return None
    return float(np.corrcoef(xa, ya)[0, 1])


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[Pass19-B] Loading hg38 DEV split and real DEV arm caches...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    sbs17b_ev, sbs17b_grp = t1_all["SBS17b"]
    sbs7a_ev, sbs7a_grp = t1_all["SBS7a"]
    sbs5_ev, _ = t1_all["SBS5"]
    del t1_all
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)

    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    rng = np.random.default_rng(20261902)
    # Sequence context check for SBS17b while hg38_seqs is in memory
    sbs17b_seq_diag = _sbs17b_sequence_context_diag(hg38_seqs, win501, sbs17b_ev, sbs5_ev, rng)
    print(f"  SBS17b seq diag: {sbs17b_seq_diag['SBS17b']}", flush=True)

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs, sbs5_ev
    gc.collect()

    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}

    # Load GSE296340 DEV dyads
    dy_p = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(DYAD_PATH, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            dy_p[c].append(int(p[1]))
    dy_arr = {c: np.sort(np.asarray(dy_p[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}
    dy_counts = np.array([dy_arr[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    dy_probs = dy_counts / dy_counts.sum()

    # Load XR-seq & PRO-seq caches
    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    xr_arms = {}
    for arm in ("XRseq_CSB_GGNER", "XRseq_WT_CPD1h", "XRseq_XPC_TCNER"):
        xr_arms[arm] = (
            {c: xr[f"{arm}__{c}__p"] for c in HG38_DEV_CHROMS},
            {c: xr[f"{arm}__{c}__s"] for c in HG38_DEV_CHROMS},
        )
    del xr
    pr = np.load(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    pr_hs_p = {c: pr[f"PROseq_HS30_All__{c}__p"] for c in HG38_DEV_CHROMS}
    pr_hs_s = {c: pr[f"PROseq_HS30_All__{c}__s"] for c in HG38_DEV_CHROMS}
    del pr

    out: dict = {"meta": {"split": "DEV", "n_perm": 299, "n_perm_spatial": 299, "donor_n_perm": 999}}
    print(f"  Ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)

    # =========================================================================
    # 1. Steer 62(e): 200-Rep Uniform Null at N=70k, mr=6 (Cross-Fit Bootstrap SE)
    # =========================================================================
    print("\n=== [1] Stage 2B Uniform Null Verification (200 reps, N=70k, mr=6, Steer 62e) ===", flush=True)
    rec = defaultdict(list)
    for r in range(200):
        ev, grp = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng, n_donors=20)
        dec = idx.decompose(
            ev, groups_by_c=grp, mask_radius=6, thin_bp=200, k_twins=8,
            n_perm=299, n_perm_spatial=299, donor_n_perm=999, include_macro_blocks=False, seed=10_000 + r,
        )
        ra, qg, rc = dec["rot_a1"], dec["q1_gc"], dec["rot_cancellation"]
        rec["rot_z"].append(ra["pooled_z"])
        rec["rot_het_p"].append(ra["p_block_het"])
        rec["rot_lor_p"].append(ra["p_lorenz_top10"])
        rec["rot_sp_p"].append(ra["p_spatial_fwer"])
        rec["gc_z"].append(qg["pooled_z"])
        rec["gc_het_p"].append(qg["p_block_het"])
        rec["gc_lor_p"].append(qg["p_lorenz_top10"])
        rec["gc_sp_p"].append(qg["p_spatial_fwer"])
        rec["coh_p"].append(rc["coh_p"])
        rec["coh_mag_se_ratio"].append(rc["coh_mag_se_ratio"])
        rec["q_adj_p"].append(rc["incoh_q_comp_adj_p"])
        rec["q_adj_z"].append(rc["incoh_q_comp_adj_z"])
        rec["axial_2phi_p"].append(rc["axial_2phi_p"])
        rec["axial_2phi_z"].append(rc["axial_2phi_z"])
        rec["donor_het_p"].append(dec["donor_summary"]["p_donor_het"])
        if (r + 1) % 50 == 0:
            print(f"  S2B uniform rep {r+1}/200 | rotZ_sd={np.std(rec['rot_z'], ddof=1):.3f} (VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)

    out["steer62e_uniform_null_N70k_mr6_200rep"] = {
        "n_reps": 200,
        "rot_a1_z": {"mean": float(np.mean(rec["rot_z"])), "sd": float(np.std(rec["rot_z"], ddof=1)), "fpr_z196": float(np.mean(np.abs(rec["rot_z"]) > 1.96))},
        "rot_het": fpr_stats(rec["rot_het_p"]),
        "rot_lor": fpr_stats(rec["rot_lor_p"]),
        "rot_sp": fpr_stats(rec["rot_sp_p"]),
        "gc_z": {"mean": float(np.mean(rec["gc_z"])), "sd": float(np.std(rec["gc_z"], ddof=1)), "fpr_z196": float(np.mean(np.abs(rec["gc_z"]) > 1.96))},
        "gc_het": fpr_stats(rec["gc_het_p"]),
        "gc_lor": fpr_stats(rec["gc_lor_p"]),
        "gc_sp": fpr_stats(rec["gc_sp_p"]),
        "rot_coh": {**fpr_stats(rec["coh_p"]), "coh_mag_se_ratio_mean": float(np.mean(rec["coh_mag_se_ratio"])), "coh_mag_se_ratio_sd": float(np.std(rec["coh_mag_se_ratio"], ddof=1))},
        "incoh_q_comp_adj": fpr_stats(rec["q_adj_p"], rec["q_adj_z"]),
        "axial_2phi": fpr_stats(rec["axial_2phi_p"], rec["axial_2phi_z"]),
        "donor_het": fpr_stats(rec["donor_het_p"]),
    }
    print(f"  -> rotZ sd={out['steer62e_uniform_null_N70k_mr6_200rep']['rot_a1_z']['sd']:.3f} FPR196={out['steer62e_uniform_null_N70k_mr6_200rep']['rot_a1_z']['fpr_z196']:.3f} gc_sp={out['steer62e_uniform_null_N70k_mr6_200rep']['gc_sp']['fpr_p05']:.3f}", flush=True)
    save_ckpt(out)

    # =========================================================================
    # 2. Steer 62(a,b): 200-Rep Exchangeable Twin-Null Across All 6 Real Arms
    # =========================================================================
    print("\n=== [2] 200-Rep Exchangeable Twin-Null Across 6 Real Arms (Steer 62b) ===", flush=True)
    twin_null_200 = {}
    arm_specs = [
        ("GSE296340_Chem_Dyad", dy_arr, None, None, 1),
        ("SBS17b", sbs17b_ev, None, sbs17b_grp, 6),
        ("SBS7a", sbs7a_ev, None, sbs7a_grp, 6),
        ("HIV1_293T", hiv_293t, None, None, 6),
        ("XRseq_CSB_GGNER", xr_arms["XRseq_CSB_GGNER"][0], xr_arms["XRseq_CSB_GGNER"][1], None, 12),
        ("PROseq_HS30_All", pr_hs_p, pr_hs_s, None, 1),
    ]
    for arm_name, ev_d, st_d, grp_d, mr in arm_specs:
        ta = time.time()
        rz, cp, qaz, qap, hp, lp, sp, ghp, glp, gsp, nm = [], [], [], [], [], [], [], [], [], [], []
        lag1_crot, lag1_qadj = [], []
        for r in range(200):
            need_mb = r < 10
            dec = idx.decompose(
                ev_d, strands_by_c=st_d, groups_by_c=grp_d, mask_radius=mr, thin_bp=200,
                max_events=100_000, k_twins=8, n_perm=299, n_perm_spatial=299, donor_n_perm=999,
                score_twins_as_events=True, include_macro_blocks=need_mb, seed=200_000 + r,
            )
            ra, qg, rc = dec["rot_a1"], dec["q1_gc"], dec["rot_cancellation"]
            rz.append(ra["pooled_z"])
            cp.append(rc["coh_p"])
            qaz.append(rc["incoh_q_comp_adj_z"])
            qap.append(rc["incoh_q_comp_adj_p"])
            hp.append(ra["p_block_het"])
            lp.append(ra["p_lorenz_top10"])
            sp.append(ra["p_spatial_fwer"])
            ghp.append(qg["p_block_het"])
            glp.append(qg["p_lorenz_top10"])
            gsp.append(qg["p_spatial_fwer"])
            nm.append(dec["n_matched_pairs"])
            if need_mb:
                r1c = _within_domain_lag1_corr(dec["macro_blocks"], "c_rot")
                r1q = _within_domain_lag1_corr(dec["macro_blocks"], "q_incoh_comp_adj")
                if r1c is not None:
                    lag1_crot.append(r1c)
                if r1q is not None:
                    lag1_qadj.append(r1q)
            if (r + 1) % 100 == 0:
                print(f"  twin-null {arm_name:20s} rep {r+1}/200 ({time.time()-ta:.1f}s)", flush=True)
        twin_null_200[arm_name] = {
            "n_reps": 200,
            "n_matched_mean": float(np.mean(nm)),
            "rot_a1_z": {"mean": float(np.mean(rz)), "sd": float(np.std(rz, ddof=1)), "fpr_z196": float(np.mean(np.abs(rz) > 1.96))},
            "rot_coh": fpr_stats(cp),
            "incoh_q_comp_adj": fpr_stats(qap, qaz),
            "rot_het": fpr_stats(hp),
            "rot_lor": fpr_stats(lp),
            "rot_sp": fpr_stats(sp),
            "gc_het": fpr_stats(ghp),
            "gc_lor": fpr_stats(glp),
            "gc_sp": fpr_stats(gsp),
            "within_domain_10kb_lag1_corr_10rep": {
                "c_rot_mean": float(np.mean(lag1_crot)) if lag1_crot else None,
                "q_adj_mean": float(np.mean(lag1_qadj)) if lag1_qadj else None,
            },
        }
        t_rec = twin_null_200[arm_name]
        print(
            f"  -> {arm_name:20s}: het={t_rec['rot_het']['fpr_p05']:.3f} lor={t_rec['rot_lor']['fpr_p05']:.3f} "
            f"sp={t_rec['rot_sp']['fpr_p05']:.3f} cohP={t_rec['rot_coh']['fpr_p05']:.3f} qAdj={t_rec['incoh_q_comp_adj']['fpr_p05']:.3f} "
            f"rotZ_sd={t_rec['rot_a1_z']['sd']:.2f} lag1={t_rec['within_domain_10kb_lag1_corr_10rep']['c_rot_mean']}",
            flush=True,
        )
    out["twin_null_6_arms_200rep"] = twin_null_200
    save_ckpt(out)

    # =========================================================================
    # 3. Steer 62(f): 50-Rep Uniform-Signal Size & Density-Matched Hotspot MDE
    # =========================================================================
    print("\n=== [3] Uniform-Signal Size & Density-Matched Hotspot MDE (50 reps/cell) ===", flush=True)
    uni_hp, uni_lp, uni_sp, uni_dp = [], [], [], []
    for r in range(50):
        cnts = rng.multinomial(40_000, dy_probs)
        ev_u, grp_u = {}, {}
        for c, k in zip(HG38_DEV_CHROMS, cnts):
            picks = np.sort(rng.choice(dy_arr[c], size=min(int(k), dy_arr[c].size), replace=False))
            ev_u[c] = picks
            grp_u[c] = rng.integers(0, 20, size=picks.size, dtype=np.int32)
        dec = idx.decompose(
            ev_u, groups_by_c=grp_u, mask_radius=1, thin_bp=200, k_twins=8,
            n_perm=299, n_perm_spatial=299, donor_n_perm=999, include_macro_blocks=False, seed=300_000 + r,
        )
        ra = dec["rot_a1"]
        uni_hp.append(ra["p_block_het"])
        uni_lp.append(ra["p_lorenz_top10"])
        uni_sp.append(ra["p_spatial_fwer"])
        uni_dp.append(dec["donor_summary"]["p_donor_het"])
    uni_res = {
        "n_reps": 50,
        "rot_het": fpr_stats(uni_hp),
        "rot_lor": fpr_stats(uni_lp),
        "rot_sp": fpr_stats(uni_sp),
        "donor_het": fpr_stats(uni_dp),
    }

    mb_tiles = []
    for c in HG38_DEV_CHROMS:
        n_mb = len(win501[c]) // 1_000_000
        dy_c = dy_arr[c]
        for m in range(n_mb):
            lo, hi = max(252, m * 1_000_000), min(len(win501[c]) - 252, (m + 1) * 1_000_000)
            i0 = int(np.searchsorted(dy_c, lo, side="left"))
            i1 = int(np.searchsorted(dy_c, hi, side="left"))
            if i1 - i0 >= 300:
                mb_tiles.append((c, m, lo, hi, dy_c[i0:i1]))
    tile_probs = np.ones(len(mb_tiles), dtype=np.float64) / len(mb_tiles)
    hotspot_ladder = {}
    for frac in [0.05, 0.10, 0.20, 0.40]:
        hp, lp, sp = [], [], []
        n_hot = max(1, int(round(frac * len(mb_tiles))))
        for r in range(50):
            hot_set = set(rng.choice(len(mb_tiles), size=n_hot, replace=False).tolist())
            t_cnts = rng.multinomial(40_000, tile_probs)
            by_c_pts = {c: [] for c in HG38_DEV_CHROMS}
            for ti_idx, (c, _m, lo, hi, dy_sl) in enumerate(mb_tiles):
                k = int(t_cnts[ti_idx])
                if k <= 0:
                    continue
                if ti_idx in hot_set:
                    by_c_pts[c].append(rng.choice(dy_sl, size=min(k, dy_sl.size), replace=False))
                else:
                    w = win501[c]
                    got, need = [], k
                    while need > 0:
                        cand = rng.integers(lo, hi, size=int(need * 1.6) + 64, dtype=np.int64)
                        cand = cand[w[cand] != 0]
                        got.append(cand[:need])
                        need -= min(need, cand.size)
                    by_c_pts[c].append(np.concatenate(got))
            ev_h = {c: np.unique(np.concatenate(by_c_pts[c])) if by_c_pts[c] else np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}
            dec = idx.decompose(
                ev_h, mask_radius=1, thin_bp=200, k_twins=8, n_perm=299, n_perm_spatial=299,
                include_macro_blocks=False, seed=400_000 + int(frac * 1000) + r,
            )
            ra = dec["rot_a1"]
            hp.append(ra["p_block_het"])
            lp.append(ra["p_lorenz_top10"])
            sp.append(ra["p_spatial_fwer"])
        hotspot_ladder[f"hot_{int(frac*100)}pct"] = {
            "n_reps": 50,
            "power_het_05": float(np.mean(np.asarray(hp) <= 0.05)),
            "power_lor_05": float(np.mean(np.asarray(lp) <= 0.05)),
            "power_sp_05": float(np.mean(np.asarray(sp) <= 0.05)),
        }
        print(f"  -> {int(frac*100):2d}% hotspot MDE (50 reps): {hotspot_ladder[f'hot_{int(frac*100)}pct']}", flush=True)
    out["steer62f_uniform_and_hotspot_50rep"] = {"uniform_signal_size": uni_res, "hotspot_mde_ladder": hotspot_ladder}
    save_ckpt(out)

    # =========================================================================
    # 4. Steer 63(a): Complex-Vector Pair Comparison on UV_CPD & PFV
    # =========================================================================
    print("\n=== [4] Steer 63(a) Complex-Vector Pair Diff on Real Paired Controls ===", flush=True)
    pair_complex_res = {}
    for pname, a_ev, b_ev, mr in [
        ("UV_CPD_Cell_vs_Naked", uv_cell, uv_nak, 1),
        ("PFV_WT_vs_Naked", pfv_wt, pfv_nak, 6),
    ]:
        da = idx.decompose(a_ev, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
        db = idx.decompose(b_ev, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
        cd = corduroy.compare_decomposition_pair(da, db, n_perm=999, n_boot=200, seed=42)
        pair_complex_res[pname] = {
            "a_coh_phi_deg": da["rot_cancellation"]["coh_phi_deg"],
            "b_coh_phi_deg": db["rot_cancellation"]["coh_phi_deg"],
            "a_rot_mean": da["rot_a1"]["pooled_mean"],
            "b_rot_mean": db["rot_a1"]["pooled_mean"],
            "compare_decomposition_pair": cd,
        }
        print(
            f"  [{pname:22s}] phi=({da['rot_cancellation']['coh_phi_deg']:+.1f} vs {db['rot_cancellation']['coh_phi_deg']:+.1f}) "
            f"phase_diff={cd['rot_phase_diff_deg']:.1f}deg | mag_diff={cd['rot_complex_diff_mag']['estimate']:.5f}(p={cd['rot_complex_diff_mag']['p_two_sided']:.4f}) "
            f"| amp_diff_p={cd['rot_c_diff']['p_two_sided']:.4f}",
            flush=True,
        )
    out["steer63a_complex_pair_diffs"] = pair_complex_res
    save_ckpt(out)

    # =========================================================================
    # 5. Steer 63(c) & 65(d): SBS17b q_adj + XR-seq Mask Sweep & 25-bp Binning
    # =========================================================================
    print("\n=== [5] Steer 63c / 65d SBS17b q_adj & XR-seq 25-bp Binning Diagnostics ===", flush=True)
    sbs17b_sweep = {}
    for mr in [1, 6, 12, 20]:
        dec_r = idx.decompose(sbs17b_ev, groups_by_c=sbs17b_grp, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=False, seed=42)
        tw_q, tw_qz, tw_qp = [], [], []
        for r in range(20):
            dec_tw = idx.decompose(
                sbs17b_ev, groups_by_c=sbs17b_grp, mask_radius=mr, thin_bp=200, max_events=100_000,
                k_twins=8, score_twins_as_events=True, include_macro_blocks=False, seed=550_000 + mr * 100 + r,
            )
            rc_t = dec_tw["rot_cancellation"]
            tw_q.append(rc_t["incoh_q_comp_adj_mean"])
            tw_qz.append(rc_t["incoh_q_comp_adj_z"])
            tw_qp.append(rc_t["incoh_q_comp_adj_p"])
        rc_r = dec_r["rot_cancellation"]
        sbs17b_sweep[f"mr{mr}"] = {
            "real": {
                "n_matched": dec_r["n_matched_pairs"],
                "incoh_q_mean": rc_r["incoh_q_mean"],
                "incoh_q_comp_adj_mean": rc_r["incoh_q_comp_adj_mean"],
                "incoh_q_comp_adj_z": rc_r["incoh_q_comp_adj_z"],
                "incoh_q_comp_adj_p": rc_r["incoh_q_comp_adj_p"],
                "rot_mean": dec_r["rot_a1"]["pooled_mean"],
                "rot_z": dec_r["rot_a1"]["pooled_z"],
                "coh_p": rc_r["coh_p"],
            },
            "twin_null_20rep": {
                "mean_q_adj": float(np.mean(tw_q)),
                "mean_z": float(np.mean(tw_qz)),
                "sd_z": float(np.std(tw_qz, ddof=1)),
                "fpr_p05": float(np.mean(np.asarray(tw_qp) <= 0.05)),
            },
        }
        print(
            f"  [SBS17b mr={mr:2d}] real q_raw={rc_r['incoh_q_mean']:+.3f} q_adj={rc_r['incoh_q_comp_adj_mean']:+.3f} "
            f"(z={rc_r['incoh_q_comp_adj_z']:+.2f}) | twin20 q_adj={np.mean(tw_q):+.3f} FPR={np.mean(np.asarray(tw_qp)<=0.05):.2f}",
            flush=True,
        )

    # Check XR-seq coordinate modulo-25 resolution + mask sweep
    xr_mod_stats = {}
    for arm, (pd, _sd) in xr_arms.items():
        all_p = np.concatenate([pd[c] for c in HG38_DEV_CHROMS])
        diffs = np.concatenate([np.diff(np.sort(pd[c])) for c in HG38_DEV_CHROMS if pd[c].size > 1])
        m25 = all_p % 25
        u_vals, u_cnt = np.unique(m25, return_counts=True)
        xr_mod_stats[arm] = {
            "n_total": int(all_p.size),
            "n_distinct_mod25": int(u_vals.size),
            "top_mod25": [(int(u), int(c)) for u, c in sorted(zip(u_vals.tolist(), u_cnt.tolist()), key=lambda x: -x[1])[:5]],
            "frac_diff_mult25": float(np.mean((diffs % 25) == 0)) if diffs.size else None,
            "frac_diff_le25bp": float(np.mean(diffs <= 25)) if diffs.size else None,
            "frac_diff_1bp": float(np.mean(diffs == 1)) if diffs.size else None,
        }

    xr_sweep = {}
    for arm, (pd, sd) in xr_arms.items():
        by_m = {}
        for mr in [1, 6, 12, 20]:
            dc = idx.decompose(pd, strands_by_c=sd, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=False, seed=42)
            rc = dc["rot_cancellation"]
            by_m[f"mr{mr}"] = {
                "n_matched": dc["n_matched_pairs"],
                "incoh_q_mean": rc["incoh_q_mean"],
                "incoh_q_comp_adj_mean": rc["incoh_q_comp_adj_mean"],
                "incoh_q_comp_adj_z": rc["incoh_q_comp_adj_z"],
                "incoh_q_comp_adj_p": rc["incoh_q_comp_adj_p"],
                "coh_amp_f0": rc["coh_amp_f0"],
                "coh_phi_deg": rc["coh_phi_deg"],
                "coh_p": rc["coh_p"],
                "rot_z": dc["rot_a1"]["pooled_z"],
            }
        xr_sweep[arm] = by_m
        print(f"  [XR-seq {arm}] mod25_unique={xr_mod_stats[arm]['n_distinct_mod25']} | mr1/12/20 q_adjZ={[round(by_m[f'mr{m}']['incoh_q_comp_adj_z'],2) for m in (1,12,20)]} | cohP={[by_m[f'mr{m}']['coh_p'] for m in (1,12,20)]}", flush=True)

    # 25-bp binning simulation on UV_CPD_Cell and GSE296340_Chem_Dyad
    bin25_sim = {}
    for nm, src in [("UV_CPD_Cell", uv_cell), ("GSE296340_Chem_Dyad", dy_arr)]:
        snapped = {c: np.unique((src[c] // 25) * 25 + 12) for c in HG38_DEV_CHROMS}
        jittered25 = {c: np.unique(src[c] + rng.integers(-12, 13, size=src[c].size, dtype=np.int64)) for c in HG38_DEV_CHROMS}
        b_res = {}
        for variant_nm, ev_v in [("raw", src), ("snapped_25bp_center", snapped), ("uniform_jitter_pm12bp", jittered25)]:
            dc = idx.decompose(ev_v, mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=False, seed=42)
            rc = dc["rot_cancellation"]
            b_res[variant_nm] = {
                "n_matched": dc["n_matched_pairs"],
                "incoh_q_mean": rc["incoh_q_mean"],
                "incoh_q_comp_adj_mean": rc["incoh_q_comp_adj_mean"],
                "incoh_q_comp_adj_z": rc["incoh_q_comp_adj_z"],
                "incoh_q_comp_adj_p": rc["incoh_q_comp_adj_p"],
                "coh_amp_f0": rc["coh_amp_f0"],
                "coh_phi_deg": rc["coh_phi_deg"],
                "coh_p": rc["coh_p"],
                "rot_z": dc["rot_a1"]["pooled_z"],
            }
        bin25_sim[nm] = b_res
        print(f"  [25bp-sim {nm}] snapped_qAdjZ={b_res['snapped_25bp_center']['incoh_q_comp_adj_z']:+.2f} snapped_cohP={b_res['snapped_25bp_center']['coh_p']:.4f}", flush=True)

    out["steer63c_65d_q_adj_and_xrseq"] = {
        "sbs17b_sequence_context": sbs17b_seq_diag,
        "sbs17b_mask_sweep": sbs17b_sweep,
        "xrseq_coordinate_diagnostics": xr_mod_stats,
        "xrseq_mask_sweep": xr_sweep,
        "binning_25bp_simulation_mr12": bin25_sim,
    }
    save_ckpt(out)

    # =========================================================================
    # 6. Steer 63(d): 50-Rep Opposite-Phase + Jitter Oracles (N=40k, mr=1)
    # =========================================================================
    print("\n=== [6] Steer 63(d) Opposite-Phase + Jitter Oracles (50 reps/cell) ===", flush=True)
    opp_jit = {}
    for cond_nm, is_opp, sg in [
        ("jitter_0.0", False, 0.0),
        ("jitter_2.5", False, 2.5),
        ("jitter_5.0", False, 5.0),
        ("opposite_50_50_sigma0.0", True, 0.0),
        ("opposite_50_50_sigma2.5", True, 2.5),
        ("opposite_50_50_sigma5.0", True, 5.0),
    ]:
        cp, cmag, az, ap, qz, qp = [], [], [], [], [], []
        for r in range(50):
            cnts = rng.multinomial(40_000, dy_probs)
            ev_o = {}
            for ci, c in enumerate(HG38_DEV_CHROMS):
                k = min(int(cnts[ci]), dy_arr[c].size)
                if k <= 0:
                    ev_o[c] = np.empty(0, dtype=np.int64)
                    continue
                p = rng.choice(dy_arr[c], size=k, replace=False)
                if is_opp:
                    p = p + rng.choice(np.array([0, 5, 6], dtype=np.int64), size=p.size, p=[0.5, 0.25, 0.25])
                if sg > 0.0:
                    p = p + np.round(rng.normal(0.0, sg, size=p.size)).astype(np.int64)
                ev_o[c] = np.unique(p)
            dec = idx.decompose(
                ev_o, mask_radius=1, thin_bp=200, k_twins=8, n_perm=299, n_perm_spatial=299,
                include_macro_blocks=False, seed=700_000 + int(is_opp) * 10_000 + int(sg * 100) + r,
            )
            rc = dec["rot_cancellation"]
            cp.append(rc["coh_p"])
            cmag.append(rc["coh_mag_se_ratio"])
            az.append(rc["axial_2phi_z"])
            ap.append(rc["axial_2phi_p"])
            qz.append(rc["incoh_q_comp_adj_z"])
            qp.append(rc["incoh_q_comp_adj_p"])
        opp_jit[cond_nm] = {
            "n_reps": 50,
            "coh_p05_power": float(np.mean(np.asarray(cp) <= 0.05)),
            "coh_mag_se_ratio_mean": float(np.mean(cmag)),
            "axial_2phi_z_mean": float(np.mean(az)),
            "axial_2phi_p05_power": float(np.mean(np.asarray(ap) <= 0.05)),
            "incoh_q_comp_adj_z_mean": float(np.mean(qz)),
            "incoh_q_comp_adj_p05_power": float(np.mean(np.asarray(qp) <= 0.05)),
        }
        v = opp_jit[cond_nm]
        print(
            f"  -> {cond_nm:24s}: coh_pw={v['coh_p05_power']:.2f} 2phiZ={v['axial_2phi_z_mean']:+5.2f}(pw={v['axial_2phi_p05_power']:.2f}) "
            f"qAdjZ={v['incoh_q_comp_adj_z_mean']:+5.2f}(pw={v['incoh_q_comp_adj_p05_power']:.2f})",
            flush=True,
        )
    out["steer63d_opposite_phase_and_jitter_50rep"] = opp_jit

    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[Pass19-B COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
