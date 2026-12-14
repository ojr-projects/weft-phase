#!/usr/bin/env python3
"""Pass 18 Milestone 2B: DEV-Only Stage 2B Structural Decomposition Calibration Sweep."""
from __future__ import annotations

import gc
import gzip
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
from data_loaders import load_hg38_split_and_masks, load_track1_somatic, load_track2_arm

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
DYAD_PATH = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass18_cal_s2b_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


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


def fpr_stats(pvals: list[float], zvals: list[float] | None = None) -> dict:
    pa = np.asarray(pvals, dtype=np.float64)
    res = {
        "n": int(pa.size),
        "fpr_p05": float(np.mean(pa <= 0.05)),
        "fpr_p01": float(np.mean(pa <= 0.01)),
    }
    if zvals is not None:
        za = np.asarray(zvals, dtype=np.float64)
        res["mean_z"] = float(np.mean(za))
        res["sd_z"] = float(np.std(za, ddof=1)) if za.size > 1 else 0.0
        res["fpr_z196"] = float(np.mean(np.abs(za) > 1.96))
    return res


def save_ckpt(data: dict) -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[2B] Loading hg38 DEV split and real DEV arm caches...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    sbs17b_ev, sbs17b_grp = t1_all["SBS17b"]
    sbs7a_ev, sbs7a_grp = t1_all["SBS7a"]
    del t1_all
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)

    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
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

    # Load XRseq_CSB & PROseq_HS30_All
    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    xr_csb_p = {c: xr[f"XRseq_CSB_GGNER__{c}__p"] for c in HG38_DEV_CHROMS}
    xr_csb_s = {c: xr[f"XRseq_CSB_GGNER__{c}__s"] for c in HG38_DEV_CHROMS}
    del xr
    pr = np.load(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    pr_hs_p = {c: pr[f"PROseq_HS30_All__{c}__p"] for c in HG38_DEV_CHROMS}
    pr_hs_s = {c: pr[f"PROseq_HS30_All__{c}__s"] for c in HG38_DEV_CHROMS}
    del pr

    out: dict = {"meta": {"split": "DEV", "n_perm": 299, "n_perm_spatial": 299, "donor_n_perm": 999}}
    print(f"  Index ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)
    rng = np.random.default_rng(20261802)

    # --- 1. Full Stage 2B Null Grid: 3 N x 3 mask x 200 reps ---
    print("\n=== [1] Full Stage 2B Null Grid (3 N x 3 mask x 200 reps) ===", flush=True)
    s2b_grid = {}
    for n_ev in [15_000, 70_000, 150_000]:
        for mr in [1, 6, 12]:
            tc = time.time()
            rec = {
                "rot_coh_p": [], "rot_coh_z": [],
                "rot_z": [], "rot_het_p": [], "rot_lor_p": [], "rot_sp_p": [],
                "gc_z": [], "gc_het_p": [], "gc_lor_p": [], "gc_sp_p": [],
                "incoh_q_p": [], "incoh_q_z": [],
                "incoh_q_comp_adj_p": [], "incoh_q_comp_adj_z": [],
                "axial_2phi_p": [], "axial_2phi_z": [],
                "donor_het_p": [],
            }
            for r in range(200):
                ev, grp = sample_uniform_rejection(win501, probs, valid_fracs, n_ev, rng, n_donors=20)
                dec = idx.decompose(
                    ev, groups_by_c=grp, mask_radius=mr, thin_bp=200, k_twins=8,
                    n_perm=299, n_perm_spatial=299, donor_n_perm=999, include_macro_blocks=False,
                    seed=100_000 + n_ev + mr * 500 + r,
                )
                ra, qg, rc = dec["rot_a1"], dec["q1_gc"], dec["rot_cancellation"]
                rec["rot_coh_p"].append(rc["coh_p"])
                rec["rot_coh_z"].append(rc["coh_z"])
                rec["rot_z"].append(ra["pooled_z"])
                rec["rot_het_p"].append(ra["p_block_het"])
                rec["rot_lor_p"].append(ra["p_lorenz_top10"])
                rec["rot_sp_p"].append(ra["p_spatial_fwer"])
                rec["gc_z"].append(qg["pooled_z"])
                rec["gc_het_p"].append(qg["p_block_het"])
                rec["gc_lor_p"].append(qg["p_lorenz_top10"])
                rec["gc_sp_p"].append(qg["p_spatial_fwer"])
                rec["incoh_q_p"].append(rc["incoh_q_p"])
                rec["incoh_q_z"].append(rc["incoh_q_z"])
                rec["incoh_q_comp_adj_p"].append(rc["incoh_q_comp_adj_p"])
                rec["incoh_q_comp_adj_z"].append(rc["incoh_q_comp_adj_z"])
                rec["axial_2phi_p"].append(rc["axial_2phi_p"])
                rec["axial_2phi_z"].append(rc["axial_2phi_z"])
                rec["donor_het_p"].append(dec["donor_summary"]["p_donor_het"])
                if (r + 1) % 50 == 0:
                    print(f"  S2B null N={n_ev:6d} mr={mr:2d} rep {r+1}/200 ({time.time()-tc:.1f}s, VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)
            key = f"N{n_ev}_mr{mr}"
            cell = {
                "rot_coh": fpr_stats(rec["rot_coh_p"], rec["rot_coh_z"]),
                "rot_a1_z": {"mean": float(np.mean(rec["rot_z"])), "sd": float(np.std(rec["rot_z"], ddof=1)), "fpr_z196": float(np.mean(np.abs(rec["rot_z"]) > 1.96))},
                "rot_het": fpr_stats(rec["rot_het_p"]),
                "rot_lor": fpr_stats(rec["rot_lor_p"]),
                "rot_sp": fpr_stats(rec["rot_sp_p"]),
                "gc_z": {"mean": float(np.mean(rec["gc_z"])), "sd": float(np.std(rec["gc_z"], ddof=1)), "fpr_z196": float(np.mean(np.abs(rec["gc_z"]) > 1.96))},
                "gc_het": fpr_stats(rec["gc_het_p"]),
                "gc_lor": fpr_stats(rec["gc_lor_p"]),
                "gc_sp": fpr_stats(rec["gc_sp_p"]),
                "incoh_q": fpr_stats(rec["incoh_q_p"], rec["incoh_q_z"]),
                "incoh_q_comp_adj": fpr_stats(rec["incoh_q_comp_adj_p"], rec["incoh_q_comp_adj_z"]),
                "axial_2phi": fpr_stats(rec["axial_2phi_p"], rec["axial_2phi_z"]),
                "donor_het": fpr_stats(rec["donor_het_p"]),
            }
            s2b_grid[key] = cell
            print(
                f"  -> {key}: cohP={cell['rot_coh']['fpr_p05']:.3f} het={cell['rot_het']['fpr_p05']:.3f} "
                f"lor={cell['rot_lor']['fpr_p05']:.3f} sp={cell['rot_sp']['fpr_p05']:.3f} "
                f"qAdjP={cell['incoh_q_comp_adj']['fpr_p05']:.3f} 2phiP={cell['axial_2phi']['fpr_p05']:.3f} "
                f"dHet={cell['donor_het']['fpr_p05']:.3f}",
                flush=True,
            )
            out["s2b_null_grid"] = s2b_grid
            save_ckpt(out)

    # --- 2. 50-Rep Exchangeable (K+1) Twin Null Across 6 Real DEV Arms ---
    print("\n=== [2] 50-rep Exchangeable Twin Null Across 6 Real Arms ===", flush=True)
    twin_null_arms = {}
    arm_specs = [
        ("GSE296340_Chem_Dyad", dy_arr, None, None, 1),
        ("SBS17b", sbs17b_ev, None, sbs17b_grp, 6),
        ("SBS7a", sbs7a_ev, None, sbs7a_grp, 6),
        ("HIV1_293T", hiv_293t, None, None, 6),
        ("XRseq_CSB_GGNER", xr_csb_p, xr_csb_s, None, 12),
        ("PROseq_HS30_All", pr_hs_p, pr_hs_s, None, 1),
    ]
    for arm_name, ev_d, st_d, grp_d, mr in arm_specs:
        rz, cp, qaz, qap, hp, lp, sp = [], [], [], [], [], [], []
        for r in range(50):
            dec = idx.decompose(
                ev_d, strands_by_c=st_d, groups_by_c=grp_d, mask_radius=mr, thin_bp=200,
                max_events=100_000, k_twins=8, n_perm=299, n_perm_spatial=299, donor_n_perm=999,
                score_twins_as_events=True, include_macro_blocks=False, seed=200_000 + r,
            )
            ra, rc = dec["rot_a1"], dec["rot_cancellation"]
            rz.append(ra["pooled_z"])
            cp.append(rc["coh_p"])
            qaz.append(rc["incoh_q_comp_adj_z"])
            qap.append(rc["incoh_q_comp_adj_p"])
            hp.append(ra["p_block_het"])
            lp.append(ra["p_lorenz_top10"])
            sp.append(ra["p_spatial_fwer"])
        twin_null_arms[arm_name] = {
            "rot_coh": fpr_stats(cp, rz),
            "incoh_q_comp_adj": fpr_stats(qap, qaz),
            "rot_het": fpr_stats(hp),
            "rot_lor": fpr_stats(lp),
            "rot_sp": fpr_stats(sp),
        }
        print(
            f"  -> twin-null {arm_name:20s}: cohP_FPR={np.mean(np.asarray(cp)<=0.05):.3f} "
            f"mean_rotZ={np.mean(rz):+.2f} qAdj_FPR={np.mean(np.asarray(qap)<=0.05):.3f} sp_FPR={np.mean(np.asarray(sp)<=0.05):.3f}",
            flush=True,
        )
    out["twin_null_6_arms_50rep"] = twin_null_arms
    save_ckpt(out)

    # --- 3. Uniform-Signal Heterogeneity Size Check (50 reps, 100% GSE296340 N=40k) ---
    print("\n=== [3] Uniform-Signal Heterogeneity Size Check (50 reps, N=40k GSE296340) ===", flush=True)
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
    out["uniform_signal_het_size_50rep"] = {
        "rot_het": fpr_stats(uni_hp),
        "rot_lor": fpr_stats(uni_lp),
        "rot_sp": fpr_stats(uni_sp),
        "donor_het": fpr_stats(uni_dp),
    }
    print(f"  -> uniform het FPR@0.05: { {k: v['fpr_p05'] for k, v in out['uniform_signal_het_size_50rep'].items()} }", flush=True)
    save_ckpt(out)

    # --- 4. Density-Matched Planted Hotspot MDE Ladder (5%, 10%, 20%, 40% x 20 reps) ---
    print("\n=== [4] Density-Matched Planted Hotspot MDE Ladder (20 reps/level) ===", flush=True)
    # Build 1-Mb tiles on DEV chroms with both dyad & valid counts >= 200
    mb_tiles = []  # (c, mb_idx, valid_frac_approx, dyad_slice)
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
        for r in range(20):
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
                    got = []
                    need = k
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
            "power_het_05": float(np.mean(np.asarray(hp) <= 0.05)),
            "power_lor_05": float(np.mean(np.asarray(lp) <= 0.05)),
            "power_sp_05": float(np.mean(np.asarray(sp) <= 0.05)),
        }
        print(f"  -> {int(frac*100):2d}% hotspot MDE: {hotspot_ladder[f'hot_{int(frac*100)}pct']}", flush=True)
    out["hotspot_mde_ladder_20rep"] = hotspot_ladder
    save_ckpt(out)

    # --- 5. Steer 54c Dilution vs Jitter vs 50/50 Opposite-Phase Oracles (20 reps, N=40k) ---
    print("\n=== [5] Steer 54c Dilution / Jitter / Opposite-Phase Oracles ===", flush=True)
    def run_oracle_20rep(mode: str, param: float, base_seed: int) -> dict:
        cz, cp, az, ap, qz, qp, ratios = [], [], [], [], [], [], []
        for r in range(20):
            if mode == "dilution":
                n_dy = int(round(40_000 * param))
                n_bg = 40_000 - n_dy
                c_dy = rng.multinomial(n_dy, dy_probs)
                ev_bg, _ = sample_uniform_rejection(win501, probs, valid_fracs, n_bg, rng, n_donors=2)
                ev_o = {}
                for ci, c in enumerate(HG38_DEV_CHROMS):
                    p_dy = rng.choice(dy_arr[c], size=min(int(c_dy[ci]), dy_arr[c].size), replace=False) if c_dy[ci] > 0 else np.empty(0, dtype=np.int64)
                    ev_o[c] = np.unique(np.concatenate([p_dy, ev_bg[c]]))
            else:
                cnts = rng.multinomial(40_000, dy_probs)
                ev_o = {}
                for ci, c in enumerate(HG38_DEV_CHROMS):
                    p = rng.choice(dy_arr[c], size=min(int(cnts[ci]), dy_arr[c].size), replace=False)
                    if mode == "jitter" and param > 0:
                        p = p + np.round(rng.normal(0.0, param, size=p.size)).astype(np.int64)
                    elif mode == "opposite_50_50":
                        # 50% at +0 bp (0 deg), 50% at +5 or +6 bp (mean 5.25 bp = 180 deg)
                        sh = rng.choice(np.array([0, 5, 6], dtype=np.int64), size=p.size, p=[0.5, 0.25, 0.25])
                        p = p + sh
                    ev_o[c] = np.unique(p)
            dec = idx.decompose(
                ev_o, mask_radius=1, thin_bp=200, k_twins=8, n_perm=299, n_perm_spatial=299,
                include_macro_blocks=False, seed=base_seed + r,
            )
            rc = dec["rot_cancellation"]
            cz.append(rc["coh_z"])
            cp.append(rc["coh_p"])
            az.append(rc["axial_2phi_z"])
            ap.append(rc["axial_2phi_p"])
            qz.append(rc["incoh_q_comp_adj_z"])
            qp.append(rc["incoh_q_comp_adj_p"])
            ratios.append(rc["coh_to_incoh_ratio"])
        return {
            "n_reps": 20,
            "coh_z_mean": float(np.mean(cz)),
            "coh_power_05": float(np.mean(np.asarray(cp) <= 0.05)),
            "axial_2phi_z_mean": float(np.mean(az)),
            "axial_2phi_power_05": float(np.mean(np.asarray(ap) <= 0.05)),
            "incoh_q_comp_adj_z_mean": float(np.mean(qz)),
            "incoh_q_comp_adj_power_05": float(np.mean(np.asarray(qp) <= 0.05)),
            "coh_to_incoh_ratio_mean": float(np.mean(ratios)),
        }

    steer54c = {}
    for f in [0.10, 0.25, 0.50, 1.0]:
        steer54c[f"dilution_{f:.2f}"] = run_oracle_20rep("dilution", f, 500_000 + int(f * 1000))
    for sg in [0.0, 2.5, 5.25]:
        steer54c[f"jitter_{sg:.2f}"] = run_oracle_20rep("jitter", sg, 550_000 + int(sg * 100))
    steer54c["opposite_50_50"] = run_oracle_20rep("opposite_50_50", 5.25, 580_000)
    out["steer54c_oracles"] = steer54c
    for k, v in steer54c.items():
        print(
            f"  -> {k:16s}: cohZ={v['coh_z_mean']:+6.1f} 2phiZ={v['axial_2phi_z_mean']:+5.2f}(p05={v['axial_2phi_power_05']:.2f}) "
            f"qAdjZ={v['incoh_q_comp_adj_z_mean']:+5.2f}(p05={v['incoh_q_comp_adj_power_05']:.2f}) ratio={v['coh_to_incoh_ratio_mean']:.3f}",
            flush=True,
        )

    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[2B COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
