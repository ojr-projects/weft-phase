#!/usr/bin/env python3
"""Step 1 statistical verification suite on hg38 DEV (Checks A-D)."""
from __future__ import annotations

import gc
import gzip
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.stats import binom

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks, load_track1_somatic

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
OUT_PATH = Path(__file__).resolve().parent / "results" / "verify_step1_stats_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                kb = int(line.split()[1])
                return kb / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    counts = rng.multinomial(n_total, probs)
    out = {}
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            out[c] = np.empty(0, dtype=np.int64)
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
                picks = rng.choice(cand, size=k_i, replace=False)
                out[c] = np.sort(picks).astype(np.int64)
                break
    return out


def summarize_zs(vals: list[float], ps: list[float] | None = None) -> dict:
    a = np.asarray(vals, dtype=np.float64)
    out = {
        "n": int(a.size),
        "mean": float(np.mean(a)),
        "sd": float(np.std(a, ddof=1)) if a.size > 1 else 0.0,
        "fpr_z196": float(np.mean(np.abs(a) > 1.96)),
    }
    if ps is not None:
        pa = np.asarray(ps, dtype=np.float64)
        out["fpr_p05"] = float(np.mean(pa <= 0.05))
    return out


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()
    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}
    print(f"DEV index built in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)

    rng = np.random.default_rng(20261214)

    # Check A: 30x N=70k uniform MH K-twins z_gc
    print("=== Check A: 30x N=70k DEV uniform MH z_gc ===", flush=True)
    z_gc_a, p_gc_a, d_gc_a = [], [], []
    for r in range(30):
        ev = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng)
        sc = idx.scan(ev, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=1000 + r)
        ro = sc["q1"]["delta_gc_core_minus_flank"]
        z_gc_a.append(ro["z_score"])
        p_gc_a.append(ro["p_two_sided"])
        d_gc_a.append(ro["estimate"])
        if (r + 1) % 10 == 0:
            print(f"    rep {r+1}/30 (elapsed {time.time()-t0:.1f}s, VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)
    sum_a = summarize_zs(z_gc_a, p_gc_a)
    sum_a["mean_d_gc"] = float(np.mean(d_gc_a))
    print(f"  Check A: mean(z_gc)={sum_a['mean']:+.3f}, sd={sum_a['sd']:.3f}, FPR(|z|>1.96)={sum_a['fpr_z196']:.3f}, FPR(p<=0.05)={sum_a['fpr_p05']:.3f}", flush=True)

    # Check B: 30x unequal-density compare_pair null (N_A=100k dense vs N_B=15k sparse)
    print("\n=== Check B: 30x unequal-density compare_pair null (100k vs 15k) ===", flush=True)
    b_metrics = {k: {"z": [], "p": []} for k in ("delta_gc_cmf_diff", "delta_incoh_cmf_diff", "p_coh_cmf_diff")}
    for r in range(30):
        ev_a = sample_uniform_rejection(win501, probs, valid_fracs, 100_000, rng)
        ev_b = sample_uniform_rejection(win501, probs, valid_fracs, 15_000, rng)
        cmp_res = idx.compare_pair(
            ev_a, ev_b, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=2000 + r
        )
        for k in b_metrics:
            b_metrics[k]["z"].append(cmp_res[k]["z_score"])
            b_metrics[k]["p"].append(cmp_res[k]["p_two_sided"])
        if (r + 1) % 10 == 0:
            print(f"    rep {r+1}/30 (elapsed {time.time()-t0:.1f}s, VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)
    sum_b = {k: summarize_zs(v["z"], v["p"]) for k, v in b_metrics.items()}
    for k, s in sum_b.items():
        print(f"  Check B [{k}]: mean={s['mean']:+.3f}, sd={s['sd']:.3f}, FPR(|z|>1.96)={s['fpr_z196']:.3f}, FPR(p<=0.05)={s['fpr_p05']:.3f}", flush=True)

    # Check C: 20x real GSE296340 DEV score_twins_as_events=True (exchangeable K+1 null)
    print("\n=== Check C: 20x real GSE296340 DEV score_twins_as_events=True ===", flush=True)
    dyad_path = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
    dy_p = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(dyad_path, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            dy_p[c].append(int(p[1]))
    dy_arr = {c: np.sort(np.asarray(dy_p[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}
    rot_z_c, coh_p_c, p_het_c, p_lor_c, p_sp_c, adj_z_c, adj_p_c = [], [], [], [], [], [], []
    for r in range(20):
        dec_n = idx.decompose(
            dy_arr,
            mask_radius=6,
            thin_bp=200,
            k_twins=8,
            n_perm=299,
            n_perm_spatial=299,
            donor_n_perm=999,
            score_twins_as_events=True,
            include_macro_blocks=False,
            seed=3000 + r,
        )
        ra = dec_n["rot_a1"]
        rc = dec_n["rot_cancellation"]
        rot_z_c.append(ra["pooled_z"])
        coh_p_c.append(rc["coh_p"])
        p_het_c.append(ra["p_block_het"])
        p_lor_c.append(ra["p_lorenz_top10"])
        p_sp_c.append(ra["p_spatial_fwer"])
        adj_z_c.append(rc["incoh_q_comp_adj_z"])
        adj_p_c.append(rc["incoh_q_comp_adj_p"])
    sum_c = {
        "rot_z": summarize_zs(rot_z_c, coh_p_c),
        "coh_p_fpr05": float(np.mean(np.asarray(coh_p_c) <= 0.05)),
        "p_het_fpr05": float(np.mean(np.asarray(p_het_c) <= 0.05)),
        "p_lor_fpr05": float(np.mean(np.asarray(p_lor_c) <= 0.05)),
        "p_sp_fpr05": float(np.mean(np.asarray(p_sp_c) <= 0.05)),
        "incoh_q_comp_adj_z": summarize_zs(adj_z_c, adj_p_c),
    }
    print(f"  Check C [rotZ]: mean={sum_c['rot_z']['mean']:+.3f}, sd={sum_c['rot_z']['sd']:.3f}, FPR(|z|>1.96)={sum_c['rot_z']['fpr_z196']:.3f}, coh_p_FPR05={sum_c['coh_p_fpr05']:.3f}", flush=True)
    print(f"  Check C [decomp]: het_FPR={sum_c['p_het_fpr05']:.3f}, lor_FPR={sum_c['p_lor_fpr05']:.3f}, sp_FPR={sum_c['p_sp_fpr05']:.3f}", flush=True)
    print(f"  Check C [incoh_q_comp_adj_z]: mean={sum_c['incoh_q_comp_adj_z']['mean']:+.3f}, sd={sum_c['incoh_q_comp_adj_z']['sd']:.3f}, FPR(p<=0.05)={sum_c['incoh_q_comp_adj_z']['fpr_p05']:.3f}", flush=True)

    # Check D: 20x XRseq_CSB_GGNER DEV twin-null + real CSB/XPC comparison (Steer 62d: no single-draw gates)
    print("\n=== Check D: XRseq_CSB & XRseq_XPC DEV + 20x CSB twin-null ===", flush=True)
    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    prefixes = sorted({k.split("__")[0] for k in xr.files if k.endswith("__p")})
    sum_d = {}
    dec_for_cmp = {}
    csb_tw_rot_z, csb_tw_coh_p, csb_tw_adj_z, csb_tw_adj_p = [], [], [], []
    for pref in prefixes:
        ev_x = {c: xr[f"{pref}__{c}__p"] for c in HG38_DEV_CHROMS if f"{pref}__{c}__p" in xr.files}
        str_x = {c: xr[f"{pref}__{c}__s"] for c in HG38_DEV_CHROMS if f"{pref}__{c}__s" in xr.files}
        want_blocks = pref in ("XRseq_CSB_GGNER", "XRseq_XPC_TCNER")
        dec_x = idx.decompose(
            ev_x,
            strands_by_c=str_x if str_x else None,
            mask_radius=12,
            thin_bp=200,
            k_twins=8,
            n_perm=299,
            n_perm_spatial=299,
            donor_n_perm=999,
            include_macro_blocks=want_blocks,
            seed=42,
        )
        if want_blocks:
            dec_for_cmp[pref] = dec_x
        rc = dec_x["rot_cancellation"]
        sum_d[pref] = {
            "n_events": int(dec_x["rot_a1"]["n_events"]),
            "rot_z": float(dec_x["rot_a1"]["pooled_z"]),
            "coh_p": float(rc["coh_p"]),
            "incoh_q_z": float(rc["incoh_q_z"]),
            "incoh_q_comp_adj_mean": float(rc["incoh_q_comp_adj_mean"]),
            "incoh_q_comp_adj_se": float(rc["incoh_q_comp_adj_se"]),
            "incoh_q_comp_adj_z": float(rc["incoh_q_comp_adj_z"]),
            "incoh_q_comp_adj_p": float(rc["incoh_q_comp_adj_p"]),
            "c_gc": float(dec_x["q1_gc"]["pooled_mean"]),
        }
        print(
            f"  {pref:20s} (n={sum_d[pref]['n_events']:6d}): rotZ={sum_d[pref]['rot_z']:+.2f} (coh_p={sum_d[pref]['coh_p']:.4f}), "
            f"incoh_q_z={sum_d[pref]['incoh_q_z']:+.2f} -> comp_adj_z={sum_d[pref]['incoh_q_comp_adj_z']:+.2f} "
            f"(p={sum_d[pref]['incoh_q_comp_adj_p']:.4f})",
            flush=True,
        )
        if pref == "XRseq_CSB_GGNER":
            for tr in range(20):
                dec_tw = idx.decompose(
                    ev_x,
                    strands_by_c=str_x if str_x else None,
                    mask_radius=12,
                    thin_bp=200,
                    k_twins=8,
                    n_perm=299,
                    n_perm_spatial=299,
                    donor_n_perm=999,
                    score_twins_as_events=True,
                    include_macro_blocks=False,
                    seed=777 + tr,
                )
                rc_tw = dec_tw["rot_cancellation"]
                csb_tw_rot_z.append(float(dec_tw["rot_a1"]["pooled_z"]))
                csb_tw_coh_p.append(float(rc_tw["coh_p"]))
                csb_tw_adj_z.append(float(rc_tw["incoh_q_comp_adj_z"]))
                csb_tw_adj_p.append(float(rc_tw["incoh_q_comp_adj_p"]))
    csb_twin_null_20rep = {
        "rot_z": summarize_zs(csb_tw_rot_z, csb_tw_coh_p),
        "coh_p_fpr05": float(np.mean(np.asarray(csb_tw_coh_p) <= 0.05)),
        "incoh_q_comp_adj": summarize_zs(csb_tw_adj_z, csb_tw_adj_p),
    }
    print(
        f"  XRseq_CSB_GGNER 20x twin-null: rot_sd={csb_twin_null_20rep['rot_z']['sd']:.3f}, "
        f"coh_p_FPR={csb_twin_null_20rep['coh_p_fpr05']:.3f}, "
        f"comp_adj_FPR={csb_twin_null_20rep['incoh_q_comp_adj']['fpr_p05']:.3f}",
        flush=True,
    )

    cmp_csb_xpc = corduroy.compare_decomposition_pair(
        dec_for_cmp["XRseq_CSB_GGNER"], dec_for_cmp["XRseq_XPC_TCNER"], n_perm=999, n_boot=200, seed=42
    )
    print(
        f"  CSB vs XPC macroblock diff: incoh_q_comp_adj_z={cmp_csb_xpc['incoh_q_comp_adj_diff']['z_score']:+.2f} "
        f"(p={cmp_csb_xpc['incoh_q_comp_adj_diff']['p_two_sided']:.4f}), rot_c_diff_z={cmp_csb_xpc['rot_c_diff']['z_score']:+.2f}",
        flush=True,
    )

    vmhwm = read_vmhwm_gb()
    # Exact 99% two-sided binomial FPR@0.05 upper bounds (alpha=0.01 -> ppf 0.995)
    hi_30 = float(binom.ppf(0.995, 30, 0.05) / 30.0)
    hi_20 = float(binom.ppf(0.995, 20, 0.05) / 20.0)
    gates = {
        "vmhwm_lt_12gb": bool(vmhwm < 12.0),
        "binom_bounds": {"n30_p05_hi99": hi_30, "n20_p05_hi99": hi_20},
        "check_a_mean_ok": bool(abs(sum_a["mean"]) <= 2.576 / float(np.sqrt(30.0))),
        "check_a_sd_ok": bool(0.65 <= sum_a["sd"] <= 1.45),
        "check_a_fpr_ok": bool(sum_a["fpr_p05"] <= hi_30),
        "check_b_fpr_ok": bool(all(v["fpr_p05"] <= hi_30 for v in sum_b.values())),
        "check_c_rot_mean_ok": bool(abs(sum_c["rot_z"]["mean"]) <= 2.576 / float(np.sqrt(20.0))),
        "check_c_rot_sd_ok": bool(0.70 <= sum_c["rot_z"]["sd"] <= 1.40),
        "check_c_coh_fpr_ok": bool(sum_c["coh_p_fpr05"] <= hi_20),
        "check_c_het_fpr_ok": bool(sum_c["p_het_fpr05"] <= hi_20),
        "check_c_lor_fpr_ok": bool(sum_c["p_lor_fpr05"] <= hi_20),
        "check_c_sp_fpr_ok": bool(sum_c["p_sp_fpr05"] <= hi_20),
        "check_c_q_adj_fpr_ok": bool(sum_c["incoh_q_comp_adj_z"]["fpr_p05"] <= hi_20),
        "check_d_twin_rot_sd_ok": bool(0.70 <= csb_twin_null_20rep["rot_z"]["sd"] <= 1.40),
        "check_d_twin_coh_fpr_ok": bool(csb_twin_null_20rep["coh_p_fpr05"] <= hi_20),
        "check_d_twin_q_adj_fpr_ok": bool(csb_twin_null_20rep["incoh_q_comp_adj"]["fpr_p05"] <= hi_20),
    }
    print(f"\nStep 1 Gates: {gates} | Peak VmHWM={vmhwm:.2f} GB | elapsed={time.time() - t0:.1f}s", flush=True)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(
        json.dumps(
            {
                "vmhwm_gb": vmhwm,
                "check_a": sum_a,
                "check_b": sum_b,
                "check_c": sum_c,
                "check_d": sum_d,
                "csb_twin_null_20rep": csb_twin_null_20rep,
                "cmp_csb_xpc": cmp_csb_xpc,
                "gates": gates,
            },
            indent=2,
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    try:
        main()
    except BaseException:
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        raise
