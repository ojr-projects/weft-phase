#!/usr/bin/env python3
"""Pass 18 Milestone 2A: DEV-Only Q1-Q4 Calibration Sweep (n_perm=999, n_boot=200)."""
from __future__ import annotations

import gc
import gzip
import json
import re
import sys
import time
from collections import Counter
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
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
DYAD_PATH = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
OUT_PATH = Path(__file__).resolve().parent / "results" / "pass18_cal_q1_q4_dev.json"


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
    with_strands: bool = False,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray] | None]:
    counts = rng.multinomial(n_total, probs)
    ev_out = {}
    str_out = {} if with_strands else None
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            if str_out is not None:
                str_out[c] = np.empty(0, dtype=np.int8)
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
                if str_out is not None:
                    str_out[c] = rng.choice(np.array([-1, 1], dtype=np.int8), size=k_i)
                break
    return ev_out, str_out


def summarize_scalar(vals: list[dict]) -> dict:
    zs = np.asarray([v["z_score"] for v in vals], dtype=np.float64)
    ps = np.asarray([v["p_two_sided"] for v in vals], dtype=np.float64)
    es = np.asarray([v["estimate"] for v in vals], dtype=np.float64)
    return {
        "n": int(zs.size),
        "mean_est": float(np.mean(es)),
        "mean_z": float(np.mean(zs)),
        "sd_z": float(np.std(zs, ddof=1)) if zs.size > 1 else 0.0,
        "fpr_p05": float(np.mean(ps <= 0.05)),
        "fpr_p01": float(np.mean(ps <= 0.01)),
        "fpr_z196": float(np.mean(np.abs(zs) > 1.96)),
    }


def save_ckpt(data: dict) -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[2A] Loading hg38 DEV split, real control arms, and Steer 51e motif pool...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    sbs17b_ev = t1_all["SBS17b"][0]
    del t1_all
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)

    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    # Pre-collect central 10-bp periodic motif burst [AT]{3}[GC]{2}[AT]{3}[GC]{2} for Steer 51e oracle-fail
    motif_re = re.compile(r"[AT]{3}[GC]{2}[AT]{3}[GC]{2}")
    motif_pool: dict[str, np.ndarray] = {}
    for c in HG38_DEV_CHROMS:
        if c not in HG38_DEV_SET:  # VERY FIRST GUARD
            continue
        seq = hg38_seqs[c]
        w = win501[c]
        pts = [m.start() + 5 for m in motif_re.finditer(seq) if 252 <= m.start() + 5 < len(seq) - 252 and w[m.start() + 5]]
        motif_pool[c] = np.asarray(pts, dtype=np.int64)
    motif_counts = np.array([motif_pool[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    motif_probs = motif_counts / motif_counts.sum()
    print(f"  Motif burst pool total valid DEV loci: {int(motif_counts.sum()):,}", flush=True)

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}

    # Load PROseq_HS30_All from cache
    pr_npz = np.load(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    proseq_hs30_p = {c: pr_npz[f"PROseq_HS30_All__{c}__p"] for c in HG38_DEV_CHROMS}
    proseq_hs30_s = {c: pr_npz[f"PROseq_HS30_All__{c}__s"] for c in HG38_DEV_CHROMS}
    del pr_npz

    out: dict = {"meta": {"split": "DEV", "n_perm": 999, "n_boot": 200}}
    print(f"  Index ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB", flush=True)

    rng = np.random.default_rng(20261801)

    # --- 1. Unstranded Q1 Null Grid: 3 N x 3 mask x 200 reps ---
    print("\n=== [1] Unstranded Q1 Null Grid (3 N x 3 mask x 200 reps) ===", flush=True)
    q1_grid = {}
    null_n70_m6_raw = []
    q1_fields = [
        "delta_gc_core_minus_flank",
        "delta_poly_at_core_minus_flank",
        "delta_incoh_core_minus_flank",
        "p_coh_core_minus_flank",
        "coh_on_minus_sb_core",
    ]
    for n_ev in [15_000, 70_000, 150_000]:
        for mr in [1, 6, 12]:
            t_c = time.time()
            recs = {f: [] for f in q1_fields}
            calls = Counter()
            for r in range(200):
                ev, _ = sample_uniform_rejection(win501, probs, valid_fracs, n_ev, rng, False)
                sc = idx.scan(ev, template=tmpl, mask_radius=mr, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=10_000 + n_ev + mr * 500 + r)
                q1 = sc["q1"]
                for f in q1_fields:
                    recs[f].append(q1[f])
                calls[q1["call"]] += 1
                if n_ev == 70_000 and mr == 6:
                    null_n70_m6_raw.append({
                        "est": float(q1["p_coh_core_minus_flank"]["estimate"]),
                        "p": float(q1["p_coh_core_minus_flank"]["p_two_sided"]),
                    })
                if (r + 1) % 50 == 0:
                    print(f"  Q1 null N={n_ev:6d} mr={mr:2d} rep {r+1}/200 ({time.time()-t_c:.1f}s, VmHWM={read_vmhwm_gb():.2f} GB)", flush=True)
            cell = {f: summarize_scalar(recs[f]) for f in q1_fields}
            cell["q1_call_counts"] = dict(calls)
            key = f"N{n_ev}_mr{mr}"
            q1_grid[key] = cell
            print(
                f"  -> {key}: FPR@0.05 gc={cell['delta_gc_core_minus_flank']['fpr_p05']:.3f} "
                f"pat={cell['delta_poly_at_core_minus_flank']['fpr_p05']:.3f} "
                f"inc={cell['delta_incoh_core_minus_flank']['fpr_p05']:.3f} "
                f"pCoh={cell['p_coh_core_minus_flank']['fpr_p05']:.3f} "
                f"on_sb={cell['coh_on_minus_sb_core']['fpr_p05']:.3f} | mean_z_gc={cell['delta_gc_core_minus_flank']['mean_z']:+.3f}",
                flush=True,
            )
            out["q1_null_grid"] = q1_grid
            save_ckpt(out)

    # --- 2. Stranded Q2 Null (N=70k, mr=6, 200 reps) ---
    print("\n=== [2] Stranded Q2 Null (N=70k, mr=6, 200 reps) ===", flush=True)
    q2_fields = [
        "asym_gc_down_minus_up",
        "asym_poly_at_down_minus_up",
        "asym_incoh_down_minus_up",
        "asym_aa_minus_tt_down_minus_up",
    ]
    q2_recs = {f: [] for f in q2_fields}
    id_flags = {k: [] for k in ("q2_identifiable", "q2_identifiable_gc", "q2_identifiable_incoh", "q2_identifiable_coh")}
    t_q2 = time.time()
    for r in range(200):
        ev, st = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng, True)
        sc = idx.scan(ev, strands_by_c=st, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=40_000 + r)
        q2 = sc["q2"]
        for f in q2_fields:
            q2_recs[f].append(q2[f])
        for k in id_flags:
            id_flags[k].append(1 if q2[k] else 0)
        if (r + 1) % 50 == 0:
            print(f"  Q2 stranded null rep {r+1}/200 ({time.time()-t_q2:.1f}s)", flush=True)
    out["q2_stranded_null"] = {
        **{f: summarize_scalar(q2_recs[f]) for f in q2_fields},
        "false_identifiable_rates": {k: float(np.mean(v)) for k, v in id_flags.items()},
    }
    print(f"  -> Q2 false-id rates: {out['q2_stranded_null']['false_identifiable_rates']}", flush=True)
    save_ckpt(out)

    # --- 3. Steer 51e Motif-Burst Oracle-Fail (20 reps, N=20k, mr=1 vs mr=20) ---
    print("\n=== [3] Steer 51e Motif-Burst Oracle-Fail (20 reps, N=20k, mr=1 vs mr=20) ===", flush=True)
    oracle_res = {}
    for mr in [1, 20]:
        ratios, pcohs, calls_m = [], [], Counter()
        for r in range(20):
            cnts = rng.multinomial(20_000, motif_probs)
            ev_m = {c: np.sort(rng.choice(motif_pool[c], size=min(int(k), motif_pool[c].size), replace=False)) for c, k in zip(HG38_DEV_CHROMS, cnts)}
            sc = idx.scan(ev_m, template=tmpl, mask_radius=mr, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=50_000 + mr * 100 + r)
            q1 = sc["q1"]
            ratios.append(float(q1["coh_vs_sb_ratio"]))
            pcohs.append(float(q1["p_coh_core_minus_flank"]["estimate"]))
            calls_m[q1["call"]] += 1
        oracle_res[f"mr{mr}"] = {
            "mean_coh_vs_sb_ratio": float(np.mean(ratios)),
            "mean_pcoh_cmf": float(np.mean(pcohs)),
            "call_counts": dict(calls_m),
        }
        print(f"  -> motif mr={mr:2d}: ratio={np.mean(ratios):.2f}, pCoh={np.mean(pcohs):+.5f}, calls={dict(calls_m)}", flush=True)
    out["steer51e_motif_oracle"] = oracle_res
    save_ckpt(out)

    # --- 4. q1_pcoh_floor ROC Sensitivity ---
    print("\n=== [4] q1_pcoh_floor ROC Sensitivity ===", flush=True)
    real_arms_roc = {}
    for name, ev_d, st_d, mr in [
        ("PFV_WT", pfv_wt, None, 6),
        ("PFV_Naked", pfv_nak, None, 6),
        ("UV_CPD_Cell", uv_cell, None, 1),
        ("UV_CPD_Naked", uv_nak, None, 1),
        ("SBS17b", sbs17b_ev, None, 6),
        ("PROseq_HS30_All", proseq_hs30_p, proseq_hs30_s, 1),
    ]:
        sc = idx.scan(ev_d, strands_by_c=st_d, template=tmpl, mask_radius=mr, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        real_arms_roc[name] = {
            "n_matched": int(sc["n_matched_pairs"]),
            "pcoh_est": float(sc["q1"]["p_coh_core_minus_flank"]["estimate"]),
            "pcoh_p": float(sc["q1"]["p_coh_core_minus_flank"]["p_two_sided"]),
            "call_at_default_002": sc["q1"]["call"],
        }
    roc_table = {}
    for fl in [0.0, 0.005, 0.01, 0.02, 0.04]:
        null_fp = float(np.mean([(x["p"] <= 0.05 and x["est"] > fl) for x in null_n70_m6_raw]))
        arms_hit = {k: bool(v["pcoh_p"] <= 0.05 and v["pcoh_est"] > fl) for k, v in real_arms_roc.items()}
        roc_table[str(fl)] = {"null_fpr_N70k_mr6": null_fp, "real_arms_rot_core": arms_hit}
    out["q1_pcoh_floor_roc"] = {"real_arms": real_arms_roc, "floors": roc_table}
    save_ckpt(out)

    # --- 5. Paired compare_pair Null (50 reps, 100k vs 15k) & Real Controls ---
    print("\n=== [5] Paired compare_pair Null (50 reps, 100k vs 15k) & Real Controls ===", flush=True)
    cmp_fields = ("delta_gc_cmf_diff", "delta_incoh_cmf_diff", "p_coh_cmf_diff")
    cmp_recs = {k: [] for k in cmp_fields}
    for r in range(50):
        eva, _ = sample_uniform_rejection(win501, probs, valid_fracs, 100_000, rng, False)
        evb, _ = sample_uniform_rejection(win501, probs, valid_fracs, 15_000, rng, False)
        cr = idx.compare_pair(eva, evb, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=60_000 + r)
        for k in cmp_fields:
            cmp_recs[k].append(cr[k])
    cmp_null = {k: summarize_scalar(v) for k, v in cmp_recs.items()}
    cmp_pfv = idx.compare_pair(pfv_wt, pfv_nak, template=tmpl, mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    cmp_uv = idx.compare_pair(uv_cell, uv_nak, template=tmpl, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    out["compare_pair_calibration"] = {
        "unequal_density_null_50rep": cmp_null,
        "PFV_WT_vs_Naked": cmp_pfv,
        "UV_CPD_Cell_vs_Naked": cmp_uv,
    }
    print(f"  -> compare_pair null FPR@0.05: { {k: v['fpr_p05'] for k, v in cmp_null.items()} }", flush=True)
    save_ckpt(out)

    # --- 6. Q4 Null & Jitter / Symmetric SHL Ladder ---
    print("\n=== [6] Q4 Null False-Identifiability & Jitter/SHL Ladder ===", flush=True)
    q4_null_verdicts = Counter()
    for r in range(200):
        ev, _ = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng, False)
        sc = idx.scan(ev, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=70_000 + r)
        q4_null_verdicts[sc["q4"]["q4_verdict"]] += 1
    q4_null_id_rate = float(q4_null_verdicts.get("IDENTIFIABLE_SHL", 0) / 200.0)
    print(f"  -> Q4 null IDENTIFIABLE_SHL rate (200 reps): {q4_null_id_rate:.3f} ({dict(q4_null_verdicts)})", flush=True)

    # Load GSE296340 dyads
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

    def run_shl_jitter_cell(shift_bp: float, sigma_bp: float, n_reps: int = 15, base_seed: int = 80_000) -> dict:
        s_gc, s_inc, r2_gc, r2_inc = [], [], [], []
        verdicts = Counter()
        for r in range(n_reps):
            cnts = rng.multinomial(40_000, dy_probs)
            ev_s = {}
            for c, k in zip(HG38_DEV_CHROMS, cnts):
                p = rng.choice(dy_arr[c], size=min(int(k), dy_arr[c].size), replace=False)
                if shift_bp > 0.0:
                    p = p + np.round(rng.choice(np.array([-1, 1], dtype=np.int64), size=p.size) * shift_bp).astype(np.int64)
                if sigma_bp > 0.0:
                    p = p + np.round(rng.normal(0.0, sigma_bp, size=p.size)).astype(np.int64)
                ev_s[c] = np.sort(p)
            sc = idx.scan(ev_s, template=tmpl, mask_radius=1, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=base_seed + r)
            q4 = sc["q4"]
            verdicts[q4["q4_verdict"]] += 1
            if q4["s_hat_gc_bp"] is not None:
                s_gc.append(q4["s_hat_gc_bp"])
            if q4["s_hat_incoh_bp"] is not None:
                s_inc.append(q4["s_hat_incoh_bp"])
            if q4["r2_gc_best"] is not None:
                r2_gc.append(q4["r2_gc_best"])
            if q4["r2_incoh_best"] is not None:
                r2_inc.append(q4["r2_incoh_best"])
        return {
            "n_reps": n_reps,
            "identifiable_rate": float(verdicts.get("IDENTIFIABLE_SHL", 0) / n_reps),
            "verdicts": dict(verdicts),
            "s_hat_gc_mean": float(np.mean(s_gc)) if s_gc else None,
            "s_hat_incoh_mean": float(np.mean(s_inc)) if s_inc else None,
            "r2_gc_mean": float(np.mean(r2_gc)) if r2_gc else None,
            "r2_incoh_mean": float(np.mean(r2_inc)) if r2_inc else None,
        }

    jitter_ladder = {f"sigma_{sg}": run_shl_jitter_cell(0.0, sg, 15, 80_000 + int(sg * 100)) for sg in [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 70.0]}
    shl36_ladder = {f"shl36.5_sigma_{sg}": run_shl_jitter_cell(36.5, sg, 15, 85_000 + int(sg * 100)) for sg in [0.0, 10.0, 20.0, 30.0]}
    out["q4_calibration"] = {
        "null_200rep_verdicts": dict(q4_null_verdicts),
        "null_false_identifiable_rate": q4_null_id_rate,
        "dyad_jitter_ladder": jitter_ladder,
        "dyad_shl36_5_plus_jitter_ladder": shl36_ladder,
    }
    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[2A COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
