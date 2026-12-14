#!/usr/bin/env python3
"""Pass 20 DEV Investigation: Steer 69(a,b), Steer 71(b), and Steer 72(a).

STRICT SPLIT GUARD:
- Calls `enforce_corduroy_split_lock("DEV")` before reading any data.
- Uses ONLY `HG38_DEV_CHROMS`, checked FIRST in every parser loop.
- Routes split caches through `guarded_np_load`.
- NEVER reads `VAL_DEV` or `VAULT_FINAL`.
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import binom

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_np_load
from data_loaders import load_hg38_split_and_masks, load_track1_somatic

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
PROSEQ_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache/proseq_gse89230_dev.npz")
PASS19_Q_JSON = REPO_ROOT / "investigations" / "structural_decomposition" / "results" / "pass19_q1_q4_and_pairs_dev.json"
OUT_PATH = REPO_ROOT / "investigations" / "structural_decomposition" / "results" / "pass20_steers69_71_dev.json"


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


def _exact_binom_bounds(n: int, alpha: float) -> dict:
    lo_c = int(binom.ppf(0.005, n, alpha))
    hi_c = int(binom.ppf(0.995, n, alpha))
    hi_1s = int(binom.ppf(0.99, n, alpha))
    return {
        "alpha": alpha,
        "two_sided_99_rate": [lo_c / n, hi_c / n],
        "one_sided_upper_99_rate": hi_1s / n,
    }


def _summarize_donor_pvals(pvals: list[float]) -> dict:
    arr = np.asarray(pvals, dtype=np.float64)
    n = int(arr.size)
    r05 = float(np.mean(arr <= 0.05))
    r01 = float(np.mean(arr <= 0.01))
    b05 = _exact_binom_bounds(n, 0.05)
    b01 = _exact_binom_bounds(n, 0.01)
    in_b05 = bool(b05["two_sided_99_rate"][0] - 1e-12 <= r05 <= b05["two_sided_99_rate"][1] + 1e-12)
    in_b01 = bool(b01["two_sided_99_rate"][0] - 1e-12 <= r01 <= b01["two_sided_99_rate"][1] + 1e-12)
    return {
        "n_reps": n,
        "rej_p05_count": int(np.sum(arr <= 0.05)),
        "rej_p05_rate": r05,
        "rej_p01_count": int(np.sum(arr <= 0.01)),
        "rej_p01_rate": r01,
        "bound_99_p05": b05,
        "bound_99_p01": b01,
        "within_99_two_sided_bounds": bool(in_b05 and in_b01),
        "p_min": float(np.min(arr)),
        "p_median": float(np.median(arr)),
        "p_max": float(np.max(arr)),
    }


def _build_elongating_genebody_masks_dev(win501: dict[str, np.ndarray]) -> dict[int, dict[str, np.ndarray]]:
    """Boolean masks matching stage_extra_dev_datasets.py:355 elongating gene-body rule on DEV."""
    masks = {
        1: {c: np.zeros(win501[c].size, dtype=bool) for c in HG38_DEV_CHROMS},
        -1: {c: np.zeros(win501[c].size, dtype=bool) for c in HG38_DEV_CHROMS},
    }
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            if p[2] != "transcript":
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            ts = s0 if st > 0 else e0
            lo = max(s0 + 500, ts + 1000) if st > 0 else (s0 + 500)
            hi = (e0 - 500) if st > 0 else min(e0 - 500, ts - 1000)
            if hi >= lo:
                lc = len(masks[st][c])
                lo_c = max(252, lo)
                hi_c = min(lc - 253, hi)
                if hi_c >= lo_c:
                    masks[st][c][lo_c : hi_c + 1] = True
    for st in (1, -1):
        for c in HG38_DEV_CHROMS:
            masks[st][c] &= win501[c]
    return masks


def _sample_tx_ctrl(
    pro_p: dict[str, np.ndarray],
    pro_s: dict[str, np.ndarray],
    gb_masks: dict[int, dict[str, np.ndarray]],
    rng: np.random.Generator,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    out_p, out_s = {}, {}
    for c in HG38_DEV_CHROMS:
        pa, sa = pro_p[c], pro_s[c]
        ps_parts, ss_parts = [], []
        for st in (1, -1):
            k = int(np.count_nonzero(sa == st))
            if k <= 0:
                continue
            cand = np.flatnonzero(gb_masks[st][c])
            pk = cand if cand.size <= k else rng.choice(cand, size=k, replace=False)
            ps_parts.append(pk.astype(np.int64))
            ss_parts.append(np.full(pk.size, st, dtype=np.int8))
        if not ps_parts:
            out_p[c] = np.empty(0, dtype=np.int64)
            out_s[c] = np.empty(0, dtype=np.int8)
        else:
            p_cat = np.concatenate(ps_parts)
            s_cat = np.concatenate(ss_parts)
            ord_i = np.argsort(p_cat)
            out_p[c] = p_cat[ord_i]
            out_s[c] = s_cat[ord_i]
    return out_p, out_s


def _outer_phi(sc: dict) -> float:
    x = np.arange(-200, 201, 5)
    amp = np.asarray(sc["coh_amp"], dtype=np.float64)
    phi = np.asarray(sc["coh_phi_deg"], dtype=np.float64)
    m = (np.abs(x) >= 15) & (np.abs(x) <= 65)
    z = np.mean(amp[m] * np.exp(1j * np.deg2rad(phi[m])))
    return float(np.rad2deg(np.angle(z)))


def _retabulate_steer72a() -> dict:
    q = json.loads(PASS19_Q_JSON.read_text(encoding="utf-8"))
    arms = json.loads(json.dumps(q["q1_roc_and_raw_q4"]["arms"]))
    if "SBS5" in arms:
        arms["SBS5"]["class"] = "positive"
    floors_eval = {}
    for fl in [0.0, 0.003, 0.005, 0.008, 0.01, 0.02]:
        fn_pos, fp_nonpos = [], []
        n_pos_det = 0
        for nm, rec in arms.items():
            hit = bool(rec["pcoh_cmf_p"] <= 0.05 and rec["pcoh_cmf_est"] > fl and rec["onsb_ok"])
            if rec["class"] == "positive":
                if hit:
                    n_pos_det += 1
                else:
                    fn_pos.append(nm)
            else:
                if hit:
                    fp_nonpos.append(nm)
        n_pos_tot = sum(1 for r in arms.values() if r["class"] == "positive")
        n_nonpos_tot = len(arms) - n_pos_tot
        floors_eval[str(fl)] = {
            "n_pos_detected": n_pos_det,
            "n_pos_total": n_pos_tot,
            "n_fp_nonpositive": len(fp_nonpos),
            "n_nonpos_total": n_nonpos_tot,
            "false_negative_positives": fn_pos,
            "false_positive_nonpositives": fp_nonpos,
        }
    return {
        "note": "Reclassified SBS5 from negative_control to positive (replicated in legacy held-out Track 1).",
        "n_positives": 11,
        "n_non_positives": 7,
        "floor_summary": floors_eval,
    }


def _sample_uniform_rejection(win501: dict[str, np.ndarray], probs: np.ndarray, valid_fracs: dict[str, float], total_n: int, rng: np.random.Generator) -> dict[str, np.ndarray]:
    counts = rng.multinomial(total_n, probs)
    ev_out = {}
    for c, k_i in zip(HG38_DEV_CHROMS, counts):
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            continue
        w = win501[c]
        hi = len(w) - 252
        need = int(k_i / max(valid_fracs[c], 0.05) * 1.15) + 64
        while True:
            cand = rng.integers(252, hi, size=need, dtype=np.int64)
            cand = np.unique(cand[w[cand]])
            if cand.size >= k_i:
                ev_out[c] = np.sort(rng.choice(cand, size=k_i, replace=False)).astype(np.int64)
                break
            need = int(need * 1.5) + 64
    return ev_out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default="initial", choices=["initial", "post_fix"])
    parser.add_argument("--skip-proseq", action="store_true")
    args = parser.parse_args()

    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print(f"[Pass20 DEV tag={args.tag}] Loading hg38 DEV masks & Track 1...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    s17_p, s17_g = t1_all["SBS17b"]
    s7a_p, s7a_g = t1_all["SBS7a"]
    del t1_all
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    out = json.loads(OUT_PATH.read_text(encoding="utf-8")) if OUT_PATH.exists() else {"meta": {"split": "DEV"}}

    # Block 1: Steer 69(a/b) 200-rep twin-null p_donor_het on SBS17b & SBS7a
    print("\n=== [1] Steer 69(a/b): 200-rep Twin-Null p_donor_het (SBS17b, SBS7a) ===", flush=True)
    donor_tn = {}
    for arm_n, ev_d, grp_d in [("SBS17b", s17_p, s17_g), ("SBS7a", s7a_p, s7a_g)]:
        ta = time.time()
        pvals = []
        i2s = []
        for r in range(200):
            dec = idx.decompose(
                ev_d, groups_by_c=grp_d, mask_radius=6, thin_bp=200, max_events=150_000,
                k_twins=8, n_perm=99, n_perm_spatial=99, donor_n_perm=999,
                score_twins_as_events=True, include_macro_blocks=False, seed=300_000 + r,
            )
            ds = dec["donor_summary"]
            pvals.append(float(ds["p_donor_het"]))
            i2s.append(float(ds["i2_pct"]))
            if (r + 1) % 100 == 0:
                print(f"  twin-null {arm_n:8s} rep {r+1}/200 ({time.time()-ta:.1f}s) p05={np.mean(np.asarray(pvals)<=0.05):.3f}", flush=True)
        real_dec = idx.decompose(
            ev_d, groups_by_c=grp_d, mask_radius=6, thin_bp=200, max_events=150_000,
            k_twins=8, n_perm=99, n_perm_spatial=99, donor_n_perm=999,
            include_macro_blocks=False, seed=42,
        )
        summ = _summarize_donor_pvals(pvals)
        summ["twin_null_i2_mean_pct"] = float(np.mean(i2s))
        summ["real_arm_donor_summary"] = real_dec["donor_summary"]
        donor_tn[arm_n] = summ
        print(
            f"  -> {arm_n:8s}: rej@0.05={summ['rej_p05_rate']:.4f} ({summ['rej_p05_count']}/200) | "
            f"rej@0.01={summ['rej_p01_rate']:.4f} ({summ['rej_p01_count']}/200) | within_99={summ['within_99_two_sided_bounds']} | "
            f"real_p={real_dec['donor_summary']['p_donor_het']:.4f} I2={real_dec['donor_summary']['i2_pct']:.1f}%",
            flush=True,
        )

    if args.tag == "post_fix":
        # Also run 200-rep uniform null donor_het verification (N=70k, mr=6, realistic random donor IDs 0..29)
        counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
        probs = counts_ok / counts_ok.sum()
        valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}
        rng_u = np.random.default_rng(20262069)
        u_pvals = []
        for r in range(200):
            ev_u = _sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng_u)
            grp_u = {c: rng_u.integers(0, 30, size=ev_u[c].size, dtype=np.int32) for c in HG38_DEV_CHROMS}
            dec_u = idx.decompose(
                ev_u, groups_by_c=grp_u, mask_radius=6, thin_bp=200, k_twins=8,
                n_perm=99, n_perm_spatial=99, donor_n_perm=999, include_macro_blocks=False, seed=400_000 + r,
            )
            u_pvals.append(float(dec_u["donor_summary"]["p_donor_het"]))
        donor_tn["uniform_null_N70k_mr6"] = _summarize_donor_pvals(u_pvals)
        print(f"  -> Uniform null donor_het: rej@0.05={donor_tn['uniform_null_N70k_mr6']['rej_p05_rate']:.4f} rej@0.01={donor_tn['uniform_null_N70k_mr6']['rej_p01_rate']:.4f}", flush=True)

    out[f"steer69_donor_twin_null_{args.tag}"] = donor_tn
    save_ckpt(out)

    # Block 2: Steer 71(b) PRO-seq strand-matched transcribed-region pseudo-event control
    if not args.skip_proseq:
        print("\n=== [2] Steer 71(b): PRO-seq Elongating vs Strand-Matched Transcribed-Region Control (TxCtrl, mr=20) ===", flush=True)
        z_pro = guarded_np_load(PROSEQ_CACHE, "DEV")
        gb_masks = _build_elongating_genebody_masks_dev(win501)
        for st_lbl, st_v in [("plus", 1), ("minus", -1)]:
            tot_m = sum(int(np.count_nonzero(gb_masks[st_v][c])) for c in HG38_DEV_CHROMS)
            print(f"  TxCtrl eligible {st_lbl} elongating gene-body win501 bases (DEV): {tot_m:,}", flush=True)

        tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
        rng_tx = np.random.default_rng(20262071)
        pro_res = {}
        for arm in ("PROseq_HS30_Elongating", "PROseq_NHS_Elongating"):
            pd, sd = {}, {}
            for c in HG38_DEV_CHROMS:
                if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                    continue
                pd[c] = z_pro[f"{arm}__{c}__p"]
                sd[c] = z_pro[f"{arm}__{c}__s"]
            tx_p, tx_s = _sample_tx_ctrl(pd, sd, gb_masks, rng_tx)
            sc_real = idx.scan(pd, strands_by_c=sd, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
            sc_ctrl = idx.scan(tx_p, strands_by_c=tx_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
            cmp_pair = idx.compare_pair(
                pd, tx_p, strands_a=sd, strands_b=tx_s, template=tmpl,
                mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
            )
            pro_res[arm] = {
                "real": {
                    "n_raw": int(sum(v.size for v in pd.values())),
                    "n_matched": int(sc_real["n_matched_pairs"]),
                    "q1": sc_real["q1"],
                    "phi_outer_15_65_deg": _outer_phi(sc_real),
                },
                "tx_ctrl": {
                    "n_raw": int(sum(v.size for v in tx_p.values())),
                    "n_matched": int(sc_ctrl["n_matched_pairs"]),
                    "q1": sc_ctrl["q1"],
                    "phi_outer_15_65_deg": _outer_phi(sc_ctrl),
                },
                "real_vs_tx_ctrl_compare_pair": cmp_pair,
            }
            d_pcoh = cmp_pair["p_coh_cmf_diff"]
            print(
                f"  [{arm}] Real pCoh={sc_real['q1']['p_coh_core_minus_flank']['estimate']:+.5f}(P={sc_real['q1']['p_coh_core_minus_flank']['p_two_sided']:.4f}) "
                f"vs TxCtrl pCoh={sc_ctrl['q1']['p_coh_core_minus_flank']['estimate']:+.5f}(P={sc_ctrl['q1']['p_coh_core_minus_flank']['p_two_sided']:.4f}) "
                f"| diff={d_pcoh['estimate']:+.5f} CI95={d_pcoh['ci95']} P={d_pcoh['p_two_sided']:.4f}",
                flush=True,
            )
        out["steer71b_proseq_tx_ctrl"] = pro_res

    # Block 3: Steer 72a Reclassification of SBS5
    out["steer72a_sbs5_reclassification"] = _retabulate_steer72a()
    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[Pass20 DEV COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
