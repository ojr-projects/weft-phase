#!/usr/bin/env python3
"""Pass 18 Milestone 3: Stage 2C Unsupervised Subcomponent Clustering (DEV Calibration & Discovery)."""
from __future__ import annotations

import gc
import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    load_cfdna_ih02_split,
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
DATA_DIR = REPO_ROOT / "data"
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
OUT_PATH = Path(__file__).resolve().parent / "results" / "stage2c_cluster_dev.json"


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


def compact_cluster_res(res: dict) -> dict:
    return {k: v for k, v in res.items() if k not in ("unit_ids", "unit_assignments", "unit_max_prob", "unit_y", "unit_se")}


def _load_tsv_dev(path: Path, col: int = 1, skip: int = 1) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for _ in range(skip):
            fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[col]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_encode_summits_dev(path: Path) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]) + int(p[9]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_gencode_dom_bins_dev(domain_bp: int = 500_000) -> tuple[dict[str, set[int]], dict[str, set[int]]]:
    tss_doms = {c: set() for c in HG38_DEV_CHROMS}
    exon_doms = {c: set() for c in HG38_DEV_CHROMS}
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            if feat == "transcript":
                pos = s0 if st > 0 else e0
                tss_doms[c].add((pos // domain_bp) * domain_bp)
            else:
                for d0 in range((s0 // domain_bp) * domain_bp, (e0 // domain_bp) * domain_bp + 1, domain_bp):
                    exon_doms[c].add(d0)
    return tss_doms, exon_doms


def _load_npz_arms(path: Path) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    z = np.load(path)
    arms = sorted({k.split("__")[0] for k in z.files})
    out = {}
    for arm in arms:
        pd, sd = {}, {}
        for c in HG38_DEV_CHROMS:
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            pd[c] = z[f"{arm}__{c}__p"]
            sd[c] = z[f"{arm}__{c}__s"]
        out[arm] = (pd, sd)
    return out


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
    donor_weights: np.ndarray | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray] | None]:
    counts = rng.multinomial(n_total, probs)
    ev_out = {}
    grp_out = {} if donor_weights is not None else None
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_out[c] = np.empty(0, dtype=np.int64)
            if grp_out is not None:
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
                if grp_out is not None:
                    grp_out[c] = rng.choice(len(donor_weights), size=k_i, p=donor_weights).astype(np.int32)
                break
    return ev_out, grp_out


def _profile_domain_subgroups(
    res: dict,
    dom_gc: dict[tuple[str, int], float],
    tss_doms: dict[str, set[int]],
    exon_doms: dict[str, set[int]],
    ctcf_doms: dict[str, set[int]],
) -> dict:
    if res["selected_k"] < 2 or not res["unit_ids"]:
        return {}
    k_sel = res["selected_k"]
    assign = np.asarray(res["unit_assignments"], dtype=np.int64)
    y_mat = np.asarray(res["unit_y"], dtype=np.float64)
    gcs, tss_f, ex_f, ct_f = [], [], [], []
    for uid in res["unit_ids"]:
        c, d0_s = uid.split(":")
        d0 = int(d0_s)
        gcs.append(dom_gc.get((c, d0), 0.41))
        tss_f.append(1.0 if d0 in tss_doms[c] else 0.0)
        ex_f.append(1.0 if d0 in exon_doms[c] else 0.0)
        ct_f.append(1.0 if d0 in ctcf_doms[c] else 0.0)
    gcs, tss_f, ex_f, ct_f = map(np.asarray, (gcs, tss_f, ex_f, ct_f))
    prof = {}
    for g in range(k_sel):
        m = assign == g
        prof[f"cluster_{g}"] = {
            "n_domains": int(m.sum()),
            "mean_y": [float(v) for v in y_mat[m].mean(axis=0)] if m.any() else [],
            "mean_block_gc": float(gcs[m].mean()) if m.any() else None,
            "frac_tss": float(tss_f[m].mean()) if m.any() else None,
            "frac_exonic": float(ex_f[m].mean()) if m.any() else None,
            "frac_ctcf": float(ct_f[m].mean()) if m.any() else None,
        }
    return prof


def _level3_nnls_ensemble(
    idx: corduroy.TranslationalIndex,
    ev_d: dict[str, np.ndarray],
    str_d: dict[str, np.ndarray] | None,
    tmpl: dict,
    mr: int,
    rng: np.random.Generator,
) -> dict:
    """Level 3: 10-fold spatial block CV + 200-boot NNLS over symmetric shifted translational templates."""
    shifts = [0, 20, 35, 50, 70]
    t_gc = np.asarray(tmpl["gc_401"], dtype=np.float64)
    t_inc = np.asarray(tmpl["incoh_81"], dtype=np.float64)
    x_comp = np.arange(-200, 201)
    x_stft = np.arange(-200, 201, 5)
    keep_c = (np.abs(x_comp) > mr) & (np.abs(x_comp) <= 180)
    keep_s = (np.abs(x_stft) > max(mr, 10)) & (np.abs(x_stft) <= 180)

    def make_basis(t_arr: np.ndarray, step: int, keep_mask: np.ndarray) -> np.ndarray:
        cols = []
        n_l = len(t_arr)
        for s in shifts:
            sh = int(round(s / step))
            v1 = np.interp(np.arange(n_l) - sh, np.arange(n_l), t_arr, left=0.0, right=0.0)
            v2 = np.interp(np.arange(n_l) + sh, np.arange(n_l), t_arr, left=0.0, right=0.0)
            cols.append((0.5 * (v1 + v2))[keep_mask])
        cols.append(np.ones(int(keep_mask.sum()), dtype=np.float64))
        return np.column_stack(cols)

    b_gc = make_basis(t_gc, 1, keep_c)
    b_inc = make_basis(t_inc, 5, keep_s)

    # Partition into 10 alternating 10-Mb spatial folds
    folds_ev = [{c: [] for c in HG38_DEV_CHROMS} for _ in range(10)]
    folds_st = [{c: [] for c in HG38_DEV_CHROMS} for _ in range(10)] if str_d is not None else None
    for c in HG38_DEV_CHROMS:
        arr = ev_d.get(c, np.empty(0, dtype=np.int64))
        if arr.size == 0:
            continue
        f_idx = (arr // 10_000_000) % 10
        sa = str_d[c] if (str_d is not None and c in str_d) else None
        for f in range(10):
            m = f_idx == f
            folds_ev[f][c] = arr[m]
            if folds_st is not None and sa is not None:
                folds_st[f][c] = sa[m]

    y_gc_folds, y_inc_folds = [], []
    for f in range(10):
        st_f = folds_st[f] if folds_st is not None else None
        sc = idx.scan(folds_ev[f], strands_by_c=st_f, template=tmpl, mask_radius=mr, thin_bp=200, max_events=15_000, k_twins=8, n_perm=1, n_boot=2, seed=42 + f)
        if sc["n_matched_pairs"] < 100 or sc["warning"]:
            continue
        y_gc_folds.append(np.asarray(sc["delta_gc"], dtype=np.float64)[keep_c])
        y_inc_folds.append(np.asarray(sc["delta_p_incoh"], dtype=np.float64)[keep_s])

    if len(y_gc_folds) < 5:
        return {"status": "INSUFFICIENT_FOLDS", "n_folds": len(y_gc_folds)}

    y_gc_folds = np.asarray(y_gc_folds)
    y_inc_folds = np.asarray(y_inc_folds)
    nf = len(y_gc_folds)

    def fit_cv_and_boot(basis: np.ndarray, y_mat: np.ndarray) -> dict:
        y_full = y_mat.mean(axis=0)
        w_full, _ = nnls(basis, y_full)
        preds_cv, trues_cv = [], []
        for f in range(nf):
            y_tr = np.delete(y_mat, f, axis=0).mean(axis=0)
            wf, _ = nnls(basis, y_tr)
            preds_cv.append(basis @ wf)
            trues_cv.append(y_mat[f])
        pcv = np.concatenate(preds_cv)
        tcv = np.concatenate(trues_cv)
        ss_res = np.sum((tcv - pcv) ** 2)
        ss_tot = np.sum((tcv - tcv.mean()) ** 2).clip(1e-18)
        r2_cv = float(1.0 - ss_res / ss_tot)
        w_boots = np.empty((200, basis.shape[1]), dtype=np.float64)
        for bi in range(200):
            pk = rng.integers(0, nf, size=nf)
            wb, _ = nnls(basis, y_mat[pk].mean(axis=0))
            w_boots[bi] = wb
        w_sum = max(float(w_full[:-1].sum()), 1e-18)
        return {
            "shifts": shifts + ["const"],
            "weights_full": [float(v) for v in w_full],
            "norm_shift_weights": [float(v / w_sum) for v in w_full[:-1]],
            "weights_ci95_lo": [float(v) for v in np.percentile(w_boots, 2.5, axis=0)],
            "weights_ci95_hi": [float(v) for v in np.percentile(w_boots, 97.5, axis=0)],
            "cv_r2_10fold": r2_cv,
        }

    return {
        "n_folds": nf,
        "gc_nnls": fit_cv_and_boot(b_gc, y_gc_folds),
        "incoh_nnls": fit_cv_and_boot(b_inc, y_inc_folds),
    }


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    print("[2C-Cluster] Loading hg38 DEV split, tracks, annotations...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok

    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()

    domain_bp = 500_000
    dom_gc: dict[tuple[str, int], float] = {}
    for c in HG38_DEV_CHROMS:
        sb = hg38_seqs[c].encode("ascii")
        for d0 in range(0, len(sb) - domain_bp + 1, domain_bp):
            sl = sb[d0 : d0 + domain_bp]
            dom_gc[(c, d0)] = float(sl.count(b"G") + sl.count(b"C")) / domain_bp
        del sb

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tss_doms, exon_doms = _load_gencode_dom_bins_dev(domain_bp)
    ctcf_peaks = _load_encode_summits_dev(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz")
    ctcf_doms = {c: {(int(p) // domain_bp) * domain_bp for p in ctcf_peaks[c]} for c in HG38_DEV_CHROMS}
    del ctcf_peaks

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    xr_arms = _load_npz_arms(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    pro_arms = _load_npz_arms(STAGE2B_CACHE / "proseq_gse89230_dev.npz")
    gse29 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    gse36 = _load_tsv_dev(DATA_DIR / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz")

    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}

    dy_counts = np.array([gse29[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    dy_probs = dy_counts / dy_counts.sum()

    # Select dense 500-kb domains on DEV (>=200 dyads) for Level 2 domain nulls and oracles
    dense_doms = []
    for c in HG38_DEV_CHROMS:
        dy_c = gse29[c]
        for d0 in range(0, len(win501[c]) - domain_bp, domain_bp):
            i0 = int(np.searchsorted(dy_c, max(252, d0), side="left"))
            i1 = int(np.searchsorted(dy_c, min(len(win501[c]) - 252, d0 + domain_bp), side="left"))
            if i1 - i0 >= 200:
                dense_doms.append((c, d0, max(252, d0), min(len(win501[c]) - 252, d0 + domain_bp), dy_c[i0:i1]))

    print(f"  Ready in {time.time() - t0:.1f}s | VmHWM={read_vmhwm_gb():.2f} GB | dense_doms={len(dense_doms)}", flush=True)
    out: dict = {"meta": {"split": "DEV"}}
    rng = np.random.default_rng(20261804)
    skew_w = rng.lognormal(0.0, 0.8, size=40)
    skew_w /= skew_w.sum()

    # === 1. Calibration Nulls (20 reps each) ===
    print("\n=== [1] Stage 2C Calibration Nulls (20 reps each) ===", flush=True)
    cal_nulls = {}
    for label, use_dyads in [("pure_random_null", False), ("uniform_gse296340_null", True)]:
        don_calls, don_k, dom_calls, dom_k = [], [], [], []
        for r in range(20):
            if not use_dyads:
                ev_n, grp_n = sample_uniform_rejection(win501, probs, valid_fracs, 70_000, rng, donor_weights=skew_w)
            else:
                cnts = rng.multinomial(70_000, dy_probs)
                ev_n, grp_n = {}, {}
                for c, k in zip(HG38_DEV_CHROMS, cnts):
                    pk = np.sort(rng.choice(gse29[c], size=min(int(k), gse29[c].size), replace=False))
                    ev_n[c] = pk
                    grp_n[c] = rng.choice(40, size=pk.size, p=skew_w).astype(np.int32)
            # For Level 2 at 70k spread over DEV, sample into 1000 domains so domains qualify (>=5 events/half)
            # AND also test genome-wide 140k! Wait: let's sample 120k genome-wide OR 70k across dense_doms cleanly.
            cd = idx.cluster_donors(ev_n, grp_n, mask_radius=6 if not use_dyads else 1, n_boot=199, seed=1000 + r)
            don_calls.append(cd["cluster_call"])
            don_k.append(cd["selected_k"])

            # Sample 48k density-matched across <=300 500-kb domains (~160 events/domain, ~80/half)
            sub_doms = [dense_doms[i] for i in rng.choice(len(dense_doms), size=min(300, len(dense_doms)), replace=False)]
            d_cnts = rng.multinomial(48_000, np.ones(len(sub_doms)) / len(sub_doms))
            ev_dm = {c: [] for c in HG38_DEV_CHROMS}
            for di, (c, _d0, lo, hi, dy_sl) in enumerate(sub_doms):
                k_d = int(d_cnts[di])
                if k_d <= 0:
                    continue
                if use_dyads:
                    ev_dm[c].append(rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False))
                else:
                    w = win501[c]
                    cand = rng.integers(lo, hi, size=int(k_d * 2.0) + 32, dtype=np.int64)
                    cand = cand[w[cand] != 0][:k_d]
                    ev_dm[c].append(cand)
            ev_dm_c = {c: np.unique(np.concatenate(v)) if v else np.empty(0, dtype=np.int64) for c, v in ev_dm.items()}
            cm = idx.cluster_domains(ev_dm_c, mask_radius=6 if not use_dyads else 1, domain_bp=domain_bp, min_events_per_half=5, n_boot=199, seed=2000 + r)
            dom_calls.append(cm["cluster_call"])
            dom_k.append(cm["selected_k"])
        cal_nulls[label] = {
            "donors_false_subgroups_rate": float(np.mean([c == "REPLICATED_SUBGROUPS" for c in don_calls])),
            "donors_false_cont_rate": float(np.mean([c != "UNIMODAL_HOMOGENEOUS" for c in don_calls])),
            "donors_k_gt1_rate": float(np.mean(np.asarray(don_k) > 1)),
            "donors_calls": dict(zip(*np.unique(don_calls, return_counts=True))),
            "domains_false_subgroups_rate": float(np.mean([c == "REPLICATED_SUBGROUPS" for c in dom_calls])),
            "domains_false_cont_rate": float(np.mean([c != "UNIMODAL_HOMOGENEOUS" for c in dom_calls])),
            "domains_k_gt1_rate": float(np.mean(np.asarray(dom_k) > 1)),
            "domains_calls": dict(zip(*np.unique(dom_calls, return_counts=True))),
        }
        print(
            f"  -> {label}: donors_fp={cal_nulls[label]['donors_false_subgroups_rate']:.2f} "
            f"(nonuni={cal_nulls[label]['donors_false_cont_rate']:.2f}), "
            f"domains_fp={cal_nulls[label]['domains_false_subgroups_rate']:.2f} "
            f"(nonuni={cal_nulls[label]['domains_false_cont_rate']:.2f})",
            flush=True,
        )
    # Fix int64 json serialization in dict counts
    for lk in cal_nulls:
        for ck in ("donors_calls", "domains_calls"):
            cal_nulls[lk][ck] = {str(k): int(v) for k, v in cal_nulls[lk][ck].items()}
    out["calibration_nulls_20rep"] = cal_nulls
    save_ckpt(out)

    # === 2. Planted Positive Oracles (10 reps each) ===
    print("\n=== [2] Stage 2C Planted Positive Oracles (10 reps each) ===", flush=True)
    oracles = {}
    for o_name, mode in [
        ("donor_50dyad_50null", "don_dn"),
        ("donor_50ph0_50ph180", "don_ph"),
        ("domain_50dyad_50null", "dom_dn"),
        ("domain_50ph0_50ph180", "dom_ph"),
    ]:
        hits, aris = [], []
        for r in range(10):
            if mode.startswith("don"):
                # 20 group-A donors, 20 group-B donors (~1000 events each = 40k)
                cnt_dy = rng.multinomial(20_000, dy_probs)
                ev_o, grp_o = {}, {}
                if mode == "don_dn":
                    ev_bg, _ = sample_uniform_rejection(win501, probs, valid_fracs, 20_000, rng, donor_weights=None)
                else:
                    cnt_b = rng.multinomial(20_000, dy_probs)
                for ci, c in enumerate(HG38_DEV_CHROMS):
                    pa = rng.choice(gse29[c], size=min(int(cnt_dy[ci]), gse29[c].size), replace=False) if cnt_dy[ci] > 0 else np.empty(0, dtype=np.int64)
                    ga = rng.integers(0, 20, size=pa.size, dtype=np.int32)
                    if mode == "don_dn":
                        pb = ev_bg[c]
                    else:
                        pb = rng.choice(gse29[c], size=min(int(cnt_b[ci]), gse29[c].size), replace=False) if cnt_b[ci] > 0 else np.empty(0, dtype=np.int64)
                        pb = pb + rng.choice(np.array([5, 6], dtype=np.int64), size=pb.size)
                    gb = rng.integers(20, 40, size=pb.size, dtype=np.int32)
                    comb_p = np.concatenate([pa, pb])
                    comb_g = np.concatenate([ga, gb])
                    # Keep unique sorted
                    _, uidx = np.unique(comb_p, return_index=True)
                    uidx.sort()
                    ev_o[c], grp_o[c] = comb_p[uidx], comb_g[uidx]
                res = idx.cluster_donors(ev_o, grp_o, mask_radius=1, n_boot=199, seed=3000 + r)
            else:
                sub_doms = [dense_doms[i] for i in rng.choice(len(dense_doms), size=min(300, len(dense_doms)), replace=False)]
                d_cnts = rng.multinomial(48_000, np.ones(len(sub_doms)) / len(sub_doms))
                ev_dm = {c: [] for c in HG38_DEV_CHROMS}
                for di, (c, _d0, lo, hi, dy_sl) in enumerate(sub_doms):
                    k_d = int(d_cnts[di])
                    if k_d <= 0:
                        continue
                    if di < len(sub_doms) // 2:
                        ev_dm[c].append(rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False))
                    else:
                        if mode == "dom_dn":
                            w = win501[c]
                            cand = rng.integers(lo, hi, size=int(k_d * 2.0) + 32, dtype=np.int64)
                            ev_dm[c].append(cand[w[cand] != 0][:k_d])
                        else:
                            pts = rng.choice(dy_sl, size=min(k_d, dy_sl.size), replace=False)
                            ev_dm[c].append(pts + rng.choice(np.array([5, 6], dtype=np.int64), size=pts.size))
                ev_o = {c: np.unique(np.concatenate(v)) if v else np.empty(0, dtype=np.int64) for c, v in ev_dm.items()}
                res = idx.cluster_domains(ev_o, mask_radius=1, domain_bp=domain_bp, min_events_per_half=5, n_boot=199, seed=4000 + r)
            hits.append(res["selected_k"] >= 2 and res["cluster_call"] == "REPLICATED_SUBGROUPS")
            if res["split_half_ari"] is not None:
                aris.append(res["split_half_ari"])
        oracles[o_name] = {
            "power_k_ge2_replicated": float(np.mean(hits)),
            "mean_split_half_ari": float(np.mean(aris)) if aris else None,
        }
        print(f"  -> {o_name:24s}: power={oracles[o_name]['power_k_ge2_replicated']:.2f}, mean_ari={oracles[o_name]['mean_split_half_ari']}", flush=True)
    out["positive_oracles_10rep"] = oracles
    save_ckpt(out)

    # === 3. Real DEV Discovery: Level 1 Donors (Track 1 Somatic) ===
    print("\n=== [3] Level 1 Unsupervised Donor Clustering (Track 1 DEV) ===", flush=True)
    l1_donors = {}
    for arm_n in sorted(t1_all.keys()):
        ep, eg = t1_all[arm_n]
        res = idx.cluster_donors(ep, eg, mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, min_events_per_half=15, n_boot=199, seed=42)
        l1_donors[arm_n] = compact_cluster_res(res)
        if res["n_units_qualified"] >= 10:
            print(
                f"  [L1 Donors] {arm_n:18s} M_qual={res['n_units_qualified']:3d}/{res['n_units_raw']:3d} "
                f"k_sel={res['selected_k']} (k_bic={res['k_bic_candidate']}) pBoot={res['p_boot_2vs1']:.3f} "
                f"ari={res['split_half_ari']} call={res['cluster_call']}",
                flush=True,
            )
    out["level1_donors_dev"] = l1_donors
    save_ckpt(out)

    # === 4. Real DEV Discovery: Level 2 Genomic Domains (All Major DEV Arms) ===
    print("\n=== [4] Level 2 Unsupervised Domain Clustering (All Major DEV Arms) ===", flush=True)
    domain_specs = [
        ("GSE296340_Chem_Dyad", gse29, None, 1),
        ("GSE36979_MNase_Dyad", gse36, None, 1),
        ("SBS17b", t1_all["SBS17b"][0], None, 6),
        ("SBS7a", t1_all["SBS7a"][0], None, 6),
        ("SBS5", t1_all["SBS5"][0], None, 6),
        ("HIV1_293T", hiv_293t, None, 6),
        ("PFV_WT", pfv_wt, None, 6),
        ("UV_CPD_Cell", uv_cell, None, 1),
        ("cfDNA_IH02_Short_5p", cf_short, None, 6),
        ("cfDNA_IH02_Mono_Mid", cf_mono, None, 1),
        ("XRseq_CSB_GGNER", xr_arms["XRseq_CSB_GGNER"][0], xr_arms["XRseq_CSB_GGNER"][1], 12),
        ("XRseq_WT_CPD1h", xr_arms["XRseq_WT_CPD1h"][0], xr_arms["XRseq_WT_CPD1h"][1], 12),
        ("XRseq_XPC_TCNER", xr_arms["XRseq_XPC_TCNER"][0], xr_arms["XRseq_XPC_TCNER"][1], 12),
        ("PROseq_HS30_All", pro_arms["PROseq_HS30_All"][0], pro_arms["PROseq_HS30_All"][1], 1),
        ("PROseq_HS30_Elongating", pro_arms["PROseq_HS30_Elongating"][0], pro_arms["PROseq_HS30_Elongating"][1], 1),
        ("PROseq_NHS_Elongating", pro_arms["PROseq_NHS_Elongating"][0], pro_arms["PROseq_NHS_Elongating"][1], 1),
    ]
    l2_domains = {}
    for arm_n, ev_d, st_d, mr in domain_specs:
        res = idx.cluster_domains(
            ev_d, strands_by_c=st_d, mask_radius=mr, thin_bp=200, max_events=150_000,
            k_twins=8, domain_bp=domain_bp, min_events_per_half=5, n_boot=199, seed=42,
        )
        entry = compact_cluster_res(res)
        if res["selected_k"] >= 2:
            entry["chromatin_profile"] = _profile_domain_subgroups(res, dom_gc, tss_doms, exon_doms, ctcf_doms)
        l2_domains[arm_n] = entry
        print(
            f"  [L2 Domains] {arm_n:22s} M_qual={res['n_units_qualified']:4d}/{res['n_units_raw']:5d} "
            f"k_sel={res['selected_k']} (k_bic={res['k_bic_candidate']}) pBoot={res['p_boot_2vs1']:.3f} "
            f"ari={res['split_half_ari']} dLL={res['cross_half_delta_ll']} call={res['cluster_call']}",
            flush=True,
        )
    out["level2_domains_dev"] = l2_domains
    save_ckpt(out)

    # === 5. Level 3 Ensemble Translational Profile Convex NNLS ===
    print("\n=== [5] Level 3 Ensemble Translational Profile Convex NNLS (10-fold CV) ===", flush=True)
    l3_nnls = {}
    for arm_n, ev_d, st_d, mr in [
        ("GSE296340_Chem_Dyad", gse29, None, 1),
        ("GSE36979_MNase_Dyad", gse36, None, 1),
        ("PFV_WT", pfv_wt, None, 6),
        ("SBS17b", t1_all["SBS17b"][0], None, 6),
        ("cfDNA_IH02_Short_5p", cf_short, None, 6),
        ("cfDNA_IH02_Mono_Mid", cf_mono, None, 1),
        ("PROseq_HS30_Elongating", pro_arms["PROseq_HS30_Elongating"][0], pro_arms["PROseq_HS30_Elongating"][1], 1),
        ("XRseq_CSB_GGNER", xr_arms["XRseq_CSB_GGNER"][0], xr_arms["XRseq_CSB_GGNER"][1], 12),
    ]:
        l3 = _level3_nnls_ensemble(idx, ev_d, st_d, tmpl, mr, rng)
        l3_nnls[arm_n] = l3
        if "gc_nnls" in l3:
            print(
                f"  [L3 NNLS] {arm_n:22s}: CV_R2 gc={l3['gc_nnls']['cv_r2_10fold']:.3f}, "
                f"incoh={l3['incoh_nnls']['cv_r2_10fold']:.3f} | w_gc={[round(w,2) for w in l3['gc_nnls']['norm_shift_weights']]}",
                flush=True,
            )
    out["level3_nnls_dev"] = l3_nnls
    out["meta"]["elapsed_sec"] = time.time() - t0
    out["meta"]["peak_vmhwm_gb"] = read_vmhwm_gb()
    save_ckpt(out)
    print(f"\n[2C-Cluster COMPLETE] elapsed={out['meta']['elapsed_sec']:.1f}s | Peak VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
