"""Track #2: S. pombe Hermes Positive/Negative Calibration Benchmark (`CALIBRATION_BENCHMARK_ONLY`).

Tests cross-organism reusability of frozen `investigations/tree_of_life/choice_lab/` READ-ONLY
on Guo et al. 2013 (`PMC3781984`, `SRP007662`) cellular (`SRR327340`) vs. naked-DNA (`SRR836165`)
Hermes transposon insertions re-aligned directly onto `ASM294v2` under Pass-38 Steer-167 parity.

Strict governance & runtime invariants (ZERO AST `assert`s; `<= 700 LOC`; `python3 -O` enforced):
  - Imports `choice_lab.{projector, likelihood, clustered_cv}` and `tol_guard` READ-ONLY.
  - Verifies frozen Corduroy `.so` SHA256 and `TOL_STAGE0_LOCK.json`.
  - Deterministic chromosome split: `DEV = chrI + chrII` (10.12 Mb); `HELD_OUT = chrIII` (2.45 Mb).
  - Memory-capped multiprocessing (`4` arm/CV workers, `2` interaction workers, `< 6 GiB` peak
    RAM) with atomic per-task checkpointing under `/home/oliver/data/weft_phase_ext/.../bench_ckpt/`.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import concurrent.futures
import gc
import json
import math
import multiprocessing
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
import pombe_hermes_adapter as ad
import pombe_hermes_align_extract as align_ext
from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from investigations.tree_of_life.choice_lab import likelihood as lik
from investigations.tree_of_life.choice_lab import projector as proj

DEV_CHROM_IDXS: frozenset[int] = frozenset({0, 1})
OUT_JSON = REPO_ROOT / "results" / "tol_pombe_hermes_choice_benchmark.json"
OUT_FIG = REPO_ROOT / "results" / "fig_tol_pombe_hermes_stipulation_s1.png"
CKPT_DIR = ad.DATA_DIR / "bench_ckpt"

SCAN_PERIODS_BP: tuple[float, ...] = (
    6.0, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.3, 10.6, 11.0, 11.5, 12.5, 13.5, 15.0, 16.0,
)
INTERACTION_PERIODS_BP: tuple[float, ...] = (7.0, 8.0, 9.0, 10.0, 10.3, 10.6, 11.5, 13.0, 15.0)
RIVAL_OOF_PERIODS_BP: tuple[float, ...] = (7.0, 8.5, 12.5, 15.0)
PROTECTED_SPAN: tuple[float, float] = (-7.5, 7.5)
ALT_PROTECTED_SPAN: tuple[float, float] = (-10.5, 10.5)
TILE_BP: int = 500
BLOCK_BP: int = 50_000
SEED: int = 20261229
N_WORKERS_ARM: int = 4
N_WORKERS_INTER: int = 2

_FORK_CTX: dict[str, Any] = {}


def _load_ckpt(name: str) -> Any | None:
    p = CKPT_DIR / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else None


def _save_ckpt(name: str, obj: Any) -> None:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    tmp = CKPT_DIR / f"{name}.json.tmp.{os.getpid()}"
    tmp.write_text(json.dumps(obj), encoding="utf-8")
    tmp.replace(CKPT_DIR / f"{name}.json")


def _summarize_effect_ci(eff: lik.ActualFitEffectSummary, p0: int) -> dict[str, Any]:
    """Extract exact conditional OR per within-set SD and 95% CI from fitted Fisher covariance."""
    beta = float(eff.beta_target[0])
    sd_w = float(eff.within_set_sd_feature)
    _, _, _, pinv = lik._symmetric_rank_and_pinv(eff.full_fit.penalized_info)
    se_beta = math.sqrt(max(0.0, float(pinv[p0, p0])))
    or_val = math.exp(beta * sd_w)
    or_lo = math.exp((beta - 1.95996398454 * se_beta) * sd_w)
    or_hi = math.exp((beta + 1.95996398454 * se_beta) * sd_w)
    z_wald = beta / se_beta if se_beta > 0.0 else 0.0
    return {
        "beta_raw": round(beta, 6),
        "se_beta_raw": round(se_beta, 6),
        "z_wald": round(z_wald, 4),
        "within_set_sd": round(sd_w, 6),
        "or_per_sd": round(or_val, 5),
        "or_ci95": [round(or_lo, 5), round(or_hi, 5)],
        "delta_ll_total": round(float(eff.delta_loglik_total), 4),
        "delta_ll_per_event": round(float(eff.delta_loglik_per_event), 6),
        "lrt_stat": round(float(eff.lrt_stat), 4),
        "p_lrt": float(eff.p_lrt),
        "p_wald": float(eff.p_wald),
        "n_sets_informative": int(eff.full_fit.n_sets_informative),
        "n_events_informative": int(eff.full_fit.n_events_informative),
    }


def _worker_full_arm(task_key: str) -> tuple[str, dict[str, Any]]:
    """Run full-sample conditional MLE + Fit-Null-Once 6-16 bp scan for one arm."""
    cached = _load_ckpt(f"arm_{task_key}")
    if cached is not None:
        print(f"[{task_key}] loaded checkpoint", flush=True)
        return task_key, cached

    t0 = time.perf_counter()
    cfg = _FORK_CTX["arms"][task_key]
    ds: lik.ChoiceDataset = cfg["ds"]
    X_nuis: np.ndarray = cfg["X_nuis"]
    bcos: np.ndarray = cfg["bcos"]
    freqs: np.ndarray = _FORK_CTX["freqs"]
    f0_idx: int = _FORK_CTX["f0_idx"]
    do_scan: bool = cfg.get("do_scan", True)

    std0 = ccv.InFoldStandardizer().fit(ds, X_nuis, family="bernoulli")
    X0_s = std0.transform(X_nuis)
    null_fit = lik.fit_conditional_choice(ds, X0_s, family="bernoulli", l2_penalty=0.0)
    z_f0 = bcos[:, f0_idx : f0_idx + 1] if bcos.ndim == 2 and bcos.shape[1] > 1 else bcos[:, :1]
    eff_f0 = lik.fit_effect_from_model(null_fit, float(freqs[f0_idx]), z_f0, l2_target=0.0)
    eff_s = _summarize_effect_ci(eff_f0, X0_s.shape[1])

    scan_rows = []
    best_off: dict[str, Any] = {}
    if do_scan:
        scanner = lik.FitNullOnceScanner(null_fit)
        for fi, freq in enumerate(freqs.tolist()):
            sr = scanner.scan_frequency(freq, bcos[:, fi : fi + 1], term_type="main")
            sgn = 1.0 if float(sr.total_score[0]) >= 0.0 else -1.0
            scan_rows.append({
                "period_bp": round(1.0 / freq, 3),
                "freq": round(freq, 6),
                "score_stat": round(float(sr.score_stat_model), 4),
                "signed_z": round(sgn * math.sqrt(max(0.0, float(sr.score_stat_model))), 4),
                "p_score": float(sr.p_value_model),
                "retained_info_frac": round(float(sr.least_retained_info_fraction), 5),
            })
        off_7_15 = [r for r in scan_rows if (7.0 <= r["period_bp"] <= 15.0) and not (10.0 <= r["period_bp"] <= 10.6)]
        best_off = max(off_7_15, key=lambda r: r["score_stat"])

    res = {
        "label": task_key,
        "effect_10p3": eff_s,
        "scan_6_to_16bp": scan_rows,
        "strongest_offband_7_15bp": best_off,
        "null_coef": null_fit.coef.tolist(),
        "full_coef": eff_f0.full_fit.coef.tolist(),
        "std_mean": std0.mean_.tolist(),
        "std_scale": std0.scale_.tolist(),
        "std_keep": std0.keep_mask_.tolist(),
    }
    _save_ckpt(f"arm_{task_key}", res)
    del null_fit, eff_f0
    gc.collect()
    print(
        f"[{task_key}] OR={eff_s['or_per_sd']:.4f} {eff_s['or_ci95']} p_LRT={eff_s['p_lrt']:.3e} "
        f"best_off={best_off.get('period_bp', 'NA')}bp [{time.perf_counter()-t0:.1f}s]",
        flush=True,
    )
    return task_key, res


def _worker_cv_fold(args: tuple[str, int]) -> tuple[str, int, str]:
    """Run one buffered-CV fold (M1, M2, M3 + 4 warm-started rivals), saving OOF etas to npz."""
    lib_key, fold_i = args
    npz_path = CKPT_DIR / f"cv_{lib_key}_f{fold_i}.npz"
    if npz_path.is_file():
        print(f"[cv {lib_key} fold {fold_i}] loaded checkpoint", flush=True)
        return lib_key, fold_i, str(npz_path)

    t0 = time.perf_counter()
    ds: lik.ChoiceDataset = _FORK_CTX["cv"][lib_key]["ds"]
    fld: ccv.CVFold = _FORK_CTX["cv"]["folds"][fold_i]
    X_nuis: np.ndarray = _FORK_CTX["cv"]["X_nuis"]
    X_pos: np.ndarray = _FORK_CTX["cv"]["X_pos"]
    bcos: np.ndarray = _FORK_CTX["cv"]["bcos"]
    freqs: np.ndarray = _FORK_CTX["freqs"]
    f0_idx: int = _FORK_CTX["f0_idx"]

    tr_ds, tr_rows = ds.subset_sets(fld.train_idx)
    va_ds, va_rows = ds.subset_sets(fld.val_idx)

    sn = ccv.InFoldStandardizer().fit(tr_ds, X_nuis[tr_rows], family="bernoulli")
    sp = ccv.InFoldStandardizer().fit(tr_ds, X_pos[tr_rows], family="bernoulli")
    Xn_tr, Xn_va = sn.transform(X_nuis[tr_rows]), sn.transform(X_nuis[va_rows])
    Xp_tr, Xp_va = sp.transform(X_pos[tr_rows]), sp.transform(X_pos[va_rows])
    p_n, p_p = Xn_tr.shape[1], Xp_tr.shape[1]

    fit1 = lik.fit_conditional_choice(tr_ds, Xn_tr, family="bernoulli", l2_penalty=1.0)
    eta1 = va_ds.offsets + Xn_va @ fit1.coef

    z0_tr, z0_va = bcos[tr_rows, f0_idx : f0_idx + 1], bcos[va_rows, f0_idx : f0_idx + 1]
    sz0 = ccv.InFoldStandardizer().fit(tr_ds, z0_tr, family="bernoulli")
    pen2 = np.concatenate([np.full(p_n, 1.0), np.array([0.0])])
    fit2 = lik.fit_conditional_choice(
        tr_ds, np.hstack([Xn_tr, sz0.transform(z0_tr)]), family="bernoulli",
        l2_penalty=pen2, init_coef=np.concatenate([fit1.coef, [0.0]]),
    )
    eta2 = va_ds.offsets + np.hstack([Xn_va, sz0.transform(z0_va)]) @ fit2.coef
    fold_or = math.exp(float(fit2.coef[-1]))

    pen3 = np.concatenate([np.full(p_n, 1.0), np.full(p_p, 50.0)])
    fit3 = lik.fit_conditional_choice(
        tr_ds, np.hstack([Xn_tr, Xp_tr]), family="bernoulli",
        l2_penalty=pen3, init_coef=np.concatenate([fit1.coef, np.zeros(p_p)]),
    )
    eta3 = va_ds.offsets + np.hstack([Xn_va, Xp_va]) @ fit3.coef

    save_d: dict[str, Any] = {
        "va_rows": va_rows, "eta1": eta1, "eta2": eta2, "eta3": eta3, "fold_or": np.array([fold_or]),
    }
    for rp in RIVAL_OOF_PERIODS_BP:
        fi_r = int(np.argmin(np.abs(1.0 / freqs - rp)))
        zr_tr, zr_va = bcos[tr_rows, fi_r : fi_r + 1], bcos[va_rows, fi_r : fi_r + 1]
        szr = ccv.InFoldStandardizer().fit(tr_ds, zr_tr, family="bernoulli")
        fit_r = lik.fit_conditional_choice(
            tr_ds, np.hstack([Xn_tr, szr.transform(zr_tr)]), family="bernoulli",
            l2_penalty=pen2, init_coef=np.concatenate([fit1.coef, [0.0]]),
        )
        save_d[f"riv_{rp}"] = va_ds.offsets + np.hstack([Xn_va, szr.transform(zr_va)]) @ fit_r.coef

    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    tmp_p = CKPT_DIR / f"cv_{lib_key}_f{fold_i}.tmp.{os.getpid()}.npz"
    np.savez_compressed(tmp_p, **save_d)
    tmp_p.replace(npz_path)
    del fit1, fit2, fit3, tr_ds, va_ds
    gc.collect()
    print(f"[cv {lib_key} fold {fold_i}] OR={fold_or:.4f} [{time.perf_counter()-t0:.1f}s]", flush=True)
    return lib_key, fold_i, str(npz_path)


def _worker_interaction_task(task: tuple[str, float]) -> dict[str, Any]:
    """Run choice_lab.likelihood.scan_interaction_with_per_freq_main_effect at one period."""
    tag, p_bp = task
    ckpt_name = f"inter_{tag}_{str(p_bp).replace('.', 'p')}"
    cached = _load_ckpt(ckpt_name)
    if cached is not None:
        print(f"[inter {tag} {p_bp}bp] loaded checkpoint", flush=True)
        return cached

    t0 = time.perf_counter()
    ds_stack: lik.ChoiceDataset = _FORK_CTX["inter"]["ds_stack"]
    X_stack: np.ndarray = _FORK_CTX["inter"]["X_stack"]
    is_cell: np.ndarray = _FORK_CTX["inter"]["is_cell"]
    freqs: np.ndarray = _FORK_CTX["freqs"]

    if tag == "mask10":
        freq = float(proj.F0_TARGET)
        z_col = _FORK_CTX["inter"]["bcos_10"][:, 0]
        sd_single = _FORK_CTX["inter"]["sd_single_10p5"]
    else:
        fi = int(np.argmin(np.abs(1.0 / freqs - p_bp)))
        freq = float(freqs[fi])
        z_col = _FORK_CTX["inter"]["bcos"][:, fi]
        sd_single = _FORK_CTX["inter"]["sd_single_10p3"]

    z_m = np.concatenate([z_col, z_col])[:, None]
    z_i = (is_cell * z_m[:, 0])[:, None]
    sr, null_f = lik.scan_interaction_with_per_freq_main_effect(
        ds_stack, X_stack, freq, z_m, z_i, family="bernoulli", l2_nuisance=0.0,
    )
    sgn = 1.0 if float(sr.total_score[0]) >= 0.0 else -1.0
    out: dict[str, Any] = {
        "tag": tag,
        "period_bp": round(1.0 / freq, 3),
        "freq": round(freq, 6),
        "score_stat": round(float(sr.score_stat_model), 4),
        "signed_z": round(sgn * math.sqrt(max(0.0, float(sr.score_stat_model))), 4),
        "p_interaction": float(sr.p_value_model),
        "retained_info_frac": round(float(sr.least_retained_info_fraction), 5),
    }
    if abs(p_bp - 10.3) < 1e-6:
        eff_d = lik.fit_effect_from_model(null_f, freq, z_i, l2_target=0.0)
        ds_s = _summarize_effect_ci(eff_d, X_stack.shape[1] + 1)
        bd, sed = float(eff_d.beta_target[0]), ds_s["se_beta_raw"]
        ds_s["or_diff_per_single_lib_sd"] = round(math.exp(bd * sd_single), 5)
        ds_s["or_diff_ci95_single_lib_sd"] = [
            round(math.exp((bd - 1.95996398454 * sed) * sd_single), 5),
            round(math.exp((bd + 1.95996398454 * sed) * sd_single), 5),
        ]
        out["_mle_10p3"] = ds_s
        del eff_d
    _save_ckpt(ckpt_name, out)
    del sr, null_f
    gc.collect()
    print(f"[inter {tag} {p_bp}bp] Z={out['signed_z']:+.2f} p={out['p_interaction']:.2e} [{time.perf_counter()-t0:.1f}s]", flush=True)
    return out


def _assemble_cv_summary(
    ds: lik.ChoiceDataset, block_ids: list[str], fold_paths: list[str],
) -> tuple[dict[str, Any], np.ndarray]:
    """Combine parallel OOF predictions and run choice_lab.clustered_cv inference."""
    n_c = ds.n_candidates
    oof1, oof2, oof3 = np.zeros(n_c), np.zeros(n_c), np.zeros(n_c)
    rival_oofs = {rp: np.zeros(n_c) for rp in RIVAL_OOF_PERIODS_BP}
    fold_ors = []
    for fp in fold_paths:
        fo = np.load(fp)
        vr = fo["va_rows"]
        oof1[vr], oof2[vr], oof3[vr] = fo["eta1"], fo["eta2"], fo["eta3"]
        fold_ors.append(float(fo["fold_or"][0]))
        for rp in RIVAL_OOF_PERIODS_BP:
            rival_oofs[rp][vr] = fo[f"riv_{rp}"]

    _, ll1, inf1, _ = lik.evaluate_dataset_likelihood(ds, oof1, family="bernoulli")
    _, ll2, _, _ = lik.evaluate_dataset_likelihood(ds, oof2, family="bernoulli")
    _, ll3, _, _ = lik.evaluate_dataset_likelihood(ds, oof3, family="bernoulli")
    exp1, _ = ccv.compute_multisite_hit_counts(ds, oof1, family="bernoulli")
    exp2, _ = ccv.compute_multisite_hit_counts(ds, oof2, family="bernoulli")

    k_inf = np.where(inf1, ds.set_k(), 0)
    n_ev = float(max(1, int(np.sum(k_inf))))
    d21 = np.where(inf1, ll2 - ll1, 0.0)
    d31 = np.where(inf1, ll3 - ll1, 0.0)
    d23 = np.where(inf1, ll2 - ll3, 0.0)

    inf_idx = np.flatnonzero(inf1)
    inf_blocks = [block_ids[i] for i in inf_idx.tolist()]
    blk_flip = ccv.independent_cluster_sign_flip_test(d21[inf_idx], inf_blocks, axis_name="block", n_flips=2000, seed=SEED)
    blk_boot = ccv.independent_block_bootstrap(d21[inf_idx], k_inf[inf_idx].astype(np.float64), inf_blocks, alpha=0.05, n_boot=2000, seed=SEED)

    rival_dlls: dict[float, np.ndarray] = {}
    for rp, eta_r in rival_oofs.items():
        _, llr, _, _ = lik.evaluate_dataset_likelihood(ds, eta_r, family="bernoulli")
        rival_dlls[rp] = np.where(inf1, llr - ll1, 0.0)

    spec = ccv.simultaneous_specificity_test(
        d21, rival_dlls, k_inf, block_ids, informative_mask=inf1,
        mode="panel_restricted", alpha=0.05, n_boot=2000, seed=SEED,
    )
    return {
        "n_folds": len(fold_paths), "buffer_bp": BLOCK_BP,
        "delta_ll_per_event_m2_vs_m1": round(float(np.sum(d21) / n_ev), 6),
        "delta_ll_per_event_m3_vs_m1": round(float(np.sum(d31) / n_ev), 6),
        "delta_ll_per_event_m2_vs_m3": round(float(np.sum(d23) / n_ev), 6),
        "extra_expected_hits_per_1000_m2_vs_m1": round(float(1000.0 * np.sum(exp2 - exp1) / n_ev), 4),
        "median_fold_or_m2": round(float(np.median(fold_ors)), 5),
        "block_boot_ci95": [round(blk_boot.ci_two_sided[0], 6), round(blk_boot.ci_two_sided[1], 6)],
        "block_boot_se": round(blk_boot.boot_se, 6),
        "block_sign_flip_p": round(float(blk_flip.p_value), 6),
        "block_sign_flip_n_blocks": int(blk_flip.n_clusters),
        "simultaneous_specificity_panel_restricted": {
            "verdict": spec.verdict, "passes_specificity": bool(spec.passes_specificity),
            "target_gain_obs": round(float(spec.target_gain_obs), 6),
            "strongest_rival_bp": float(spec.strongest_rival_obs),
            "strongest_rival_gain_obs": round(float(spec.strongest_rival_gain_obs), 6),
            "observed_margin": round(float(spec.observed_margin), 6),
            "lower_bound_percentile_block": round(float(spec.lower_bound_percentile_block), 6),
            "lower_bound_studentized_block": round(float(spec.lower_bound_studentized_block), 6),
            "n_blocks": int(spec.n_blocks),
        },
    }, d21


def main() -> None:
    t_start = time.perf_counter()
    corduroy_sha = tg.check_frozen_corduroy_so()
    tg.enforce_tol_locks()

    sites_npz, align_meta = align_ext.build_or_load_cache(force=False, threads=8)
    seqs = ad.load_asm294v2()
    contig_encs = [proj.encode_sequence(seqs[c]) for c in ad.NUC_CHROMS]

    t_u0 = time.perf_counter()
    u31 = ad.compute_exact_31mer_uniqueness(seqs)
    u31_sec = round(time.perf_counter() - t_u0, 3)
    ann = ad.parse_annotations(seqs)
    msei_d = {c: ad.msei_nearest_distances(seqs[c]) for c in ad.NUC_CHROMS}

    tsd_audit = {
        "cellular": ad.audit_tsd_alignment(seqs, sites_npz["cell_chrom"], sites_npz["cell_strand"], sites_npz["cell_p0"]),
        "naked": ad.audit_tsd_alignment(seqs, sites_npz["naked_chrom"], sites_npz["naked_strand"], sites_npz["naked_p0"]),
    }

    hit_cell = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    hit_naked = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    hit_cell31 = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    hit_naked31 = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    for pref, a_all, a_31 in (("cell", hit_cell, hit_cell31), ("naked", hit_naked, hit_naked31)):
        ch_a, st_a, p0_a = sites_npz[f"{pref}_chrom"], sites_npz[f"{pref}_strand"], sites_npz[f"{pref}_p0"]
        r_a, r31_a = sites_npz[f"{pref}_reads"], sites_npz[f"{pref}_reads_ge31"]
        tsd_s = np.where(st_a == 0, p0_a, p0_a - 7)
        for ci in range(3):
            m = (ch_a == ci) & (tsd_s >= 0) & (tsd_s + 8 <= len(seqs[ad.NUC_CHROMS[ci]]))
            np.add.at(a_all[ci], tsd_s[m], r_a[m])
            np.add.at(a_31[ci], tsd_s[m], r31_a[m])

    cand_parts: dict[str, list[np.ndarray]] = {
        k: [] for k in ("ch", "pos", "tile", "yc", "yn", "yc31", "yn31", "igr", "disp", "frame", "dup", "ddn", "win")
    }
    for ci, c in enumerate(ad.NUC_CHROMS):
        ce = contig_encs[ci]
        cs_n = np.concatenate(([0], np.cumsum((ce >= 4).astype(np.int32))))
        ig = np.arange(70, ce.size - 78, dtype=np.int32)
        m_a = ann[c]
        elig = ig[
            (ce[ig + 1] == 3) & (ce[ig + 6] == 0)
            & u31[c][ig] & u31[c][ig - 23]
            & ((cs_n[ig + 78] - cs_n[ig - 70]) == 0)
            & (~m_a["repeat"][ig]) & (~m_a["essential"][ig]) & (~m_a["cond_dep"][ig])
        ]
        cand_parts["ch"].append(np.full(elig.size, ci, dtype=np.int8))
        cand_parts["pos"].append(elig)
        cand_parts["tile"].append(elig // TILE_BP)
        cand_parts["yc"].append((hit_cell[ci][elig] > 0).astype(np.int64))
        cand_parts["yn"].append((hit_naked[ci][elig] > 0).astype(np.int64))
        cand_parts["yc31"].append((hit_cell31[ci][elig] > 0).astype(np.int64))
        cand_parts["yn31"].append((hit_naked31[ci][elig] > 0).astype(np.int64))
        cand_parts["igr"].append(~m_a["protein_coding"][elig])
        cand_parts["disp"].append(m_a["viable"][elig])
        cand_parts["frame"].append(m_a["cds_frame"][elig])
        cand_parts["dup"].append(msei_d[c][0][elig])
        cand_parts["ddn"].append(msei_d[c][1][elig])
        cand_parts["win"].append(ad.extract_windows_batch(ce, elig))

    C = {k: (np.vstack(v) if k == "win" else np.concatenate(v)) for k, v in cand_parts.items()}
    invariance_audit = ad.verify_protected_span_invariance(C["win"], PROTECTED_SPAN)
    dev_mask = np.isin(C["ch"], list(DEV_CHROM_IDXS))
    motif_pwm, pwm_audit = ad.build_cross_chrom_pwm_score(C["win"], C["ch"], C["yn"])

    def _assemble_shared(mask: np.ndarray, yc: np.ndarray, yn: np.ndarray, include_frame: bool = False) -> dict[str, Any]:
        idx = np.flatnonzero(mask)
        ch_s, pos_s, til_s, yc_s, yn_s = C["ch"][idx], C["pos"][idx], C["tile"][idx], yc[idx], yn[idx]
        keys = ch_s.astype(np.int64) * 100_000 + til_s.astype(np.int64)
        if keys.size > 1 and not np.all(keys[:-1] <= keys[1:]):
            raise RuntimeError("Candidate tile keys must be monotonically sorted")
        _, starts, counts = np.unique(keys, return_index=True, return_counts=True)
        keep_r, sizes, ctgs, crds, blks = [], [], [], [], []
        for st, cnt in zip(starts.tolist(), counts.tolist()):
            if cnt < 2:
                continue
            kc, kn = int(yc_s[st : st + cnt].sum()), int(yn_s[st : st + cnt].sum())
            if (1 <= kc < cnt) and (1 <= kn < cnt):
                keep_r.append(idx[st : st + cnt])
                sizes.append(cnt)
                ci = int(ch_s[st])
                ctgs.append(ad.CHROM_NAMES[ci])
                crds.append(float(pos_s[st] + 0.5 * TILE_BP))
                blks.append(f"{ad.CHROM_NAMES[ci]}_b{int(pos_s[st]) // BLOCK_BP}")
        ridx = np.concatenate(keep_r)
        ds_c = lik.build_choice_dataset(yc[ridx], sizes, block_ids=blks)
        ds_n = lik.build_choice_dataset(yn[ridx], sizes, block_ids=blks)
        Xn = ad.build_nuisance_matrix(
            C["win"][ridx], C["dup"][ridx], C["ddn"][ridx], motif_pwm[ridx],
            cds_frame=(C["frame"][ridx] if include_frame else None),
        )
        return {
            "row_idx": ridx, "ds_cell": ds_c, "ds_naked": ds_n, "X_nuis": Xn,
            "contigs": ctgs, "coords": np.asarray(crds, dtype=np.float64), "block_ids": blks,
            "n_shared_tiles": len(sizes), "n_candidates": int(ridx.size),
            "n_cell_hits": int(ds_c.y.sum()), "n_naked_hits": int(ds_n.y.sum()),
        }

    dev_s = _assemble_shared(dev_mask, C["yc"], C["yn"])
    igr_s = _assemble_shared(dev_mask & C["igr"], C["yc"], C["yn"])
    disp_s = _assemble_shared(dev_mask & C["disp"], C["yc"], C["yn"], include_frame=True)
    held_s = _assemble_shared(~dev_mask, C["yc"], C["yn"])
    dev31_s = _assemble_shared(dev_mask, C["yc31"], C["yn31"])
    print(
        f"[support] DEV shared={dev_s['n_shared_tiles']:,} (cand={dev_s['n_candidates']:,}, "
        f"cell={dev_s['n_cell_hits']:,}, naked={dev_s['n_naked_hits']:,}) | "
        f"IGR={igr_s['n_shared_tiles']:,} | DispORF={disp_s['n_shared_tiles']:,} | HeldOut={held_s['n_shared_tiles']:,}",
        flush=True,
    )

    freqs = np.array([1.0 / p for p in SCAN_PERIODS_BP], dtype=np.float64)
    f0_idx = int(np.argmin(np.abs(freqs - proj.F0_TARGET)))
    bp_m = proj.BatchProjector(freqs, channel="WW-SS", is_half=True, win_bases=ad.WIN_BASES, protected_base_span=PROTECTED_SPAN)
    bp_u = proj.BatchProjector(freqs, channel="WW-SS", is_half=True, win_bases=ad.WIN_BASES, protected_base_span=None)
    bp_10 = proj.BatchProjector([proj.F0_TARGET], channel="WW-SS", is_half=True, win_bases=ad.WIN_BASES, protected_base_span=ALT_PROTECTED_SPAN)

    bcos_dev_m = bp_m.project_windows(C["win"][dev_s["row_idx"]]).even_1df()
    bcos_dev_u = bp_u.project_windows(C["win"][dev_s["row_idx"]]).even_1df()
    bcos_dev_10 = bp_10.project_windows(C["win"][dev_s["row_idx"]]).even_1df()
    bcos_igr = bp_m.project_windows(C["win"][igr_s["row_idx"]]).even_1df()
    bcos_disp = bp_m.project_windows(C["win"][disp_s["row_idx"]]).even_1df()
    bcos_held = bp_m.project_windows(C["win"][held_s["row_idx"]]).even_1df()
    bcos_31 = bp_m.project_windows(C["win"][dev31_s["row_idx"]]).even_1df()[:, f0_idx : f0_idx + 1]
    X_pos_dev = ad.build_free_pos_wwss_flank(C["win"][dev_s["row_idx"]], PROTECTED_SPAN, bin_bp=8)

    folds = ccv.assign_buffered_block_folds(
        dev_s["contigs"], dev_s["coords"], dev_s["block_ids"],
        n_folds=5, buffer_bp=float(BLOCK_BP), set_weights=dev_s["ds_cell"].set_k(),
    )

    # Wave 1 & 2: 4-worker pool for all 14 full-sample arms + 10 buffered CV folds (< 5 GiB RAM)
    _FORK_CTX.clear()
    _FORK_CTX["freqs"] = freqs
    _FORK_CTX["f0_idx"] = f0_idx
    _FORK_CTX["arms"] = {
        "cellular_dev_masked": {"ds": dev_s["ds_cell"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_m, "do_scan": True},
        "naked_dev_masked": {"ds": dev_s["ds_naked"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_m, "do_scan": True},
        "unmasked_cell": {"ds": dev_s["ds_cell"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_u, "do_scan": True},
        "unmasked_naked": {"ds": dev_s["ds_naked"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_u, "do_scan": True},
        "igr_cell": {"ds": igr_s["ds_cell"], "X_nuis": igr_s["X_nuis"], "bcos": bcos_igr, "do_scan": False},
        "igr_naked": {"ds": igr_s["ds_naked"], "X_nuis": igr_s["X_nuis"], "bcos": bcos_igr, "do_scan": False},
        "disp_cell": {"ds": disp_s["ds_cell"], "X_nuis": disp_s["X_nuis"], "bcos": bcos_disp, "do_scan": False},
        "disp_naked": {"ds": disp_s["ds_naked"], "X_nuis": disp_s["X_nuis"], "bcos": bcos_disp, "do_scan": False},
        "held_cell": {"ds": held_s["ds_cell"], "X_nuis": held_s["X_nuis"], "bcos": bcos_held, "do_scan": False},
        "held_naked": {"ds": held_s["ds_naked"], "X_nuis": held_s["X_nuis"], "bcos": bcos_held, "do_scan": False},
        "mask10_cell": {"ds": dev_s["ds_cell"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_10, "do_scan": False},
        "mask10_naked": {"ds": dev_s["ds_naked"], "X_nuis": dev_s["X_nuis"], "bcos": bcos_dev_10, "do_scan": False},
        "ge31_cell": {"ds": dev31_s["ds_cell"], "X_nuis": dev31_s["X_nuis"], "bcos": bcos_31, "do_scan": False},
        "ge31_naked": {"ds": dev31_s["ds_naked"], "X_nuis": dev31_s["X_nuis"], "bcos": bcos_31, "do_scan": False},
    }
    _FORK_CTX["cv"] = {
        "cellular": {"ds": dev_s["ds_cell"]}, "naked": {"ds": dev_s["ds_naked"]},
        "folds": folds, "X_nuis": dev_s["X_nuis"], "X_pos": X_pos_dev, "bcos": bcos_dev_m,
    }

    mp_ctx = multiprocessing.get_context("fork")
    with concurrent.futures.ProcessPoolExecutor(max_workers=N_WORKERS_ARM, mp_context=mp_ctx) as ex:
        arm_futs = {k: ex.submit(_worker_full_arm, k) for k in _FORK_CTX["arms"]}
        cv_futs = [ex.submit(_worker_cv_fold, (lib, fi)) for lib in ("cellular", "naked") for fi in range(5)]
        arms = {k: f.result()[1] for k, f in arm_futs.items()}
        cv_paths = {"cellular": [""] * 5, "naked": [""] * 5}
        for f in cv_futs:
            lib, fi, fp = f.result()
            cv_paths[lib][fi] = fp

    # Wave 3: 2-worker memory-capped pool for stacked Cellular-minus-Naked interaction scans (< 4 GiB RAM)
    n_c = dev_s["ds_cell"].n_candidates
    ds_stack = lik.build_choice_dataset(
        np.concatenate([dev_s["ds_naked"].y, dev_s["ds_cell"].y]),
        np.concatenate([dev_s["ds_naked"].set_sizes(), dev_s["ds_cell"].set_sizes()]),
    )
    Xs_s = ccv.InFoldStandardizer().fit(dev_s["ds_naked"], dev_s["X_nuis"], family="bernoulli").transform(dev_s["X_nuis"])
    p_s = Xs_s.shape[1]
    X_stack = np.zeros((2 * n_c, 2 * p_s), dtype=np.float64)
    X_stack[:n_c, :p_s] = Xs_s
    X_stack[n_c:, p_s:] = Xs_s
    is_cell = np.zeros(2 * n_c, dtype=np.float64)
    is_cell[n_c:] = 1.0

    _FORK_CTX.clear()
    _FORK_CTX["freqs"] = freqs
    _FORK_CTX["inter"] = {
        "ds_stack": ds_stack, "X_stack": X_stack, "is_cell": is_cell,
        "bcos": bcos_dev_m, "bcos_10": bcos_dev_10,
        "sd_single_10p3": lik.within_set_sd(dev_s["ds_cell"], bcos_dev_m[:, f0_idx], family="bernoulli"),
        "sd_single_10p5": lik.within_set_sd(dev_s["ds_cell"], bcos_dev_10[:, 0], family="bernoulli"),
    }
    gc.collect()
    inter_tasks = [("mask7p5", p_bp) for p_bp in INTERACTION_PERIODS_BP] + [("mask10", 10.3)]
    with concurrent.futures.ProcessPoolExecutor(max_workers=N_WORKERS_INTER, mp_context=mp_ctx) as ex:
        inter_out = list(ex.map(_worker_interaction_task, inter_tasks))

    int_rows = [r for r in inter_out if r["tag"] == "mask7p5"]
    inter_mle = next(r.pop("_mle_10p3") for r in int_rows if "_mle_10p3" in r)
    inter_m10 = next(r for r in inter_out if r["tag"] == "mask10")
    inter_mle_m10 = inter_m10.pop("_mle_10p3")

    cv_cell, oof_dll_cell = _assemble_cv_summary(dev_s["ds_cell"], dev_s["block_ids"], cv_paths["cellular"])
    cv_naked, oof_dll_naked = _assemble_cv_summary(dev_s["ds_naked"], dev_s["block_ids"], cv_paths["naked"])
    arms["cellular_dev_masked"]["buffered_cv"] = cv_cell
    arms["naked_dev_masked"]["buffered_cv"] = cv_naked

    z0 = bcos_dev_m[:, f0_idx]
    n_t = dev_s["ds_cell"].n_sets
    pz = np.array([
        float(np.mean(z0[dev_s["ds_cell"].set_slice(s)][dev_s["ds_cell"].y[dev_s["ds_cell"].set_slice(s)] > 0])
              - np.mean(z0[dev_s["ds_naked"].set_slice(s)][dev_s["ds_naked"].y[dev_s["ds_naked"].set_slice(s)] > 0]))
        for s in range(n_t)
    ], dtype=np.float64)
    z_flip = ccv.independent_cluster_sign_flip_test(pz, dev_s["block_ids"], axis_name="block", n_flips=2000, seed=SEED)
    z_boot = ccv.independent_block_bootstrap(pz, np.ones(n_t), dev_s["block_ids"], alpha=0.05, n_boot=2000, seed=SEED)
    pdll = (oof_dll_cell / np.maximum(1.0, dev_s["ds_cell"].set_k())) - (oof_dll_naked / np.maximum(1.0, dev_s["ds_naked"].set_k()))
    d_flip = ccv.independent_cluster_sign_flip_test(pdll, dev_s["block_ids"], axis_name="block", n_flips=2000, seed=SEED + 7)
    d_boot = ccv.independent_block_bootstrap(pdll, np.ones(n_t), dev_s["block_ids"], alpha=0.05, n_boot=2000, seed=SEED + 7)
    res_inter = {
        "interaction_10p3_mle": inter_mle,
        "interaction_10p3_mle_mask10p5": inter_mle_m10,
        "interaction_scan_per_freq_main_refit": int_rows,
        "matched_tile_paired_z10p3": {
            "n_shared_tiles": int(n_t), "mean_diff_cell_minus_naked": round(z_boot.estimate, 6),
            "block_boot_se": round(z_boot.boot_se, 6),
            "block_boot_ci95": [round(z_boot.ci_two_sided[0], 6), round(z_boot.ci_two_sided[1], 6)],
            "block_sign_flip_p": round(float(z_flip.p_value), 6),
        },
        "matched_tile_paired_oof_dll_per_event": {
            "mean_diff_cell_minus_naked": round(d_boot.estimate, 6),
            "block_boot_se": round(d_boot.boot_se, 6),
            "block_boot_ci95": [round(d_boot.ci_two_sided[0], 6), round(d_boot.ci_two_sided[1], 6)],
            "block_sign_flip_p": round(float(d_flip.p_value), 6),
        },
    }

    def _eval_held_oos(arm_dict: dict[str, Any], ds_h: lik.ChoiceDataset) -> float:
        m, sc, kp = np.asarray(arm_dict["std_mean"]), np.asarray(arm_dict["std_scale"]), np.asarray(arm_dict["std_keep"], dtype=bool)
        Xh = (held_s["X_nuis"][:, kp] - m[None, kp]) / sc[None, kp]
        ll1, _, _, _ = lik.evaluate_dataset_likelihood(ds_h, Xh @ np.asarray(arm_dict["null_coef"]))
        ll2, _, _, _ = lik.evaluate_dataset_likelihood(ds_h, np.hstack([Xh, bcos_held[:, f0_idx : f0_idx + 1]]) @ np.asarray(arm_dict["full_coef"]))
        return round((ll2 - ll1) / max(1, int(ds_h.y.sum())), 6)

    held_oos = {
        "n_shared_tiles_chrIII": held_s["n_shared_tiles"],
        "cellular_frozen_dev_oos_delta_ll_per_event": _eval_held_oos(arms["cellular_dev_masked"], held_s["ds_cell"]),
        "naked_frozen_dev_oos_delta_ll_per_event": _eval_held_oos(arms["naked_dev_masked"], held_s["ds_naked"]),
    }

    shifted_oracle = ad.shifted_tsd_oracle(contig_encs, sites_npz, bp_m, f0_idx, DEV_CHROM_IDXS)

    dev_c_hits = dev_s["row_idx"][dev_s["ds_cell"].y > 0]
    dev_n_hits = dev_s["row_idx"][dev_s["ds_naked"].y > 0]
    prof_cell = ad.compute_wwss_profile(contig_encs, C["ch"][dev_c_hits], C["pos"][dev_c_hits] + 3)
    prof_naked = ad.compute_wwss_profile(contig_encs, C["ch"][dev_n_hits], C["pos"][dev_n_hits] + 3)
    prof_dyad = ad.compute_wwss_profile(contig_encs, sites_npz["dyad_chrom"], sites_npz["dyad_pos"])

    forest_items = [
        ("Cellular (DEV, ±7.5 bp)", arms["cellular_dev_masked"]["effect_10p3"]["or_per_sd"], arms["cellular_dev_masked"]["effect_10p3"]["or_ci95"], f"(OOF dLL={cv_cell['delta_ll_per_event_m2_vs_m1']:+.5f})"),
        ("Naked DNA (DEV, ±7.5 bp)", arms["naked_dev_masked"]["effect_10p3"]["or_per_sd"], arms["naked_dev_masked"]["effect_10p3"]["or_ci95"], f"(OOF dLL={cv_naked['delta_ll_per_event_m2_vs_m1']:+.5f})"),
        ("Interaction: Cell-Naked (±7.5)", inter_mle["or_diff_per_single_lib_sd"], inter_mle["or_diff_ci95_single_lib_sd"], f"(p={inter_mle['p_lrt']:.1e})"),
        ("Cellular (DEV, ±10.5 bp)", arms["mask10_cell"]["effect_10p3"]["or_per_sd"], arms["mask10_cell"]["effect_10p3"]["or_ci95"], ""),
        ("Naked DNA (DEV, ±10.5 bp)", arms["mask10_naked"]["effect_10p3"]["or_per_sd"], arms["mask10_naked"]["effect_10p3"]["or_ci95"], ""),
        ("Interaction: Cell-Naked (±10.5)", inter_mle_m10["or_diff_per_single_lib_sd"], inter_mle_m10["or_diff_ci95_single_lib_sd"], f"(p={inter_mle_m10['p_lrt']:.1e})"),
        ("Cellular: Pure Intergenic", arms["igr_cell"]["effect_10p3"]["or_per_sd"], arms["igr_cell"]["effect_10p3"]["or_ci95"], ""),
        ("Cellular: Held-Out chrIII", arms["held_cell"]["effect_10p3"]["or_per_sd"], arms["held_cell"]["effect_10p3"]["or_ci95"], f"(OOS dLL={held_oos['cellular_frozen_dev_oos_delta_ll_per_event']:+.5f})"),
        ("Naked: Held-Out chrIII", arms["held_naked"]["effect_10p3"]["or_per_sd"], arms["held_naked"]["effect_10p3"]["or_ci95"], f"(OOS dLL={held_oos['naked_frozen_dev_oos_delta_ll_per_event']:+.5f})"),
        ("Oracle: Unmasked Naked", arms["unmasked_naked"]["effect_10p3"]["or_per_sd"], arms["unmasked_naked"]["effect_10p3"]["or_ci95"], "(LEAK)"),
    ]
    ad.render_stipulation_s1_plot(
        OUT_FIG, arms["cellular_dev_masked"], arms["naked_dev_masked"], res_inter,
        arms["unmasked_cell"], arms["unmasked_naked"], forest_items, prof_cell, prof_naked, prof_dyad,
    )

    def _strip(d: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in d.items() if k not in ("null_coef", "full_coef", "std_mean", "std_scale", "std_keep")}

    payload = {
        "benchmark_version": "TOL_POMBE_HERMES_CHOICE_BENCHMARK_v1",
        "governance_disposition": "CALIBRATION_BENCHMARK_ONLY",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_sec": round(time.perf_counter() - t_start, 2),
        "frozen_corduroy_so_sha256": corduroy_sha,
        "choice_lab_read_only_verified": True,
        "split_protocol": {"dev_chroms": ["I (NC_003424.3)", "II (NC_003423.3)"], "held_out_chroms": ["III (NC_003421.2)"], "buffered_cv_block_bp": BLOCK_BP, "buffered_cv_buffer_bp": BLOCK_BP, "tile_bp": TILE_BP},
        "input_sha256s": {
            "asm294v2_fasta": align_meta["asm294v2_sha256"],
            "gff3": tg.sha256_file(ad.GFF_PATH),
            "fypo_viability": tg.sha256_file(ad.FYPO_PATH),
            "SRR327340_sra": align_meta["cellular"]["sra_sha256"],
            "SRR836165_sra": align_meta["naked"]["sra_sha256"],
            "gse46975_gsm1142337": align_meta["gse46975_dyads"]["sha256"],
            "aligned_cache_npz": align_meta["cache_npz_sha256"],
        },
        "alignment_and_preprocessing": align_meta,
        "mappability_31mer_elapsed_sec": u31_sec,
        "tsd_alignment_audit": tsd_audit,
        "flanking_pwm_audit": pwm_audit,
        "protected_span_invariance": invariance_audit,
        "shared_support_counts": {
            k: {m: v[m] for m in ("n_shared_tiles", "n_candidates", "n_cell_hits", "n_naked_hits")}
            for k, v in (("dev_non_essential", dev_s), ("dev_pure_intergenic", igr_s), ("dev_dispensable_orf", disp_s), ("dev_ge31nt_insert", dev31_s), ("held_out_chrIII", held_s))
        },
        "arms": {
            "cellular_dev_masked": _strip(arms["cellular_dev_masked"]),
            "naked_dev_masked": _strip(arms["naked_dev_masked"]),
            "cellular_minus_naked_shared_interaction": res_inter,
            "pure_intergenic_cellular": _strip(arms["igr_cell"]),
            "pure_intergenic_naked": _strip(arms["igr_naked"]),
            "dispensable_orf_cellular": _strip(arms["disp_cell"]),
            "dispensable_orf_naked": _strip(arms["disp_naked"]),
            "held_out_chrIII_cellular": _strip(arms["held_cell"]),
            "held_out_chrIII_naked": _strip(arms["held_naked"]),
            "held_out_chrIII_frozen_dev_oos": held_oos,
        },
        "sensitivities": {
            "mask_10p5bp_cellular_dev": arms["mask10_cell"]["effect_10p3"],
            "mask_10p5bp_naked_dev": arms["mask10_naked"]["effect_10p3"],
            "min_insert_31nt_cellular_dev": arms["ge31_cell"]["effect_10p3"],
            "min_insert_31nt_naked_dev": arms["ge31_naked"]["effect_10p3"],
        },
        "broken_oracle_checks": {
            "unmasked_motif_cellular_dev": _strip(arms["unmasked_cell"]),
            "unmasked_motif_naked_dev": _strip(arms["unmasked_naked"]),
            "shifted_uncentered_strand_pooling": shifted_oracle,
        },
        "stipulation_s1_figure": str(OUT_FIG.relative_to(REPO_ROOT)),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[DONE] Wrote {OUT_JSON} and {OUT_FIG} in {payload['elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
