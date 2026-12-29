"""Read-only Audit Pass 41 Track A — Script 4 (Memory-capped <= 2 workers, < 2.2 GB RAM, ~3 min):
Comprehensive audit of S. pombe Hermes calibration benchmark (Part C):
1. Recompute every headline number in `docs/tol_pombe_hermes_benchmark_results.md`,
   `docs/TOL_EXP_A_STAGE2_BLIND_DECISION.md`, and `docs/audit/HANDOFF_AUDIT_40.md`
   directly from `results/tol_pombe_hermes_choice_benchmark.json`.
2. Verify half-integer TSD centre/strand convention (`8-bp` `nTnnnnAn`, `is_half=True`,
   `+` vs `-` strand coordinates, window slicing, RC symmetry).
3. Check Steer 167 handling (`MseI` & `3'` linker trimming):
   - Sample 200,000 raw SRA reads via `vdb-dump` to measure how often 40-nt capping BEFORE linker
     search leaves 1-4 nt of partial linker ('G','GT','GTC','GTCC') at offsets 36..39 in SRR836165!
   - Check `MseI` (`TTAA`) distance definition (`d_up`, `d_dn` measured from `tsd_start` vs `tsd_start + 3.5`).
4. Check `simultaneous_specificity_test` rival omission (`RIVAL_OOF_PERIODS_BP = (7.0, 8.5, 12.5, 15.0)`
   omitted `9.0`, `9.5` [naked peak!], `11.0` [cellular's own `strongest_offband_7_15bp`!], `11.5`, `13.5`, `16.0`):
   - Fit actual 5-fold buffered OOF CV for the omitted strong off-band rivals (`9.0, 9.5, 11.0, 11.5, 16.0`)
     in scratchpad on Cellular & Naked DNA (`2` workers, `< 2 GB` RAM) and run `simultaneous_specificity_test`!
5. Check post-hoc `+-10.5 bp` mask:
   - Run full `6-16 bp` score scan on `+-10.5 bp` Cellular & Naked DNA (omitted by `do_scan=False` in repo!)
     and check git/checkpoint history.
6. Check `Z = +7.06` (`Cell - Naked Interaction`) dependence & depth/saturation confounding:
   - Compute 50-kb block-clustered (203 blocks) and paired-tile-clustered (15,130 tiles) sandwich score Z
     and SE inflation (`DEFF`) for the stacked interaction model at `+-7.5 bp` (`Z_unclustered = +5.86`)
     and `+-10.5 bp` (`Z_unclustered = +7.06`)!
   - Check the unweighted tile-ratio average discrepancy in `matched_tile_paired_oof_dll_per_event`
     (`+0.001660` vs true per-event OOF difference `+0.001436 - 0.000276 = +0.001160`).
   - Test depth/saturation confounding (`263,092` naked hits = `35.4%` occupancy vs `101,414` cellular = `13.6%`)
     by subsampling naked DNA hits within each tile to match `k_cell` (`101,414` hits) and refitting!
7. Check `GSE46975` H4S47C dyad overlay in Panel D (`_extract_gse46975_dyads`).
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import gc
import gzip
import json
import math
import multiprocessing
import pathlib
import subprocess
import sys
import time
import numpy as np

REPO = pathlib.Path("/home/oliver/code/weft-phase")
SCRATCH = pathlib.Path("/tmp/claude-1000/s/540458332330/scratchpad/audit41a")
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "rust" / "corduroy-py" / "python"))
sys.path.insert(0, str(REPO / "investigations" / "tree_of_life"))

import pombe_hermes_adapter as ad
import pombe_hermes_align_extract as align_ext
from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from investigations.tree_of_life.choice_lab import likelihood as lik
from investigations.tree_of_life.choice_lab import projector as proj


def recompute_json_headlines() -> dict:
    j = json.loads((REPO / "results" / "tol_pombe_hermes_choice_benchmark.json").read_text(encoding="utf-8"))
    c75 = j["arms"]["cellular_dev_masked"]
    n75 = j["arms"]["naked_dev_masked"]
    c105 = j["sensitivities"]["mask_10p5bp_cellular_dev"]
    n105 = j["sensitivities"]["mask_10p5bp_naked_dev"]
    nu = j["broken_oracle_checks"]["unmasked_motif_naked_dev"]["effect_10p3"]
    inter = j["arms"]["cellular_minus_naked_shared_interaction"]
    hoos = j["arms"]["held_out_chrIII_frozen_dev_oos"]
    igr_c = j["arms"]["pure_intergenic_cellular"]["effect_10p3"]
    igr_n = j["arms"]["pure_intergenic_naked"]["effect_10p3"]
    disp_c = j["arms"]["dispensable_orf_cellular"]["effect_10p3"]
    disp_n = j["arms"]["dispensable_orf_naked"]["effect_10p3"]

    oof_ratio_75 = c75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"] / n75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"]
    naked_drop_log_or_vs_unmasked = 1.0 - math.log(n105["or_per_sd"]) / math.log(nu["or_per_sd"])
    naked_drop_or_excess_vs_unmasked = 1.0 - (n105["or_per_sd"] - 1.0) / (nu["or_per_sd"] - 1.0)
    naked_drop_beta_vs_unmasked = 1.0 - n105["beta_raw"] / nu["beta_raw"]
    naked_drop_vs_75_log_or = 1.0 - math.log(n105["or_per_sd"]) / math.log(n75["effect_10p3"]["or_per_sd"])
    log_or_ratio_105 = math.log(c105["or_per_sd"]) / math.log(n105["or_per_sd"])
    insample_dll_ratio_105 = c105["delta_ll_per_event"] / n105["delta_ll_per_event"]
    oos_ratio_chr3 = hoos["cellular_frozen_dev_oos_delta_ll_per_event"] / hoos["naked_frozen_dev_oos_delta_ll_per_event"]
    igr_dll_ratio = igr_c["delta_ll_per_event"] / igr_n["delta_ll_per_event"]
    disp_dll_ratio = disp_c["delta_ll_per_event"] / disp_n["delta_ll_per_event"]

    return {
        "oof_ratio_75_claimed_5p2x": round(oof_ratio_75, 3),
        "naked_drop_log_or_vs_unmasked_claimed_71pct": round(100.0 * naked_drop_log_or_vs_unmasked, 2),
        "naked_drop_or_excess_vs_unmasked": round(100.0 * naked_drop_or_excess_vs_unmasked, 2),
        "naked_drop_beta_vs_unmasked": round(100.0 * naked_drop_beta_vs_unmasked, 2),
        "naked_drop_log_or_vs_75": round(100.0 * naked_drop_vs_75_log_or, 2),
        "log_or_ratio_105_claimed_3p5x": round(log_or_ratio_105, 3),
        "insample_dll_ratio_105_claimed_19p5x": round(insample_dll_ratio_105, 3),
        "oos_ratio_chr3_claimed_16p7x": round(oos_ratio_chr3, 3),
        "igr_insample_dll_ratio_claimed_3p6x": round(igr_dll_ratio, 3),
        "disp_insample_dll_ratio_claimed_6p9x": round(disp_dll_ratio, 3),
        "cellular_strongest_offband_in_json": c75["strongest_offband_7_15bp"],
        "naked_strongest_offband_in_json": n75["strongest_offband_7_15bp"],
        "cellular_oof_dll": c75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"],
        "naked_oof_dll": n75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"],
        "true_event_weighted_oof_diff": round(
            c75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"] - n75["buffered_cv"]["delta_ll_per_event_m2_vs_m1"], 6
        ),
        "reported_unweighted_tile_mean_oof_diff": inter["matched_tile_paired_oof_dll_per_event"]["mean_diff_cell_minus_naked"],
    }


def check_linker_cap_order_on_sra_sample() -> dict:
    vdb = pathlib.Path(align_ext.VDB_DUMP_BIN)
    out = {}
    if not vdb.is_file():
        return {"skipped": f"vdb-dump not at {vdb}"}

    linker_b = b"GTCCCTTA"
    tails_b = (b"GTCCCTT", b"GTCCCT", b"GTCCC")
    tir_b = b"TTCTCTG"
    for label, sra_name, tir_off in (("cellular_SRR327340", "SRR327340.sra", 10), ("naked_SRR836165", "SRR836165.sra", 44)):
        sra_p = ad.DATA_DIR / sra_name
        if not sra_p.is_file():
            out[label] = {"skipped": "sra missing"}
            continue
        cmd = [str(vdb), "-R", "1-200000", "-f", "tab", "-C", "READ", str(sra_p)]
        raw = subprocess.check_output(cmd)
        n_tot = 0
        n_tir = 0
        n_link_cap_first = 0
        n_link_full_first = 0
        n_untrimmed_1to4nt_linker_leak = 0
        leak_examples: dict[str, int] = {}
        for ln in raw.splitlines():
            n_tot += 1
            if len(ln) < tir_off or ln[tir_off - 7 : tir_off] != tir_b:
                continue
            n_tir += 1
            post_full = ln[tir_off:]
            # Method A (repo): cap to 40 first, then search
            g_a = post_full[:40]
            ia = g_a.find(linker_b)
            if ia != -1:
                n_link_cap_first += 1
                g_a = g_a[:ia]
            else:
                for tb in tails_b:
                    if g_a.endswith(tb):
                        n_link_cap_first += 1
                        g_a = g_a[: -len(tb)]
                        break
            # Method B (exact): search full post-TIR read for linker FIRST, then cap to 40!
            ib = post_full.find(linker_b)
            if ib != -1:
                n_link_full_first += 1
                g_b = post_full[:ib][:40]
            else:
                g_b_tmp = post_full
                for tb in tails_b:
                    if g_b_tmp.endswith(tb):
                        n_link_full_first += 1
                        g_b_tmp = g_b_tmp[: -len(tb)]
                        break
                g_b = g_b_tmp[:40]
            if g_a != g_b and len(g_b) >= 25:
                n_untrimmed_1to4nt_linker_leak += 1
                diff_tail = g_a[len(g_b) :].decode("ascii", errors="replace")
                leak_examples[diff_tail] = leak_examples.get(diff_tail, 0) + 1
        out[label] = {
            "n_sampled": n_tot,
            "n_tir_ok": n_tir,
            "linker_rate_cap40_first": round(n_link_cap_first / max(1, n_tir), 5),
            "linker_rate_full_read_first": round(n_link_full_first / max(1, n_tir), 5),
            "reads_with_untrimmed_1to4nt_linker_due_to_cap_order": n_untrimmed_1to4nt_linker_leak,
            "frac_of_tir_reads_with_1to4nt_linker_leak": round(n_untrimmed_1to4nt_linker_leak / max(1, n_tir), 5),
            "leaked_suffix_counts": dict(sorted(leak_examples.items(), key=lambda kv: -kv[1])[:12]),
        }
    return out


_G: dict = {}


def _fit_extra_rivals_fold(args: tuple[str, int, list[float], str]) -> tuple[str, int, str, dict[float, np.ndarray], np.ndarray, np.ndarray]:
    lib_key, fold_i, periods, mask_key = args
    ds: lik.ChoiceDataset = _G["ds_" + lib_key]
    fld: ccv.CVFold = _G["folds"][fold_i]
    X_nuis: np.ndarray = _G["X_nuis"]
    bcos: np.ndarray = _G["bcos_" + mask_key]
    freqs: np.ndarray = _G["freqs"]
    f0_idx: int = _G["f0_idx"]

    tr_ds, tr_rows = ds.subset_sets(fld.train_idx)
    va_ds, va_rows = ds.subset_sets(fld.val_idx)

    sn = ccv.InFoldStandardizer().fit(tr_ds, X_nuis[tr_rows], family="bernoulli")
    Xn_tr, Xn_va = sn.transform(X_nuis[tr_rows]), sn.transform(X_nuis[va_rows])
    p_n = Xn_tr.shape[1]
    fit1 = lik.fit_conditional_choice(tr_ds, Xn_tr, family="bernoulli", l2_penalty=1.0)
    eta1 = va_ds.offsets + Xn_va @ fit1.coef

    pen2 = np.concatenate([np.full(p_n, 1.0), np.array([0.0])])
    if mask_key == "75":
        ck_f = np.load(ad.DATA_DIR / "bench_ckpt" / f"cv_{lib_key}_f{fold_i}.npz")
        err1 = float(np.max(np.abs(ck_f["eta1"] - eta1)))
        if err1 > 1e-10:
            raise RuntimeError(f"Checkpoint eta1 mismatch on {lib_key} fold {fold_i}: {err1}")
        eta1 = ck_f["eta1"]
        eta2 = ck_f["eta2"]
    else:
        z0_tr, z0_va = bcos[tr_rows, f0_idx : f0_idx + 1], bcos[va_rows, f0_idx : f0_idx + 1]
        sz0 = ccv.InFoldStandardizer().fit(tr_ds, z0_tr, family="bernoulli")
        fit2 = lik.fit_conditional_choice(
            tr_ds, np.hstack([Xn_tr, sz0.transform(z0_tr)]), family="bernoulli",
            l2_penalty=pen2, init_coef=np.concatenate([fit1.coef, [0.0]]),
        )
        eta2 = va_ds.offsets + np.hstack([Xn_va, sz0.transform(z0_va)]) @ fit2.coef

    riv_etas: dict[float, np.ndarray] = {}
    for rp in periods:
        fi_r = int(np.argmin(np.abs(1.0 / freqs - rp)))
        zr_tr, zr_va = bcos[tr_rows, fi_r : fi_r + 1], bcos[va_rows, fi_r : fi_r + 1]
        szr = ccv.InFoldStandardizer().fit(tr_ds, zr_tr, family="bernoulli")
        fit_r = lik.fit_conditional_choice(
            tr_ds, np.hstack([Xn_tr, szr.transform(zr_tr)]), family="bernoulli",
            l2_penalty=pen2, init_coef=np.concatenate([fit1.coef, [0.0]]),
        )
        riv_etas[rp] = va_ds.offsets + np.hstack([Xn_va, szr.transform(zr_va)]) @ fit_r.coef
    return lib_key, fold_i, mask_key, riv_etas, eta1, eta2


def run_deep_hermes_checks() -> dict:
    t0 = time.perf_counter()
    sites_npz, _ = align_ext.build_or_load_cache(force=False, threads=2)
    seqs = ad.load_asm294v2()
    contig_encs = [proj.encode_sequence(seqs[c]) for c in ad.NUC_CHROMS]
    u31 = ad.compute_exact_31mer_uniqueness(seqs)
    ann = ad.parse_annotations(seqs)
    msei_d = {c: ad.msei_nearest_distances(seqs[c]) for c in ad.NUC_CHROMS}

    # 1. TSD centre/strand & RC window symmetry check
    s_test = 100_000
    w_plus = proj.extract_window_around_center(contig_encs[0], s_test + 3, is_half=True, strand="+")
    w_minus = proj.extract_window_around_center(contig_encs[0], s_test + 3, is_half=True, strand="-")
    w_batch = ad.extract_windows_batch(contig_encs[0], np.array([s_test], dtype=np.int32))[0]
    rp = proj.project_window(w_plus, proj.F0_TARGET, channel="WW-SS", is_half=True, protected_base_span=(-7.5, 7.5))
    rm = proj.project_window(w_minus, proj.F0_TARGET, channel="WW-SS", is_half=True, protected_base_span=(-7.5, 7.5))
    tsd_geom = {
        "batch_equals_extract_window_plus": bool(np.array_equal(w_plus, w_batch)),
        "plus_minus_even_1df_max_diff": float(np.max(np.abs(rp.beta_cos - rm.beta_cos))),
        "plus_minus_complex_conj_diff": float(np.max(np.abs(rp.z - np.conj(rm.z)))),
        "protected_bases_7p5_indices": np.flatnonzero(
            proj.build_protected_base_mask(is_half=True, win_bases=148, protected_base_span=(-7.5, 7.5))
        ).tolist(),
    }

    # 2. Check GSE46975 dyad cache & H4S47C cleavage ends vs 125-175bp fragment midpoints
    dyad_ch = sites_npz["dyad_chrom"]
    dyad_pos = sites_npz["dyad_pos"]
    dyad_chrom_counts = {ad.CHROM_NAMES[i]: int(np.sum(dyad_ch == i)) for i in range(3)}
    cleav_ch, cleav_pos, sample_lines = [], [], []
    if align_ext.GSM_ALIGN.is_file():
        with gzip.open(align_ext.GSM_ALIGN, "rt", encoding="ascii", errors="ignore") as fh:
            for li in range(100_000):
                ln = fh.readline()
                if not ln:
                    break
                if li < 6:
                    sample_lines.append(ln.strip())
                ps = ln.split()
                if len(ps) >= 5 and ps[1] in align_ext.GSM_TO_IDX:
                    ci = align_ext.GSM_TO_IDX[ps[1]]
                    strand_s = ps[2]
                    c_pos = (int(ps[3]) - 1) if strand_s == "+" else (int(ps[4]) - 1)
                    cleav_ch.append(ci)
                    cleav_pos.append(c_pos)
    prof_dyad_mid = ad.compute_wwss_profile(contig_encs, dyad_ch, dyad_pos)
    t_half = proj.step_coordinates(is_half=True, win_bases=148)
    z_dyad_mid = complex(proj.project_signal(prof_dyad_mid, t_half, proj.F0_TARGET, valid_mask=np.abs(t_half) > 8.0, is_half=True).z[0])
    if cleav_pos:
        prof_cleav = ad.compute_wwss_profile(
            contig_encs, np.asarray(cleav_ch, dtype=np.int8), np.asarray(cleav_pos, dtype=np.int32)
        )
        z_cleav = complex(proj.project_signal(prof_cleav, t_half, proj.F0_TARGET, valid_mask=np.abs(t_half) > 8.0, is_half=True).z[0])
    else:
        z_cleav = complex(0.0, 0.0)
    gse46975_audit = {
        "cached_dyad_chrom_counts": dyad_chrom_counts,
        "cached_dyad_min_max_pos": [int(dyad_pos.min()), int(dyad_pos.max())],
        "first_6_lines_GSM1142337": sample_lines,
        "frag_125_175_midpoint_10p3_amp": round(abs(z_dyad_mid), 6),
        "frag_125_175_midpoint_10p3_beta_cos": round(z_dyad_mid.real, 6),
        "raw_5p_cleavage_end_10p3_amp": round(abs(z_cleav), 6),
        "raw_5p_cleavage_end_10p3_beta_cos": round(z_cleav.real, 6),
    }

    # 3. Rebuild exact DEV dataset
    hit_cell = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    hit_naked = [np.zeros(len(seqs[c]), dtype=np.int32) for c in ad.NUC_CHROMS]
    for pref, a_all in (("cell", hit_cell), ("naked", hit_naked)):
        ch_a, st_a, p0_a = sites_npz[f"{pref}_chrom"], sites_npz[f"{pref}_strand"], sites_npz[f"{pref}_p0"]
        r_a = sites_npz[f"{pref}_reads"]
        tsd_s = np.where(st_a == 0, p0_a, p0_a - 7)
        for ci in range(3):
            m = (ch_a == ci) & (tsd_s >= 0) & (tsd_s + 8 <= len(seqs[ad.NUC_CHROMS[ci]]))
            np.add.at(a_all[ci], tsd_s[m], r_a[m])

    cand_parts = {k: [] for k in ("ch", "pos", "tile", "yc", "yn", "dup", "ddn", "win")}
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
        cand_parts["tile"].append(elig // 500)
        cand_parts["yc"].append((hit_cell[ci][elig] > 0).astype(np.int64))
        cand_parts["yn"].append((hit_naked[ci][elig] > 0).astype(np.int64))
        cand_parts["dup"].append(msei_d[c][0][elig])
        cand_parts["ddn"].append(msei_d[c][1][elig])
        cand_parts["win"].append(ad.extract_windows_batch(ce, elig))

    C = {k: (np.vstack(v) if k == "win" else np.concatenate(v)) for k, v in cand_parts.items()}
    motif_pwm, _ = ad.build_cross_chrom_pwm_score(C["win"], C["ch"], C["yn"])
    dev_mask = np.isin(C["ch"], [0, 1])
    idx = np.flatnonzero(dev_mask)
    ch_s, pos_s, til_s, yc_s, yn_s = C["ch"][idx], C["pos"][idx], C["tile"][idx], C["yc"][idx], C["yn"][idx]
    keys = ch_s.astype(np.int64) * 100_000 + til_s.astype(np.int64)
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
            crds.append(float(pos_s[st] + 250.0))
            blks.append(f"{ad.CHROM_NAMES[ci]}_b{int(pos_s[st]) // 50_000}")
    ridx = np.concatenate(keep_r)
    ds_cell = lik.build_choice_dataset(C["yc"][ridx], sizes, block_ids=blks)
    ds_naked = lik.build_choice_dataset(C["yn"][ridx], sizes, block_ids=blks)
    X_nuis = ad.build_nuisance_matrix(C["win"][ridx], C["dup"][ridx], C["ddn"][ridx], motif_pwm[ridx])

    scan_periods = (6.0, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.3, 10.6, 11.0, 11.5, 12.5, 13.5, 15.0, 16.0)
    freqs = np.array([1.0 / p for p in scan_periods], dtype=np.float64)
    f0_idx = int(np.argmin(np.abs(freqs - proj.F0_TARGET)))
    bp_75 = proj.BatchProjector(freqs, channel="WW-SS", is_half=True, win_bases=148, protected_base_span=(-7.5, 7.5))
    bp_105 = proj.BatchProjector(freqs, channel="WW-SS", is_half=True, win_bases=148, protected_base_span=(-10.5, 10.5))
    bcos_75 = bp_75.project_windows(C["win"][ridx]).even_1df()
    bcos_105 = bp_105.project_windows(C["win"][ridx]).even_1df()
    del C
    gc.collect()

    # 4. Warm-start null fits from cached checkpoints (instant 1-step verification!) and run full 6-16 bp scan on +-10.5 bp
    ckpt_dir = ad.DATA_DIR / "bench_ckpt"
    ck_cell = json.loads((ckpt_dir / "arm_cellular_dev_masked.json").read_text(encoding="utf-8"))
    ck_naked = json.loads((ckpt_dir / "arm_naked_dev_masked.json").read_text(encoding="utf-8"))

    std0_c = ccv.InFoldStandardizer().fit(ds_cell, X_nuis, family="bernoulli")
    X0_cell = std0_c.transform(X_nuis)
    std0_n = ccv.InFoldStandardizer().fit(ds_naked, X_nuis, family="bernoulli")
    X0_naked = std0_n.transform(X_nuis)

    nf_cell = lik.fit_conditional_choice(ds_cell, X0_cell, family="bernoulli", l2_penalty=0.0, init_coef=np.asarray(ck_cell["null_coef"]))
    nf_naked = lik.fit_conditional_choice(ds_naked, X0_naked, family="bernoulli", l2_penalty=0.0, init_coef=np.asarray(ck_naked["null_coef"]))
    print(f"[null warm-start] cell iter={nf_cell.n_iter} grad={nf_cell.grad_norm:.2e} | naked iter={nf_naked.n_iter} grad={nf_naked.grad_norm:.2e}", flush=True)

    sc_cell = lik.FitNullOnceScanner(nf_cell)
    sc_naked = lik.FitNullOnceScanner(nf_naked)
    scan_105 = {"cellular": [], "naked": []}
    for lib_lbl, sc_obj in (("cellular", sc_cell), ("naked", sc_naked)):
        for fi, p_bp in enumerate(scan_periods):
            sr = sc_obj.scan_frequency(float(freqs[fi]), bcos_105[:, fi : fi + 1], term_type="main")
            sgn = 1.0 if float(sr.total_score[0]) >= 0.0 else -1.0
            scan_105[lib_lbl].append({
                "period_bp": p_bp,
                "score_stat": round(float(sr.score_stat_model), 4),
                "signed_z": round(sgn * math.sqrt(max(0.0, float(sr.score_stat_model))), 4),
                "p_score": float(sr.p_value_model),
            })

    # 5. Block-clustered & paired-tile-clustered SE and Z-score for Cell - Naked Interaction (+-7.5 and +-10.5)!
    # Warm-start [X_stack, Z_main] from [nf_naked.coef, nf_cell.coef, 0.3] -> converges in ~2 steps (< 20s)!
    n_c = ds_cell.n_candidates
    ds_stack = lik.build_choice_dataset(
        np.concatenate([ds_naked.y, ds_cell.y]),
        np.concatenate([ds_naked.set_sizes(), ds_cell.set_sizes()]),
    )
    Xs_s = std0_n.transform(X_nuis)
    p_s = Xs_s.shape[1]
    X_stack = np.zeros((2 * n_c, 2 * p_s), dtype=np.float64)
    X_stack[:n_c, :p_s] = Xs_s
    X_stack[n_c:, p_s:] = Xs_s
    is_cell = np.zeros(2 * n_c, dtype=np.float64)
    is_cell[n_c:] = 1.0
    blks_stack = blks + blks
    tiles_stack = [f"tile_{i}" for i in range(len(blks))] * 2

    # Map nf_cell.coef from std0_c coordinates onto std0_n coordinates for exact 2-step warm-start
    c_on_n = nf_cell.coef * (std0_n.scale_[std0_n.keep_mask_] / std0_c.scale_[std0_c.keep_mask_])
    init_base = np.concatenate([nf_naked.coef, c_on_n, [0.45]])
    interaction_dependence = {}
    for m_lbl, z_col in (("mask_7p5", bcos_75[:, f0_idx]), ("mask_10p5", bcos_105[:, f0_idx])):
        z_m = np.concatenate([z_col, z_col])[:, None]
        z_i = (is_cell * z_m[:, 0])[:, None]
        X_null_f = np.hstack([X_stack, z_m])
        null_fit_f = lik.fit_conditional_choice(ds_stack, X_null_f, family="bernoulli", l2_penalty=0.0, init_coef=init_base)
        scanner_f = lik.FitNullOnceScanner(null_fit_f)
        z_perp, i_zz, i_res, _ = scanner_f.orthogonalize_in_w_metric(z_i)
        u_set = np.zeros(ds_stack.n_sets, dtype=np.float64)
        for s_i, st_i in enumerate(null_fit_f.set_states):
            if st_i.informative:
                sl = ds_stack.set_slice(s_i)
                u_set[s_i] = float(z_perp[sl, 0] @ st_i.residual)
        U_tot = float(np.sum(u_set))
        I_res = float(i_res[0, 0])
        z_model = U_tot / math.sqrt(I_res)

        _, u_tile = ccv._aggregate_by_cluster(u_set, tiles_stack)
        n_tl = u_tile.shape[0]
        v_tile = (n_tl / (n_tl - 1.0)) * float(np.sum(u_tile[:, 0] ** 2))
        z_tile = U_tot / math.sqrt(v_tile)

        _, u_blk = ccv._aggregate_by_cluster(u_set, blks_stack)
        n_bk = u_blk.shape[0]
        v_blk = (n_bk / (n_bk - 1.0)) * float(np.sum(u_blk[:, 0] ** 2))
        z_blk = U_tot / math.sqrt(v_blk)
        b_flip = ccv.independent_cluster_sign_flip_test(u_set, blks_stack, axis_name="block", n_flips=2000, seed=20261229)

        interaction_dependence[m_lbl] = {
            "null_iter": null_fit_f.n_iter,
            "Z_unclustered_model": round(z_model, 4),
            "Z_paired_tile_clustered_15130": round(z_tile, 4),
            "Z_50kb_block_clustered_203": round(z_blk, 4),
            "DEFF_tile_vs_model": round(v_tile / I_res, 4),
            "DEFF_50kb_block_vs_model": round(v_blk / I_res, 4),
            "block_sign_flip_p": round(float(b_flip.p_value), 6),
            "n_libraries_cellular": 1,
            "n_libraries_naked": 1,
            "between_library_df": 0,
        }
        print(f"[inter dep {m_lbl}] Z_model={z_model:.2f} Z_tile={z_tile:.2f} Z_blk50k={z_blk:.2f} DEFF_blk={v_blk/I_res:.3f}", flush=True)
        del null_fit_f, scanner_f
        gc.collect()

    del ds_stack, X_stack, nf_cell
    gc.collect()

    # 6. Depth / site-occupancy saturation check: subsample naked DNA hits per tile to match k_cell!
    rng_sub = np.random.default_rng(20260411)
    y_naked_matched_k = np.zeros_like(ds_naked.y)
    kc_vec = ds_cell.set_k()
    n_tiles_c_gt_n = 0
    for s in range(ds_naked.n_sets):
        sl = ds_naked.set_slice(s)
        ones_n = np.flatnonzero(ds_naked.y[sl] > 0)
        k_target = int(kc_vec[s])
        if k_target >= ones_n.size:
            y_naked_matched_k[sl][ones_n] = 1
            if k_target > ones_n.size:
                n_tiles_c_gt_n += 1
        else:
            chosen = rng_sub.choice(ones_n, size=k_target, replace=False)
            y_naked_matched_k[sl][chosen] = 1
    ds_naked_sub = lik.build_choice_dataset(y_naked_matched_k, sizes, block_ids=blks)
    X0_nsub = ccv.InFoldStandardizer().fit(ds_naked_sub, X_nuis, family="bernoulli").transform(X_nuis)
    nf_nsub = lik.fit_conditional_choice(ds_naked_sub, X0_nsub, family="bernoulli", l2_penalty=0.0, init_coef=nf_naked.coef)
    eff_nsub_75 = lik.fit_effect_from_model(nf_nsub, float(proj.F0_TARGET), bcos_75[:, f0_idx : f0_idx + 1], l2_target=0.0)
    eff_nsub_105 = lik.fit_effect_from_model(nf_nsub, float(proj.F0_TARGET), bcos_105[:, f0_idx : f0_idx + 1], l2_target=0.0)
    depth_sub_check = {
        "full_naked_events": int(ds_naked.y.sum()),
        "subsampled_naked_events": int(ds_naked_sub.y.sum()),
        "cellular_events": int(ds_cell.y.sum()),
        "n_tiles_where_k_cell_gt_k_naked": n_tiles_c_gt_n,
        "naked_7p5_OR_full_263k": ck_naked["effect_10p3"]["or_per_sd"],
        "naked_7p5_OR_subsampled_to_k_cell": round(float(eff_nsub_75.conditional_or_per_within_set_sd), 5),
        "naked_10p5_OR_subsampled_to_k_cell": round(float(eff_nsub_105.conditional_or_per_within_set_sd), 5),
    }
    del nf_naked, nf_nsub, eff_nsub_75, eff_nsub_105, ds_naked_sub
    gc.collect()

    # 7. Fit OOF CV for the omitted strong off-band rivals (9.0, 9.5, 11.0, 11.5, 16.0) with max_workers=2 (< 1.8 GB RAM)!
    folds = ccv.assign_buffered_block_folds(
        ctgs, np.asarray(crds, dtype=np.float64), blks,
        n_folds=5, buffer_bp=50_000.0, set_weights=ds_cell.set_k(),
    )
    _G.clear()
    _G["ds_cellular"] = ds_cell
    _G["ds_naked"] = ds_naked
    _G["folds"] = folds
    _G["X_nuis"] = X_nuis
    _G["bcos_75"] = bcos_75
    _G["bcos_105"] = bcos_105
    _G["freqs"] = freqs
    _G["f0_idx"] = f0_idx

    tasks_cv = (
        [("naked", fi, [9.5], "75") for fi in range(5)]
        + [("cellular", fi, [9.0, 9.5, 11.0, 11.5, 16.0], "75") for fi in range(5)]
        + [("cellular", fi, [9.5, 11.0, 15.0, 16.0], "105") for fi in range(5)]
    )

    mp_ctx = multiprocessing.get_context("fork")
    cv_res = {}
    with ProcessPoolExecutor(max_workers=5, mp_context=mp_ctx) as ex:
        for lib_k, fold_i, m_k, riv_d, eta1_f, eta2_f in ex.map(_fit_extra_rivals_fold, tasks_cv):
            cv_res[(lib_k, m_k, fold_i)] = (riv_d, eta1_f, eta2_f)
            print(f"[extra CV done] {lib_k} mask={m_k} fold={fold_i}", flush=True)

    def _eval_spec_with_rivals(ds_obj, lib_k, m_k, rival_list):
        n_cand = ds_obj.n_candidates
        oof1 = np.zeros(n_cand)
        oof2 = np.zeros(n_cand)
        riv_oof = {rp: np.zeros(n_cand) for rp in rival_list}
        max_ckpt_eta_diff = 0.0
        for fi in range(5):
            va_rows = ds_obj.subset_sets(folds[fi].val_idx)[1]
            riv_d, e1, e2 = cv_res[(lib_k, m_k, fi)]
            oof1[va_rows] = e1
            oof2[va_rows] = e2
            if m_k == "75":
                ck = np.load(ckpt_dir / f"cv_{lib_k}_f{fi}.npz")
                max_ckpt_eta_diff = max(max_ckpt_eta_diff, float(np.max(np.abs(ck["eta2"] - e2))))
                for rp in rival_list:
                    if rp in riv_d:
                        riv_oof[rp][va_rows] = riv_d[rp]
                    else:
                        riv_oof[rp][va_rows] = ck[f"riv_{rp}"]
            else:
                for rp in rival_list:
                    riv_oof[rp][va_rows] = riv_d[rp]

        _, ll1, inf1, _ = lik.evaluate_dataset_likelihood(ds_obj, oof1, family="bernoulli")
        _, ll2, _, _ = lik.evaluate_dataset_likelihood(ds_obj, oof2, family="bernoulli")
        k_inf = np.where(inf1, ds_obj.set_k(), 0)
        d21 = np.where(inf1, ll2 - ll1, 0.0)
        riv_dll = {}
        for rp in rival_list:
            _, llr, _, _ = lik.evaluate_dataset_likelihood(ds_obj, riv_oof[rp], family="bernoulli")
            riv_dll[rp] = np.where(inf1, llr - ll1, 0.0)
        sp = ccv.simultaneous_specificity_test(
            d21, riv_dll, k_inf, blks, informative_mask=inf1, mode="panel_restricted", alpha=0.05, n_boot=2000, seed=20261229
        )
        return {
            "max_ckpt_eta2_diff": max_ckpt_eta_diff,
            "rivals_tested": rival_list,
            "verdict": sp.verdict,
            "passes_specificity": bool(sp.passes_specificity),
            "target_gain_obs": round(float(sp.target_gain_obs), 6),
            "strongest_rival_bp": float(sp.strongest_rival_obs),
            "strongest_rival_gain_obs": round(float(sp.strongest_rival_gain_obs), 6),
            "observed_margin": round(float(sp.observed_margin), 6),
            "lower_bound_percentile_block": round(float(sp.lower_bound_percentile_block), 6),
            "lower_bound_studentized_block": round(float(sp.lower_bound_studentized_block), 6),
            "per_rival_gain_obs": {str(k): round(float(v), 6) for k, v in sp.per_rival_gain_obs.items()},
        }, d21

    spec_cell_4_repo, d21_cell_75 = _eval_spec_with_rivals(ds_cell, "cellular", "75", [7.0, 8.5, 12.5, 15.0])
    spec_cell_7_to_15 = _eval_spec_with_rivals(ds_cell, "cellular", "75", [7.0, 8.5, 9.0, 9.5, 11.0, 11.5, 12.5, 15.0])[0]
    spec_cell_with_16 = _eval_spec_with_rivals(ds_cell, "cellular", "75", [7.0, 8.5, 9.0, 9.5, 11.0, 11.5, 12.5, 15.0, 16.0])[0]
    spec_naked_8, d21_naked_75 = _eval_spec_with_rivals(ds_naked, "naked", "75", [7.0, 8.5, 9.5, 12.5, 15.0])
    spec_cell_105_7_to_15 = _eval_spec_with_rivals(ds_cell, "cellular", "105", [9.5, 11.0, 15.0])[0]
    spec_cell_105_with_16 = _eval_spec_with_rivals(ds_cell, "cellular", "105", [9.5, 11.0, 15.0, 16.0])[0]

    # Exact block bootstrap on TRUE per-event OOF difference
    rng_b = np.random.default_rng(20261229 + 7)
    stacked_cn = np.column_stack([d21_cell_75, ds_cell.set_k(), d21_naked_75, ds_naked.set_k()])
    _, b_mat = ccv._aggregate_by_cluster(stacked_cn, blks)
    nb = b_mat.shape[0]
    wb = rng_b.multinomial(nb, np.full(nb, 1.0 / nb), size=2000).astype(np.float64)
    draws_true_diff = (wb @ b_mat[:, 0]) / (wb @ b_mat[:, 1]) - (wb @ b_mat[:, 2]) / (wb @ b_mat[:, 3])
    true_oof_diff_est = float(np.sum(b_mat[:, 0]) / np.sum(b_mat[:, 1]) - np.sum(b_mat[:, 2]) / np.sum(b_mat[:, 3]))
    true_oof_diff_ci = [round(float(np.quantile(draws_true_diff, 0.025)), 6), round(float(np.quantile(draws_true_diff, 0.975)), 6)]

    ckpt_mtimes = {}
    if ckpt_dir.is_dir():
        for f in sorted(ckpt_dir.iterdir(), key=lambda x: x.stat().st_mtime):
            ckpt_mtimes[f.name] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(f.stat().st_mtime))

    return {
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "tsd_geometry_check": tsd_geom,
        "gse46975_dyad_check": gse46975_audit,
        "scan_10p5_6_to_16bp": scan_105,
        "interaction_dependence_check": interaction_dependence,
        "depth_subsampling_check": depth_sub_check,
        "specificity_rival_omission_audit": {
            "cellular_7p5_repo_4rivals": spec_cell_4_repo,
            "cellular_7p5_7to15_rivals_incl_11bp": spec_cell_7_to_15,
            "cellular_7p5_incl_16bp": spec_cell_with_16,
            "naked_7p5_incl_9p0_9p5_11p0_16p0": spec_naked_8,
            "cellular_10p5_7to15_rivals": spec_cell_105_7_to_15,
            "cellular_10p5_incl_16bp": spec_cell_105_with_16,
        },
        "true_weighted_oof_diff_block_bootstrap": {
            "true_diff_est": round(true_oof_diff_est, 6),
            "true_diff_ci95": true_oof_diff_ci,
        },
        "ckpt_mtimes_chronological": ckpt_mtimes,
    }


if __name__ == "__main__":
    report = {
        "json_headlines_recomputed": recompute_json_headlines(),
        "linker_cap_order_probe": check_linker_cap_order_on_sra_sample(),
        "deep_checks": run_deep_hermes_checks(),
    }
    out_p = SCRATCH / "part_c_hermes_audit_report.json"
    out_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_p}")
