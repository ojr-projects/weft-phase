"""Read-only Audit Pass 41 Track A — Script 2:
Mutation testing of `choice_lab` in scratchpad ONLY (zero writes to repo):
1. Runs all 24 mutations from `docs/audit/pass40_resubmission/a/mut2.py`.
2. Explicitly verifies for EVERY mutation:
   - Exact target substring match (`count == 1`, or `>= 1` for `LAST_`),
   - Valid Python syntax (`ast.parse` succeeds),
   - Clean module import (`import choice_lab.{projector,likelihood,clustered_cv}` succeeds without error),
   so NO mutant is counted as 'CAUGHT' merely due to NOMATCH, SyntaxError, or ImportError!
3. Runs 12 NEW mutations targeting the Pass-40 remediation code (Steers 182, 190, 191).
"""
from __future__ import annotations

import ast
from concurrent.futures import ThreadPoolExecutor
import json
import os
import pathlib
import shutil
import subprocess

REPO = pathlib.Path("/home/oliver/code/weft-phase")
SCRATCH = pathlib.Path("/tmp/claude-1000/s/540458332330/scratchpad/audit41a")
PY = "/home/oliver/mamba/envs/analysis/bin/python3"

C = "clustered_cv.py"
L = "likelihood.py"
P = "projector.py"

# Exact 24 mutations from docs/audit/pass40_resubmission/a/mut2.py
MUT2 = [
    ("drop_plant_bootstrap", C, "            and (lo_pct_p > 0.0)\n            and (lo_stud_p > 0.0)\n            and (ci_tgt_p[0] > 0.0)\n", ""),
    ("drop_cgm_bounds", C, "            and (cgm_margin_lb > 0.0)\n            and (float(cgm_tgt_ci[0]) > 0.0)\n", ""),
    ("block_only_pass_population", C, "            and (lo_pct_p > 0.0)\n            and (lo_stud_p > 0.0)\n            and (ci_tgt_p[0] > 0.0)\n            and (cgm_margin_lb > 0.0)\n            and (float(cgm_tgt_ci[0]) > 0.0)\n", ""),
    ("plant_boot_uses_blocks", C, '            k_arr,\n            active_plants,\n            axis_name="plant"', '            k_arr,\n            active_blocks,\n            axis_name="plant"'),
    ("cgm_spec_drop_plant_term", C, "    v_2way = v_p + v_b - v_c\n", "    v_2way = v_b\n"),
    ("cgm_spec_df_max", C, "    df_eff = max(1, min(n_p, n_b) - 1)\n    t_crit_1s", "    df_eff = max(1, max(n_p, n_b) - 1)\n    t_crit_1s"),
    ("cgm_spec_first_rival_only", C, "    return float(np.min(lb_rivals)), ci_tgt_cgm", "    return float(lb_rivals[0]), ci_tgt_cgm"),
    ("cgm_spec_neg_var_passes", C, '        else:\n            lb_rivals[j] = float("-inf")', "        else:\n            lb_rivals[j] = float(delta_obs[j])"),
    ("paired_ignore_mask_count", C, '        active = (k_arr > 0.0) & inf_m\n    else:\n        active = k_arr > 0.0\n\n    active_idx = np.flatnonzero(active)\n    if active_idx.size == 0:\n        raise ValueError("Total event count must be strictly positive")\n\n    d_arr', '        active = np.ones_like(k_arr, bool); d_arr=np.where(inf_m,d_arr,0.); k_arr=np.where(inf_m,k_arr,0.)\n    else:\n        active = k_arr > 0.0\n\n    active_idx = np.flatnonzero(active)\n    if active_idx.size == 0:\n        raise ValueError("Total event count must be strictly positive")\n\n    d_arr'),
    ("verify_no_buffer", C, "    if contigs is not None and coords is not None and buffer_bp > 0.0:\n        if len(contigs)", "    if False:\n        if len(contigs)"),
    ("LAST_verify_no_right", C, "                if np.any(has_right):", "                if False:"),
    ("LAST_verify_no_left", C, "                if np.any(has_left):", "                if False:"),
    ("verify_no_linkage", C, '    if linkage_ids is not None:\n        if len(linkage_ids) != n_sets:\n            raise ValueError(f"linkage_ids length {len(linkage_ids)} != n_sets {n_sets}")\n        link_to_fold', '    if False:\n        if len(linkage_ids) != n_sets:\n            raise ValueError(f"linkage_ids length {len(linkage_ids)} != n_sets {n_sets}")\n        link_to_fold'),
    ("fallback_flag_false", C, "        inner_fallback_flags.append(used_unbuffered_fb)", "        inner_fallback_flags.append(False)"),
    ("panel_verdict_unlabelled", C, '            verdict = "panel_specific"', '            verdict = "specific"'),
    ("scale_norm_off", C, "    cl_norm = cl_mat / max_scale", "    cl_norm = cl_mat"),
    ("sign_reversed", C, "1 if obs_sum[0] > 0.0 else (-1 if", "-1 if obs_sum[0] > 0.0 else (1 if"),
    ("standardise_target_all", C, "        std_z = InFoldStandardizer().fit(tr_ds, Zt[tr_rows], family=family)\n        std_p", "        std_z = InFoldStandardizer().fit(dataset, Zt, family=family)\n        std_p"),
    ("percentile_two_way_df_oof", C, "df_eff = max(1, min(sandwich.n_plants, sandwich.n_blocks) - 1)", "df_eff = max(1, max(sandwich.n_plants, sandwich.n_blocks) - 1)"),
    ("union_only_own_mask", P, "            np.isin(genomic_coords_k, sorted_union)", "            np.isin(genomic_coords_k, sorted_union) & (np.abs(genomic_coords_k - center_k) <= 7)"),
    ("union_includes_zero_prob", P, "        if p_k == 0.0:\n            continue\n        eff_coord", "        eff_coord"),
    ("block_ids_boot_no_reselect_plant", C, "    max_riv_boot = riv_boot[np.arange(n_boot), win_idx_boot]", "    max_riv_boot = riv_boot[:, best_riv_idx]"),
    ("oof_cgm_center_mean", C, "infl = (d_arr - theta_hat * k_arr) / tot_k", "infl = d_arr / tot_k"),
    ("oof_plant_flip_uses_blocks", C, '        d_arr,\n        plant_ids,\n        axis_name="plant"', '        d_arr,\n        block_ids,\n        axis_name="plant"'),
]

# 12 NEW mutations targeting the newly added Steer 182, 190, 191 code in clustered_cv.py
NEW_M = [
    ("new_oof_disable_plant_flip_gate", C,
     '    if mode == "population" and region.valid and (not region.contains_zero) and (region.direction is not None):',
     '    if False and mode == "population" and region.valid and (not region.contains_zero) and (region.direction is not None):'),
    ("new_oof_gate_uses_block_flip_p", C,
     "            (plt_flip.p_value <= float(alpha))",
     "            (blk_flip.p_value <= float(alpha))"),
    ("new_oof_gate_applies_to_panel_mode_too", C,
     '    if mode == "population" and region.valid and (not region.contains_zero) and (region.direction is not None):',
     '    if mode in ("population", "panel_restricted") and region.valid and (not region.contains_zero) and (region.direction is not None):'),
    ("new_oof_gate_keeps_direction_on_block", C,
     "                direction=None,\n                direction_deg=None,",
     "                direction=region.direction,\n                direction_deg=region.direction_deg,"),
    ("new_kish_formula_max_instead_of_sumsq", C,
     "    return float((tot * tot) / sum_sq) if sum_sq > 0.0 else 0.0",
     "    return float(tot / float(np.max(pos))) if sum_sq > 0.0 else 0.0"),
    ("new_oof_kish_drops_event_weights", C,
     "        center=False,\n        event_weights=k_arr,\n    )",
     "        center=False,\n        event_weights=None,\n    )"),
    ("new_spec_kish_drops_event_weights", C,
     "        policy = enforce_group_count_policy(\n            active_plants, mode=mode, min_groups=min_groups, weights=k_arr\n        )",
     "        policy = enforce_group_count_policy(\n            active_plants, mode=mode, min_groups=min_groups, weights=None\n        )"),
    ("new_imbalance_warn_drops_ratio_clause", C,
     "    if (n_plants_eff < min_eff_groups) or (n_plants_eff < min_eff_ratio * float(n_plants)):",
     "    if (n_plants_eff < min_eff_groups):"),
    ("new_imbalance_warn_drops_abs15_clause", C,
     "    if (n_plants_eff < min_eff_groups) or (n_plants_eff < min_eff_ratio * float(n_plants)):",
     "    if (n_plants_eff < min_eff_ratio * float(n_plants)):"),
    ("new_lopo_frac_pos_includes_empty", C,
     "        frac_pos = float(np.mean(dll_active > 0.0))",
     "        frac_pos = float(np.mean(dll_vec > 0.0))"),
    ("new_lopo_median_includes_empty", C,
     "        med_dll = float(np.median(dll_active))",
     "        med_dll = float(np.median(dll_vec))"),
    ("new_lopo_max_includes_empty", C,
     "        max_dll = float(np.max(dll_active))",
     "        max_dll = float(np.max(dll_vec))"),
]


def prepare_base_tree() -> pathlib.Path:
    base = SCRATCH / "mut_work" / "base"
    shutil.rmtree(base.parent, ignore_errors=True)
    (base / "investigations" / "tree_of_life" / "choice_lab").mkdir(parents=True)
    (base / "tests").mkdir(parents=True)
    # Create empty namespace __init__.py markers in scratch copy if needed
    for rel_init in ("investigations/__init__.py", "investigations/tree_of_life/__init__.py", "tests/__init__.py"):
        src_i = REPO / rel_init
        if src_i.is_file():
            shutil.copy2(src_i, base / rel_init)
    for fname in ("__init__.py", "projector.py", "likelihood.py", "clustered_cv.py"):
        shutil.copy2(
            REPO / "investigations" / "tree_of_life" / "choice_lab" / fname,
            base / "investigations" / "tree_of_life" / "choice_lab" / fname,
        )
    for tname in ("test_choice_projector.py", "test_choice_likelihood.py"):
        shutil.copy2(REPO / "tests" / tname, base / "tests" / tname)
    return base


def eval_one(base: pathlib.Path, item: tuple[str, str, str, str]) -> dict:
    name, fname, target, repl = item
    d = SCRATCH / "mut_work" / "runs" / name
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(base, d)
    p = d / "investigations" / "tree_of_life" / "choice_lab" / fname
    s = p.read_text(encoding="utf-8")
    cnt = s.count(target)
    if (cnt != 1 and not name.startswith("LAST_")) or cnt == 0:
        return {"name": name, "file": fname, "match_count": cnt, "syntax_ok": False, "import_ok": False, "status": "NOMATCH", "fails": []}
    q = s.rindex(target)
    mutated = s[:q] + repl + s[q + len(target) :]
    try:
        ast.parse(mutated)
        syntax_ok = True
    except SyntaxError as exc:
        return {"name": name, "file": fname, "match_count": cnt, "syntax_ok": False, "import_ok": False, "status": f"SYNTAX_ERROR: {exc}", "fails": []}

    p.write_text(mutated, encoding="utf-8")
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONPATH=f"{d}:{REPO}/rust/corduroy-py/python:{REPO}",
    )
    imp = subprocess.run(
        [PY, "-O", "-c", "import investigations.tree_of_life.choice_lab.projector, investigations.tree_of_life.choice_lab.likelihood, investigations.tree_of_life.choice_lab.clustered_cv"],
        cwd=str(d),
        env=env,
        capture_output=True,
        text=True,
    )
    if imp.returncode != 0:
        return {"name": name, "file": fname, "match_count": cnt, "syntax_ok": True, "import_ok": False, "status": f"IMPORT_ERROR: {imp.stderr[:200]}", "fails": []}

    tmod = "tests.test_choice_projector" if fname == P else "tests.test_choice_likelihood"
    res = subprocess.run([PY, "-O", "-m", "unittest", tmod], cwd=str(d), env=env, capture_output=True, text=True)
    fails = [ln.split()[1] for ln in res.stderr.splitlines() if ln.startswith(("FAIL:", "ERROR:"))]
    shutil.rmtree(d, ignore_errors=True)
    status = "CAUGHT" if fails else ("CRASHED_NON_UNITTEST" if res.returncode != 0 else "SURVIVED")
    return {
        "name": name,
        "file": fname,
        "match_count": cnt,
        "syntax_ok": syntax_ok,
        "import_ok": True,
        "returncode": res.returncode,
        "status": status,
        "fails": fails,
    }


if __name__ == "__main__":
    base_dir = prepare_base_tree()
    out_mut2 = []
    out_new = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for r in ex.map(lambda it: eval_one(base_dir, it), MUT2):
            print("MUT2", r["name"], r["status"], "match=", r["match_count"], "import=", r["import_ok"], r["fails"], flush=True)
            out_mut2.append(r)
        for r in ex.map(lambda it: eval_one(base_dir, it), NEW_M):
            print("NEW_M", r["name"], r["status"], "match=", r["match_count"], "import=", r["import_ok"], r["fails"], flush=True)
            out_new.append(r)
    summary = {
        "mut2_total": len(out_mut2),
        "mut2_caught": sum(r["status"] == "CAUGHT" for r in out_mut2),
        "mut2_all_matched_and_imported": all(r["syntax_ok"] and r["import_ok"] for r in out_mut2),
        "mut2_results": out_mut2,
        "new_total": len(out_new),
        "new_caught": sum(r["status"] == "CAUGHT" for r in out_new),
        "new_all_matched_and_imported": all(r["syntax_ok"] and r["import_ok"] for r in out_new),
        "new_results": out_new,
    }
    out_p = SCRATCH / "part_a_mutations_report.json"
    out_p.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_p}")
