"""Read-only Audit Pass 41 Track A — Script 1:
1. Verify SHA256s, AST assert counts == 0, git status / sealed splits / absence of Order 4 lock & results.
2. Compare HEAD `choice_lab.clustered_cv` vs `1721ae8` `choice_lab.clustered_cv` on identical synthetic data
   across every `panel_restricted` and CV function that Order 4 (and general panel callers) depend on.
3. Verify Steer 189 wording against `exp_a_blind_neff_info.py` and `exp_a_blind_opportunity.py` and all docs.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
import pathlib
import shutil
import subprocess
import sys
import types
import numpy as np

REPO = pathlib.Path("/home/oliver/code/weft-phase")
SCRATCH = pathlib.Path("/tmp/claude-1000/s/540458332330/scratchpad/audit41a")
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "rust" / "corduroy-py" / "python"))


def check_files_and_asserts() -> dict:
    targets = [
        "investigations/tree_of_life/choice_lab/__init__.py",
        "investigations/tree_of_life/choice_lab/projector.py",
        "investigations/tree_of_life/choice_lab/likelihood.py",
        "investigations/tree_of_life/choice_lab/clustered_cv.py",
        "tests/test_choice_projector.py",
        "tests/test_choice_likelihood.py",
        "docs/tol_choice_likelihood_spec.md",
        "docs/tol_exp_a_opportunity_audit.md",
        "docs/tol_exp_a_neff_governance.md",
        "investigations/tree_of_life/pombe_hermes_adapter.py",
        "investigations/tree_of_life/pombe_hermes_align_extract.py",
        "investigations/tree_of_life/pombe_hermes_choice_benchmark.py",
        "docs/tol_pombe_hermes_benchmark.md",
        "docs/tol_pombe_hermes_benchmark_results.md",
        "results/tol_pombe_hermes_choice_benchmark.json",
        "results/fig_tol_pombe_hermes_stipulation_s1.png",
        "investigations/tree_of_life/exp_a_order4_pipeline.py",
        "investigations/tree_of_life/exp_a_order4_runner.py",
        "rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so",
    ]
    out = {}
    for rel in targets:
        p = REPO / rel
        raw = p.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        n_assert = None
        n_lines = None
        if rel.endswith(".py"):
            txt = raw.decode("utf-8")
            n_lines = len(txt.splitlines())
            tree = ast.parse(txt)
            n_assert = sum(isinstance(node, ast.Assert) for node in ast.walk(tree))
        out[rel] = {"sha256": sha, "bytes": len(raw), "lines": n_lines, "ast_asserts": n_assert}

    forbidden_order4_files = [
        "splits/EXP_A_ORDER4_EXECUTION_LOCK.json",
        "results/tol_exp_a_order4_real_dev.json",
        "results/tol_exp_a_order4_run_receipt.json",
        "results/fig_tol_exp_a_order4_real_dev.png",
    ]
    forbidden_present = [rel for rel in forbidden_order4_files if (REPO / rel).exists()]
    return {"files": out, "forbidden_order4_files_present": forbidden_present}


def load_choice_lab_at_commit(commit: str, pkg_alias: str):
    pkg_dir = SCRATCH / f"pkg_{commit}" / pkg_alias
    shutil.rmtree(pkg_dir.parent, ignore_errors=True)
    pkg_dir.mkdir(parents=True, exist_ok=True)
    for fname in ("__init__.py", "projector.py", "likelihood.py", "clustered_cv.py"):
        blob = subprocess.check_output(
            ["git", "-C", str(REPO), "show", f"{commit}:investigations/tree_of_life/choice_lab/{fname}"]
        )
        (pkg_dir / fname).write_bytes(blob)
    sys.path.insert(0, str(pkg_dir.parent))
    return importlib.import_module(f"{pkg_alias}.clustered_cv"), importlib.import_module(f"{pkg_alias}.likelihood"), importlib.import_module(f"{pkg_alias}.projector")


def compare_arrays_or_scalars(a, b, tol=0.0) -> tuple[bool, str]:
    if type(a) != type(b) and not (isinstance(a, (float, np.floating)) and isinstance(b, (float, np.floating))):
        return False, f"type mismatch {type(a)} vs {type(b)}: {a!r} vs {b!r}"
    if a is None and b is None:
        return True, "identical None"
    if isinstance(a, np.ndarray):
        if a.shape != b.shape:
            return False, f"shape {a.shape} vs {b.shape}"
        if np.issubdtype(a.dtype, np.floating):
            diff = float(np.max(np.abs(np.nan_to_num(a) - np.nan_to_num(b)))) if a.size else 0.0
            nan_eq = bool(np.array_equal(np.isnan(a), np.isnan(b)))
            return (diff <= tol and nan_eq), f"max_diff={diff:.3e}, nan_eq={nan_eq}"
        eq = bool(np.array_equal(a, b))
        return eq, f"array_equal={eq}"
    if isinstance(a, (float, np.floating)):
        if np.isnan(a) and np.isnan(b):
            return True, "both NaN"
        if np.isinf(a) and np.isinf(b) and (a > 0) == (b > 0):
            return True, "both same-sign inf"
        diff = abs(float(a) - float(b))
        return diff <= tol, f"diff={diff:.3e} ({a} vs {b})"
    if isinstance(a, dict):
        if set(a.keys()) != set(b.keys()):
            return False, f"keys {set(a.keys())} vs {set(b.keys())}"
        for k in a:
            ok, msg = compare_arrays_or_scalars(a[k], b[k], tol=tol)
            if not ok:
                return False, f"key {k!r}: {msg}"
        return True, "dict identical"
    if isinstance(a, (tuple, list)):
        if len(a) != len(b):
            return False, f"len {len(a)} vs {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            ok, msg = compare_arrays_or_scalars(x, y, tol=tol)
            if not ok:
                return False, f"idx {i}: {msg}"
        return True, "seq identical"
    return (a == b), f"{a!r} vs {b!r}"


def compare_dataclasses(obj_old, obj_new) -> dict:
    f_old = set(obj_old.__dataclass_fields__.keys())
    f_new = set(obj_new.__dataclass_fields__.keys())
    shared = sorted(f_old & f_new)
    added = sorted(f_new - f_old)
    removed = sorted(f_old - f_new)
    diffs = {}
    identical = []
    for k in shared:
        v_old = getattr(obj_old, k)
        v_new = getattr(obj_new, k)
        if k == "folds":
            ok = len(v_old) == len(v_new) and all(
                fo.fold_id == fn.fold_id
                and fo.label == fn.label
                and fo.n_embargoed == fn.n_embargoed
                and np.array_equal(fo.train_idx, fn.train_idx)
                and np.array_equal(fo.val_idx, fn.val_idx)
                for fo, fn in zip(v_old, v_new)
            )
            msg = f"folds_equal={ok}"
        elif hasattr(v_old, "__dataclass_fields__"):
            sub = compare_dataclasses(v_old, v_new)
            ok = len(sub["changed_shared_fields"]) == 0 and len(sub["removed_fields"]) == 0
            msg = json.dumps(sub)
        else:
            ok, msg = compare_arrays_or_scalars(v_old, v_new, tol=0.0)
        if ok:
            identical.append(k)
        else:
            diffs[k] = {"old": repr(v_old)[:240], "new": repr(v_new)[:240], "detail": msg}
    return {
        "n_shared": len(shared),
        "identical_shared_fields": identical,
        "changed_shared_fields": diffs,
        "added_fields": added,
        "removed_fields": removed,
    }


def run_parity_1721ae8_vs_head() -> dict:
    ccv_old, lik_old, proj_old = load_choice_lab_at_commit("1721ae8", "choice_lab_1721ae8")
    from investigations.tree_of_life.choice_lab import clustered_cv as ccv_new
    from investigations.tree_of_life.choice_lab import likelihood as lik_new
    from investigations.tree_of_life.choice_lab import projector as proj_new

    results = {}

    # 0. Verify projector.py and likelihood.py are byte-identical between 1721ae8 and HEAD
    for mod_name in ("__init__.py", "projector.py", "likelihood.py"):
        b_old = subprocess.check_output(["git", "-C", str(REPO), "show", f"1721ae8:investigations/tree_of_life/choice_lab/{mod_name}"])
        b_new = (REPO / "investigations" / "tree_of_life" / "choice_lab" / mod_name).read_bytes()
        results[f"byte_identical_{mod_name}"] = (b_old == b_new)

    # 1. Exact Order-4 call pattern:
    # (a) assign_buffered_block_folds with 4 DEV chroms, 600 blocks, 100kb buffer, block weights
    rng = np.random.default_rng(20261229)
    n_blocks = 600
    chroms = [f"chr{[1,4,7,10][i % 4]}" for i in range(n_blocks)]
    coords = np.array([(i // 4) * 100_000.0 + 50_000.0 for i in range(n_blocks)], dtype=np.float64)
    blk_ids = [f"{c}_b{i // 4}" for i, c in enumerate(chroms)]
    bw = rng.integers(1, 50, size=n_blocks).astype(np.float64)

    folds_old = ccv_old.assign_buffered_block_folds(chroms, coords, blk_ids, n_folds=5, buffer_bp=100_000.0, set_weights=bw)
    folds_new = ccv_new.assign_buffered_block_folds(chroms, coords, blk_ids, n_folds=5, buffer_bp=100_000.0, set_weights=bw)
    results["assign_buffered_block_folds_exact_match"] = all(
        fo.fold_id == fn.fold_id
        and fo.label == fn.label
        and fo.n_embargoed == fn.n_embargoed
        and np.array_equal(fo.train_idx, fn.train_idx)
        and np.array_equal(fo.val_idx, fn.val_idx)
        for fo, fn in zip(folds_old, folds_new)
    )

    # (b) assign_leave_one_plant_out_folds with 17 plants (exact Order-4 Col 4b call)
    plant_names_17 = [f"ND58_{i:02d}" for i in range(15)] + ["ND67_51", "ND67_52"]
    lopo_f_old = ccv_old.assign_leave_one_plant_out_folds(plant_names_17)
    lopo_f_new = ccv_new.assign_leave_one_plant_out_folds(plant_names_17)
    results["assign_lopo_folds_17plants_exact_match"] = all(
        fo.fold_id == fn.fold_id
        and fo.label == fn.label
        and np.array_equal(fo.train_idx, fn.train_idx)
        and np.array_equal(fo.val_idx, fn.val_idx)
        for fo, fn in zip(lopo_f_old, lopo_f_new)
    )

    # (c) simultaneous_specificity_test in mode="panel_restricted" across 6 scenarios:
    #     - plant_ids=None (exact Order-4 Col 2 & Col 3 call on block-level OOF gains, 76 rivals, n_boot=2000)
    #     - plant_ids=17 balanced plants
    #     - plant_ids=17 uneven plants (1/rank^2)
    #     each under: (i) strong positive signal, (ii) rival-dominated (period unresolved), (iii) pure null
    spec_cases = {}
    for scenario_name, tgt_shift, riv0_shift in (
        ("pos_signal", 0.05, 0.0),
        ("rival_beats_target", 0.03, 0.06),
        ("null_no_gain", 0.0, 0.0),
    ):
        block_k = rng.integers(0, 35, size=n_blocks).astype(np.float64)
        inf_mask = block_k > 0.0
        tgt = tgt_shift * block_k + rng.normal(0.0, 0.25, size=n_blocks)
        rivals = {fi: ((riv0_shift * block_k if fi == 0 else 0.0) + rng.normal(0.0, 0.25, size=n_blocks)) for fi in range(76)}
        p17_bal = [plant_names_17[i % 17] for i in range(n_blocks)]
        w17 = (np.arange(17) + 1.0) ** -2.0
        w17 /= w17.sum()
        p17_unb_idx = rng.choice(17, size=n_blocks, p=w17)
        p17_unb_idx[:17] = np.arange(17)
        p17_unb = [plant_names_17[i] for i in p17_unb_idx]

        for pl_label, pl_arg in (("plant_ids_None_Order4", None), ("plant_ids_17_bal", p17_bal), ("plant_ids_17_unb", p17_unb)):
            so = ccv_old.simultaneous_specificity_test(
                target_gain_per_set=tgt,
                rival_gains_per_set=rivals,
                k_per_set=block_k,
                block_ids=blk_ids,
                informative_mask=inf_mask,
                plant_ids=pl_arg,
                mode="panel_restricted",
                min_groups=20,
                alpha=0.025,
                n_boot=2000,
                seed=20261229,
            )
            sn = ccv_new.simultaneous_specificity_test(
                target_gain_per_set=tgt,
                rival_gains_per_set=rivals,
                k_per_set=block_k,
                block_ids=blk_ids,
                informative_mask=inf_mask,
                plant_ids=pl_arg,
                mode="panel_restricted",
                min_groups=20,
                alpha=0.025,
                n_boot=2000,
                seed=20261229,
            )
            spec_cases[f"{scenario_name}__{pl_label}"] = compare_dataclasses(so, sn)
    results["simultaneous_specificity_panel_restricted"] = spec_cases

    # (d) paired_oof_two_way_inference in mode="panel_restricted" (17 plants, balanced & 1/rank^2 uneven)
    oof_cases = {}
    for label, p_arg in (("17_bal", p17_bal), ("17_unb", p17_unb)):
        for sig_lbl, mu in (("pos", 0.08), ("null", 0.0), ("neg", -0.08)):
            k_pos = np.maximum(block_k, 1.0)
            d_set = mu * k_pos + rng.normal(0.0, 0.3, size=n_blocks)
            oo = ccv_old.paired_oof_two_way_inference(
                d_set, k_pos, p_arg, blk_ids, mode="panel_restricted", alpha=0.025, n_resamples=1000, seed=77
            )
            on = ccv_new.paired_oof_two_way_inference(
                d_set, k_pos, p_arg, blk_ids, mode="panel_restricted", alpha=0.025, n_resamples=1000, seed=77
            )
            oof_cases[f"{label}_{sig_lbl}"] = compare_dataclasses(oo, on)
    results["paired_oof_panel_restricted"] = oof_cases

    # (e) run_three_model_cv & run_leave_one_plant_out_stability (17 non-empty plants)
    n_sets_cv, m_cand = 170, 8
    sizes_cv = np.full(n_sets_cv, m_cand, dtype=np.int64)
    X_nuis = rng.normal(size=(n_sets_cv * m_cand, 3))
    Z_tgt = rng.normal(size=(n_sets_cv * m_cand, 1))
    X_pos = rng.normal(size=(n_sets_cv * m_cand, 5))
    eta = X_nuis @ np.array([0.4, -0.3, 0.2]) + 0.35 * Z_tgt[:, 0]
    y_cv = np.zeros(n_sets_cv * m_cand, dtype=np.int64)
    for s in range(n_sets_cv):
        sl = slice(s * m_cand, (s + 1) * m_cand)
        y_cv[s * m_cand + int(np.argmax(eta[sl] + rng.gumbel(size=m_cand)))] = 1
    p_cv = [plant_names_17[s % 17] for s in range(n_sets_cv)]
    b_cv = [f"chr1_b{s // 5}" for s in range(n_sets_cv)]
    c_cv = ["chr1"] * n_sets_cv
    x_cv = np.array([(s // 5) * 100_000.0 + 50_000.0 for s in range(n_sets_cv)])

    ds_old = lik_old.build_choice_dataset(y_cv, sizes_cv, plant_ids=p_cv, block_ids=b_cv)
    ds_new = lik_new.build_choice_dataset(y_cv, sizes_cv, plant_ids=p_cv, block_ids=b_cv)
    f_cv_old = ccv_old.assign_buffered_block_folds(c_cv, x_cv, b_cv, n_folds=5, buffer_bp=100_000.0)
    f_cv_new = ccv_new.assign_buffered_block_folds(c_cv, x_cv, b_cv, n_folds=5, buffer_bp=100_000.0)

    cv_old = ccv_old.run_three_model_cv(
        ds_old, X_nuis, Z_tgt, X_pos, f_cv_old,
        contigs=c_cv, coords=x_cv, block_ids=b_cv, buffer_bp=100_000.0,
        l2_nuisance_grid=(0.1, 1.0), l2_pos_grid=(1.0, 10.0),
    )
    cv_new = ccv_new.run_three_model_cv(
        ds_new, X_nuis, Z_tgt, X_pos, f_cv_new,
        contigs=c_cv, coords=x_cv, block_ids=b_cv, buffer_bp=100_000.0,
        l2_nuisance_grid=(0.1, 1.0), l2_pos_grid=(1.0, 10.0),
    )
    results["run_three_model_cv_parity"] = compare_dataclasses(cv_old, cv_new)

    lopo_old = ccv_old.run_leave_one_plant_out_stability(ds_old, X_nuis, Z_tgt, p_cv)
    lopo_new = ccv_new.run_leave_one_plant_out_stability(ds_new, X_nuis, Z_tgt, p_cv)
    results["lopo_17_nonempty_plants_parity"] = compare_dataclasses(lopo_old, lopo_new)

    # (f) Direct edge-case probe on two_way_sandwich_covariance with zero event_weights on 1 plant
    vals_edge = rng.normal(size=40)
    p_edge = [f"P{i // 2:02d}" for i in range(40)]  # 20 plants, 2 sets each
    b_edge = [f"B{i % 10:02d}" for i in range(40)]
    ew_edge = np.ones(40, dtype=np.float64)
    ew_edge[:2] = 0.0  # Plant P00 has event_weights == 0, but vals_edge[:2] != 0 and no informative_mask!
    try:
        sw_edge = ccv_new.two_way_sandwich_covariance(vals_edge, p_edge, b_edge, mode="panel_restricted", event_weights=ew_edge)
        # Count actual distinct plants aggregated into P_mat vs sw_edge.n_plants:
        results["sandwich_zero_event_weight_edge_case"] = {
            "raised": False,
            "reported_n_plants": sw_edge.n_plants,
            "actual_distinct_plants_in_vals": len(set(p_edge)),
            "mismatch_n_plants_vs_P_mat_rows": (sw_edge.n_plants != len(set(p_edge))),
        }
    except Exception as exc:
        results["sandwich_zero_event_weight_edge_case"] = {"raised": True, "error": repr(exc)}

    return results


def check_steer189_docs() -> dict:
    # Search across docs/ for any residual inaccurate deletion or zero-nondev-disk claims
    hits = {}
    for md in sorted((REPO / "docs").rglob("*.md")):
        if "archive" in md.parts:
            continue
        txt = md.read_text(encoding="utf-8", errors="replace")
        for i, line in enumerate(txt.splitlines(), 1):
            low = line.lower()
            if ("elig_positions" in low) or ("_tmp_nondev_kmer" in low) or ("deleted after pass a" in low) or ("freed after pass a" in low) or ("zero non-dev" in low):
                hits.setdefault(str(md.relative_to(REPO)), []).append(f"L{i}: {line.strip()}")
    return hits


if __name__ == "__main__":
    report = {
        "files_and_asserts": check_files_and_asserts(),
        "parity_1721ae8_vs_head": run_parity_1721ae8_vs_head(),
        "steer189_doc_hits": check_steer189_docs(),
    }
    out_path = SCRATCH / "part_a_parity_and_b_report.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
