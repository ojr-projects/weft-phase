"""Unit & blinding-integrity tests for Paramecium Exp B Order-2/3 MILORD choice pipeline.

Zero AST `assert` statements; runs strictly under `python3 -O` with `OMP_NUM_THREADS=1`.
"""
from __future__ import annotations

import ast, inspect, json, tempfile, unittest
from pathlib import Path

import numpy as np

from investigations.tree_of_life.choice_lab.likelihood import (
    FitNullOnceScanner, build_choice_dataset, fit_conditional_choice,
)
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    REPO_ROOT, assert_dev_scaffold_only, load_paramecium_lock,
)
from investigations.tree_of_life.paramecium_exp_b import stage23_milord_choice_prep as mod
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET

SCRIPT_PATH = REPO_ROOT / "investigations" / "tree_of_life" / "paramecium_exp_b" / "stage23_milord_choice_prep.py"
TEST_PATH = Path(__file__).resolve()
RESULT_JSON = REPO_ROOT / "results" / "paramecium_exp_b" / "stage23_milord_choice_cal_power.json"


class TestParameciumExpBMilordChoice(unittest.TestCase):
    def test_zero_ast_asserts_and_loc_cap(self) -> None:
        for p in (SCRIPT_PATH, TEST_PATH):
            src = p.read_text(encoding="utf-8")
            n_assert = sum(1 for n in ast.walk(ast.parse(src, filename=str(p))) if isinstance(n, ast.Assert))
            self.assertEqual(n_assert, 0, f"Found AST assert in {p}")
        n_lines = len(SCRIPT_PATH.read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(n_lines, 650, f"stage23_milord_choice_prep.py exceeds 650 LOC ({n_lines})")

    def test_vault_final_blocked_at_line1_parsers(self) -> None:
        lock = load_paramecium_lock()
        vault_scaf = lock["vault_final_scaffolds"][0]
        vault_num = vault_scaf.split("_")[1]
        with tempfile.TemporaryDirectory() as td:
            gff = Path(td) / "bad.MILORD.gff3"
            gff.write_text(
                f"scaffold51_{vault_num}_with_IES\tMILORD\tinternal_eliminated_sequence\t10\t40\t.\t.\t.\t"
                f"ID=MILORD.{vault_num}.10.40;bounded_by_ta=TRUE;support_variant=5;sequence=TA" + "A" * 29 + "\n",
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                mod.parse_dev_milord_normalized(gff, lock, {}, {}, {})

            tsv = Path(td) / "bad_cov.tsv"
            tsv.write_text(f"ies_id\tscaffold\tin_cds\nIESM.PTET.51.1.{vault_num}.10\t{vault_scaf}\t1\n", encoding="utf-8")
            with self.assertRaises(PermissionError):
                mod.load_dev_in_cds_map(tsv, lock)

    def test_normalize_ta_pair_merges_microhomology_shifts(self) -> None:
        # Left TA at 0-based 10..12, right TA at 0-based 38..40 (L = 28)
        mseq = "A" * 10 + "TATTTTTTCGAAATTTTAGAACAAATTC" + "TA" + "G" * 20
        exc = mseq[10:38]
        self.assertEqual(mod.normalize_ta_pair(mseq, 11, 38, exc), (10, 38))
        self.assertEqual(mod.normalize_ta_pair(mseq, 12, 39, exc), (10, 38))
        self.assertEqual(mod.normalize_ta_pair(mseq, 13, 40, exc), (10, 38))

    def test_unique_31mer_junction_observability(self) -> None:
        j_unique = "ACGTACGTACGTTAGTAGCGTACGTACGTAA"
        j_dup = "TTTTAAAACCCCGGGTAGCCCGGGGAAAATT"
        j_in_mac = "GCGCATATGCGCATATAATATGCGCATATGC"
        # Embed RC of j_in_mac inside MAC
        mac_rc = mod.reverse_complement(j_in_mac)
        mic_seqs = {"scaffold_1": "A" * 50 + "C" * 50}
        mac_seqs = {"scaffold_1": "G" * 20 + mac_rc + "G" * 20}
        mask = mod.check_unique_31mer_junctions([j_unique, j_dup, j_dup, j_in_mac, "ACGT" * 5 + "N" + "ACGT" * 2 + "AA"], mic_seqs, mac_seqs)
        self.assertEqual(mask.tolist(), [True, False, False, False, False])

    def test_fast_scanner_exact_parity_vs_choice_lab(self) -> None:
        rng = np.random.default_rng(20260425)
        sizes = np.array([8, 10, 9, 12, 7, 11] * 5, dtype=np.int64)
        n_sets, n_cand = sizes.size, int(np.sum(sizes))
        k_arr = np.array([2 if (i % 6 == 0) else 1 for i in range(n_sets)], dtype=np.int64)
        offsets = np.concatenate([[0], np.cumsum(sizes)])
        x_raw = rng.normal(size=(n_cand, 4))
        q, _ = np.linalg.qr(x_raw, mode="reduced")
        x_qr = q * np.sqrt(float(n_cand))
        eta = x_qr @ np.array([0.2, -0.15, 0.1, -0.05])
        y = mod.sample_conditional_bernoulli(eta, offsets, k_arr, rng)
        for s in range(n_sets):
            self.assertEqual(int(np.sum(y[offsets[s] : offsets[s + 1]])), int(k_arr[s]))
        blocks = [f"comp_{i % 6}" for i in range(n_sets)]
        scanner = mod.FastChoiceScanner(offsets, k_arr, x_qr, blocks)
        z_col = rng.normal(size=n_cand)
        beta_f, pi_f, resid_f, info_f, dp_f = scanner.fit_nuisance(y, np.zeros(4))
        u_f, ires_f = scanner.scan_columns(pi_f, resid_f, info_f, dp_f, z_col[:, None])

        ds = build_choice_dataset(y, sizes, block_ids=blocks)
        fit_ref = fit_conditional_choice(ds, x_qr, family="bernoulli", l2_penalty=0.0, tol=1e-11)
        sr_ref = FitNullOnceScanner(fit_ref).scan_frequency(F0_TARGET, z_col)
        self.assertLess(float(np.max(np.abs(beta_f - fit_ref.coef))), 1e-10)
        self.assertLess(float(np.max(np.abs(u_f[:, 0] - sr_ref.per_set_scores[:, 0]))), 1e-10)
        self.assertLess(abs(float(ires_f[0]) - float(sr_ref.residual_info[0, 0])), 1e-9)

    def test_blinded_nuisance_signature_and_artifact_invariants(self) -> None:
        sig = inspect.signature(mod.fit_blinded_nuisance_only_null)
        self.assertEqual(list(sig.parameters.keys()), ["ds_obs", "x_nuis_qr"])
        self.assertTrue(RESULT_JSON.is_file(), f"Missing output JSON: {RESULT_JSON}")
        data = json.loads(RESULT_JSON.read_text(encoding="utf-8"))
        self.assertIs(data["real_10_3bp_outcomes_computed"], False)
        self.assertIs(data["blinding_attestation"]["real_10_3bp_outcomes_computed"], False)
        self.assertEqual(data["blinding_attestation"]["miret_retention_files_read"], 0)
        self.assertEqual(data["blinding_attestation"]["vault_final_records_read"], 0)
        self.assertIs(data["blinding_attestation"]["vault_final_sealed"], True)
        self.assertEqual(data["runtime_execution_audit"]["ast_assert_count_measured"], 0)
        nc = data["calibration_and_power"]["null_calibration_real_nuisance"]
        sh = data["calibration_and_power"]["wgd1_cluster_shock_oracle"]
        self.assertTrue(nc["broken_oracle_fails_loudly"])
        self.assertTrue(sh["unclustered_oracle_fails_loudly"])
        self.assertLessEqual(nc["wgd1_clustered_sign_flip_fwer"], 0.08)
        self.assertLessEqual(data["calibration_and_power"]["max_wrong_period_false_promotion_rate"], 0.05)
        self.assertIn(data["milord_verdict"]["verdict"], {"MILORD_GO_POWERED", "MILORD_SECONDARY_EXPLORATORY", "MILORD_DROP_UNDERPOWERED"})
        npz_p = Path(data["blinded_choice_dataset_npz"]["path"])
        if npz_p.is_file():
            lock = load_paramecium_lock()
            with np.load(npz_p, allow_pickle=False) as zf:
                for sc in np.unique(zf["set_scaffold"]):
                    assert_dev_scaffold_only(str(sc), lock)


if __name__ == "__main__":
    unittest.main()
