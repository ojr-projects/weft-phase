#!/usr/bin/env python3
"""Steers 36 & 39 Committed Refusal & Safeguard Test Suite for `AUDIT 3` (`VAULT_FINAL`).

Streams its log line-by-line to disk as it runs (Steer 40b), records interpreter flags (`-O`),
working directory, UTC timestamps, commit hash, and all script SHA256s, uses ZERO Python `assert`
statements, touches ZERO `VAULT_FINAL` data, and verifies EVERY Steer 36 & 39 refusal gate:

  1. CLI refusal without `--confirm-vault-unseal` (`audit3_stage_vault.py`, `audit3_vault_runner.py` `--tracks` & `--summarize`)
  2. CLI rejects removed `--lock-file` flag (`Steer 39c`)
  3. Clean git worktree passes preflight with `git_is_clean == True` and returns `lock_sha`
  4. Missing `--confirm-vault-unseal` refused
  5. Dirty worktree — untracked file refused BEFORE opening any file
  6. Dirty worktree — modified tracked file (`M pilot/...`) refused (`Steer 39d`)
  7. Wrong `--expected-head` refused
  8. Script SHA256 mismatch refused
  9. Missing bigWig & bigWig SHA256 mismatch refused BEFORE opening bigWig
 10. Missing required input (`REFUSED[MISSING_INPUT]`) & unregistered input refused (`Steer 39b/d`)
 11. Required input SHA256 mismatch (plain input & decompressed mask) refused (`Steer 39b/d`)
 12. Staged vault dyads hash mismatch vs `audit3_vault_dyads_qc.json` refused (`Steer 39b/d`)
 13. Reference JSON hash mismatch & git-blob mismatch vs `0cce49b`/`766b81a` refused (`Steer 39c/d`)
 14. Pre-existing output collision refused (no overwrite)
 15. `pilot/` code drift relative to lockfile `code_commit` refused
 16. Missing script in `ProvenanceLedger` hard-fails (`FileNotFoundError`)
 17. Missing local `cfDNA` `.bgz` or `.tbi` refused (no unhashed remote streaming)
 18. Real production error-path traceback capture via subprocess invocation of `audit3_stage_vault.py` under `-O` (`Steer 39d`)
 19. Real `verify_fast_lo_split` on `DEV` `chr22` passes normally and refuses unconditionally under `-O` on forced mismatch (`Steer 39a`)

Writes:
  - results/audit3_safeguard_tests.json
  - results/audit3_safeguard_tests_raw_log.txt (streamed line-by-line during execution)
"""
from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import traceback
from datetime import datetime, timezone
from pathlib import Path

from audit3_vault_core import (
    ALL_TRANSITIVE_CORE_SCRIPTS,
    DATA_DIR,
    REPO_ROOT,
    RES_DIR,
    FastChainLiftOverSplit,
    ProvenanceLedger,
    collect_interpreter_flags,
    collect_tool_versions,
    enforce_preflight_safeguards,
    git_state_snapshot,
    sha256_file,
    sha256_gzip_decompressed,
)
from audit3_vault_runner import _load_cfdna_short_split, verify_fast_lo_split


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"SAFEGUARD TEST FAILED: {msg}")


def _run_git(cwd: Path, *args: str) -> str:
    r = subprocess.run(["git", *args], cwd=str(cwd), capture_output=True, text=True, check=False)
    _require(r.returncode == 0, f"git {' '.join(args)} failed: {r.stderr}")
    return r.stdout.strip()


def _expect_refusal(fn, expected_tag: str) -> dict:
    try:
        fn()
    except (SystemExit, FileNotFoundError, RuntimeError) as exc:
        msg = str(exc)
        _require(expected_tag in msg, f"Expected tag {expected_tag!r}, got {type(exc).__name__}: {msg!r}")
        return {"refused": True, "exc_type": type(exc).__name__, "expected_tag": expected_tag, "observed_message": msg}
    raise RuntimeError(f"Expected refusal {expected_tag!r}, but call succeeded without raising!")


def main() -> None:
    started_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    # Capture git state BEFORE opening raw log
    git_snap = git_state_snapshot(REPO_ROOT)
    interp_flags = collect_interpreter_flags()
    tool_vers = collect_tool_versions()

    all_scripts = [
        Path(__file__),
        REPO_ROOT / "pilot" / "audit3_stage_vault.py",
        REPO_ROOT / "pilot" / "audit3_vault_runner.py",
        REPO_ROOT / "pilot" / "audit3_plot_figures.py",
        REPO_ROOT / "pilot" / "audit3_dev_parity_test.py",
    ] + [REPO_ROOT / s for s in ALL_TRANSITIVE_CORE_SCRIPTS]
    script_hashes = {str(p.resolve().relative_to(REPO_ROOT.resolve())): sha256_file(p) for p in all_scripts}

    log_path = RES_DIR / "audit3_safeguard_tests_raw_log.txt"
    out_json = RES_DIR / "audit3_safeguard_tests.json"
    log_fh = open(log_path, "w", encoding="utf-8")

    def _log(s: str) -> None:
        print(s, flush=True)
        log_fh.write(s + "\n")
        log_fh.flush()

    try:
        _log(f"=== STEERS 36 & 39 SAFEGUARD REFUSAL TEST SUITE (started={started_utc}) ===")
        _log(f"GIT_HEAD={git_snap['git_head']} | GIT_CLEAN={git_snap['git_is_clean']} | DIRTY={git_snap['git_dirty_files']}")
        _log(f"INTERPRETER_FLAGS={json.dumps(interp_flags, sort_keys=True)}")
        _log(f"TOOL_VERSIONS={json.dumps(tool_vers, sort_keys=True)}")

        results: dict[str, dict] = {}
        py = sys.executable

        # 1. Live CLI refusal checks on real scripts without --confirm-vault-unseal
        for name, argv in [
            ("cli_stage_no_unseal", [py, "-O", str(REPO_ROOT / "pilot" / "audit3_stage_vault.py")]),
            ("cli_runner_tracks_no_unseal", [py, "-O", str(REPO_ROOT / "pilot" / "audit3_vault_runner.py"), "--tracks", "1"]),
            ("cli_runner_summarize_no_unseal", [py, "-O", str(REPO_ROOT / "pilot" / "audit3_vault_runner.py"), "--summarize"]),
        ]:
            r = subprocess.run(argv, cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
            comb = (r.stdout + "\n" + r.stderr).strip()
            _require(r.returncode != 0 and "REFUSED[NO_UNSEAL_FLAG]" in comb, f"{name} did not refuse: rc={r.returncode}, out={comb}")
            results[name] = {"returncode": r.returncode, "refused": True, "observed_message": comb.splitlines()[-1]}
            _log(f"  [PASS] {name}: rc={r.returncode} -> {results[name]['observed_message']}")

        # 2. Live CLI rejects removed --lock-file flag (Steer 39c)
        for name, script_rel in [
            ("cli_stage_rejects_lock_file_arg", "pilot/audit3_stage_vault.py"),
            ("cli_runner_rejects_lock_file_arg", "pilot/audit3_vault_runner.py"),
        ]:
            r = subprocess.run([py, "-O", str(REPO_ROOT / script_rel), "--lock-file", "/tmp/evil.json"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
            comb = (r.stdout + "\n" + r.stderr).strip()
            _require(r.returncode != 0 and "unrecognized arguments: --lock-file" in comb, f"{name} accepted --lock-file: {comb}")
            results[name] = {"returncode": r.returncode, "refused": True, "observed_message": comb.splitlines()[-1]}
            _log(f"  [PASS] {name}: rc={r.returncode} -> {results[name]['observed_message']}")

        # 3–17. Isolated temporary git repo testing every Steer 36 & 39 preflight refusal gate
        with tempfile.TemporaryDirectory(prefix="audit3_safeguard_test_") as td:
            tmp = Path(td)
            _run_git(tmp, "init", "-q")
            _run_git(tmp, "config", "user.email", "test@local")
            _run_git(tmp, "config", "user.name", "Test")
            (tmp / "pilot").mkdir()
            (tmp / "splits").mkdir()
            (tmp / "data").mkdir()
            (tmp / "results").mkdir()

            sp_a = tmp / "pilot" / "dummy_runner.py"
            sp_a.write_text("print('ok')\n", encoding="utf-8")
            ref_j = tmp / "results" / "dev_ref.json"
            ref_j.write_text('{"ref": 1}\n', encoding="utf-8")
            (tmp / ".gitignore").write_text("data/\n", encoding="utf-8")
            _run_git(tmp, "add", "pilot/dummy_runner.py", "results/dev_ref.json", ".gitignore")
            _run_git(tmp, "commit", "-q", "-m", "code_and_ref_commit")
            code_head = _run_git(tmp, "rev-parse", "HEAD")

            bw_a = tmp / "data" / "GSM8968767_Hela-NS-chem-1_umap.bw"
            bw_a.write_bytes(b"DUMMY_BIGWIG_BYTES_1")
            inp_a = tmp / "data" / "dummy_input.bed.gz"
            with gzip.open(inp_a, "wb") as gfh:
                gfh.write(b"chr1\t10\t20\n")
            mask_a = tmp / "data" / "dummy_mask.bed.gz"
            with gzip.open(mask_a, "wb") as gfh:
                gfh.write(b"chr1\t0\t100\n")
            dy_a = tmp / "data" / "staged_dyads.tsv.gz"
            dy_a.write_bytes(b"DUMMY_STAGED_DYADS")
            qc_a = tmp / "data" / "dyads_qc.json"
            qc_a.write_text(json.dumps({"output_sha256": sha256_file(dy_a)}), encoding="utf-8")

            lock_p = tmp / "splits" / "AUDIT3_LOCK.json"
            lock_obj = {
                "code_commit": code_head,
                "script_sha256s": {"pilot/dummy_runner.py": sha256_file(sp_a)},
                "bigwig_sha256s": {bw_a.name: sha256_file(bw_a)},
                "input_sha256s": {inp_a.name: sha256_file(inp_a)},
                "mask_decompressed_sha256s": {mask_a.name: sha256_gzip_decompressed(mask_a)},
                "reference_json_sha256s": {"results/dev_ref.json": sha256_file(ref_j)},
            }
            lock_p.write_text(json.dumps(lock_obj, indent=2) + "\n", encoding="utf-8")
            _run_git(tmp, "add", "splits/AUDIT3_LOCK.json")
            _run_git(tmp, "commit", "-q", "-m", "lock_commit")
            clean_head = _run_git(tmp, "rev-parse", "HEAD")
            out_dummy = tmp / "results" / "out.json"

            # 3. Clean worktree + exact HEAD + all matching hashes -> PASSES with git_is_clean=True & lock_sha
            gs_ok, _, lsha_ok = enforce_preflight_safeguards(
                confirm_vault_unseal=True,
                expected_head=clean_head,
                lock_file=lock_p,
                required_scripts=[sp_a],
                planned_outputs=[out_dummy],
                required_bigwigs={bw_a.name: bw_a},
                required_inputs=[inp_a],
                required_decompressed_masks=[mask_a],
                staged_dyads_qc_check=(dy_a, qc_a),
                required_ref_jsons=[(ref_j, code_head)],
                repo_root=tmp,
            )
            _require(gs_ok["git_is_clean"] is True and gs_ok["git_head"] == clean_head and lsha_ok == sha256_file(lock_p), f"Clean pass failed: {gs_ok}")
            results["clean_tree_passes_all_gates"] = {"passed": True, "git_is_clean": gs_ok["git_is_clean"], "lock_sha_matched": True}
            _log("  [PASS] clean_tree_passes_all_gates")

            # 4. Missing unseal flag
            results["preflight_no_unseal_flag"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=False, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[NO_UNSEAL_FLAG]",
            )

            # 5. Dirty worktree — untracked file
            untracked = tmp / "results" / "stray.txt"
            untracked.write_text("dirty\n", encoding="utf-8")
            results["dirty_untracked_file_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[DIRTY_WORKTREE]",
            )
            untracked.unlink()

            # 6. Dirty worktree — modified tracked file (Steer 39d)
            orig_sp_txt = sp_a.read_text(encoding="utf-8")
            sp_a.write_text(orig_sp_txt + "# modified\n", encoding="utf-8")
            results["dirty_modified_tracked_file_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[DIRTY_WORKTREE]",
            )
            sp_a.write_text(orig_sp_txt, encoding="utf-8")
            _log("  [PASS] dirty_untracked_file_refused & dirty_modified_tracked_file_refused")

            # 7. Wrong --expected-head
            results["head_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head="0" * 40, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[HEAD_MISMATCH]",
            )

            # 8. Script SHA256 mismatch
            bad_script_lock = tmp / "data" / "bad_script_lock.json"
            bad_obj = dict(lock_obj)
            bad_obj["script_sha256s"] = {"pilot/dummy_runner.py": "f" * 64}
            bad_script_lock.write_text(json.dumps(bad_obj), encoding="utf-8")
            results["script_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_script_lock,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[SCRIPT_HASH_MISMATCH]",
            )

            # 9. Missing bigWig & bigWig SHA256 mismatch
            results["missing_bigwig_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_bigwigs={bw_a.name: tmp / "data" / "nonexistent.bw"}, repo_root=tmp,
                ),
                "REFUSED[MISSING_BIGWIG]",
            )
            bad_bw_lock = tmp / "data" / "bad_bw_lock.json"
            bad_bw = dict(lock_obj)
            bad_bw["bigwig_sha256s"] = {bw_a.name: "e" * 64}
            bad_bw_lock.write_text(json.dumps(bad_bw), encoding="utf-8")
            results["bigwig_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_bw_lock,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_bigwigs={bw_a.name: bw_a}, repo_root=tmp,
                ),
                "REFUSED[BIGWIG_HASH_MISMATCH]",
            )

            # 10 & 11. Missing input, plain input hash mismatch, decompressed mask hash mismatch (Steer 39b/d)
            results["missing_required_input_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_inputs=[tmp / "data" / "missing_track4.vcf.gz"], repo_root=tmp,
                ),
                "REFUSED[MISSING_INPUT]",
            )
            bad_inp_lock = tmp / "data" / "bad_inp_lock.json"
            bad_inp = dict(lock_obj)
            bad_inp["input_sha256s"] = {inp_a.name: "a" * 64}
            bad_inp_lock.write_text(json.dumps(bad_inp), encoding="utf-8")
            results["input_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_inp_lock,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_inputs=[inp_a], repo_root=tmp,
                ),
                "REFUSED[INPUT_HASH_MISMATCH]",
            )
            bad_msk_lock = tmp / "data" / "bad_msk_lock.json"
            bad_msk = dict(lock_obj)
            bad_msk["mask_decompressed_sha256s"] = {mask_a.name: "b" * 64}
            bad_msk_lock.write_text(json.dumps(bad_msk), encoding="utf-8")
            results["mask_decompressed_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_msk_lock,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_decompressed_masks=[mask_a], repo_root=tmp,
                ),
                "REFUSED[INPUT_HASH_MISMATCH]",
            )

            # 12. Staged vault dyads hash mismatch vs QC record (Steer 39b/d)
            bad_qc = tmp / "data" / "bad_dyads_qc.json"
            bad_qc.write_text(json.dumps({"output_sha256": "c" * 64}), encoding="utf-8")
            results["staged_dyads_qc_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    staged_dyads_qc_check=(dy_a, bad_qc), repo_root=tmp,
                ),
                "REFUSED[STAGED_DYADS_HASH_MISMATCH]",
            )

            # 13. Reference JSON hash mismatch & git-blob mismatch (Steer 39c/d)
            bad_ref_lock = tmp / "data" / "bad_ref_lock.json"
            bad_ref = dict(lock_obj)
            bad_ref["reference_json_sha256s"] = {"results/dev_ref.json": "d" * 64}
            bad_ref_lock.write_text(json.dumps(bad_ref), encoding="utf-8")
            results["ref_json_hash_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_ref_lock,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_ref_jsons=[(ref_j, code_head)], repo_root=tmp,
                ),
                "REFUSED[REF_JSON_HASH_MISMATCH]",
            )
            # Commit a modified dev_ref.json + matching lockfile hash, then check against original code_head blob -> REFUSED[REF_JSON_BLOB_MISMATCH]
            ref_j.write_text('{"ref": 999}\n', encoding="utf-8")
            lock_obj_blob = dict(lock_obj)
            lock_obj_blob["reference_json_sha256s"] = {"results/dev_ref.json": sha256_file(ref_j)}
            lock_p.write_text(json.dumps(lock_obj_blob, indent=2) + "\n", encoding="utf-8")
            _run_git(tmp, "add", "results/dev_ref.json", "splits/AUDIT3_LOCK.json")
            _run_git(tmp, "commit", "-q", "-m", "tamper_ref_json")
            tampered_head = _run_git(tmp, "rev-parse", "HEAD")
            results["ref_json_git_blob_mismatch_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=tampered_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy],
                    required_ref_jsons=[(ref_j, code_head)], repo_root=tmp,
                ),
                "REFUSED[REF_JSON_BLOB_MISMATCH]",
            )
            _log("  [PASS] inputs, masks, staged dyads QC, & ref JSON hash/blob refusals all fired")

            # 14. Existing output collision
            existing_out = tmp / "data" / "existing_output.json"
            existing_out.write_text("{}\n", encoding="utf-8")
            results["output_exists_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=tampered_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[existing_out], repo_root=tmp,
                ),
                "REFUSED[OUTPUT_EXISTS]",
            )

            # 15. Pilot code drift relative to lockfile code_commit
            sp_a.write_text("print('drifted')\n", encoding="utf-8")
            _run_git(tmp, "add", "pilot/dummy_runner.py")
            _run_git(tmp, "commit", "-q", "-m", "drift_pilot")
            drift_head = _run_git(tmp, "rev-parse", "HEAD")
            results["pilot_code_drift_refused"] = _expect_refusal(
                lambda: enforce_preflight_safeguards(
                    confirm_vault_unseal=True, expected_head=drift_head, lock_file=lock_p,
                    required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
                ),
                "REFUSED[PILOT_CODE_DRIFT]",
            )

            # 16. Missing script in ProvenanceLedger hard-fails
            results["missing_script_hard_fails"] = _expect_refusal(
                lambda: ProvenanceLedger("test", "DEV", [tmp / "pilot" / "does_not_exist.py"], git_snapshot=gs_ok),
                "Missing required script",
            )

            # 17. Missing local cfDNA .bgz and missing .tbi both refuse
            miss_bgz = tmp / "data" / "EE86274.hg38.frag.tsv.bgz"
            results["missing_local_cfdna_bgz_refused"] = _expect_refusal(
                lambda: _load_cfdna_short_split(miss_bgz, [("chr1", "1-100")], "DEV"),
                "REFUSED[MISSING_LOCAL_CFDNA]",
            )
            miss_bgz.write_bytes(b"dummy")
            results["missing_local_cfdna_tbi_refused"] = _expect_refusal(
                lambda: _load_cfdna_short_split(miss_bgz, [("chr1", "1-100")], "DEV"),
                "REFUSED[MISSING_LOCAL_TBI]",
            )
            _log("  [PASS] output collision, pilot drift, missing script, & missing local cfDNA/.tbi refusals all fired")

        # 18. Real production error-path traceback capture via subprocess invocation of audit3_stage_vault.py under -O (Steer 39d)
        with tempfile.TemporaryDirectory(prefix="audit3_prod_tb_") as td2:
            pr = Path(td2)
            _run_git(pr, "init", "-q")
            _run_git(pr, "config", "user.email", "test@local")
            _run_git(pr, "config", "user.name", "Test")
            (pr / "pilot").mkdir()
            (pr / "splits").mkdir()
            (pr / "results").mkdir()
            (pr / "data" / "shared").mkdir(parents=True)
            (pr / "data" / "ref").mkdir(parents=True)
            (pr / "data" / "tracks").mkdir(parents=True)
            (pr / "data" / "staged").mkdir(parents=True)

            # Copy actual production stage script + transitive modules into isolated temp repo
            prod_scripts = ["pilot/audit3_stage_vault.py"] + ALL_TRANSITIVE_CORE_SCRIPTS
            for rel in prod_scripts:
                shutil.copy2(REPO_ROOT / rel, pr / rel)
            (pr / ".gitignore").write_text("data/\nresults/\n__pycache__/\n", encoding="utf-8")
            _run_git(pr, "add", "pilot/", ".gitignore")
            _run_git(pr, "commit", "-q", "-m", "prod_copy")
            pr_code_head = _run_git(pr, "rev-parse", "HEAD")

            # Tiny dummy hg38 (only chr1 -> forces load_hg_split('VAULT_FINAL') to raise RuntimeError inside production try/except!)
            hg_d = pr / "data" / "shared" / "hg38.fa.gz"
            with gzip.open(hg_d, "wt", encoding="ascii") as gfh:
                gfh.write(">chr1\nACGTACGT\n")
            u_d = pr / "data" / "ref" / "hg38_k50.umap.bed.gz"
            r_d = pr / "data" / "shared" / "hg38_rmsk.txt.gz"
            t_d = pr / "data" / "ref" / "hg38_simpleRepeat.txt.gz"
            for mp in (u_d, r_d, t_d):
                with gzip.open(mp, "wt", encoding="ascii") as gfh:
                    gfh.write("# empty\n")
            bw1_d = pr / "data" / "tracks" / "GSM8968767_Hela-NS-chem-1_umap.bw"
            bw2_d = pr / "data" / "tracks" / "GSM8968768_Hela-NS-chem-2_umap.bw"
            bw1_d.write_bytes(b"NOT_A_BIGWIG_1")
            bw2_d.write_bytes(b"NOT_A_BIGWIG_2")

            pr_lock = {
                "code_commit": pr_code_head,
                "script_sha256s": {rel: sha256_file(pr / rel) for rel in prod_scripts},
                "bigwig_sha256s": {bw1_d.name: sha256_file(bw1_d), bw2_d.name: sha256_file(bw2_d)},
                "input_sha256s": {hg_d.name: sha256_file(hg_d)},
                "mask_decompressed_sha256s": {
                    u_d.name: sha256_gzip_decompressed(u_d),
                    r_d.name: sha256_gzip_decompressed(r_d),
                    t_d.name: sha256_gzip_decompressed(t_d),
                },
            }
            (pr / "splits" / "AUDIT3_LOCK.json").write_text(json.dumps(pr_lock, indent=2) + "\n", encoding="utf-8")
            _run_git(pr, "add", "splits/AUDIT3_LOCK.json")
            _run_git(pr, "commit", "-q", "-m", "prod_lock")
            pr_head = _run_git(pr, "rev-parse", "HEAD")

            r_pr = subprocess.run(
                [py, "-O", str(pr / "pilot" / "audit3_stage_vault.py"), "--confirm-vault-unseal", "--expected-head", pr_head, "--machine", "tbtest"],
                cwd=str(pr), capture_output=True, text=True, check=False,
            )
            logs_found = sorted((pr / "results").glob("audit3_vault_staging_raw_log_tbtest_*.txt"))
            _require(r_pr.returncode != 0 and len(logs_found) == 1, f"Production error path failed unexpectedly: rc={r_pr.returncode}, logs={logs_found}, err={r_pr.stderr}")
            log_txt = logs_found[0].read_text(encoding="utf-8")
            _require(
                "=== STEER 36/39 PROVENANCE HEADER" in log_txt
                and "LOCK_FILE_SHA256=" in log_txt
                and '"optimize": 1' in log_txt
                and "Traceback (most recent call last):" in log_txt
                and "RuntimeError: Expected ['chr10', 'chr16', 'chr2', 'chr20', 'chr8']" in log_txt,
                f"Production log missing header/flags/traceback:\n{log_txt}",
            )
            results["production_error_path_traceback_and_header_captured"] = {
                "passed": True,
                "returncode": r_pr.returncode,
                "log_filename": logs_found[0].name,
                "has_startup_header": True,
                "has_lock_sha256": True,
                "has_optimize_flag_1": True,
                "has_production_traceback": True,
            }
            _log(f"  [PASS] production_error_path_traceback_and_header_captured -> {logs_found[0].name}")

        # 19. Real verify_fast_lo_split on DEV chr22: passes normally & refuses unconditionally under -O on forced mismatch (Steer 39a)
        chain_gz = DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"
        lo_dev = FastChainLiftOverSplit(chain_gz, "DEV")
        lo_ok_res = verify_fast_lo_split(lo_dev, chain_gz, "chr22")
        _require(lo_ok_res["n_agree"] == lo_ok_res["n_both"] and lo_ok_res["n_both"] > 250, f"DEV verify_fast_lo_split failed: {lo_ok_res}")
        lo_dev.q_starts["chr22"] = lo_dev.q_starts["chr22"] + 7  # force mismatch!
        lo_refuse = _expect_refusal(lambda: verify_fast_lo_split(lo_dev, chain_gz, "chr22"), "FastChainLiftOverSplit parity mismatch")
        results["verify_fast_lo_split_dev_pass_and_forced_mismatch_refused"] = {
            "dev_pass_counts": lo_ok_res,
            "forced_mismatch_refused": lo_refuse,
            "optimize_flag": interp_flags["optimize"],
        }
        _log(f"  [PASS] verify_fast_lo_split_dev_pass_and_forced_mismatch_refused (optimize={interp_flags['optimize']}, n_agree={lo_ok_res['n_agree']}/{lo_ok_res['n_both']})")

        finished_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        summary = {
            "test": "STEERS_36_39_AUDIT3_SAFEGUARD_REFUSAL_TESTS",
            "started_utc": started_utc,
            "finished_utc": finished_utc,
            "git": git_snap,
            "interpreter_flags": interp_flags,
            "tool_versions": tool_vers,
            "script_sha256s": script_hashes,
            "n_tests_passed": len(results),
            "all_refusals_verified": True,
            "tests": results,
        }
        out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        _log(f"=== ALL {len(results)} STEERS 36 & 39 SAFEGUARD TESTS PASSED -> {out_json.name} (sha256={sha256_file(out_json)}) ===")
    except BaseException:
        traceback.print_exc(file=log_fh)
        log_fh.flush()
        raise
    finally:
        log_fh.close()


if __name__ == "__main__":
    main()
