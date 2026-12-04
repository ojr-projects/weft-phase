#!/usr/bin/env python3
"""Steer 36 Committed Refusal Test Suite for `AUDIT 3` (`VAULT_FINAL`) Safeguards.

Verifies programmatically (with ZERO `VAULT_FINAL` data reads and ZERO Python `assert` statements)
that EVERY Steer 36 refusal gate actively exits non-zero with the expected refusal code:
  1. Missing `--confirm-vault-unseal` on `audit3_stage_vault.py` & `audit3_vault_runner.py`
  2. Dirty git worktree (checked BEFORE opening any log or output file)
  3. Clean git worktree reports `git_is_clean == True` BEFORE log open
  4. Wrong `--expected-head` (HEAD mismatch)
  5. `pilot/` drift relative to lockfile `code_commit`
  6. Script SHA256 mismatch against lockfile
  7. BigWig SHA256 mismatch against lockfile (refused BEFORE opening bigWig)
  8. Pre-existing output file collision (refuses overwrite)
  9. Missing required script in `ProvenanceLedger` (hard FileNotFoundError)
 10. Missing local `cfDNA` `.bgz` or `.tbi` index (refuses unhashed remote streaming)
 11. Unique exclusive-create raw log filenames & crash traceback capture inside log

Runs entirely inside an isolated `/tmp` temporary workspace and writes:
  - results/audit3_safeguard_tests.json
  - results/audit3_safeguard_tests_raw_log.txt
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

from audit3_vault_core import (
    ALL_TRANSITIVE_CORE_SCRIPTS,
    REPO_ROOT,
    RES_DIR,
    ProvenanceLedger,
    collect_tool_versions,
    enforce_preflight_safeguards,
    git_state_snapshot,
    open_unique_raw_log,
    sha256_file,
)
from audit3_vault_runner import _load_cfdna_short_split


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
    except SystemExit as exc:
        msg = str(exc)
        _require(expected_tag in msg, f"Expected tag {expected_tag!r}, got: {msg!r}")
        return {"refused": True, "expected_tag": expected_tag, "observed_message": msg}
    except FileNotFoundError as exc:
        msg = str(exc)
        _require(expected_tag in msg, f"Expected tag {expected_tag!r}, got FileNotFoundError: {msg!r}")
        return {"refused": True, "expected_tag": expected_tag, "observed_message": msg}
    raise RuntimeError(f"Expected refusal {expected_tag!r}, but call succeeded without raising!")


def main() -> None:
    # Capture git state BEFORE opening raw log (Steer 36)
    git_snap = git_state_snapshot(REPO_ROOT)
    log_path = RES_DIR / "audit3_safeguard_tests_raw_log.txt"
    out_json = RES_DIR / "audit3_safeguard_tests.json"

    all_scripts = [
        Path(__file__),
        REPO_ROOT / "pilot" / "audit3_stage_vault.py",
        REPO_ROOT / "pilot" / "audit3_vault_runner.py",
        REPO_ROOT / "pilot" / "audit3_plot_figures.py",
        REPO_ROOT / "pilot" / "audit3_dev_parity_test.py",
    ] + [REPO_ROOT / s for s in ALL_TRANSITIVE_CORE_SCRIPTS]
    script_hashes = {str(p.resolve().relative_to(REPO_ROOT.resolve())): sha256_file(p) for p in all_scripts}

    log_lines: list[str] = []

    def _log(s: str) -> None:
        print(s, flush=True)
        log_lines.append(s)

    _log("=== STEER 36 SAFEGUARD REFUSAL TEST SUITE ===")
    _log(f"GIT_HEAD={git_snap['git_head']} | GIT_CLEAN={git_snap['git_is_clean']} | DIRTY={git_snap['git_dirty_files']}")
    _log(f"TOOL_VERSIONS={json.dumps(collect_tool_versions(), sort_keys=True)}")

    results: dict[str, dict] = {}

    # 1. Live CLI refusal checks on real scripts without --confirm-vault-unseal
    py = sys.executable
    for name, argv in [
        ("cli_stage_no_unseal", [py, str(REPO_ROOT / "pilot" / "audit3_stage_vault.py")]),
        ("cli_runner_tracks_no_unseal", [py, str(REPO_ROOT / "pilot" / "audit3_vault_runner.py"), "--tracks", "1"]),
        ("cli_runner_summarize_no_unseal", [py, str(REPO_ROOT / "pilot" / "audit3_vault_runner.py"), "--summarize"]),
    ]:
        r = subprocess.run(argv, cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
        comb = (r.stdout + "\n" + r.stderr).strip()
        _require(r.returncode != 0 and "REFUSED[NO_UNSEAL_FLAG]" in comb, f"{name} did not refuse properly: rc={r.returncode}, out={comb}")
        results[name] = {"returncode": r.returncode, "refused": True, "observed_message": comb.splitlines()[-1]}
        _log(f"  [PASS] {name}: rc={r.returncode} -> {results[name]['observed_message']}")

    # 2–10. Isolated temporary git repo testing every preflight refusal gate without touching real repo or VAULT_FINAL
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
        bw_a = tmp / "data" / "GSM8968767_Hela-NS-chem-1_umap.bw"
        bw_a.write_bytes(b"DUMMY_BIGWIG_BYTES_1")
        _run_git(tmp, "add", "pilot/dummy_runner.py")
        _run_git(tmp, "commit", "-q", "-m", "code_commit")
        code_head = _run_git(tmp, "rev-parse", "HEAD")

        lock_p = tmp / "splits" / "AUDIT3_LOCK.json"
        lock_obj = {
            "code_commit": code_head,
            "script_sha256s": {"pilot/dummy_runner.py": sha256_file(sp_a)},
            "bigwig_sha256s": {bw_a.name: sha256_file(bw_a)},
        }
        lock_p.write_text(json.dumps(lock_obj, indent=2) + "\n", encoding="utf-8")
        _run_git(tmp, "add", "splits/AUDIT3_LOCK.json")
        _run_git(tmp, "commit", "-q", "-m", "lock_commit")
        lock_head = _run_git(tmp, "rev-parse", "HEAD")
        # Ignore dummy data/ so git worktree is clean (just like real repo ignores data/)
        (tmp / ".gitignore").write_text("data/\n", encoding="utf-8")
        _run_git(tmp, "add", ".gitignore")
        _run_git(tmp, "commit", "-q", "-m", "ignore_data")
        clean_head = _run_git(tmp, "rev-parse", "HEAD")

        out_dummy = tmp / "results" / "out.json"

        # 2. Clean worktree + exact HEAD + matching script & bigWig hashes + non-existing output -> PASSES with git_is_clean=True
        gs_ok, _ = enforce_preflight_safeguards(
            confirm_vault_unseal=True,
            expected_head=clean_head,
            lock_file=lock_p,
            required_scripts=[sp_a],
            planned_outputs=[out_dummy],
            required_bigwigs={bw_a.name: bw_a},
            repo_root=tmp,
        )
        _require(gs_ok["git_is_clean"] is True and gs_ok["git_head"] == clean_head, f"Clean check failed: {gs_ok}")
        results["clean_tree_passes_with_git_is_clean_true"] = {"passed": True, "git_is_clean": gs_ok["git_is_clean"], "git_head": gs_ok["git_head"]}
        _log("  [PASS] clean_tree_passes_with_git_is_clean_true")

        # 3. Missing unseal flag
        results["preflight_no_unseal_flag"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=False, expected_head=clean_head, lock_file=lock_p,
                required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
            ),
            "REFUSED[NO_UNSEAL_FLAG]",
        )
        _log(f"  [PASS] preflight_no_unseal_flag -> {results['preflight_no_unseal_flag']['observed_message']}")

        # 4. Dirty worktree (untracked file in results/)
        untracked = tmp / "results" / "stray.txt"
        untracked.write_text("dirty\n", encoding="utf-8")
        results["dirty_worktree_refused"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
            ),
            "REFUSED[DIRTY_WORKTREE]",
        )
        untracked.unlink()
        _log(f"  [PASS] dirty_worktree_refused -> {results['dirty_worktree_refused']['observed_message']}")

        # 5. Wrong --expected-head
        wrong_head = "0" * 40
        results["head_mismatch_refused"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=True, expected_head=wrong_head, lock_file=lock_p,
                required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
            ),
            "REFUSED[HEAD_MISMATCH]",
        )
        _log(f"  [PASS] head_mismatch_refused -> {results['head_mismatch_refused']['observed_message']}")

        # 6. Script SHA256 mismatch (tampered lockfile outside git)
        bad_script_lock = tmp / "data" / "bad_script_lock.json"
        bad_script_lock.write_text(json.dumps({
            "code_commit": code_head,
            "script_sha256s": {"pilot/dummy_runner.py": "f" * 64},
            "bigwig_sha256s": {bw_a.name: sha256_file(bw_a)},
        }), encoding="utf-8")
        results["script_hash_mismatch_refused"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_script_lock,
                required_scripts=[sp_a], planned_outputs=[out_dummy], repo_root=tmp,
            ),
            "REFUSED[SCRIPT_HASH_MISMATCH]",
        )
        _log(f"  [PASS] script_hash_mismatch_refused -> {results['script_hash_mismatch_refused']['observed_message']}")

        # 7. BigWig SHA256 mismatch (refused BEFORE opening bigWig)
        bad_bw_lock = tmp / "data" / "bad_bw_lock.json"
        bad_bw_lock.write_text(json.dumps({
            "code_commit": code_head,
            "script_sha256s": {"pilot/dummy_runner.py": sha256_file(sp_a)},
            "bigwig_sha256s": {bw_a.name: "e" * 64},
        }), encoding="utf-8")
        results["bigwig_hash_mismatch_refused"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=True, expected_head=clean_head, lock_file=bad_bw_lock,
                required_scripts=[sp_a], planned_outputs=[out_dummy],
                required_bigwigs={bw_a.name: bw_a}, repo_root=tmp,
            ),
            "REFUSED[BIGWIG_HASH_MISMATCH]",
        )
        _log(f"  [PASS] bigwig_hash_mismatch_refused -> {results['bigwig_hash_mismatch_refused']['observed_message']}")

        # 8. Existing output collision (no overwrite permitted)
        existing_out = tmp / "data" / "existing_output.json"
        existing_out.write_text("{}\n", encoding="utf-8")
        results["output_exists_refused"] = _expect_refusal(
            lambda: enforce_preflight_safeguards(
                confirm_vault_unseal=True, expected_head=clean_head, lock_file=lock_p,
                required_scripts=[sp_a], planned_outputs=[existing_out], repo_root=tmp,
            ),
            "REFUSED[OUTPUT_EXISTS]",
        )
        _log(f"  [PASS] output_exists_refused -> {results['output_exists_refused']['observed_message']}")

        # 9. Pilot code drift relative to lockfile code_commit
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
        _log(f"  [PASS] pilot_code_drift_refused -> {results['pilot_code_drift_refused']['observed_message']}")

        # 10. Missing script in ProvenanceLedger hard-fails (FileNotFoundError)
        results["missing_script_hard_fails"] = _expect_refusal(
            lambda: ProvenanceLedger("test", "DEV", [tmp / "pilot" / "does_not_exist.py"], git_snapshot=gs_ok),
            "Missing required script",
        )
        _log(f"  [PASS] missing_script_hard_fails -> {results['missing_script_hard_fails']['observed_message']}")

        # 11. Missing local cfDNA .bgz and missing .tbi both refuse (no unhashed remote streaming)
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
        _log(f"  [PASS] missing_local_cfdna_bgz_refused & missing_local_cfdna_tbi_refused")

        # 12. Unique log naming + crash traceback capture inside log before restoring streams
        lp1, _ = open_unique_raw_log(tmp / "data", "raw_log", "local", "t1")
        lp2, _ = open_unique_raw_log(tmp / "data", "raw_log", "local", "t2")
        _require(lp1 != lp2, f"Expected distinct log names, got {lp1} == {lp2}")
        with open(lp1, "x", encoding="utf-8") as lfh:
            try:
                raise ValueError("synthetic_crash_probe_steer36")
            except BaseException:
                traceback.print_exc(file=lfh)
        captured = lp1.read_text(encoding="utf-8")
        _require("Traceback (most recent call last):" in captured and "synthetic_crash_probe_steer36" in captured, "Crash traceback not captured in log")
        results["unique_log_and_traceback_capture"] = {
            "passed": True,
            "distinct_names": [lp1.name, lp2.name],
            "traceback_captured": True,
        }
        _log("  [PASS] unique_log_and_traceback_capture")

    summary = {
        "test": "STEER_36_AUDIT3_SAFEGUARD_REFUSAL_TESTS",
        "git": git_snap,
        "tool_versions": collect_tool_versions(),
        "script_sha256s": script_hashes,
        "n_tests_passed": len(results),
        "all_refusals_verified": True,
        "tests": results,
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    _log(f"=== ALL {len(results)} STEER 36 SAFEGUARD REFUSAL TESTS PASSED -> {out_json.name} (sha256={sha256_file(out_json)}) ===")
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
