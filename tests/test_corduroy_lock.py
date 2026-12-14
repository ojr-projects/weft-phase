import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import investigations.corduroy_guard as corduroy_guard
from investigations.corduroy_guard import (
    enforce_corduroy_split_lock,
    guarded_gzip_open,
    guarded_np_load,
)
from data_loaders import (
    load_cfdna_ih02_split,
    load_track1_somatic,
    split_chroms,
)


class TestCorduroyLock(unittest.TestCase):
    def test_dev_allowed_and_held_out_refused(self) -> None:
        lock = enforce_corduroy_split_lock("DEV")
        self.assertEqual(lock["mode"], "DEV_ONLY")
        self.assertTrue(lock["val_dev_sealed"])
        self.assertTrue(lock["vault_final_sealed"])

        with self.assertRaises(PermissionError):
            enforce_corduroy_split_lock("VAL_DEV")
        with self.assertRaises(PermissionError):
            enforce_corduroy_split_lock("VAULT_FINAL")
        with self.assertRaises(PermissionError):
            split_chroms("VAL_DEV")
        with self.assertRaises(PermissionError):
            split_chroms("VAULT_FINAL")
        # Steer 66(b): verify real cache/track loaders refuse before reading any disk asset
        with self.assertRaises(PermissionError):
            load_cfdna_ih02_split("VAL_DEV", {}, {})
        with self.assertRaises(PermissionError):
            load_track1_somatic("VAULT_FINAL", {}, {})

    def test_missing_or_tampered_lock_refused(self) -> None:
        head_sha = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        with tempfile.TemporaryDirectory() as td:
            missing = Path(td) / "NONEXISTENT_LOCK.json"
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("DEV", lock_path=missing)

            bad = Path(td) / "BAD_LOCK.json"
            bad.write_text(json.dumps({"lock_version": "TAMPERED"}), encoding="utf-8")
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("DEV", lock_path=bad)

            # Steer 66(b): modified-but-versioned lockfile attempting to unseal VAL_DEV
            forged = Path(td) / "FORGED_UNLOCK.json"
            forged.write_text(
                json.dumps(
                    {
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "val_dev_sealed": False,
                        "authorized_val_dev_commit": "0" * 40,
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("VAL_DEV", lock_path=forged)

            # Even if attacker copies current HEAD into forged lockfile, non-default path or dirty tree blocks unlock
            forged_head = Path(td) / "FORGED_HEAD_LOCK.json"
            forged_head.write_text(
                json.dumps(
                    {
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "val_dev_sealed": False,
                        "authorized_val_dev_commit": head_sha,
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("VAL_DEV", lock_path=forged_head)

            # Wrong commit SHA also explicitly blocked
            forged_bad_sha = Path(td) / "WRONG_SHA.json"
            wrong_sha = ("a" if head_sha[0] != "a" else "b") + head_sha[1:]
            forged_bad_sha.write_text(
                json.dumps(
                    {
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "val_dev_sealed": False,
                        "authorized_val_dev_commit": wrong_sha,
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(PermissionError):
                enforce_corduroy_split_lock("VAL_DEV", lock_path=forged_bad_sha)

            # Steer 70c: filename isolation in guarded_np_load / guarded_gzip_open
            with self.assertRaises(PermissionError):
                guarded_np_load(Path(td) / "foo_val_dev.npz", "DEV")
            with self.assertRaises(PermissionError):
                guarded_gzip_open(Path(td) / "human_valdev_dyads.tsv.gz", "DEV")
            with self.assertRaises(PermissionError):
                guarded_np_load(Path(td) / "vault_secret.npz", "DEV")

    def test_default_path_git_unlock_and_caller_enforcement(self) -> None:
        """Steer 68(a,b,c): reach git ancestor/diff unlock & caller verification through default path."""
        with tempfile.TemporaryDirectory() as td:
            tmp_repo = Path(td) / "repo"
            (tmp_repo / "splits").mkdir(parents=True)
            subprocess.run(["git", "init", str(tmp_repo)], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(tmp_repo), "config", "user.email", "test@example.com"], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(tmp_repo), "config", "user.name", "Test User"], check=True, capture_output=True)

            lock_file = tmp_repo / "splits" / "CORDUROY_DEV_LOCK.json"
            runner_file = tmp_repo / "runner.py"
            lock_file.write_text(
                json.dumps(
                    {
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "val_dev_sealed": True,
                        "vault_final_sealed": True,
                        "authorized_val_dev_commit": None,
                        "authorized_vault_final_commit": None,
                    }
                ),
                encoding="utf-8",
            )
            runner_file.write_text("print('frozen runner v1')\n", encoding="utf-8")
            subprocess.run(["git", "-C", str(tmp_repo), "add", "--", "splits/CORDUROY_DEV_LOCK.json", "runner.py"], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(tmp_repo), "commit", "-m", "Freeze pre-reg commit"], check=True, capture_output=True)
            auth_sha = subprocess.run(
                ["git", "-C", str(tmp_repo), "rev-parse", "HEAD"],
                check=True,
                capture_output=True,
                text=True,
            ).stdout.strip()

            # Unlock commit touches ONLY splits/CORDUROY_DEV_LOCK.json
            lock_file.write_text(
                json.dumps(
                    {
                        "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                        "val_dev_sealed": False,
                        "vault_final_sealed": True,
                        "authorized_val_dev_commit": auth_sha,
                        "authorized_vault_final_commit": None,
                    }
                ),
                encoding="utf-8",
            )
            subprocess.run(["git", "-C", str(tmp_repo), "add", "--", "splits/CORDUROY_DEV_LOCK.json"], check=True, capture_output=True)
            subprocess.run(["git", "-C", str(tmp_repo), "commit", "-m", "Unlock VAL_DEV lockfile only"], check=True, capture_output=True)

            with patch.object(corduroy_guard, "REPO_ROOT", tmp_repo), patch.object(
                corduroy_guard, "DEFAULT_LOCK_PATH", lock_file
            ):
                # 1. PASS: default lock path + valid ancestor diff (only lockfile changed) + clean tracked caller
                unlocked = enforce_corduroy_split_lock("VAL_DEV", caller_path=runner_file)
                self.assertEqual(unlocked["_provenance"]["authorized_commit"], auth_sha)
                self.assertEqual(unlocked["_provenance"]["caller_relpath"], "runner.py")
                self.assertEqual(len(unlocked["_provenance"]["caller_sha256"]), 64)

                # Still refuses VAULT_FINAL while sealed
                with self.assertRaises(PermissionError):
                    enforce_corduroy_split_lock("VAULT_FINAL", caller_path=runner_file)

                # 2. FAIL: untracked caller script (Steer 68c)
                rogue = tmp_repo / "rogue_untracked.py"
                rogue.write_text("print('rogue')\n", encoding="utf-8")
                with self.assertRaises(PermissionError):
                    enforce_corduroy_split_lock("VAL_DEV", caller_path=rogue)
                rogue.unlink()

                # 3. FAIL: dirty tracked caller / tree
                runner_file.write_text("print('dirty edit')\n", encoding="utf-8")
                with self.assertRaises(PermissionError):
                    enforce_corduroy_split_lock("VAL_DEV", caller_path=runner_file)
                runner_file.write_text("print('frozen runner v1')\n", encoding="utf-8")

                # 4. FAIL: code modified in commit after authorized_val_dev_commit (Steer 68a)
                subprocess.run(["git", "-C", str(tmp_repo), "commit", "--allow-empty", "-m", "dummy"], check=True, capture_output=True)
                runner_file.write_text("print('modified post-freeze')\n", encoding="utf-8")
                subprocess.run(["git", "-C", str(tmp_repo), "add", "--", "runner.py"], check=True, capture_output=True)
                subprocess.run(["git", "-C", str(tmp_repo), "commit", "-m", "Post-freeze code drift"], check=True, capture_output=True)
                with self.assertRaises(PermissionError):
                    enforce_corduroy_split_lock("VAL_DEV", caller_path=runner_file)

                # 5. FAIL: wrong 40-char authorized SHA
                wrong_sha = ("a" if auth_sha[0] != "a" else "b") + auth_sha[1:]
                lock_file.write_text(
                    json.dumps(
                        {
                            "lock_version": "CORDUROY_DEV_LOCK_v1_STEER50C",
                            "val_dev_sealed": False,
                            "vault_final_sealed": True,
                            "authorized_val_dev_commit": wrong_sha,
                            "authorized_vault_final_commit": None,
                        }
                    ),
                    encoding="utf-8",
                )
                subprocess.run(["git", "-C", str(tmp_repo), "add", "--", "splits/CORDUROY_DEV_LOCK.json"], check=True, capture_output=True)
                subprocess.run(["git", "-C", str(tmp_repo), "commit", "-m", "Wrong SHA lock"], check=True, capture_output=True)
                with self.assertRaises(PermissionError):
                    enforce_corduroy_split_lock("VAL_DEV", caller_path=runner_file)


if __name__ == "__main__":
    unittest.main()
