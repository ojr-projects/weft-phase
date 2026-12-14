import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

from investigations.corduroy_guard import enforce_corduroy_split_lock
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


if __name__ == "__main__":
    unittest.main()
