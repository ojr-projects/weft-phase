"""Hard refusal lock guard for Corduroy split isolation (Steers 50c, 66a).

Zero `assert` statements are used so guards remain active under `python -O`.
Refuses any read of `VAL_DEV` or `VAULT_FINAL` (including cached `*_val_dev*` files)
unless `splits/CORDUROY_DEV_LOCK.json` contains explicit authorization AND the current
git `HEAD` matches that exact authorized commit on a clean working tree (zero dirty
tracked files, including the lockfile itself).
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK_PATH = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"


def _verify_git_clean_at_commit(authorized_commit: str, split: str) -> None:
    if not isinstance(authorized_commit, str) or len(authorized_commit) != 40 or not all(
        ch in "0123456789abcdefABCDEF" for ch in authorized_commit
    ):
        raise PermissionError(
            f"REFUSED (Steer 66a): {split} authorized commit must be a 40-char git SHA, got {authorized_commit!r}."
        )
    try:
        head_p = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        head_sha = head_p.stdout.strip().lower()
        st_p = subprocess.run(
            ["git", "-C", str(REPO_ROOT), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            check=True,
        )
    except Exception as exc:
        raise PermissionError(
            f"REFUSED (Steer 66a): Failed git HEAD/clean-tree verification for {split}: {exc}"
        ) from exc

    if head_sha != authorized_commit.lower():
        raise PermissionError(
            f"REFUSED (Steer 66a): Git HEAD ({head_sha}) does not match authorized {split} commit ({authorized_commit})."
        )
    if st_p.stdout.strip():
        raise PermissionError(
            f"REFUSED (Steer 66a): Tracked git working tree is dirty during {split} unlock check:\n{st_p.stdout.strip()}"
        )


def enforce_corduroy_split_lock(
    split: str,
    lock_path: Path | None = None,
) -> dict:
    """Enforce split lockfile before loading any sequences, masks, or caches."""
    lp = DEFAULT_LOCK_PATH if lock_path is None else Path(lock_path)
    if not lp.exists():
        raise PermissionError(f"Missing required Corduroy split lockfile: {lp}")
    try:
        lock = json.loads(lp.read_text(encoding="utf-8"))
    except Exception as exc:
        raise PermissionError(f"Unreadable/corrupt Corduroy split lockfile {lp}: {exc}") from exc

    if not isinstance(lock, dict) or lock.get("lock_version") != "CORDUROY_DEV_LOCK_v1_STEER50C":
        raise PermissionError(f"Invalid Corduroy lockfile schema/version in {lp}")

    if split == "DEV":
        return lock

    if lp.resolve() != DEFAULT_LOCK_PATH.resolve():
        raise PermissionError(
            f"REFUSED (Steer 66a): Held-out split {split} may only be unlocked via committed {DEFAULT_LOCK_PATH}, not {lp}."
        )

    if split == "VAL_DEV":
        if bool(lock.get("val_dev_sealed", True)) or not lock.get("authorized_val_dev_commit"):
            raise PermissionError(
                "REFUSED (Steer 50c): VAL_DEV is sealed in splits/CORDUROY_DEV_LOCK.json; "
                "cannot load VAL_DEV sequences or *_val_dev* caches without written O.J.R. authorization."
            )
        _verify_git_clean_at_commit(str(lock["authorized_val_dev_commit"]), "VAL_DEV")
        return lock

    if split == "VAULT_FINAL":
        if bool(lock.get("vault_final_sealed", True)) or not lock.get("authorized_vault_final_commit"):
            raise PermissionError(
                "REFUSED (Steer 50c): VAULT_FINAL is sealed in splits/CORDUROY_DEV_LOCK.json; "
                "cannot load VAULT_FINAL sequences or caches without written O.J.R. authorization."
            )
        _verify_git_clean_at_commit(str(lock["authorized_vault_final_commit"]), "VAULT_FINAL")
        return lock

    raise PermissionError(f"REFUSED (Steer 50c): Unrecognized or disallowed split={split!r}")
