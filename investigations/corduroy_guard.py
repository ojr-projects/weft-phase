"""Hard refusal lock guard for Corduroy split isolation (Steers 50c, 66a, 68a-c).

Zero `assert` statements are used so guards remain active under `python -O`.
Refuses any read of `VAL_DEV` or `VAULT_FINAL` (including cached `*_val_dev*` files)
unless:
1. `splits/CORDUROY_DEV_LOCK.json` (the default lockfile path only) authorizes the split
   and names a 40-char `authorized_<split>_commit` SHA.
2. `authorized_<split>_commit` is an ancestor of `git HEAD`, the ONLY file changed
   between `authorized_<split>_commit` and `HEAD` is `splits/CORDUROY_DEV_LOCK.json`,
   and the tracked working tree is clean (`Steer 68a`).
3. The calling script (`caller_path` or `sys.argv[0]`) is a tracked, unmodified file
   inside the repository, whose SHA256 is recorded in provenance (`Steer 68c`).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK_PATH = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"
LOCK_REL_POSIX = "splits/CORDUROY_DEV_LOCK.json"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _verify_git_unlock(authorized_commit: str, split: str) -> dict[str, str]:
    if not isinstance(authorized_commit, str) or len(authorized_commit) != 40 or not all(
        ch in "0123456789abcdefABCDEF" for ch in authorized_commit
    ):
        raise PermissionError(
            f"REFUSED (Steer 68a): {split} authorized commit must be a 40-char git SHA, got {authorized_commit!r}."
        )
    auth_sha = authorized_commit.lower()
    repo_root = Path(REPO_ROOT).resolve()
    try:
        head_p = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        head_sha = head_p.stdout.strip().lower()
        anc_p = subprocess.run(
            ["git", "-C", str(repo_root), "merge-base", "--is-ancestor", auth_sha, "HEAD"],
            capture_output=True,
            text=True,
        )
        diff_p = subprocess.run(
            ["git", "-C", str(repo_root), "diff", "--name-only", auth_sha, "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        st_p = subprocess.run(
            ["git", "-C", str(repo_root), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            check=True,
        )
    except Exception as exc:
        raise PermissionError(
            f"REFUSED (Steer 68a): Failed git HEAD/unlock verification for {split}: {exc}"
        ) from exc

    if anc_p.returncode != 0:
        raise PermissionError(
            f"REFUSED (Steer 68a): Authorized commit {auth_sha} is not an ancestor of HEAD ({head_sha})."
        )

    changed_files = [line.strip().replace("\\", "/") for line in diff_p.stdout.splitlines() if line.strip()]
    if changed_files != [LOCK_REL_POSIX]:
        raise PermissionError(
            f"REFUSED (Steer 68a): Between authorized commit {auth_sha} and HEAD ({head_sha}), "
            f"changed files MUST be strictly [{LOCK_REL_POSIX!r}], got {changed_files!r}."
        )

    if st_p.stdout.strip():
        raise PermissionError(
            f"REFUSED (Steer 68a): Tracked git working tree is dirty during {split} unlock check:\n{st_p.stdout.strip()}"
        )
    return {"head_sha": head_sha, "authorized_commit": auth_sha}


def _verify_caller_script(caller_path: Path | str | None, split: str) -> dict[str, str]:
    raw_caller = sys.argv[0] if caller_path is None else str(caller_path)
    if not raw_caller or raw_caller in ("-c", "-m", "<stdin>"):
        raise PermissionError(
            f"REFUSED (Steer 68c): {split} read requires a tracked caller script path, got {raw_caller!r}."
        )
    repo_root = Path(REPO_ROOT).resolve()
    cand = Path(raw_caller)
    if not cand.is_absolute() and not cand.exists() and (repo_root / cand).exists():
        cand = repo_root / cand
    cp = cand.resolve()
    if not cp.is_file():
        raise PermissionError(f"REFUSED (Steer 68c): Caller script does not exist on disk: {raw_caller!r}")
    try:
        rel_posix = cp.relative_to(repo_root).as_posix()
    except ValueError as exc:
        raise PermissionError(
            f"REFUSED (Steer 68c): Caller script {cp} is outside repository root {repo_root}."
        ) from exc

    try:
        ls_p = subprocess.run(
            ["git", "-C", str(repo_root), "ls-files", "--error-unmatch", "--", rel_posix],
            capture_output=True,
            text=True,
        )
        st_p = subprocess.run(
            ["git", "-C", str(repo_root), "status", "--porcelain", "--", rel_posix],
            capture_output=True,
            text=True,
            check=True,
        )
    except Exception as exc:
        raise PermissionError(
            f"REFUSED (Steer 68c): Failed git tracking verification for caller {rel_posix!r}: {exc}"
        ) from exc

    if ls_p.returncode != 0:
        raise PermissionError(
            f"REFUSED (Steer 68c): Untracked caller script {rel_posix!r} is forbidden for held-out split {split}."
        )
    if st_p.stdout.strip():
        raise PermissionError(
            f"REFUSED (Steer 68c): Uncommitted/modified caller script {rel_posix!r} is forbidden for {split}: "
            f"{st_p.stdout.strip()}"
        )
    return {"caller_relpath": rel_posix, "caller_sha256": _sha256_file(cp)}


def enforce_corduroy_split_lock(
    split: str,
    lock_path: Path | None = None,
    caller_path: Path | str | None = None,
) -> dict[str, Any]:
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
        git_info = _verify_git_unlock(str(lock["authorized_val_dev_commit"]), "VAL_DEV")
        caller_info = _verify_caller_script(caller_path, "VAL_DEV")
        out = dict(lock)
        out["_provenance"] = {
            "split": "VAL_DEV",
            "lock_path": str(lp.resolve()),
            "lock_sha256": _sha256_file(lp),
            **git_info,
            **caller_info,
        }
        return out

    if split == "VAULT_FINAL":
        if bool(lock.get("vault_final_sealed", True)) or not lock.get("authorized_vault_final_commit"):
            raise PermissionError(
                "REFUSED (Steer 50c): VAULT_FINAL is sealed in splits/CORDUROY_DEV_LOCK.json; "
                "cannot load VAULT_FINAL sequences or caches without written O.J.R. authorization."
            )
        git_info = _verify_git_unlock(str(lock["authorized_vault_final_commit"]), "VAULT_FINAL")
        caller_info = _verify_caller_script(caller_path, "VAULT_FINAL")
        out = dict(lock)
        out["_provenance"] = {
            "split": "VAULT_FINAL",
            "lock_path": str(lp.resolve()),
            "lock_sha256": _sha256_file(lp),
            **git_info,
            **caller_info,
        }
        return out

    raise PermissionError(f"REFUSED (Steer 50c): Unrecognized or disallowed split={split!r}")


def _check_split_filename_isolation(path: Path, split: str) -> None:
    name_l = path.name.lower()
    if split == "DEV" and ("val_dev" in name_l or "valdev" in name_l or "vault" in name_l):
        raise PermissionError(
            f"REFUSED (Steer 70c): split='DEV' attempted to read held-out asset {path}"
        )
    if split != "VAULT_FINAL" and "vault" in name_l:
        raise PermissionError(
            f"REFUSED (Steer 70c): split={split!r} attempted to read VAULT asset {path}"
        )


def guarded_np_load(
    path: Path | str,
    split: str,
    caller_path: Path | str | None = None,
    **kwargs: Any,
) -> Any:
    """Load an .npy/.npz cache strictly after enforcing the split lock and filename isolation."""
    import numpy as np

    p = Path(path)
    enforce_corduroy_split_lock(split, caller_path=caller_path)
    _check_split_filename_isolation(p, split)
    return np.load(p, **kwargs)


def guarded_gzip_open(
    path: Path | str,
    split: str,
    mode: str = "rt",
    caller_path: Path | str | None = None,
    **kwargs: Any,
) -> Any:
    """Open a .gz file strictly after enforcing the split lock and filename isolation."""
    p = Path(path)
    enforce_corduroy_split_lock(split, caller_path=caller_path)
    _check_split_filename_isolation(p, split)
    return gzip.open(p, mode, **kwargs)
