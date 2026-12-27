"""Stage authorized reference inputs for Exp A (W22 v2 FASTA & metadata) and Cal C2 (introners archive).

Zero `assert` statements; enforces TOL locks and frozen Corduroy binary SHA256 before downloading.
Does NOT download any Exp B (Paramecium) ENA files (deferred to AWS EC2 Spot per O.J.R.).
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

EXT_ROOT = Path("/home/oliver/data/weft_phase_ext/tol_stage0")
MAIZE_DIR = EXT_ROOT / "maize_mu"
INTRONER_DIR = EXT_ROOT / "introners"
MANIFEST_OUT = REPO_ROOT / "results" / "tol_stage1_ref_manifest.json"
UA = "Mozilla/5.0 (X11; Linux x86_64) weft-phase-stage1/1.0"

NCBI_W22_BASE = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/644/905/"
    "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0/"
)

TARGETS = [
    (
        "exp_a_w22_assembly_report",
        NCBI_W22_BASE + "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt",
        MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt",
    ),
    (
        "exp_a_w22_feature_count",
        NCBI_W22_BASE + "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_feature_count.txt",
        MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_feature_count.txt",
    ),
    (
        "exp_a_w22_genomic_fna_gz",
        NCBI_W22_BASE + "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz",
        MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz",
    ),
    (
        "cal_c2_introners_2024_tar_gz",
        "https://github.com/lgozasht/Introner-elements/raw/main/all_introners_2024.tar.gz",
        INTRONER_DIR / "all_introners_2024.tar.gz",
    ),
]


def _download(url: str, dest: Path, timeout: int = 300) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return {
            "url": url,
            "path": str(dest),
            "reused": True,
            "bytes": dest.stat().st_size,
            "mb": round(dest.stat().st_size / 1e6, 2),
            "sha256": tg.sha256_file(dest),
        }
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    t0 = time.monotonic()
    h = hashlib.sha256()
    n = 0
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=timeout) as resp, tmp.open("wb") as fh:
        expected = resp.headers.get("Content-Length")
        expected_int = int(expected) if expected and expected.isdigit() else None
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
            h.update(chunk)
            n += len(chunk)
    dt = max(time.monotonic() - t0, 1e-6)
    if expected_int is not None and n != expected_int:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Truncated download for {url}: got {n}, expected {expected_int}")
    tmp.replace(dest)
    return {
        "url": url,
        "path": str(dest),
        "reused": False,
        "bytes": n,
        "mb": round(n / 1e6, 2),
        "elapsed_sec": round(dt, 2),
        "mb_per_sec": round((n / 1e6) / dt, 3),
        "sha256": h.hexdigest(),
    }


def main() -> int:
    tg.enforce_tol_locks(track="exp_a_maize_mu")
    tg.enforce_tol_locks(track="cal_c2_introners")
    so_sha = tg.check_frozen_corduroy_so()

    records = {}
    for key, url, dest in TARGETS:
        print(f"Fetching {key} -> {dest.name} ...", flush=True)
        rec = _download(url, dest, timeout=600)
        print(f"  done: {rec['mb']} MB | reused={rec['reused']} | sha256={rec['sha256'][:12]}", flush=True)
        records[key] = rec

    fc_text = (MAIZE_DIR / "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_feature_count.txt").read_text(
        encoding="utf-8", errors="replace"
    )
    out = {
        "manifest_version": "TOL_STAGE1_REFS_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "files": records,
        "w22_feature_count_preview": fc_text.splitlines()[:40],
        "exp_b_paramecium_status": "DEFERRED_TO_AWS_EC2_SPOT",
    }
    MANIFEST_OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {MANIFEST_OUT}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
