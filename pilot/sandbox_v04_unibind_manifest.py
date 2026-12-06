#!/usr/bin/env python3
"""SANDBOX v0.4 — Committed UniBind 2021 hg38 Robust DAMO 201-BED Provenance Manifest (Steer 26).

Documents the exact selection provenance, file inventory, SHA256 hashes, and dominant motif widths
of all downloaded UniBind 2021 hg38 Robust DAMO TFBS BED files under data/tracks/track3_tfs/unibind/
(read strictly for file metadata & DEV chr1 width sanity — ZERO VAL_DEV/VAULT_FINAL reads).

Writes:
  - results/sandbox_v04_unibind_manifest.json
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from sandbox_v04_pioneer_tfs import T3_DIR, TF_PANEL

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# Exact per-TF dataset caps passed to the UniBind 2021 hg38 Robust DAMO REST API query
# (datasets sorted descending by `total_peaks`; all DAMO BEDs within the top `cap` datasets downloaded).
UNIBIND_DATASET_CAPS: dict[str, int] = {
    "FOXA1": 6, "FOXA2": 8, "GATA3": 6, "ESR1": 6, "SPI1": 6,
    "NR3C1": 6, "CEBPA": 8, "CEBPB": 6, "POU5F1": 10, "SOX2": 15,
    "KLF4": 8, "TP53": 25, "ASCL1": 8, "CTCF": 6,
    "MAX": 6, "YY1": 8, "MYC": 6, "CREB1": 8, "SP1": 8, "NRF1": 15,
}


def main() -> None:
    per_tf = {}
    tot_files = 0
    for tf, mid, role in TF_PANEL:
        tf_dir = T3_DIR / "unibind" / tf
        beds = sorted(tf_dir.glob("*.bed")) if tf_dir.exists() else []
        tot_files += len(beds)
        cap = UNIBIND_DATASET_CAPS[tf]
        per_tf[tf] = {
            "jaspar_ref_id": mid,
            "role": role,
            "dataset_cap_by_total_peaks": cap,
            "n_bed_files": len(beds),
            "selection_rule": (
                f"Top {cap} UniBind 2021 hg38 Robust datasets sorted descending by API `total_peaks` "
                f"(https://unibind.uio.no/api/v1/datasets/?tf_name={tf}&species=Homo+sapiens&collection=Robust&page_size=200), "
                f"collecting all DAMO BED files returned per dataset (yielded {len(beds)} BEDs), "
                f"then locked to the TF's single dominant motif width in sandbox_v04_pioneer_tfs.py."
            ),
            "files": [
                {"name": b.name, "bytes": b.stat().st_size, "sha256": _sha256(b)}
                for b in beds
            ],
        }
    out = {
        "experiment": "SANDBOX_v04_Track3_UniBind_BED_Selection_Manifest",
        "total_tfs": len(TF_PANEL),
        "total_bed_files": tot_files,
        "dataset_caps": UNIBIND_DATASET_CAPS,
        "tfs": per_tf,
    }
    p_out = RES_DIR / "sandbox_v04_unibind_manifest.json"
    p_out.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {p_out} ({len(TF_PANEL)} TFs, {tot_files} BED files)", flush=True)


if __name__ == "__main__":
    main()
