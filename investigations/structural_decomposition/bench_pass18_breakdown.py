#!/usr/bin/env python3
"""Quick timing breakdown of scan (n_perm/n_boot) vs decompose on hg38 DEV."""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    print(f"Local os.cpu_count(): {os.cpu_count()}", flush=True)
    hg38_seqs, _b, win147_ok = load_hg38_split_and_masks("DEV")
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    rng = np.random.default_rng(777)

    n = 150_000
    lengths = np.array([int(np.count_nonzero(win501[c])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    counts = rng.multinomial(n, lengths / lengths.sum())
    ev = {}
    for c, k in zip(HG38_DEV_CHROMS, counts):
        w = win501[c]
        v = np.flatnonzero(w)
        v = v[(v >= 252) & (v < len(w) - 252)]
        ev[c] = np.sort(rng.choice(v, size=min(int(k), v.size), replace=False)).astype(np.int64)

    for np_, nb_ in [(1000, 300), (250, 50), (200, 20)]:
        t0 = time.time()
        _ = idx.scan(ev, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=np_, n_boot=nb_, seed=1)
        print(f"N=150k scan(n_perm={np_:4d}, n_boot={nb_:3d}) -> {time.time() - t0:.3f}s", flush=True)


if __name__ == "__main__":
    main()
