#!/usr/bin/env python3
"""Stage 2 Step 2: Freeze Mouse ESC (GSE82127, mm9 DEV Only) Translational Template.

Strictly reads ONLY mm9 DEV autosomes (`chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19`).
Builds whole-501-bp validity mask (umap k50 == 1.0 + UCSC soft-mask RepeatMasker/TRF + simpleRepeat + zero-N),
runs `corduroy.run_translational_scan` (`k_twins=8, d_min=600, d_max=2000`), and freezes:
  - `investigations/translational_positioning/results/mm9_translational_template_dev.json`
"""
from __future__ import annotations

import gzip
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

import corduroy

MM9_DEV_CHROMS = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19")
MM9_DEV_SET = set(MM9_DEV_CHROMS)

REF_DIR = REPO_ROOT / "data" / "ref"
STAGED_DIR = REPO_ROOT / "data" / "staged"
OUT_PATH = Path(__file__).resolve().parent / "results" / "mm9_translational_template_dev.json"


def _load_mm9_dev_seqs_and_masks() -> tuple[dict[str, str], dict[str, np.ndarray]]:
    t0 = time.time()
    print("[1/3] Loading mm9 DEV FASTA & soft-masking lowercase repeats...", flush=True)
    seqs: dict[str, str] = {}
    base_ok: dict[str, np.ndarray] = {}
    cur = None
    keep = False
    buf: list[str] = []
    with gzip.open(REF_DIR / "mm9_dev.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == ">":
                if cur is not None and keep:
                    s = "".join(buf)
                    raw_b = np.frombuffer(s.encode("ascii", errors="ignore"), dtype=np.uint8)
                    # Uppercase A,C,G,T only (soft-masked repeats in UCSC FASTA are lowercase a,c,g,t)
                    ok = (raw_b == ord("A")) | (raw_b == ord("C")) | (raw_b == ord("G")) | (raw_b == ord("T"))
                    seqs[cur] = s.upper()
                    base_ok[cur] = ok
                cur = line[1:].split()[0]
                keep = cur in MM9_DEV_SET
                buf = []
            elif keep:
                buf.append(line.strip())
    if cur is not None and keep:
        s = "".join(buf)
        raw_b = np.frombuffer(s.encode("ascii", errors="ignore"), dtype=np.uint8)
        ok = (raw_b == ord("A")) | (raw_b == ord("C")) | (raw_b == ord("G")) | (raw_b == ord("T"))
        seqs[cur] = s.upper()
        base_ok[cur] = ok

    print("[2/3] Applying mm9_k50.umap.bed.gz & mm9_simpleRepeat.txt.gz...", flush=True)
    umap_ok = {c: np.zeros(len(s), dtype=bool) for c, s in seqs.items()}
    with gzip.open(REF_DIR / "mm9_k50.umap.bed.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "#")):
                continue
            p = line.split("\t", 4)
            c = p[0]
            if c not in MM9_DEV_SET:
                continue
            umap_ok[c][int(p[1]) : int(p[2])] = True
    for c in MM9_DEV_CHROMS:
        base_ok[c] &= umap_ok[c]
    del umap_ok

    with gzip.open(REF_DIR / "mm9_simpleRepeat.txt.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t", 5)
            if len(p) < 4:
                continue
            c = p[1]
            if c not in MM9_DEV_SET:
                continue
            base_ok[c][int(p[2]) : int(p[3])] = False

    win501: dict[str, np.ndarray] = {}
    tot_bp = tot_valid = 0
    for c in MM9_DEV_CHROMS:
        m = base_ok[c]
        cs = np.concatenate(([0], np.cumsum(m, dtype=np.int32)))
        w147 = np.zeros(m.size, dtype=bool)
        w147[73 : m.size - 73] = (cs[147:] - cs[:-147]) == 147
        w501 = corduroy.expand_win147_to_win501(w147)
        win501[c] = w501
        tot_bp += int(m.size)
        tot_valid += int(w501.sum())
    print(f"  mm9 DEV win501 ready in {time.time() - t0:.1f}s: {tot_valid:,}/{tot_bp:,} ({100.0*tot_valid/tot_bp:.2f}%)", flush=True)
    return seqs, win501


def _load_mm9_chem_dev_dyads() -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = defaultdict(list)
    with gzip.open(STAGED_DIR / "mouse_gse82127_chem_dev_dyads.tsv.gz", "rt", encoding="ascii") as fh:
        hdr = fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            c = p[0]
            if c not in MM9_DEV_SET:
                continue
            by_c[c].append(int(p[1]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in MM9_DEV_CHROMS}


def main() -> None:
    t0 = time.time()
    seqs, win501 = _load_mm9_dev_seqs_and_masks()
    dyads = _load_mm9_chem_dev_dyads()
    print(f"[3/3] Running Corduroy translational scan on GSE82127 mm9 DEV dyads ({sum(v.size for v in dyads.values()):,} raw)...", flush=True)
    res = corduroy.run_translational_scan(
        seqs=seqs,
        events_by_c=dyads,
        win501_ok=win501,
        mask_radius=1,
        thin_bp=200,
        max_events=250_000,
        k_twins=8,
        d_min=600,
        d_max=2000,
        n_perm=1000,
        n_boot=500,
        seed=42,
    )
    q1 = res["q1"]
    q3 = res["q3"]
    print(
        f"  Matched n={res['n_matched_pairs']:,} (B={res['n_clusters']:,}, Keff={res['k_eff_mean']:.2f}) | "
        f"Q1={q1['call']} dGC_cmf={q1['delta_gc_core_minus_flank']['estimate']:+.5f} (z={q1['delta_gc_core_minus_flank']['z_score']:+.2f}, p={q1['delta_gc_core_minus_flank']['p_two_sided']:.4f}) | "
        f"dIncoh_cmf={q1['delta_incoh_core_minus_flank']['estimate']:+.3f} (z={q1['delta_incoh_core_minus_flank']['z_score']:+.2f}, p={q1['delta_incoh_core_minus_flank']['p_two_sided']:.4f}) | "
        f"pCoh_cmf={q1['p_coh_core_minus_flank']['estimate']:+.6f} (p={q1['p_coh_core_minus_flank']['p_two_sided']:.4f})",
        flush=True,
    )
    print(
        f"  Q3 shape={q3['morphology_call']} | GC dome={q3['dome_gc_inner']:+.5f}, outer={q3['outer_gc_core']:+.5f}, "
        f"trough={q3['trough_gc_linker']:+.5f}, neighbor={q3['neighbor_gc_core']:+.5f} | "
        f"Incoh dome={q3['dome_incoh_inner']:+.2f}, outer={q3['outer_incoh_core']:+.2f}, "
        f"trough={q3['trough_incoh_linker']:+.2f}, neighbor={q3['neighbor_incoh_core']:+.2f}",
        flush=True,
    )
    out = {
        "source": "Mouse ESC GSE82127 H4S47C chemical dyads (mm9 DEV autosomes only)",
        "runtime_sec": round(time.time() - t0, 2),
        "template": {
            "gc_401": res["delta_gc"],
            "poly_at_401": res["delta_poly_at"],
            "incoh_81": res["delta_p_incoh"],
            "coh_81": res["p_coh"],
        },
        "full_scan": res,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
