"""Auditor (Claude Fable) Pass 4 / CP0 read-only checks at 9d17932. Writes nothing.

Imports the builder's own functions from pilot/ and reads DEV chr22 + sample-level exposure tables only.

    python docs/audit/pass4_cp0_check.py

1. Can the G0.2 calibration arm fail? Feed the builder's evaluate_null_panel() the same overlapping
   stride-10 windows that the builder's oracle-fail arm uses as the "broken" case.
2. Where do G0.3 control windows sit relative to the validity mask, compared with centres drawn
   uniformly from valid positions (stand-in for dyads, which need only a valid centre)?
3. Which SBS28-positive samples have SBS17b = 0 in the cached exposure tables?
"""
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pilot"))

from cp0_g02_real_nulls import (  # noqa: E402
    build_chr22_valid_mask,
    evaluate_null_panel,
    extract_tiled_windows,
    load_fasta_seqs,
)

DATA = ROOT / "data"


def part1(seqs):
    print("== 1. Builder's calibration arm on OVERLAPPING stride-10 unmasked chr22 windows (first 40,000)")
    ov = extract_tiled_windows(seqs, win_len=147, stride=10, valid_masks=None)[:40000]
    res = evaluate_null_panel(ov, n_draws=3000, n_ref=6000, n_blocks_target=1000, seed_base=[2026, 12, 3, 4])
    print("  ", res)
    print("   (the builder's oracle-fail arm calls these same windows broken: FWER 0.62 / 0.32)")


def part2(seqs, mask):
    print("\n== 2. Control placement vs the validity mask on chr22 (no dyad exclusion applied; d_min = 200)")
    s = seqs["chr22"]
    L = len(s)
    ok = mask.copy()
    ok[:74] = False
    ok[L - 74:] = False
    cand = np.flatnonzero(ok)
    kept, last = [], -10**9
    for p in cand:  # same left-to-right rule as count_and_collect_controls()
        p = int(p)
        if p - last < 200 or "N" in s[p - 73:p + 74]:
            continue
        kept.append(p)
        last = p
    ctrl = np.array(kept)
    rng = np.random.default_rng([2026, 12, 3, 5])
    rnd = rng.choice(cand, size=ctrl.size, replace=False)
    csum = np.concatenate([[0], np.cumsum(~mask)])

    def report(name, c):
        left = (csum[c] - csum[c - 73]) / 73.0
        right = (csum[c + 74] - csum[c + 1]) / 73.0
        run_start = ~mask[c - 1]
        print(f"   {name:28s} n={c.size:6d}  centre is first valid base of a run: {run_start.mean():.3f}"
              f"  masked share of left 73 bp: {left.mean():.3f}  right 73 bp: {right.mean():.3f}"
              f"  windows fully valid: {np.mean((left == 0) & (right == 0)):.3f}")

    report("controls (builder rule)", ctrl)
    report("uniform valid centres", rnd)
    runs = np.diff(np.flatnonzero(np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))))[::2]
    print(f"   valid runs on chr22: n={runs.size}, median length={int(np.median(runs))} bp, share of runs < 147 bp={np.mean(runs < 147):.2f}")


def part3():
    print("\n== 3. SBS28-positive samples with SBS17b = 0 (sample-level exposure tables)")
    proj = {}
    sheet = DATA / "shared" / "pcawg" / "pcawg_sample_sheet.tsv"
    with open(sheet) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            proj[row["icgc_specimen_id"]] = row.get("dcc_project_code", "?")
    for name, path in [
        ("PCAWG", DATA / "shared" / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"),
        ("nonPCAWG", DATA / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv"),
    ]:
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
        pos = [r_ for r_ in rows if float(r_["SBS28"]) > 0]
        neg17 = [r_ for r_ in pos if float(r_["SBS17b"]) == 0]
        print(f"   {name}: SBS28>0 samples={len(pos)}, of which SBS17b=0: {len(neg17)}")
        for r_ in neg17:
            sn = r_["Sample Names"]
            print(f"      {r_.get('Cancer Types', '?'):22s} SBS28={float(r_['SBS28']):8.0f} project={proj.get(sn, 'n/a (not in PCAWG sheet)')}")


if __name__ == "__main__":
    part3()
    seqs = load_fasta_seqs(DATA / "shared" / "hg38.fa.gz", organism="human", keep_chroms={"chr22"})
    mask = build_chr22_valid_mask(len(seqs["chr22"]))
    part2(seqs, mask)
    part1(seqs)
