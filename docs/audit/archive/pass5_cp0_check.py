"""Auditor (Claude Fable) Pass 5 / CP0-fix read-only checks at 6f494e5. Writes nothing.

    python docs/audit/pass5_cp0_check.py

1. Staged DEV tables in data/staged/: hashes against the committed JSON, DEV-only chromosomes, row counts,
   minimum spacing, control distance to the nearest staged dyad, matched sets are equal-sized subsets.
2. Human chr22: whole-147-bp validity of every staged set against the mask rebuilt from the raw
   UMAP / RepeatMasker / TRF files, and GC balance of matched dyads vs matched controls.
3. Independent replicate of Steer-15 arm (b) (GC-tercile blocks, 1:1 matched) on chr22 control windows
   with fresh seeds, using the builder's own worker function.
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "pilot"))

import cp0_g02_cp1_null_calibration as cal  # noqa: E402
from cp0_g02_real_nulls import build_chr22_valid_mask  # noqa: E402
from cp0_g03_dyads_and_acf import load_fasta_with_lens  # noqa: E402
from dsp_core import DEV_SETS, whole_window_valid_mask  # noqa: E402

STAGED = ROOT / "data" / "staged"
SETS = {
    "yeast_gse36063": "yeast",
    "human_gse296340_interphase": "human",
    "mouse_gse82127_chem": "mouse",
    "mouse_gse82127_mnase": "mouse",
}
EXTRA_DYADS = ["human_gse296340_metaphase", "human_gse296340_shared", "human_gse36979_mnase"]


def all_hashes():
    out = set()

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if "sha256" in k and isinstance(v, str):
                    out.add(v)
                else:
                    walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)

    for n in ("cp0_g03_dyads_acf.json", "cp0_g03_human_somatic.json"):
        walk(json.loads((ROOT / "results" / n).read_text()))
    return out


def load(path):
    by = {}
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            c, p, _ = line.split("\t")
            by.setdefault(c, []).append(int(p))
    return {c: np.array(sorted(v), dtype=np.int64) for c, v in by.items()}


def nearest(a, b):
    i = np.searchsorted(b, a)
    left = np.where(i > 0, a - b[np.maximum(i - 1, 0)], 10**9)
    right = np.where(i < b.size, b[np.minimum(i, b.size - 1)] - a, 10**9)
    return left, right


def part1():
    print("== 1. Staged tables")
    hs = all_hashes()
    files = sorted(STAGED.glob("*.tsv.gz"))
    bad = [f.name for f in files if hashlib.sha256(f.read_bytes()).hexdigest() not in hs]
    print(f"   {len(files)} files; hashes not found in committed JSON: {bad if bad else 'none'}")
    tabs = {}
    for pre, org in SETS.items():
        d = load(STAGED / f"{pre}_dev_dyads.tsv.gz")
        c = load(STAGED / f"{pre}_dev_ctrls.tsv.gz")
        md = load(STAGED / f"{pre}_dev_matched_dyads.tsv.gz")
        mc = load(STAGED / f"{pre}_dev_matched_ctrls.tsv.gz")
        tabs[pre] = (d, c, md, mc)
        n = [sum(v.size for v in x.values()) for x in (d, c, md, mc)]
        nondev = set().union(*[set(x) for x in (d, c, md, mc)]) - set(DEV_SETS[org])
        gap = [min((np.diff(v).min() for v in x.values() if v.size > 1), default=-1) for x in (d, c, md, mc)]
        le, ri = zip(*[nearest(c[k], d[k]) for k in c if k in d])
        le, ri = np.concatenate(le), np.concatenate(ri)
        near = np.minimum(le, ri)
        sub = all(np.isin(md[k], d[k]).all() for k in md) and all(np.isin(mc[k], c[k]).all() for k in mc)
        per_chrom_eq = all(md[k].size == mc.get(k, np.empty(0)).size for k in md)
        print(f"   {pre:28s} n dyads/ctrls/m_dyads/m_ctrls = {n}  non-DEV chroms: {sorted(nondev) or 'none'}")
        print(f"   {'':28s} min spacing = {gap}  ctrl->nearest staged dyad: min={near.min()} "
              f"300-305 right={np.mean((le >= 300) & (le <= 305)):.4f} left={np.mean((ri >= 300) & (ri <= 305)):.4f}"
              f"  matched are subsets: {sub}; equal per chrom: {per_chrom_eq}")
    for pre in EXTRA_DYADS:
        d = load(STAGED / f"{pre}_dev_dyads.tsv.gz")
        gap = min(np.diff(v).min() for v in d.values() if v.size > 1)
        print(f"   {pre:28s} n dyads = {sum(v.size for v in d.values())}  non-DEV: {sorted(set(d) - set(DEV_SETS['human'])) or 'none'}  min spacing = {gap}")
    som = set()
    with gzip.open(STAGED / "human_dev_somatic.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            som.add(line.split("\t")[1])
    print(f"   human_dev_somatic chroms outside DEV: {sorted(som - set(DEV_SETS['human'])) or 'none'}")
    return tabs


def part2(tabs, seq, base):
    print("\n== 2. Human chr22: whole-147-bp validity (mask rebuilt from raw files) and GC balance")
    ok = whole_window_valid_mask(seq, base, half_w=73)
    u8 = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    gc = np.concatenate([[0], np.cumsum((u8 == ord("G")) | (u8 == ord("C")))])

    def gcf(p):
        return (gc[p + 74] - gc[p - 73]) / 147.0

    d, c, md, mc = (x["chr22"] for x in tabs["human_gse296340_interphase"])
    for name, p in [("dyads", d), ("ctrls", c), ("matched dyads", md), ("matched ctrls", mc)]:
        print(f"   interphase {name:14s} n={p.size:6d} fully valid: {ok[p].mean():.4f}  mean GC: {gcf(p).mean():.4f}")
    for pre in EXTRA_DYADS:
        p = load(STAGED / f"{pre}_dev_dyads.tsv.gz")["chr22"]
        print(f"   {pre:25s} n={p.size:6d} fully valid: {ok[p].mean():.4f}")


def part3():
    print("\n== 3. Independent replicate of arm (b) matched (GC-tercile 10-kb blocks) on chr22, fresh seeds")
    pool = cal._extract_dev_control_pool(["chr22"], d_min=200)
    order = np.argsort(pool["mb"], kind="mergesort")
    um, st, cnt = np.unique(pool["mb"][order], return_index=True, return_counts=True)
    keep = cnt >= 5
    um, st, cnt = um[keep], st[keep], cnt[keep]
    idx = {int(b): order[s:s + n] for b, s, n in zip(um, st, cnt)}
    g = np.array([pool["feat"][idx[int(b)], 0].mean() for b in um])
    top, bot = um[g >= np.percentile(g, 66.667)], um[g <= np.percentile(g, 33.333)]
    cal._init_worker({**pool, "top_blocks": top, "bot_blocks": bot, "mb_to_idx": idx})
    for tag, dm in [("unmatched", False), ("matched", True)]:
        reps = cal._run_arm_b_batch([(100000 + r, 150, dm) for r in range(600)])
        s = cal._summarize_reps(reps)
        print(f"   {tag:9s} n_reps={s['n_reps']} n/side={s['median_n_per_side']} blocks: top={top.size} bot={bot.size}  "
              f"FWER one-sided S1={s['fwer_S1_one_sided']} S_cross={s['fwer_Scross_one_sided']}  "
              f"two-sided S1={s['fwer_S1_two_sided']} S_cross={s['fwer_Scross_two_sided']}  "
              f"boot CI excl 0: S1={s['boot_ci95_excl_zero_S1']} S_cross={s['boot_ci95_excl_zero_Scross']}")


if __name__ == "__main__":
    tabs = part1()
    seqs, _ = load_fasta_with_lens(ROOT / "data" / "shared" / "hg38.fa.gz", "human", {"chr22"})
    base = build_chr22_valid_mask(len(seqs["chr22"]))
    part2(tabs, seqs["chr22"], base)
    del seqs
    part3()
