#!/usr/bin/env python3
"""Verify exact candidate fixes for Steers 51d, 52b, 53c, 54b on DEV before editing Rust."""
from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks, load_track1_somatic

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    win501_hg38 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    idx = corduroy.TranslationalIndex(hg38_seqs, win501_hg38)
    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    valid_sites = {c: np.flatnonzero(win501_hg38[c]).astype(np.int64) for c in HG38_DEV_CHROMS}
    chrom_counts = np.array([valid_sites[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    chrom_probs = chrom_counts / chrom_counts.sum()
    rng = np.random.default_rng(777)

    # 1. Test band=[250, 2000] vs [300, 1500] vs [600, 2000] at N=70,000 (40 reps DEV)
    print("=== [1] z_gc mean/FPR at N=70,000 DEV across twin bands ===", flush=True)
    for d_min, d_max in [(600, 2000), (250, 2000), (200, 1500)]:
        z_gc, z_inc, p_gc, p_inc, p_coh = [], [], [], [], []
        for r in range(30):
            draws = rng.multinomial(70_000, chrom_probs)
            ev = {c: np.sort(rng.choice(valid_sites[c], size=int(draws[ci]), replace=False)) for ci, c in enumerate(HG38_DEV_CHROMS)}
            sc = idx.scan(ev, template=tmpl, mask_radius=1, thin_bp=200, k_twins=8, d_min=d_min, d_max=d_max, n_perm=99, n_boot=20, seed=1000 + r)
            q1 = sc["q1"]
            z_gc.append(q1["delta_gc_core_minus_flank"]["z_score"])
            z_inc.append(q1["delta_incoh_core_minus_flank"]["z_score"])
            p_gc.append(q1["delta_gc_core_minus_flank"]["p_two_sided"])
            p_inc.append(q1["delta_incoh_core_minus_flank"]["p_two_sided"])
            p_coh.append(q1["p_coh_core_minus_flank"]["p_two_sided"])
        print(
            f"  band=[{d_min:3d},{d_max:4d}] N=70k (30r): "
            f"z_gc mean={np.mean(z_gc):+.3f} (se={np.std(z_gc)/np.sqrt(30):.3f}) fpr_gc={np.mean(np.array(p_gc)<=0.05):.3f} | "
            f"z_inc mean={np.mean(z_inc):+.3f} fpr_inc={np.mean(np.array(p_inc)<=0.05):.3f} fpr_pcoh={np.mean(np.array(p_coh)<=0.05):.3f}",
            flush=True,
        )

    # 2. Also test why Q4 s_coh failed vs s_coh_complex on planted SHL
    # Notice stft_coh is p_coh(x), and template has coh_81 (which is p_coh, always >=0).
    # What about strand-oriented or complex interference? Let's check p_coh(x) shape on +-36.5 and +-70!
    print("\n=== [2] Check XR-seq vs SBS17b vs GSE296340 147-bp composition vs q_147 ===", flush=True)
    # Build quick helper extracting 147-bp [GC, polyAT] of random events vs XR-seq vs SBS17b using Python on chr19+chr22
    xr = np.load(STAGE2B_CACHE / "xrseq_gse67941_dev.npz")
    s17 = load_track1_somatic("DEV", hg38_seqs, win147_ok)["SBS17b"][0]
    dyad_path = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
    dy_p = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(dyad_path, "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] in dy_p:
                dy_p[p[0]].append(int(p[1]))
    dy_arr = {c: np.sort(np.asarray(dy_p[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}

    for label, pos_d, st_d in [
        ("XRseq_CSB_m12", {c: xr[f"XRseq_CSB_GGNER__{c}__p"] for c in HG38_DEV_CHROMS}, {c: xr[f"XRseq_CSB_GGNER__{c}__s"] for c in HG38_DEV_CHROMS}),
        ("XRseq_CSB_m1", {c: xr[f"XRseq_CSB_GGNER__{c}__p"] for c in HG38_DEV_CHROMS}, {c: xr[f"XRseq_CSB_GGNER__{c}__s"] for c in HG38_DEV_CHROMS}),
        ("SBS17b_m6", s17, None),
        ("GSE296340_m1", dy_arr, None),
    ]:
        mr = 12 if "m12" in label else (6 if "m6" in label else 1)
        dec = idx.decompose(pos_d, strands_by_c=st_d, mask_radius=mr, thin_bp=200, max_events=50_000, k_twins=8, d_min=250, d_max=2000, n_perm=99, n_perm_spatial=99, seed=42)
        rc = dec["rot_cancellation"]
        print(f"  {label:16s} band=[250,2000]: incoh_q={rc['incoh_q_mean']:+.4f} (SE={rc['incoh_q_se']:.4f}, z={rc['incoh_q_z']:+.2f}) | coh_z={rc['coh_z']:+.1f}", flush=True)

    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
