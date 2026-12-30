#!/usr/bin/env python3
"""SANDBOX v0.5c — Track 4d High-N Human Germline Chromatin Phasing (1000G NYGC 30x Phased DEV chr19+chr22).

Because the NYGC 3,202-sample phased VCFs exclude unphasable AC=1 singletons and start at AC=2,
this script evaluates:
  1. Germline_1000G_Rare_AC2_5_CpG     (AC in [2, 5], AF < 0.0008 — youngest human germline CpG>TpG!)
  2. Germline_1000G_Rare_AC2_5_nonCpG  (AC in [2, 5], AF < 0.0008 — youngest non-CpG germline SNVs!)
  3. Germline_1000G_Common_AF5pct_CpG  (AF >= 0.05 — ancient standing CpG>TpG polymorphisms)
  4. Germline_1000G_Common_AF5pct_nonCpG (AF >= 0.05 — ancient standing non-CpG polymorphisms)

Uses 100% human-map-free mouse GSE82127 universal template (M=5 bp and M=10 bp) in A1, and
blind GSE296340 (-1 bp) HeLa chemical dyads (4-mer conditioned) in A2.
STRICT INVARIANT: is_held_out("human", c) is line 1 of every loop; VAL_DEV & VAULT_FINAL sealed.

Writes:
  - results/sandbox_v05c_germline_1kgp.json
"""
from __future__ import annotations

import gzip
import json
import time
from pathlib import Path
import numpy as np

from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import DEV_SETS
from sandbox_phase_mc import ExactOEShiftNullCache, filter_dyads_whole_window, is_held_out
from sandbox_v03_retroviral_causal import (
    fit_universal_mouse_templates,
    precompute_dyad_4mer_and_ttaa,
    run_a2_integration_overlay,
)
from sandbox_v05_damage_dsb_cfdna_germline import (
    filter_and_thin_dev,
    run_a1_generic_mc,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
T4_DIR = DATA_DIR / "tracks" / "track4"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"


def load_1000g_rare_and_common(vcf_paths: list[Path], hg38_dev: dict[str, str]) -> dict[str, dict[str, np.ndarray]]:
    dev_set = set(DEV_SETS["human"])
    buckets = ("Rare_AC2_5_CpG", "Rare_AC2_5_nonCpG", "Common_AF5pct_CpG", "Common_AF5pct_nonCpG")
    out: dict[str, dict[str, list[int]]] = {b: {c: [] for c in dev_set} for b in buckets}
    for vp in vcf_paths:
        with gzip.open(vp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                p = line.split("\t", 8)
                c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c not in dev_set or p[6] not in ("PASS", "."):
                    continue
                ref, alt = p[3], p[4]
                if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                    continue
                info = p[7]
                # Fast AC & AF parse from leading fields (AC=..;AF=..;)
                ac = -1
                af = -1.0
                for tok in info.split(";", 4):
                    if tok.startswith("AC="):
                        try:
                            ac = int(tok[3:])
                        except ValueError:
                            ac = -1
                    elif tok.startswith("AF="):
                        try:
                            af = float(tok[3:])
                        except ValueError:
                            af = -1.0
                is_rare = (2 <= ac <= 5)
                is_comm = (af >= 0.05)
                if not (is_rare or is_comm):
                    continue
                pos0 = int(p[1]) - 1
                s_c = hg38_dev[c]
                if pos0 < 2 or pos0 >= len(s_c) - 2:
                    continue
                is_cpg = (ref == "C" and alt == "T" and s_c[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s_c[pos0 - 1] == "C")
                if is_rare:
                    out["Rare_AC2_5_CpG" if is_cpg else "Rare_AC2_5_nonCpG"][c].append(pos0)
                else:
                    out["Common_AF5pct_CpG" if is_cpg else "Common_AF5pct_nonCpG"][c].append(pos0)
    return {b: {c: np.array(v, dtype=np.int64) for c, v in d.items()} for b, d in out.items()}


def main() -> None:
    t0 = time.time()
    print("1. Fitting universal MOUSE DEV templates (M=5 bp, M=10 bp)...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((5.0, 10.0))

    print("2. Loading hg38 DEV sequences, masks, and HeLa dyads...", flush=True)
    dev_h = set(DEV_SETS["human"])
    sub_chroms = {"chr19", "chr22"}
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_h)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_h = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_h},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_h = build_whole_window_masks({c: hg38_dev[c] for c in sub_chroms}, {c: base_h[c] for c in sub_chroms})
    for c in dev_h:
        if c not in win_h:
            win_h[c] = np.empty(0, dtype=np.bool_)
    dy_h_all = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy_h_sub = {c: (dy_h_all[c] if c in sub_chroms else np.empty(0, dtype=np.int64)) for c in dev_h}
    dy_h, dy_mask_meta = filter_dyads_whole_window(dy_h_sub, win_h, organism="human")
    m4_int_h, m4_half_h, m_ttaa_h = precompute_dyad_4mer_and_ttaa(hg38_dev, dy_h)
    shift_cache_g = ExactOEShiftNullCache(hg38_dev, dy_h, organism="human", k_mer=4, is_half=False, k_shifts=16, block_bp=1_000_000, seed=6650)

    print("3. Streaming 1000G NYGC 30x DEV chr19 + chr22 VCFs...", flush=True)
    raw = load_1000g_rare_and_common([T4_DIR / "1kGP_chr19.vcf.gz", T4_DIR / "1kGP_chr22.vcf.gz"], hg38_dev)

    arms_out = {}
    n_a1_cells = 16  # 4 arms x 2 masks x 2 channels (Steer 27 multiple-testing denominator)
    for bi, bname in enumerate(("Rare_AC2_5_CpG", "Rare_AC2_5_nonCpG", "Common_AF5pct_CpG", "Common_AF5pct_nonCpG")):
        pos_by_c, cnts = filter_and_thin_dev(raw[bname], "human", hg38_dev, win_h, None, seed=6600 + bi)
        a1_m5 = run_a1_generic_mc(bname + "_M5", "human", pos_by_c, False, 5.0, hg38_dev, win_h, mouse_tmpls[5.0], match_dinuc_at_center=True, seed=6700 + bi)
        a1_m10 = run_a1_generic_mc(bname + "_M10", "human", pos_by_c, False, 10.0, hg38_dev, win_h, mouse_tmpls[10.0], match_dinuc_at_center=True, seed=6800 + bi)
        for d_m in (a1_m5, a1_m10):
            for ch in ("WW-SS", "rank12"):
                if ch in d_m:
                    d_m[ch]["p_bonf_16cells"] = round(min(1.0, d_m[ch]["p_FWER_mb_flip_1000"] * n_a1_cells), 5)
        phi_p = a1_m5.get("rank12", {}).get("phi_pred_rate_deg", None)
        a2, _ = run_a2_integration_overlay(bname, pos_by_c, False, False, hg38_dev, dy_h, m4_int_h, m4_half_h, m_ttaa_h, phi_p, seed=6900 + bi, shift_cache=shift_cache_g, a1_mask_M_bp=5.0)
        arms_out[bname] = {"counts": cnts, "A1_M5": a1_m5, "A1_M10": a1_m10, "A2_HeLa_chem": a2}
        ww5, mc5 = a1_m5.get("WW-SS", {}), a1_m5.get("rank12", {})
        mc10 = a1_m10.get("rank12", {})
        print(
            f"   [1000G_{bname:20s}] N_thin={cnts['n_thinned_200bp']:7,d} | "
            f"A1 M5 z(WW={ww5.get('snr_z_f0',0):4.1f}, MC={mc5.get('snr_z_f0',0):4.1f}, Rnb={mc5.get('R_nb',0):4.1f}, p={mc5.get('p_FWER_mb_flip_1000',1):.3f}, pB={mc5.get('p_bonf_16cells',1):.3f}) φ5={mc5.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"M10 z_MC={mc10.get('snr_z_f0',0):4.1f} (pB={mc10.get('p_bonf_16cells',1):.3f}) | "
            f"A2 n={a2.get('n_in_window',0):6,d} R_nb={a2.get('R_nb_S1_mut',0):5.1f} p={a2.get('p_FWER_shift_1000',1):.3f} φ={a2.get('phi_rate_deg',0):+6.1f}°",
            flush=True,
        )

    out_obj = {
        "experiment": "SANDBOX_v05c_Track4d_1000G_Germline_Rare_vs_Common",
        "split": "DEV_ONLY (chr19 + chr22; VAL_DEV and VAULT_FINAL sealed; unique non-repeat whole-147bp DNA only)",
        "n_a1_cells_tested": n_a1_cells,
        "dyad_whole147_mask_counts": dy_mask_meta,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
    }
    out_json = RES_DIR / "sandbox_v05c_germline_1kgp.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
