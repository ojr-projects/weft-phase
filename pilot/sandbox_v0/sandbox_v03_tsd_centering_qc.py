#!/usr/bin/env python3
"""SANDBOX v0.3 — Committed Track 2 TSD-Centering QC & Offset Scan (-3 to +3 bp, Strand-Split) (Steer 25).

Verifies exact integration target-site duplication (TSD) symmetry centering on human DEV chr1 across
all Track 2 retroviral & transposon arms (PFV WT, PFV Naked, SimianFV, HIV-1 293T/U2OS/HeLa, MLV K562,
piggyBat WT & Mutant):
  - Scans integer/half-integer candidate center offsets delta in {-3.0, -2.5, ..., +3.0} bp
  - Computes Watson-Crick palindrome correlation r_WC(delta) between base frequencies at [-10..-1] and
    reverse-complement frequencies at [+1..+10] around the candidate center (both pooled AND strand-split
    '+' vs '-' where BED strand is present!)
  - Confirms our chosen center_mode maximizes palindrome symmetry and reports strand-split consistency.

STRICT INVARIANT: is_held_out("human", c) is line 1 of every parser loop; DEV chr1 ONLY!

Writes:
  - results/sandbox_v03_tsd_centering_qc.json
"""
from __future__ import annotations

import gzip
import json
import time
from pathlib import Path
import numpy as np

from cp0_g03_human_somatic_and_splits import load_hg_autosomes
from dsp_core import _BASE_LUT as BASE_ENC
from sandbox_phase_mc import is_held_out
from sandbox_v01_pancancer_atlas import FastChainLiftOver

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
T2_DIR = DATA_DIR / "tracks" / "track2_integrations"
RES_DIR = REPO_ROOT / "results"


def _palindrome_r(seq_bytes: np.ndarray, centers: np.ndarray, is_half: bool, half_w: int = 10) -> float:
    """Pearson correlation between base-composition matrix (4, half_w) left of center vs
    reverse-complement matrix right of center. Exact 1.0 for a perfect palindrome centered at center!
    """
    if centers.size < 100:
        return 0.0
    L = seq_bytes.size
    centers = centers[(centers >= half_w + 5) & (centers < L - half_w - 5)]
    if centers.size > 40000:
        centers = centers[:40000]
    if centers.size < 100:
        return 0.0
    # Left offsets: for integer center c -> c - half_w .. c - 1; right -> c + 1 .. c + half_w
    # For half-integer center c + 0.5 -> left: c - half_w + 1 .. c; right: c + 1 .. c + half_w
    l_offs = np.arange(-half_w + (1 if is_half else 0), 1 if is_half else 0, dtype=np.int64)
    r_offs = np.arange(1, half_w + 1, dtype=np.int64)
    left_mat = np.zeros((4, half_w), dtype=np.float64)
    right_rc = np.zeros((4, half_w), dtype=np.float64)
    for j in range(half_w):
        bl = BASE_ENC[seq_bytes[centers + l_offs[j]]]
        br = BASE_ENC[seq_bytes[centers + r_offs[half_w - 1 - j]]]
        for b in range(4):
            left_mat[b, j] = float(np.mean(bl == b))
            right_rc[b, j] = float(np.mean(br == (3 - b)))
    lv = left_mat.ravel()
    rv = right_rc.ravel()
    if np.std(lv) < 1e-12 or np.std(rv) < 1e-12:
        return 0.0
    return float(np.corrcoef(lv, rv)[0, 1])


def _load_chr1_raw(files: list[Path], build: str, cmode: str, lo: FastChainLiftOver) -> tuple[np.ndarray, np.ndarray]:
    """Load unique DEV chr1 positions & strands (+1 / -1) under the registered center_mode."""
    pos_s = []
    st_s = []
    seen = set()
    for fp in files:
        opener = gzip.open if fp.name.endswith(".gz") else open
        with opener(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if not line or line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c != "chr1":
                    continue
                s = int(p[1])
                st = 1 if (len(p) < 6 or p[5] != "-") else -1
                if cmode == "pfv_2bp":
                    pos = s
                elif cmode == "hiv_1bp":
                    pos = s
                elif cmode == "mlv_4bp":
                    pos = s + 1
                elif cmode == "pbat_ttaa":
                    pos = (s - 2) if st == 1 else (s + 1)
                else:
                    raise ValueError(cmode)
                if pos not in seen:
                    seen.add(pos)
                    pos_s.append(pos)
                    st_s.append(st)
    pos_a = np.array(pos_s, dtype=np.int64)
    st_a = np.array(st_s, dtype=np.int8)
    if build == "hg19" and pos_a.size:
        ok, q_ci, q_pos = lo.lift_batch("chr1", pos_a)
        c1_i = lo.c_to_i["chr1"]
        keep = ok & (q_ci == c1_i)
        pos_a, st_a = q_pos[keep], st_a[keep]
    return pos_a, st_a


def main() -> None:
    t0 = time.time()
    hg38_c1, _ = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms={"chr1"})
    sb1 = np.frombuffer(hg38_c1["chr1"].encode("ascii"), dtype=np.uint8)
    lo = FastChainLiftOver(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", {"chr1"})

    specs = [
        ("PFV_Cellular_WT_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp", True),
        ("PFV_InVitro_NakedDNA_hg38", [T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", True),
        ("SimianFV_Cellular_WT_hg38", [T2_DIR / "gse97973" / "GSM2584481_SimianFV_2comp_WT_combined_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", True),
        ("HIV1_HeLa_All_Matched", sorted((T2_DIR / "gse264150").glob("GSM*_HeLa_*.bed.gz")), "hg19", "hiv_1bp", False),
        ("HIV1_293T_WT", [T2_DIR / "gse279615" / f for f in ("GSM8576907_1.bed.gz", "GSM8576908_2.bed.gz", "GSM8576911_5.bed.gz", "GSM8576912_6.bed.gz")], "hg19", "hiv_1bp", False),
        ("HIV1_U2OS_WT", sorted((T2_DIR / "gse264150").glob("GSM*_U2OS_NT_*.bed.gz")), "hg19", "hiv_1bp", False),
        ("MLV_K562_WT", [T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp", True),
        ("piggyBat_WT_HCT116_hg38", sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_LERE_*.bed.gz")), "hg38", "pbat_ttaa", True),
        ("piggyBat_Mut_HCT116_hg38", sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_mut_*.bed.gz")), "hg38", "pbat_ttaa", True),
    ]

    # Scan relative half-bp offsets delta in [-3.0, +3.0] around registered center!
    deltas = [round(x * 0.5, 1) for x in range(-6, 7)]
    out = {}
    for name, files, build, cmode, reg_half in specs:
        pos_a, st_a = _load_chr1_raw(files, build, cmode, lo)
        base_shift = 0.5 if reg_half else 0.0
        scan_all, scan_pos, scan_neg = {}, {}, {}
        for d in deltas:
            tot = base_shift + d
            cand_half = (abs(tot - round(tot)) > 0.25)
            int_shift = int(np.floor(tot))
            p_sh = pos_a + int_shift
            scan_all[f"{d:+.1f}"] = round(_palindrome_r(sb1, p_sh, cand_half), 4)
            p_plus = p_sh[st_a > 0]
            p_minus = p_sh[st_a < 0]
            if p_plus.size >= 100:
                scan_pos[f"{d:+.1f}"] = round(_palindrome_r(sb1, p_plus, cand_half), 4)
            if p_minus.size >= 100:
                scan_neg[f"{d:+.1f}"] = round(_palindrome_r(sb1, p_minus, cand_half), 4)
        best_d = max(scan_all.items(), key=lambda kv: kv[1])
        out[name] = {
            "n_chr1_sites": int(pos_a.size),
            "n_plus": int(np.sum(st_a > 0)),
            "n_minus": int(np.sum(st_a < 0)),
            "registered_is_half": reg_half,
            "r_at_registered_0p0": scan_all["+0.0"],
            "best_delta_bp": best_d[0],
            "best_r": best_d[1],
            "offset_scan_pooled": scan_all,
            "offset_scan_plus_strand": scan_pos,
            "offset_scan_minus_strand": scan_neg,
        }
        print(f"  [{name:26s}] n_chr1={pos_a.size:7,d} (+:{np.sum(st_a>0):6,d} -:{np.sum(st_a<0):6,d}) | r(0.0)={scan_all['+0.0']:.4f} | best={best_d[0]} (r={best_d[1]:.4f})", flush=True)

    res_obj = {
        "experiment": "SANDBOX_v03_Track2_TSD_Centering_QC_Offset_Scan",
        "split": "DEV_chr1_ONLY (VAL_DEV and VAULT_FINAL sealed)",
        "runtime_sec": round(time.time() - t0, 1),
        "arms": out,
    }
    out_p = RES_DIR / "sandbox_v03_tsd_centering_qc.json"
    out_p.write_text(json.dumps(res_obj, indent=2) + "\n")
    print(f"Wrote {out_p}", flush=True)


if __name__ == "__main__":
    main()
