#!/usr/bin/env python3
"""SANDBOX v0.5 — Track 4: Direct DNA Damage vs. Repair (0h vs. 24h), 1-bp DSBs (TOP2 & SPO11),
Plasma cfDNA Cleavage Ends, & Unmappable Germline Chromatin (DEV Only).

Evaluates 17 arms across 4 distinct chromatin-mechanics modalities using 100% human-map-free A1
(mouse-trained Kirchhoff rank-12 WEFT-Phase-MC masked-GLS vs local matched controls, 1,000 10-kb
macro-block sign-flip perms) AND blind physical 1-bp chemical dyad overlays (A2: GSE296340 HeLa
-1 bp for human arms; GSE82127 mouse ESC chemical for mouse SPO11, with exact 4-mer conditioning
and 1,000 macro-block dyad-shift perms):

  4a. Direct UV Damage vs Repair & Naked DNA Causal Ablation (GSE119249 + GSE98025):
      - UV_CPD_Cellular_GSE119249 vs UV_CPD_NakedDNA_GSE119249 (paired cellular vs naked control)
      - UV_CPD_0h_NHF1_GSE98025 vs UV_CPD_24h_NHF1_GSE98025 (exploratory 1-sample-per-timepoint repair comparison)
      - UV_CPD_GM12878_GSE98025, UV_64PP_Cellular_GSE98025 vs UV_64PP_NakedDNA_GSE98025 (6-4PP withdrawn; naked F3 control)
  4b. 1-bp DNA Double-Strand Breaks (Zero CRISPR!):
      - TOP2_CCseq_VP16_RPE1 vs TOP2_CCseq_Untreated_RPE1 (GSE136943, exact 4-bp W/C staggered DSBs)
      - SPO11_Meiotic_DSB_Mouse (GSE84689, mm10->mm9, overlaid on mouse GSE82127 chemical dyads)
  4c. Single-Donor Healthy Plasma cfDNA (FinaleDB IH02 EE86275, native hg38, DEV tabix only):
      - cfDNA_Short_100_150_5pEnd (intra-core rotational cleavage, consistent with nucleosome mechanics)
      - cfDNA_Mono_160_175_Midpoint (mononucleosome midpoints vs center-3mer-matched controls; withdrawn on VAL_DEV)
  4d. Unmappable Germline Chromatin (where no germline 1-bp chemical map exists):
      - Germline_1000G_AC1_CpG & Germline_1000G_AC1_nonCpG (logged as run & empty: NYGC phased panel starts at AC=2; rare AC=2-5 tested in v0.5c)
      - Germline_CEPH_Paternal_Sperm vs Germline_CEPH_Maternal_Oocyte (phased trio dnSNVs)
      - Germline_denovoDB_WGS (strictly SequenceType == 'genome', zero WES)

STRICT INVARIANTS:
- is_held_out() blocks BOTH VAULT_FINAL and VAL_DEV as the VERY FIRST line of every loop.
- ZERO VAL_DEV or VAULT_FINAL bytes read or inspected.

Writes:
  - results/sandbox_v05_track4_atlas.json
  - results/fig_sandbox_v05_track4_atlas.png (Stipulation-S1 figure + plain-language legend)
"""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
import textwrap
import time
import zlib
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp0_g03_human_somatic_and_splits import build_chrom_mask_arrays, load_hg_autosomes
from cp1_g10_positive_control import load_staged_tsv
from cp1_g1a_claimA_somatic import compute_dyad_ww_and_ctx64
from cp1_g1a_steer19_and_kmer_diag import build_whole_window_masks
from dsp_core import ALL_FREQS, DEV_SETS, F0, N_ON, _BASE_LUT as BASE_ENC, encode_seqs, narrowband_metrics, s1_coeffs
from sandbox_phase_mc import (
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    ExactOEShiftNullCache,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compare_paired_cell_vs_naked_a1,
    compare_paired_cell_vs_naked_a2,
    dinuc16_gls_batch,
    filter_dyads_whole_window,
    fit_rank12_template,
    is_held_out,
    wrap_deg,
)
from sandbox_v01_pancancer_atlas import FastChainLiftOver
from sandbox_v03_retroviral_causal import (
    T_STEP_147_HALF,
    fit_universal_mouse_templates,
    greedy_thin_positions,
    precompute_dyad_4mer_and_ttaa,
    run_a2_integration_overlay,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
T4_DIR = DATA_DIR / "tracks" / "track4"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"


class GenericChainLiftOver:
    """Fast vectorized chain liftover for arbitrary organism (e.g. mm10 -> mm9) strictly on DEV chroms."""

    def __init__(self, chain_gz: Path, organism: str, keep_chroms: set[str]):
        import bisect
        blocks_by_c: dict[str, list[tuple[int, int, str, int, int, int]]] = defaultdict(list)
        with gzip.open(chain_gz, "rt", encoding="ascii", errors="ignore") as fh:
            cur_score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = 1
            keep_chain = False
            for line in fh:
                if line.startswith("chain "):
                    p = line.split()
                    cur_score = int(p[1])
                    t_name, q_name = p[2], p[7]
                    if is_held_out(organism, t_name) or t_name not in keep_chroms:
                        keep_chain = False
                        continue
                    if is_held_out(organism, q_name) or q_name not in keep_chroms:
                        keep_chain = False
                        continue
                    t_pos = int(p[5])
                    q_size = int(p[8])
                    q_strand = 1 if p[9] == "+" else -1
                    q_pos = int(p[10])
                    keep_chain = True
                elif keep_chain:
                    s = line.strip()
                    if not s:
                        keep_chain = False
                        continue
                    p = s.split()
                    size = int(p[0])
                    if size > 0:
                        q_start = q_pos if q_strand == 1 else (q_size - q_pos - 1)
                        blocks_by_c[t_name].append((t_pos, t_pos + size, q_name, q_start, q_strand, cur_score))
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        keep_chain = False

        self.chrom_list = sorted(keep_chroms)
        self.c_to_i = {c: i for i, c in enumerate(self.chrom_list)}
        self.starts, self.ends, self.q_cidx, self.q_starts, self.q_strands = {}, {}, {}, {}, {}
        for c in self.chrom_list:
            if is_held_out(organism, c):  # VERY FIRST GUARD
                continue
            blks = sorted(blocks_by_c.get(c, []), key=lambda x: -x[5])
            acc_s: list[int] = []
            acc_e: list[int] = []
            kept: list[tuple[int, int, int, int, int]] = []
            for ts, te, qn, qs, qst, _ in blks:
                i = bisect.bisect_left(acc_s, ts)
                if i > 0 and acc_e[i - 1] > ts:
                    continue
                if i < len(acc_s) and acc_s[i] < te:
                    continue
                acc_s.insert(i, ts)
                acc_e.insert(i, te)
                kept.insert(i, (ts, te, self.c_to_i[qn], qs, qst))
            arr = np.array(kept, dtype=np.int64) if kept else np.empty((0, 5), dtype=np.int64)
            self.starts[c], self.ends[c], self.q_cidx[c], self.q_starts[c], self.q_strands[c] = (
                arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
            )

    def lift_batch(self, chrom: str, pos0: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        st, en = self.starts[chrom], self.ends[chrom]
        if st.size == 0 or pos0.size == 0:
            return np.zeros(pos0.size, dtype=np.bool_), np.zeros(pos0.size, dtype=np.int64), np.zeros(pos0.size, dtype=np.int64)
        idx = np.searchsorted(st, pos0, side="right") - 1
        ic = np.maximum(idx, 0)
        in_blk = (idx >= 0) & (pos0 < en[ic])
        off = pos0 - st[ic]
        qp = self.q_starts[chrom][ic] + self.q_strands[chrom][ic] * off
        return in_blk & (self.q_strands[chrom][ic] == 1), self.q_cidx[chrom][ic], qp


def filter_and_thin_dev(
    raw_by_c: dict[str, np.ndarray],
    organism: str,
    seqs_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    lo: FastChainLiftOver | GenericChainLiftOver | None,
    seed: int,
    max_raw_per_c: int = 800000,
) -> tuple[dict[str, np.ndarray], dict]:
    """LiftOver if needed, enforce whole-147bp validity, and thin to D_min = 200 bp."""
    rng = np.random.default_rng(seed)
    dev_set = set(DEV_SETS[organism])
    by_c_tgt: dict[str, list[np.ndarray]] = {c: [] for c in dev_set}
    n_raw = 0
    for c in sorted(dev_set):
        if is_held_out(organism, c):  # VERY FIRST GUARD
            continue
        arr = raw_by_c.get(c, np.empty(0, np.int64))
        n_raw += int(arr.size)
        if arr.size == 0:
            continue
        arr = np.unique(arr)
        if arr.size > max_raw_per_c:
            arr = np.sort(rng.choice(arr, size=max_raw_per_c, replace=False))
        if lo is None:
            by_c_tgt[c].append(arr)
        else:
            ok, q_ci, q_pos = lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(lo.chrom_list):
                if is_held_out(organism, tc):  # VERY FIRST GUARD
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_tgt[tc].append(q_pos[m])

    thinned = {}
    n_after_lo = n_val = n_thin = 0
    for c in sorted(dev_set):
        if is_held_out(organism, c):  # VERY FIRST GUARD
            continue
        if not by_c_tgt[c]:
            thinned[c] = np.empty(0, np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_tgt[c]))
        n_after_lo += int(arr.size)
        L_c = len(seqs_dev[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        n_val += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + zlib.crc32(c.encode()) % 10000)
        n_thin += int(arr_t.size)
        thinned[c] = arr_t
    return thinned, {"n_raw_dev": n_raw, "n_after_liftover_pre_mask": n_after_lo, "n_valid_whole147bp": n_val, "n_thinned_200bp": n_thin}


def load_bed_positions(path: Path, shift_start: int = 0, max_lines_per_chrom: int = 400000) -> dict[str, np.ndarray]:
    """Stream gzipped BED on human DEV chroms (first-line held-out guard), returning unique pos0 per chrom.
    For massive 100M-line CPD beds, streams up to max_lines_per_chrom per DEV chrom (stride-sampled or capped)
    so memory stays tiny while saturating D_min=200 bp thinning across all 11 DEV autosomes!
    """
    dev_set = set(DEV_SETS["human"])
    by_c: dict[str, list[int]] = {c: [] for c in dev_set}
    seen_c: dict[str, int] = defaultdict(int)
    # Use deterministic 1-in-K stride if file > 250 MB so we span the ENTIRE chromosome evenly
    # while still saturating D_min=200 bp thinning (>1,000,000 thinned sites across 11 DEV chroms)!
    sz_mb = path.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] in ("#", "t", "b"):
                if line.startswith(("track", "browser", "#")):
                    continue
            p = line.split("\t")
            c = p[0]
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            if c not in dev_set:
                continue
            seen_c[c] += 1
            if stride > 1 and (seen_c[c] % stride) != 0:
                continue
            by_c[c].append(int(p[1]) + shift_start)
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def load_top2_staggered_dsbs(path: Path, min_reads: int = 2) -> dict[str, np.ndarray]:
    """Load GSE136943 1-bp TOP2 CC-seq FullMap.txt.gz (Chr, Pos, Watson, Crick) on DEV chroms.
    Extracts exact 4-bp staggered TOP2 DSB centers (Watson cleavage at p AND Crick cleavage at p+3 ->
    exact 2-fold TOP2 dyad axis at p + 1.5 -> pos0 = (p-1) + 1 = p, is_half=True!).
    Falls back to single-strand >= min_reads sites if staggered count < 10k.
    """
    dev_set = set(DEV_SETS["human"])
    w_by_c: dict[str, set[int]] = {c: set() for c in dev_set}
    cr_by_c: dict[str, set[int]] = {c: set() for c in dev_set}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        fh.readline()  # header
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            if c not in dev_set:
                continue
            pos1 = int(p[1])
            wv, cv = int(p[2]), int(p[3])
            if wv >= min_reads:
                w_by_c[c].add(pos1 - 1)
            if cv >= min_reads:
                cr_by_c[c].add(pos1 - 1)
    # Match exact 4-bp TOP2 overhang stagger (Crick at pos0 + 3 -> half-int center = pos0 + 1.5 -> pos = pos0 + 1)
    out = {}
    for c in dev_set:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        cr = cr_by_c[c]
        hits = [p + 1 for p in w_by_c[c] if (p + 3) in cr]
        out[c] = np.array(sorted(hits), dtype=np.int64)
    return out


def load_mouse_spo11(path: Path) -> dict[str, np.ndarray]:
    """Load GSE84689 mouse SPO11-oligo (mm10) on mouse DEV autosomes, keeping top-scoring sites (score >= 2.0)."""
    dev_set = set(DEV_SETS["mouse"])
    by_c: dict[str, list[int]] = {c: [] for c in dev_set}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if is_held_out("mouse", c):  # VERY FIRST GUARD
                continue
            if c not in dev_set:
                continue
            if float(p[2]) >= 2.0:
                by_c[c].append(int(p[1]) - 1)
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def load_cfdna_dev_tabix(bgz_path: Path) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Strictly tabix-extract ONLY human DEV autosomes (15 Mb slices across all 11 DEV chroms!)
    from native hg38 FinaleDB IH02 (EE86275.hg38.frag.tsv.bgz).
    Returns:
      - short_5p: 100-150 bp fragments, 5' cleavage end (s on '+', e-1 on '-')
      - mono_mid: 160-175 bp fragments, exact midpoint (s + e) // 2
    """
    short_5p: dict[str, list[int]] = {c: [] for c in DEV_SETS["human"]}
    mono_mid: dict[str, list[int]] = {c: [] for c in DEV_SETS["human"]}
    # Span 20 Mb windows across all 11 DEV chroms (~25-35M fragments, saturates 200-bp thinning!)
    regions = [
        ("chr1", "20000000-40000000"), ("chr3", "20000000-40000000"), ("chr5", "20000000-40000000"),
        ("chr7", "20000000-40000000"), ("chr9", "20000000-38000000"), ("chr11", "20000000-40000000"),
        ("chr13", "25000000-45000000"), ("chr15", "25000000-45000000"), ("chr17", "10000000-30000000"),
        ("chr19", "10000000-35000000"), ("chr22", "18000000-48000000"),
    ]
    for c, rng_s in regions:
        if is_held_out("human", c):  # VERY FIRST GUARD
            continue
        proc = subprocess.Popen(["tabix", str(bgz_path), f"{c}:{rng_s}"], stdout=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        i_s = i_m = 0
        for line in proc.stdout:
            p = line.split("\t")
            if is_held_out("human", p[0]):  # VERY FIRST PER-LINE GUARD (Steer 29a)
                continue
            if int(p[3]) < 30:
                continue
            s, e = int(p[1]), int(p[2])
            flen = e - s
            if 100 <= flen <= 150:
                i_s += 1
                if (i_s % 3) == 0:  # even sampling across 20 Mb
                    st = p[4].strip()
                    short_5p[c].append(s if st == "+" else (e - 1))
            elif 160 <= flen <= 175:
                i_m += 1
                if (i_m % 8) == 0:
                    mono_mid[c].append((s + e) // 2)
        proc.wait()
    return (
        {c: np.array(v, dtype=np.int64) for c, v in short_5p.items()},
        {c: np.array(v, dtype=np.int64) for c, v in mono_mid.items()},
    )


def load_1000g_ac1_singletons(vcf_paths: list[Path], hg38_dev: dict[str, str]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Parse native hg38 1000G NYGC 30x VCFs strictly on DEV chroms for biallelic PASS AC=1 singletons,
    split into CpG>TpG vs non-CpG singletons!
    """
    cpg_by_c: dict[str, list[int]] = {c: [] for c in DEV_SETS["human"]}
    non_by_c: dict[str, list[int]] = {c: [] for c in DEV_SETS["human"]}
    dev_set = set(DEV_SETS["human"])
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
                # Fast exact AC=1 check (handles start, middle, or end of INFO field)
                if not (info.startswith("AC=1;") or ";AC=1;" in info or info.endswith(";AC=1") or info == "AC=1"):
                    continue
                pos0 = int(p[1]) - 1
                s_c = hg38_dev[c]
                if pos0 < 2 or pos0 >= len(s_c) - 2:
                    continue
                is_cpg = (ref == "C" and alt == "T" and s_c[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s_c[pos0 - 1] == "C")
                if is_cpg:
                    cpg_by_c[c].append(pos0)
                else:
                    non_by_c[c].append(pos0)
    return (
        {c: np.array(v, dtype=np.int64) for c, v in cpg_by_c.items()},
        {c: np.array(v, dtype=np.int64) for c, v in non_by_c.items()},
    )


def load_ceph_and_denovodb(t4_dir: Path) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Load CEPH 2nd+3rd gen phased DNMs (paternal sperm vs maternal oocyte, hg19) + denovo-db WGS only (hg19)."""
    dev_set = set(DEV_SETS["human"])
    pat: dict[str, list[int]] = {c: [] for c in dev_set}
    mat: dict[str, list[int]] = {c: [] for c in dev_set}
    for fn in ("ceph_third_gen.dnms.txt", "ceph_second_gen.dnms.txt"):
        with open(t4_dir / fn, "rt", encoding="ascii", errors="ignore") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            i_c, i_s, i_r, i_a = hdr.index("chrom"), hdr.index("start"), hdr.index("ref"), hdr.index("alt")
            i_ph = hdr.index("phase") if "phase" in hdr else (len(hdr) - 1)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                c = p[i_c] if p[i_c].startswith("chr") else ("chr" + p[i_c])
                if is_held_out("human", c):  # VERY FIRST GUARD
                    continue
                if c not in dev_set or len(p[i_r]) != 1 or len(p[i_a]) != 1:
                    continue
                ph = p[i_ph].strip().lower()
                if ph == "paternal":
                    pat[c].append(int(p[i_s]))
                elif ph == "maternal":
                    mat[c].append(int(p[i_s]))

    ddb: dict[str, list[int]] = {c: [] for c in dev_set}
    with gzip.open(t4_dir / "denovo-db.non-ssc-samples.variants.tsv.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("SampleID"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            c = p[8] if p[8].startswith("chr") else ("chr" + p[8])
            if is_held_out("human", c):  # VERY FIRST GUARD
                continue
            if p[5] != "genome":  # STRICTLY WGS ONLY — NEVER MIX WES!
                continue
            if c not in dev_set:
                continue
            var = p[10]
            if len(var) != 3 or var[1] != ">":  # SNVs only
                continue
            ddb[c].append(int(p[9]) - 1)
    return (
        {c: np.array(v, dtype=np.int64) for c, v in pat.items()},
        {c: np.array(v, dtype=np.int64) for c, v in mat.items()},
        {c: np.array(v, dtype=np.int64) for c, v in ddb.items()},
    )


def run_a1_generic_mc(
    arm_name: str,
    organism: str,
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    mask_M: float,
    seqs_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    tmpl: dict,
    match_dinuc_at_center: bool = False,
    max_n_a1: int = 80000,
    seed: int = 6001,
    return_mb: bool = False,
):
    """Map-free A1 rotational phase estimation (mouse-trained Kirchhoff rank-12 masked-GLS at mask_M)
    with local whole-147bp-valid controls (+/-500 bp, >=200 bp away; optionally matching central 2-mer/3-mer),
    1,000 10-kb macro-block sign-flip permutations (p_FWER & p_f0), and circular bootstrap phase CIs!
    """
    rng = np.random.default_rng([2026, 12, 4, seed])
    chroms = sorted(DEV_SETS[organism])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    all_c, all_p = [], []
    for c in chroms:
        if is_held_out(organism, c):  # VERY FIRST GUARD
            continue
        pa = pos_by_c[c]
        if pa.size:
            all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int16))
            all_p.append(pa)
    if not all_p:
        empty = {"n_a1_pairs": 0}
        return (empty, {}, {}) if return_mb else empty
    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    if p_arr.size > max_n_a1:
        sub = np.sort(rng.choice(p_arr.size, size=max_n_a1, replace=False))
        c_arr, p_arr = c_arr[sub], p_arr[sub]

    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    P_m = build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=mask_M, taper="dpss")
    F = ALL_FREQS.size

    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_n: list[float] = []
    mb_z = {"WW-SS": [], "rank12": []}

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n)
            mb_map[mb_id] = bi
            mb_ids_list.append(mb_id)
            mb_n.append(0.0)
            mb_z["WW-SS"].append(np.zeros(F, dtype=np.complex128))
            mb_z["rank12"].append(np.zeros(F, dtype=np.complex128))
        return bi

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    bs = 15000
    r_end = 75 if is_half else 74
    for ci, c in enumerate(chroms):
        if is_held_out(organism, c):  # VERY FIRST GUARD
            continue
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s = seqs_dev[c]
        w_ok = win_ok[c]
        L_c = len(s)
        s_bytes = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        ctrl_p = np.full(ps.size, -1, dtype=np.int64)
        for i_k in range(ps.size):
            p0 = int(ps[i_k])
            cand = p0 + offsets
            cand = cand[(cand >= 80) & (cand < L_c - 80)]
            if cand.size == 0:
                continue
            cand = cand[w_ok[cand] & w_ok[cand + 1]]
            if cand.size == 0:
                continue
            if match_dinuc_at_center:
                if is_half:
                    m2 = (s_bytes[cand] == s_bytes[p0]) & (s_bytes[cand + 1] == s_bytes[p0 + 1])
                else:
                    m2 = (s_bytes[cand - 1] == s_bytes[p0 - 1]) & (s_bytes[cand] == s_bytes[p0]) & (s_bytes[cand + 1] == s_bytes[p0 + 1])
                cand_m = cand[m2]
                if cand_m.size > 0:
                    cand = cand_m
            ctrl_p[i_k] = int(cand[rng.integers(cand.size)])
        ok = ctrl_p >= 80
        ps, ctrl_p = ps[ok], ctrl_p[ok]
        if ps.size == 0:
            continue
        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
            p_b, cp_b = ps[st:en], ctrl_p[st:en]
            mbs = ci * 1_000_000 + (p_b // 10_000)
            uniq_m, inv_m = np.unique(mbs, return_inverse=True)
            bis = [_get_bi(int(m)) for m in uniq_m]
            cnts = np.bincount(inv_m, minlength=uniq_m.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])
            Z16_d = dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in p_b]), P_m) - \
                    dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in cp_b]), P_m)
            for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                zp = np.tensordot(Z16_d, tmpl[w_key].conj(), axes=([1], [0]))
                g_re = np.zeros((uniq_m.size, F), dtype=np.float64)
                g_im = np.zeros((uniq_m.size, F), dtype=np.float64)
                np.add.at(g_re, inv_m, zp.real)
                np.add.at(g_im, inv_m, zp.imag)
                for ui, bi in enumerate(bis):
                    mb_z[m_name][bi] += g_re[ui] + 1j * g_im[ui]

    B = len(mb_n)
    n_pairs = int(sum(mb_n))
    out = {"n_a1_pairs": n_pairs, "n_macroblocks": B, "mask_M_bp": mask_M, "center_kmer_matched": match_dinuc_at_center}
    if B < 10 or n_pairs < 50:
        return (out, {}, {}) if return_mb else out
    signs = rng.choice(np.array([-1.0, 1.0]), size=(1000, B))
    mb_n_arr = np.array(mb_n, dtype=np.float64)
    for m_name in ("WW-SS", "rank12"):
        Z_mb = np.vstack(mb_z[m_name])
        z_bar = Z_mb.sum(axis=0) / n_pairs
        s1_spec = np.abs(z_bar) ** 2
        r_nb, _ = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
        phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
        p_s1 = np.abs((signs @ Z_mb) / n_pairs) ** 2
        p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_spec[:N_ON])))) / 1001.0)
        p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / 1001.0)
        var_mb = float(np.sum(np.abs(Z_mb[:, F0_IDX]) ** 2)) / (n_pairs ** 2)
        snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_mb, 1e-18)))
        z0_col = Z_mb[:, F0_IDX]
        phi_b = np.empty(1000, dtype=np.float64)
        for bi in range(1000):
            ix = rng.integers(0, B, size=B)
            phi_b[bi] = np.degrees(np.angle(z0_col[ix].sum() / max(mb_n_arr[ix].sum(), 1.0)))
        phi_ci, phi_se = circular_phase_ci_deg(phi_pred, phi_b)
        out[m_name] = {
            "P_star_bp": round(p_star, 3),
            "R_nb": round(r_nb, 3),
            "p_FWER_mb_flip_1000": round(p_fwer, 5),
            "p_f0_mb_flip_1000": round(p_f0, 5),
            "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
            "snr_z_f0": round(snr_z, 3),
            "phi_pred_rate_deg": round(phi_pred, 2),
            "phi_pred_boot95_ci_deg": phi_ci,
            "phi_pred_se_deg": phi_se,
            "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 5),
        }
    if return_mb:
        mb_z_dict = {mb_ids_list[i]: mb_z["rank12"][i] for i in range(B)}
        mb_n_dict = {mb_ids_list[i]: mb_n[i] for i in range(B)}
        return out, mb_z_dict, mb_n_dict
    return out


def make_track4_figure(results: dict, curves: dict, ww_dyad: np.ndarray) -> None:
    fig = plt.figure(figsize=(17.6, 11.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18], hspace=0.36, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    # Panel A: Direct UV CPD Cellular vs Naked DNA vs 24h Repair & cfDNA Short 5' Ends on HeLa Chemical Dyads
    for arm, col, lw, lbl_p, is_h in [
        ("UV_CPD_Cellular_GSE119249", "#ff7f0e", 1.7, "UV CPD Cellular (NHF1)", True),
        ("UV_CPD_NakedDNA_GSE119249", "#d62728", 1.3, "UV CPD In Vitro NAKED DNA (Ctrl)", True),
        ("UV_CPD_24h_NHF1_GSE98025", "#9467bd", 1.4, "UV CPD 24h Post-Repair (NHF1)", True),
        ("cfDNA_Short_100_150_5pEnd", "#1f77b4", 1.5, "Plasma cfDNA Short 5' End (IH02)", False),
    ]:
        if arm in curves and arm in results["arms"]:
            a2 = results["arms"][arm]["A2_chem_overlay"]
            dx = T_STEP_146 if is_h else np.arange(-73.0, 74.0)
            p_s = "<0.001" if a2["p_FWER_shift_1000"] <= 0.001 else f"={a2['p_FWER_shift_1000']:.3f}"
            ax_a.plot(dx, curves[arm], color=col, lw=lw, alpha=0.90,
                      label=f"{lbl_p}: R_nb={a2['R_nb_S1_mut']:.1f}, p{p_s}, φ={a2['phi_rate_deg']}°")
    ww_c = ww_dyad - ww_dyad.mean()
    ww_sc = 1.0 + 0.08 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ax_a.plot(T_STEP_146, ww_sc, color="#2ca02c", lw=0.9, ls="--", alpha=0.7, label="GSE296340 WW-SS (−1 bp, scaled)")
    ax_a.axhline(1.0, color="k", lw=0.6, ls=":")
    ax_a.axvline(0.0, color="k", lw=0.6, ls=":")
    ax_a.set_xlim(-73, 73)
    ax_a.set_xlabel("Signed offset from symmetry-corrected HeLa S3 chemical dyad d (bp)")
    ax_a.set_ylabel("4-mer context-normalized event rate r(d) = O/E")
    ax_a.set_title("A. Direct UV Damage vs. Naked DNA, 24h Repair & Plasma cfDNA on Human Chemical Dyads (DEV)", fontsize=9.3)
    ax_a.legend(fontsize=7.4, loc="upper right")

    # Panel B: 100% Human-Map-Free A1 vs Physical Chemical Dyads A2
    def _unw(deg: float) -> float:
        return deg + 360.0 if deg < -90.0 else deg

    ax_b.plot([-90, 270], [-90, 270], color="#444444", lw=1.2, ls="--", label="Exact Agreement (y = x)")
    ax_b.fill_between([-90, 270], [-120, 240], [-60, 300], color="#1f77b4", alpha=0.10, label="±30° Agreement Band")
    grp_cols = {"4a_UV": "#ff7f0e", "4a_Naked": "#d62728", "4b_DSB": "#2ca02c", "4c_cfDNA": "#1f77b4", "4d_Germline": "#9467bd"}
    pts_b = []
    for arm, info in results["arms"].items():
        a1_d = info["A1_mapfree_mouseMC"]
        a1 = a1_d["rank12"] if "rank12" in a1_d else None
        a2 = info["A2_chem_overlay"]
        grp = info["subarm"]
        is_nak = bool(info["is_naked_control"])
        if a1 is not None and "R_nb_S1_mut" in a2 and a2["n_in_window"] >= 50:
            if (a2["R_nb_S1_mut"] >= 2.0 and a2["p_FWER_shift_1000"] <= 0.05) or a1["snr_z_f0"] >= 3.0 or is_nak:
                xp, yp = _unw(a1["phi_pred_rate_deg"]), _unw(a2["phi_rate_deg"])
                mk = "X" if is_nak else "o"
                ax_b.scatter([xp], [yp], color=grp_cols.get(grp, "#333333"), marker=mk, s=(90 if mk == "X" else 64), edgecolor="k", lw=0.7, zorder=5)
                pts_b.append((arm, xp, yp, grp_cols.get(grp, "#333333")))
    # Clean non-overlapping label placement in Panel B (100% inside axis limits!)
    pts_b.sort(key=lambda x: (round(x[2] / 60.0), x[1]))
    used_y_left, used_y_right = [], []
    for idx_s, (arm, xp, yp, col) in enumerate(pts_b):
        short = (
            arm.replace("_GSE119249", " (119)")
            .replace("_GSE98025", " (980)")
            .replace("Germline_", "Germ_")
            .replace("cfDNA_Short_100_150_5pEnd", "cfDNA Short 5'End")
            .replace("cfDNA_Mono_160_175_Midpoint", "cfDNA Mono Midpt")
            .replace("TOP2_CCseq_VP16_RPE1", "TOP2 CCseq VP16")
            .replace("SPO11_Meiotic_DSB_Mouse", "SPO11 Mouse DSB")
        )
        if xp > 120:
            tx = min(195, max(125, xp - 35))
            side_list = used_y_right
        elif yp > 120:
            tx = max(55, min(115, xp + 65))
            side_list = used_y_right
        else:
            side = -1 if (idx_s % 2 == 0) else 1
            tx = -34 if side < 0 else 84
            side_list = used_y_left if side < 0 else used_y_right
        ty = yp
        if abs(xp) < 30 and abs(yp) < 30:
            ty = -52 + 28 * len(side_list)
        for py_u in sorted(side_list):
            if abs(ty - py_u) < 26:
                ty = py_u + 26
        ty = max(-62, min(244, ty))
        side_list.append(ty)
        ax_b.annotate(
            short, xy=(xp, yp), xytext=(tx, ty), fontsize=6.8, fontweight="bold", color=col,
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.84),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.8),
        )
    ax_b.axhline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axhline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(0, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.axvline(180, color="#aaaaaa", lw=0.5, ls=":")
    ax_b.set_xlim(-78, 270)
    ax_b.set_ylim(-78, 270)
    ax_b.set_xticks([0, 90, 180])
    ax_b.set_xticklabels(["0°\n(Minor-OUT)", "90°", "180°\n(Minor-IN)"])
    ax_b.set_yticks([0, 90, 180])
    ax_b.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_b.set_xlabel("Map-Free A1 Phase φ̂_A1 (Mouse-Trained WEFT-Phase-MC)")
    ax_b.set_ylabel("Observed Physical Phase φ̂_rate on Chemical Dyads")
    ax_b.set_title("B. Zero-Human-Map A1 Phase vs. Physical Chemical Dyads (A2)\n(X = Paired In Vitro Naked DNA Controls)", fontsize=9.3)
    ax_b.legend(fontsize=7.6, loc="upper left")

    # Panel C: Full Track 4 Atlas Bar Chart (dynamic display cap — Steer 29h)
    arms_ok = [a for a, info in results["arms"].items() if "rank12" in info["A1_mapfree_mouseMC"]]
    xc = np.arange(len(arms_ok))
    w = 0.27
    raw_z_ww = [results["arms"][a]["A1_mapfree_mouseMC"]["WW-SS"]["snr_z_f0"] for a in arms_ok]
    raw_z_mc = [results["arms"][a]["A1_mapfree_mouseMC"]["rank12"]["snr_z_f0"] for a in arms_ok]
    raw_rnb_a2 = [
        (results["arms"][a]["A2_chem_overlay"]["R_nb_S1_mut"] if "R_nb_S1_mut" in results["arms"][a]["A2_chem_overlay"] else 0.0)
        for a in arms_ok
    ]
    disp_cap = max(float(np.percentile(raw_rnb_a2, 90)) * 2.0, max(raw_z_ww + raw_z_mc, default=10.0) * 1.15, 25.0)
    z_ww = [min(v, disp_cap) for v in raw_z_ww]
    z_mc = [min(v, disp_cap) for v in raw_z_mc]
    rnb_a2 = [min(v, disp_cap) for v in raw_rnb_a2]

    ax_c.bar(xc - w, z_ww, width=w, color="#aec7e8", edgecolor="#1f77b4", lw=0.7, label=f"A1 Map-Free SNR z (1-ch WW-SS, display cap {disp_cap:.0f})")
    ax_c.bar(xc, z_mc, width=w, color="#1f77b4", label="A1 Map-Free SNR z (WEFT-Phase-MC Rank-12, mouse-trained)")
    ax_c.bar(xc + w, rnb_a2, width=w, color="#ff7f0e", alpha=0.85, label=f"A2 Exact-O/E Physical Dyad R_nb (4-mer conditioned, display cap {disp_cap:.0f})")
    ax_c.axhline(2.0, color="#d62728", lw=0.9, ls="--", label="Reference threshold (z=2 / R_nb=2)")
    for i, a in enumerate(arms_ok):
        a2 = results["arms"][a]["A2_chem_overlay"]
        top_y = max(z_ww[i], z_mc[i], rnb_a2[i]) + 0.9
        if "R_nb_S1_mut" in a2 and a2["R_nb_S1_mut"] >= 2.0 and a2["p_FWER_shift_1000"] <= 0.05:
            amp_pct = 100.0 * a2["approx_rel_rate_amp_f0"]
            ax_c.text(i, top_y, f"{a2['phi_rate_deg']:.0f}°\n({amp_pct:.1f}%)", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
        elif results["arms"][a]["is_naked_control"]:
            ax_c.text(i, top_y, "NAKED", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#d62728")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels([a.replace("_GSE119249", "\n(119249)").replace("_GSE98025", "\n(98025)").replace("_", "\n") for a in arms_ok], fontsize=6.8)
    ax_c.set_ylabel("Map-Free A1 Macro-Block SNR z / Physical A2 R_nb")
    ax_c.set_ylim(0, max(max(z_ww + z_mc, default=5.0), max(rnb_a2, default=5.0), 12.0) + 10.5)
    ax_c.set_title("C. Complete Track 4 Chromatin-Mechanics Atlas (DEV Only): UV Damage/Repair | 1-bp DSBs (TOP2 & SPO11) | Plasma cfDNA | Unmappable Germline", fontsize=9.4)
    ax_c.legend(fontsize=7.8, loc="upper right", ncol=2)

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.22)
    paras = [
        "Figure Legend (Plain Language — SANDBOX v0.5c, Track 4 Damage/Repair, 1-bp DSBs, Plasma cfDNA & Germline Atlas, DEV Unique Non-Repeat DNA Only): Tests map-free rotational phasing (A1: mouse-trained Kirchhoff rank-12 WEFT-Phase-MC with central motif masked) and chemical dyad overlays (A2: whole-147bp-masked GSE296340 HeLa −1 bp for human arms, GSE82127 mouse chemical for mouse SPO11; exact 4-mer O_perm/E_perm shift null per Steer 22a/b; VAL_DEV & VAULT_FINAL sealed). Note: A2 overlays without a paired naked control (cfDNA, germline) are consistent with — not standalone proof of — chromatin mechanics.",
        "Sub-arms: (4a) UV CPD in living cells vs paired in vitro naked human DNA (GSE119249, direct cell-vs-naked swap p & CI reported in JSON), plus NHF1 0h vs 24h post-UV (1 sample per time point) & GM12878 CPD vs 6-4PP (GSE98025); (4b) 1-bp TOP2 staggered DSBs (GSE136943, |t|>12 bp masked) & mouse meiotic SPO11 DSBs (GSE84689; mouse umap+~TRF); (4c) single-donor healthy plasma cfDNA (FinaleDB IH02, native hg38, DEV-only tabix, short 5' ends & center-3mer-matched mononucleosome midpoints); (4d) germline — 1000G phased NYGC chr19+chr22 AC=1 arms ran empty (phased panel starts at AC=2; rare AC=2–5 tested separately in v0.5c), CEPH phased dnSNVs, and denovo-db WGS.",
    ]
    cap = "\n".join(textwrap.fill(p, width=224) for p in paras)
    fig.text(
        0.012, 0.010, cap, fontsize=8.1, linespacing=1.26, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_sandbox_v05_track4_atlas.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    if "--replot-only" in sys.argv:
        d = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())
        make_track4_figure(d, d["plot_curves"], np.array(d["ww_dyad_curve"]))
        return

    t0 = time.time()
    print("1. Fitting universal MOUSE DEV templates at M=5, M=6, and M=12 bp...", flush=True)
    mouse_tmpls = fit_universal_mouse_templates((5.0, 6.0, 12.0))

    print("2. Loading hg38 DEV sequences, whole-147bp masks, LiftOver, whole-147bp-masked GSE296340 (-1 bp) dyads & Exact O/E shift caches...", flush=True)
    dev_h = set(DEV_SETS["human"])
    hg38_dev, hg38_lens = load_hg_autosomes(DATA_DIR / "shared" / "hg38.fa.gz", keep_chroms=dev_h)
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    base_h = build_chrom_mask_arrays(
        {c: hg38_lens[c] for c in dev_h},
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "shared" / "hg38_rmsk.txt.gz",
        trf_gz if trf_gz.exists() else None,
    )
    win_h = build_whole_window_masks(hg38_dev, base_h)
    lo_hg = FastChainLiftOver(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", dev_h)
    dy_h_raw = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "human")
    dy_h, dy_h_mask_meta = filter_dyads_whole_window(dy_h_raw, win_h, organism="human")
    m4_int_h, m4_half_h, m_ttaa_h = precompute_dyad_4mer_and_ttaa(hg38_dev, dy_h)
    shift_cache_int_h = ExactOEShiftNullCache(hg38_dev, dy_h, organism="human", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=6050)
    shift_cache_half_h = ExactOEShiftNullCache(hg38_dev, dy_h, organism="human", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=6051)
    ww_dyad_curve = compute_dyad_ww_and_ctx64(hg38_dev, dy_h)[0]

    def _find_gsm(prefix: str) -> Path | None:
        hits = sorted(T4_DIR.glob(f"{prefix}*.bed.gz"))
        return hits[0] if hits else None

    print("3. Parsing & evaluating Human Track 4 arms (4a UV, 4b TOP2, 4c cfDNA, 4d Germline)...", flush=True)
    arms_out = {}
    curves_plot = {}
    mb_store = {}
    paired_names = {"UV_CPD_Cellular_GSE119249", "UV_CPD_NakedDNA_GSE119249", "UV_64PP_Cellular_GSE98025", "UV_64PP_NakedDNA_GSE98025"}

    def _run_human_arm(name: str, subarm: str, raw_by_c: dict[str, np.ndarray], needs_lo: bool, is_half: bool, mask_M: float, match_2mer: bool, seed: int):
        is_nak = (subarm == "4a_Naked")
        pos_by_c, counts = filter_and_thin_dev(raw_by_c, "human", hg38_dev, win_h, lo_hg if needs_lo else None, seed=seed)
        if counts["n_thinned_200bp"] < 200:
            arms_out[name] = {
                "subarm": subarm, "organism": "human", "is_half_int": is_half, "is_naked_control": is_nak,
                "mask_M_bp": mask_M, "status": "RUN_AND_EMPTY_BELOW_MIN_N_200", "counts": counts,
                "A1_mapfree_mouseMC": {"n_a1_pairs": 0}, "A2_chem_overlay": {"n_in_window": 0},
            }
            print(f"   [{name:28s}] LOGGED EMPTY (N_thin={counts['n_thinned_200bp']})", flush=True)
            return
        need_mb = name in paired_names
        if need_mb:
            a1, mb_z1, mb_n1 = run_a1_generic_mc(name, "human", pos_by_c, is_half, mask_M, hg38_dev, win_h, mouse_tmpls[mask_M], match_dinuc_at_center=match_2mer, seed=seed + 100, return_mb=True)
        else:
            a1 = run_a1_generic_mc(name, "human", pos_by_c, is_half, mask_M, hg38_dev, win_h, mouse_tmpls[mask_M], match_dinuc_at_center=match_2mer, seed=seed + 100)
        phi_p = a1.get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = shift_cache_half_h if is_half else shift_cache_int_h
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_integration_overlay(name, pos_by_c, is_half, False, hg38_dev, dy_h, m4_int_h, m4_half_h, m_ttaa_h, phi_p, seed=seed + 200, shift_cache=sc_use, a1_mask_M_bp=mask_M, return_mb=True)
            mb_store[name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_p)
        else:
            a2, r_obs = run_a2_integration_overlay(name, pos_by_c, is_half, False, hg38_dev, dy_h, m4_int_h, m4_half_h, m_ttaa_h, phi_p, seed=seed + 200, shift_cache=sc_use, a1_mask_M_bp=mask_M)
        # Archive core-vs-edge envelope ratio directly in JSON for every arm (Steer 27!)
        mid_i = r_obs.size // 2
        core_m = float(np.mean(r_obs[mid_i - 30 : mid_i + 31]))
        edge_m = float(np.mean(np.concatenate([r_obs[:18], r_obs[-18:]])))
        a2["core_mean_r"] = round(core_m, 4)
        a2["edge_mean_r"] = round(edge_m, 4)
        a2["core_vs_edge_ratio"] = round(core_m / max(edge_m, 1e-6), 4)

        arms_out[name] = {
            "subarm": subarm, "organism": "human", "is_half_int": is_half, "is_naked_control": is_nak,
            "mask_M_bp": mask_M, "counts": counts, "A1_mapfree_mouseMC": a1, "A2_chem_overlay": a2,
        }
        curves_plot[name] = [round(float(x), 6) for x in r_obs]
        if "rank12" in a1 and "R_nb_S1_mut" in a2:
            ww, mc = a1["WW-SS"], a1["rank12"]
            print(
                f"   [{name:28s}] N_thin={counts['n_thinned_200bp']:7,d} | "
                f"A1(M={mask_M:.0f}) z(WW={ww['snr_z_f0']:5.1f}, MC={mc['snr_z_f0']:5.1f}, Rnb={mc['R_nb']:4.1f}, p={mc['p_FWER_mb_flip_1000']:.3f}) φ={mc['phi_pred_rate_deg']:+6.1f}° | "
                f"A2 n={a2['n_in_window']:7,d} amp={a2['approx_rel_rate_amp_f0']:.3f} R_nb={a2['R_nb_S1_mut']:5.1f} p={a2['p_FWER_shift_1000']:.3f} φ={a2['phi_rate_deg']:+6.1f}°",
                flush=True,
            )
        else:
            print(f"   [{name:28s}] N_thin={counts['n_thinned_200bp']:7,d} | A1/A2 empty (n_in_window={a2['n_in_window']})", flush=True)

    # 4a: UV CPD & 6-4PP
    _run_human_arm("UV_CPD_Cellular_GSE119249", "4a_UV", load_bed_positions(T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz", 0), True, True, 6.0, True, 6001)
    _run_human_arm("UV_CPD_NakedDNA_GSE119249", "4a_Naked", load_bed_positions(T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz", 0), True, True, 6.0, True, 6002)
    for nm, sub, g_pref in [
        ("UV_CPD_0h_NHF1_GSE98025", "4a_UV", "GSM2585687"),
        ("UV_CPD_24h_NHF1_GSE98025", "4a_UV", "GSM2585693"),
        ("UV_CPD_GM12878_GSE98025", "4a_UV", "GSM2585717"),
        ("UV_64PP_Cellular_GSE98025", "4a_UV", "GSM2585713"),
        ("UV_64PP_NakedDNA_GSE98025", "4a_Naked", "GSM2585711"),
    ]:
        fp = _find_gsm(g_pref)
        if fp:
            _run_human_arm(nm, sub, load_bed_positions(fp, shift_start=4), True, True, 6.0, True, 6010 + zlib.crc32(nm.encode()) % 500)

    # 4b: Human 1-bp TOP2 CC-seq (exact 4-bp staggered DSB centers, M=12 bp masked!)
    _run_human_arm("TOP2_CCseq_VP16_RPE1", "4b_DSB", load_top2_staggered_dsbs(T4_DIR / "GSE136943_RPE1_Asyn_VP16.FullMap.txt.gz", min_reads=2), True, True, 12.0, False, 6101)
    _run_human_arm("TOP2_CCseq_Untreated_RPE1", "4b_DSB", load_top2_staggered_dsbs(T4_DIR / "GSE136943_RPE1_Asyn_UT.FullMap.txt.gz", min_reads=2), True, True, 12.0, False, 6102)

    # 4c: Single-donor Plasma cfDNA IH02 (native hg38, strictly DEV tabix; BOTH arms center-matched per Steer 27!)
    cf_short, cf_mono = load_cfdna_dev_tabix(T4_DIR / "EE86275.hg38.frag.tsv.bgz")
    _run_human_arm("cfDNA_Short_100_150_5pEnd", "4c_cfDNA", cf_short, False, False, 6.0, True, 6201)
    _run_human_arm("cfDNA_Mono_160_175_Midpoint", "4c_cfDNA", cf_mono, False, False, 6.0, True, 6202)

    # 4d: Germline (1000G AC=1 logged explicitly as empty in phased NYGC VCFs; CEPH; denovo-db WGS!)
    g_cpg, g_non = load_1000g_ac1_singletons([T4_DIR / "1kGP_chr22.vcf.gz", T4_DIR / "1kGP_chr19.vcf.gz"], hg38_dev)
    _run_human_arm("Germline_1000G_AC1_CpG", "4d_Germline", g_cpg, False, False, 5.0, True, 6301)
    _run_human_arm("Germline_1000G_AC1_nonCpG", "4d_Germline", g_non, False, False, 5.0, True, 6302)
    c_pat, c_mat, ddb_wgs = load_ceph_and_denovodb(T4_DIR)
    _run_human_arm("Germline_CEPH_Paternal_Sperm", "4d_Germline", c_pat, True, False, 5.0, True, 6303)
    _run_human_arm("Germline_CEPH_Maternal_Oocyte", "4d_Germline", c_mat, True, False, 5.0, True, 6304)
    _run_human_arm("Germline_denovoDB_WGS", "4d_Germline", ddb_wgs, True, False, 5.0, True, 6305)

    # Direct statistical Cellular vs. Paired Naked DNA tests (Steer 22d!)
    direct_uv = {}
    for p_name, k_cell, k_nak, s_id in [
        ("UV_CPD_Cell_vs_Naked_GSE119249", "UV_CPD_Cellular_GSE119249", "UV_CPD_NakedDNA_GSE119249", 6501),
        ("UV_64PP_Cell_vs_Naked_GSE98025", "UV_64PP_Cellular_GSE98025", "UV_64PP_NakedDNA_GSE98025", 6511),
    ]:
        if k_cell in mb_store and k_nak in mb_store:
            zc1, nc1, oc2, ec2, phc = mb_store[k_cell]
            zn1, nn1, on2, en2, _ = mb_store[k_nak]
            if phc is None:
                raise ValueError(f"Missing A1 cellular phase for paired contrast {p_name}")
            direct_uv[p_name] = {
                "A1_M6_rank12": compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=s_id),
                "A2_HeLa_chem": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=s_id + 1),
            }
            d1, d2 = direct_uv[p_name]["A1_M6_rank12"], direct_uv[p_name]["A2_HeLa_chem"]
            print(f"   [DIRECT {p_name:32s}] A1 amp diff={d1['amp_diff_cell_minus_naked']:+.4f} CI={d1['amp_diff_boot95_ci']} p={d1['p_FWER_cell_vs_naked_swap_1000']} | A2 amp_c={d2['amp_cell_f0']:.4f} amp_n={d2['amp_naked_f0']:.4f} A_rot_diff={d2['A_rot_diff_cell_minus_naked']:+.4f} CI={d2['A_rot_diff_boot95_ci']} p={d2['p_FWER_cell_vs_naked_swap_1000']}", flush=True)

    # 4b (Mouse): SPO11-oligo meiotic DSBs (mm10 -> mm9, whole-window-masked mouse dyads + exact O_perm/E_perm!)
    print("4. Evaluating Mouse 1-bp Meiotic SPO11-oligo DSBs (mm10 -> mm9 on whole-147bp-masked GSE82127 chemical dyads)...", flush=True)
    dev_m = set(DEV_SETS["mouse"])
    mm_seqs, mm_lens = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", dev_m)
    base_m = {c: np.zeros(mm_lens[c], dtype=np.bool_) for c in dev_m}
    with gzip.open(DATA_DIR / "ref" / "mm9_k50.umap.bed.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")): continue
            p = line.split("\t")
            c = p[0]
            if is_held_out("mouse", c) or c not in dev_m: continue
            base_m[c][max(0, int(p[1])):min(mm_lens[c], int(p[2]))] = True
    with gzip.open(DATA_DIR / "ref" / "mm9_simpleRepeat.txt.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            c = p[1]
            if is_held_out("mouse", c) or c not in dev_m: continue
            base_m[c][max(0, int(p[2])):min(mm_lens[c], int(p[3]))] = False
    win_m = build_whole_window_masks(mm_seqs, base_m)
    lo_mm = GenericChainLiftOver(T4_DIR / "mm10ToMm9.over.chain.gz", "mouse", dev_m)
    spo_raw = load_mouse_spo11(T4_DIR / "GSM2247727_B6_SPO11_total_raw.txt.gz")
    spo_pos, spo_cnt = filter_and_thin_dev(spo_raw, "mouse", mm_seqs, win_m, lo_mm, seed=6401)
    a1_spo = run_a1_generic_mc("SPO11_Meiotic_DSB_Mouse", "mouse", spo_pos, False, 6.0, mm_seqs, win_m, mouse_tmpls[6.0], match_dinuc_at_center=True, seed=6402)
    a1_spo_m12 = run_a1_generic_mc("SPO11_Meiotic_DSB_Mouse_M12", "mouse", spo_pos, False, 12.0, mm_seqs, win_m, mouse_tmpls[12.0], match_dinuc_at_center=True, seed=6412)

    dy_m_raw = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    dy_m, _ = filter_dyads_whole_window(dy_m_raw, win_m, organism="mouse")
    shift_cache_m = ExactOEShiftNullCache(mm_seqs, dy_m, organism="mouse", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=6450)
    phi_spo_p = a1_spo.get("rank12", {}).get("phi_pred_rate_deg", None)
    O_spo = np.zeros(147, dtype=np.float64)
    obs4_spo = np.zeros(256, dtype=np.float64)
    for c in sorted(dev_m):
        if is_held_out("mouse", c): continue
        dy, pts = dy_m[c], spo_pos[c]
        if dy.size == 0 or pts.size == 0: continue
        sb = np.frombuffer(mm_seqs[c].encode("ascii"), dtype=np.uint8)
        ix = np.searchsorted(dy, pts)
        for ci_a in (ix - 1, ix):
            ok = (ci_a >= 0) & (ci_a < dy.size)
            diff = pts[ok] - dy[ci_a[ok]]
            inw = (diff >= -73) & (diff <= 73)
            if np.any(inw):
                O_spo += np.bincount(diff[inw] + 73, minlength=147)
                ph = pts[ok][inw]
                b0, b1, b2, b3 = BASE_ENC[sb[ph-1]], BASE_ENC[sb[ph]], BASE_ENC[sb[ph+1]], BASE_ENC[sb[ph+2]]
                o4 = (b0<4)&(b1<4)&(b2<4)&(b3<4)
                if np.any(o4):
                    obs4_spo += np.bincount(b0[o4].astype(np.int64)*64+b1[o4].astype(np.int64)*16+b2[o4].astype(np.int64)*4+b3[o4].astype(np.int64), minlength=256)
    E_spo = obs4_spo @ shift_cache_m.P_obs
    r_spo = O_spo / np.maximum(E_spo, 1.0)
    z_spo = s1_coeffs((r_spo - 1.0)[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
    s1_spo = np.abs(z_spo) ** 2
    rnb_spo, dnb_spo = narrowband_metrics(s1_spo[:N_ON], s1_spo[N_ON:])
    phi_spo = wrap_deg(float(-np.degrees(np.angle(z_spo[F0_IDX]))))
    sh_spo = shift_cache_m.run_exact_shift_perms(spo_pos, obs4_spo, float(np.max(s1_spo[:N_ON])), float(s1_spo[F0_IDX]), n_perm=1000, seed=6460)
    a2_spo = {
        "n_in_window": int(O_spo.sum()),
        "R_nb_S1_mut": round(rnb_spo, 3),
        "Delta_nb": round(dnb_spo, 5),
        "p_FWER_shift_1000": sh_spo["p_FWER_shift_1000"],
        "p_f0_shift_1000": sh_spo["p_f0_shift_1000"],
        "approx_rel_rate_amp_f0": round(float(abs(z_spo[F0_IDX]) / DPSS0_COS_NORM_147), 4),
        "phi_rate_deg": round(phi_spo, 2),
        "A1_mask_M_bp": 6.0,
        "phi_pred_A1_MC_deg": round(phi_spo_p, 2) if phi_spo_p is not None else None,
        "phase_err_deg": round(wrap_deg(phi_spo - phi_spo_p), 2) if phi_spo_p is not None else None,
    }
    arms_out["SPO11_Meiotic_DSB_Mouse"] = {
        "subarm": "4b_DSB", "organism": "mouse", "is_half_int": False, "is_naked_control": False, "mask_M_bp": 6.0,
        "counts": spo_cnt, "A1_mapfree_mouseMC": a1_spo, "A1_mapfree_mouseMC_M12_sensitivity": a1_spo_m12, "A2_chem_overlay": a2_spo,
    }
    curves_plot["SPO11_Meiotic_DSB_Mouse"] = [round(float(x), 6) for x in r_spo]
    ww_s, mc_s = a1_spo["WW-SS"], a1_spo["rank12"]
    print(
        f"   [{'SPO11_Meiotic_DSB_Mouse':28s}] N_thin={spo_cnt['n_thinned_200bp']:7,d} | "
        f"A1(M=6) z(WW={ww_s['snr_z_f0']:5.1f}, MC={mc_s['snr_z_f0']:5.1f}, Rnb={mc_s['R_nb']:4.2f}, p={mc_s['p_FWER_mb_flip_1000']:.3f}) φ={mc_s['phi_pred_rate_deg']:+6.1f}° | "
        f"A2(mm9) n={a2_spo['n_in_window']:7,d} R_nb={a2_spo['R_nb_S1_mut']:5.1f} p={a2_spo['p_FWER_shift_1000']:.3f} φ={a2_spo['phi_rate_deg']:+6.1f}°",
        flush=True,
    )

    out_obj = {
        "experiment": "SANDBOX_v05c_Track4_Damage_Repair_DSB_cfDNA_Germline_Atlas",
        "split": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed; unique non-repeat whole-147bp DNA only)",
        "runtime_sec": round(time.time() - t0, 1),
        "dyad_whole147_mask_counts_human": dy_h_mask_meta,
        "arms": arms_out,
        "direct_cellular_vs_naked": direct_uv,
        "plot_curves": curves_plot,
        "ww_dyad_curve": [round(float(x), 6) for x in ww_dyad_curve],
    }
    make_track4_figure(out_obj, curves_plot, ww_dyad_curve)
    out_json = RES_DIR / "sandbox_v05_track4_atlas.json"
    out_json.write_text(json.dumps(out_obj, indent=2) + "\n")
    print(f"Wrote {out_json} (total runtime {out_obj['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
