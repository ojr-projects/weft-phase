#!/usr/bin/env python3
"""AUDIT 3 (`VAULT_FINAL`) Single-Shot Confirmatory Runner — `WEFT-Phase`.

Executes ONLY the exact pre-registered arms in `docs/AUDIT3_PREREGISTRATION.md`:
  - 12 Physical-Overlay (`A2` + `A1`) & Docking Arms:
      Track 1 (6): SBS7a, SBS7d, SBS17a, SBS17b, SBS1, SBS7c
      Track 2 (3): PFV_Cellular_WT vs. PFV_InVitro_NakedDNA (+ SHL ±3.5 docking contrast), MLV_K562_WT
      Track 4 (3): UV_CPD_Cellular vs. UV_CPD_NakedDNA (GSE119249), UV_CPD_GM12878 (GSE98025),
                   cfDNA_IH02_Short_100_150_5pEnd (EE86275)
  - 1 Separate Sequence-Level (`A1`-Only) Arm:
      Track 4 (1): 1000G_Rare_AC2_5_nonCpG (chr16 + chr20, M=5 bp rank-12, cap 80,000)
  - +2 O.J.R.-Authorized Deep Healthy cfDNA Generalization Donors (`[EXTENDED — O.J.R. 2026-12-04]`):
      Track 4 (2): cfDNA_IH01_Short_100_150_5pEnd (EE86274), cfDNA_BH01_Short_100_150_5pEnd (EE86217)

ZERO withdrawn arms return (`HIV1_293T_WT`, `cfDNA_Mono_160_175_Midpoint`, F1, F2, Track 3 TFs,
and the 6 non-replicated Tier-2 somatic arms are excluded).

GOVERNANCE LOCKS (Steers 31 & 32):
- Committed BEFORE any `VAULT_FINAL` read.
- Requires explicit `--confirm-vault-unseal` CLI flag before reading any `VAULT_FINAL` data.
- ZERO plotting code inside this script (all plots live in separate `pilot/audit3_plot_figures.py`).
- Writes RAW UNEDITED per-machine logs (`results/audit3_vault_raw_log_<machine>.txt`) and
  per-machine SHA256 manifests (`results/audit3_vault_manifest_<machine>.json`, NEVER deleted!),
  recording git HEAD, clean/dirty status, script SHA256s, all input SHA256s (incl. decompressed
  mask hashes, mouse inputs, signature tables), and all output SHA256s!
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import shutil
import subprocess
import sys
import time
import traceback
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from pyliftover import LiftOver

from audit3_vault_core import (
    ALL_TRANSITIVE_CORE_SCRIPTS,
    DATA_DIR,
    DEFAULT_LOCK_FILE,
    REPO_ROOT,
    RES_DIR,
    STAGED_DIR,
    ExactOEShiftNullCacheSplit,
    FastChainLiftOverSplit,
    ProvenanceLedger,
    build_split_masks,
    compute_dyad_ww_and_ctx64_split,
    enforce_preflight_safeguards,
    get_target_chroms,
    load_hg_split,
    load_split_dyads,
    open_unique_raw_log,
    precompute_dyad_4mer_split,
    record_mouse_dev_inputs,
    record_signature_table_inputs,
    run_a2_generic_split,
    sha256_file,
)
from cp0_g03_human_somatic_and_splits import canon_mut_key
from dsp_core import (
    ALL_FREQS,
    F0,
    N_ON,
    ON_FREQS,
    _BASE_LUT as BASE_ENC,
    _basis,
    detrend_quad,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)
from sandbox_phase_mc import (
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compare_paired_cell_vs_naked_a1,
    compare_paired_cell_vs_naked_a2,
    dinuc16_gls_batch,
    wrap_deg,
)
from sandbox_v01_pancancer_atlas import build_signature_lookups
from sandbox_v03_retroviral_causal import (
    T2_DIR,
    T_STEP_147_HALF,
    _compute_shl35_metric,
    fit_universal_mouse_templates,
    greedy_thin_positions,
)

T4_DIR = DATA_DIR / "tracks" / "track4"
VAULT_DYADS_PATH = STAGED_DIR / "human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz"
TABIX_BIN = shutil.which("tabix") or "/home/oliver/micromamba/envs/modtools/bin/tabix"

# Locked exact Track 1 carried-forward arms (5 Tier-1 + 1 replicated Tier-2 = 6 arms)
T1_CARRIED = [
    ("SBS7a", "Tier1", 0.0, 3100, 3500, 3200),
    ("SBS7d", "Tier1", 0.0, 3101, 3501, 3201),
    ("SBS17a", "Tier1", 180.0, 3102, 3502, 3202),
    ("SBS17b", "Tier1", 180.0, 3103, 3503, 3203),
    ("SBS1", "Tier1", 0.0, 3104, 3504, 3204),
    ("SBS7c", "Tier2_Replicated", 0.0, 3105, 3505, 3205),
]
T1_CARRIED_SET = {a for a, *_ in T1_CARRIED}

# Locked exact VAULT_FINAL 20-Mb euchromatic regions for cfDNA (5 x 20 Mb = 100 Mb)
VAULT_CFDNA_REGIONS = [
    ("chr2", "20000000-40000000"),
    ("chr8", "20000000-40000000"),
    ("chr10", "20000000-40000000"),
    ("chr16", "10000000-30000000"),
    ("chr20", "35000000-55000000"),
]

# Remote FinaleDB URLs for O.J.R.-authorized +2 Snyder-2016 dsDNA healthy donors
CFDNA_EXTRA_DONORS = [
    ("cfDNA_IH01_Short_100_150_5pEnd", "EE86274", "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86274/hg38/EE86274.hg38.frag.tsv.bgz", 6211),
    ("cfDNA_BH01_Short_100_150_5pEnd", "EE86217", "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz", 6221),
]


class _RawTeeStream:
    def __init__(self, orig, fh):
        self._orig = orig
        self._fh = fh

    def write(self, s: str) -> int:
        self._orig.write(s)
        self._fh.write(s)
        self._fh.flush()
        return len(s)

    def flush(self) -> None:
        self._orig.flush()
        self._fh.flush()


def _resolve_ref_paths() -> tuple[Path, Path, Path, Path, Path]:
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    if not hg38_fa.exists():
        hg38_fa = DATA_DIR / "ref" / "hg38.fa.gz"
    rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk_gz.exists():
        rmsk_gz = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
    return (
        hg38_fa,
        rmsk_gz,
        DATA_DIR / "ref" / "hg38_k50.umap.bed.gz",
        DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz",
        DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz",
    )


def verify_fast_lo_split(fast_lo: FastChainLiftOverSplit, chain_gz: Path, check_chrom: str) -> dict:
    py_lo = LiftOver(str(chain_gz))
    rng_v = np.random.default_rng(42)
    test_p = rng_v.integers(15_000_000, 55_000_000, size=500, dtype=np.int64)
    tgt_set = set(fast_lo.chrom_list)
    f_ok, f_ci, f_pos = fast_lo.lift_batch(check_chrom, test_p)
    n_agree = n_both = n_py_only = n_fast_only = 0
    for i in range(500):
        res_py = py_lo.convert_coordinate(check_chrom, int(test_p[i]))
        py_valid_plus = bool(res_py and len(res_py) == 1 and res_py[0][0] in tgt_set and res_py[0][2] == "+")
        if f_ok[i] and py_valid_plus:
            n_both += 1
            if res_py[0][0] == fast_lo.chrom_list[f_ci[i]] and int(res_py[0][1]) == int(f_pos[i]):
                n_agree += 1
        elif py_valid_plus and not f_ok[i]:
            n_py_only += 1
        elif f_ok[i] and not py_valid_plus:
            n_fast_only += 1
    print(f"   FastChainLiftOverSplit parity ({check_chrom}): {n_agree}/{n_both} exact, py_only={n_py_only}, fast_only={n_fast_only}", flush=True)
    if not (n_both > 250 and n_agree == n_both and n_py_only == 0 and n_fast_only == 0):
        raise RuntimeError(
            f"FastChainLiftOverSplit parity mismatch on {check_chrom}: "
            f"n_agree={n_agree}/{n_both}, py_only={n_py_only}, fast_only={n_fast_only}"
        )
    return {"chrom": check_chrom, "n_agree": n_agree, "n_both": n_both, "py_only": n_py_only, "fast_only": n_fast_only}


# =============================================================================
# SPLIT-PARAMETERIZED DRIVERS (SHARED BY BOTH DEV PARITY TEST & VAULT_FINAL RUN)
# =============================================================================

def parse_track1_mutations_split(
    hg19_split: dict[str, str],
    hg38_split: dict[str, str],
    base_masks: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit,
    pcawg_lut: dict,
    nonp_lut: dict,
    aliquot_to_sp: dict[str, str],
    target_split: str,
    arm_names: list[str],
    ledger: ProvenanceLedger | None = None,
):
    tgt_set, tgt_list = get_target_chroms(target_split)
    arm_set = set(arm_names)
    raw_by_arm_c: dict[str, dict[str, list[tuple[int, int, str]]]] = {a: {c: [] for c in tgt_list} for a in arm_names}
    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    t0 = time.time()
    n_p_hits = 0
    seen_p = set()
    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    if ledger is not None:
        ledger.record_input_before_read(maf_gz, "track1_pcawg_maf")
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = hdr.index("Reference_Allele"), hdr.index("Tumor_Seq_Allele2"), hdr.index("Tumor_Sample_Barcode"), hdr.index("ref_context")
        for line in fh:
            p = line.split("\t")
            c = "chr" + p[ic] if not p[ic].startswith("chr") else p[ic]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            if p[ivt] != "SNP":
                continue
            sp = aliquot_to_sp.get(p[it])
            if sp is None:
                continue
            ctx = p[iref]
            if len(ctx) < 12:
                continue
            key = canon_mut_key(ctx[9:12].upper(), p[ir], p[ia])
            if key is None:
                continue
            arms = pcawg_lut.get((sp, key[0], key[1]))
            if arms is None:
                continue
            seen_p.add(c)
            pos0 = int(p[ip]) - 1
            did = _did("P:" + sp)
            rb = p[ir].upper()
            for a in arms:
                if a in arm_set:
                    raw_by_arm_c[a][c].append((pos0, did, rb))
            n_p_hits += 1
    if ledger is not None:
        ledger.update_input_chroms(maf_gz, seen_p)
    print(f"   PCAWG {target_split} streamed in {time.time()-t0:.1f}s ({n_p_hits:,} assigned SNVs)", flush=True)

    t1 = time.time()
    n_np_hits = 0
    seen_np = set()
    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    if ledger is not None:
        ledger.record_input_before_read(np_gz, "track1_nonpcawg_simple")
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            if p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            samp = p[1]
            pos0 = int(p[6]) - 1
            s19 = hg19_split[c]
            if pos0 < 1 or pos0 >= len(s19) - 1:
                continue
            key = canon_mut_key(s19[pos0 - 1 : pos0 + 2], p[8], p[9])
            if key is None:
                continue
            arms = nonp_lut.get((samp, key[0], key[1]))
            if arms is None:
                continue
            seen_np.add(c)
            did = _did("N:" + samp)
            rb = p[8].upper()
            for a in arms:
                if a in arm_set:
                    raw_by_arm_c[a][c].append((pos0, did, rb))
            n_np_hits += 1
    if ledger is not None:
        ledger.update_input_chroms(np_gz, seen_np)
    print(f"   nonPCAWG {target_split} streamed in {time.time()-t1:.1f}s ({n_np_hits:,} assigned SNVs)", flush=True)

    out: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    qc_by_arm: dict[str, dict[str, int]] = {}
    for a in arm_names:
        by_c_lists: dict[str, tuple[list[np.ndarray], list[np.ndarray]]] = {c: ([], []) for c in tgt_list}
        n_raw_19 = n_lifted = n_masked = n_refok = 0
        for c in tgt_list:
            recs = raw_by_arm_c[a][c]
            if not recs:
                continue
            n_raw_19 += len(recs)
            pos19 = np.fromiter((r[0] for r in recs), dtype=np.int64, count=len(recs))
            dids = np.fromiter((r[1] for r in recs), dtype=np.int32, count=len(recs))
            rbs = np.fromiter((ord(r[2]) for r in recs), dtype=np.uint8, count=len(recs))
            ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
            if not np.any(ok):
                continue
            q_ci, q_pos, dids, rbs = q_ci[ok], q_pos[ok], dids[ok], rbs[ok]
            n_lifted += int(q_pos.size)
            for ti, tc in enumerate(tgt_list):
                m_t = q_ci == ti
                if not np.any(m_t):
                    continue
                tp, td, tr = q_pos[m_t], dids[m_t], rbs[m_t]
                s38 = hg38_split[tc]
                msk = base_masks[tc]
                inb = (tp >= 75) & (tp < len(s38) - 75)
                tp, td, tr = tp[inb], td[inb], tr[inb]
                if tp.size == 0:
                    continue
                vm = msk[tp]
                tp, td, tr = tp[vm], td[vm], tr[vm]
                n_masked += int(tp.size)
                if tp.size == 0:
                    continue
                s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
                ref_ok = s_bytes[tp] == tr
                tp, td = tp[ref_ok], td[ref_ok]
                n_refok += int(tp.size)
                if tp.size:
                    by_c_lists[tc][0].append(tp)
                    by_c_lists[tc][1].append(td)

        arm_dict: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        n_thinned = 0
        for tc in tgt_list:
            if not by_c_lists[tc][0]:
                arm_dict[tc] = (np.empty(0, np.int64), np.empty(0, np.int32), np.empty(0, np.uint8))
                continue
            tp = np.concatenate(by_c_lists[tc][0])
            td = np.concatenate(by_c_lists[tc][1])
            order = np.lexsort((tp, td))
            tp, td = tp[order], td[order]
            keep = np.zeros(tp.size, dtype=np.bool_)
            last_d, last_p = -1, -10**9
            for idx_k in range(tp.size):
                dc_v, pc_v = int(td[idx_k]), int(tp[idx_k])
                if dc_v != last_d or (pc_v - last_p) >= 200:
                    keep[idx_k] = True
                    last_d, last_p = dc_v, pc_v
            tp, td = tp[keep], td[keep]
            p_ord = np.argsort(tp)
            tp, td = tp[p_ord], td[p_ord]
            s_bytes = np.frombuffer(hg38_split[tc].encode("ascii"), dtype=np.uint8)
            b0, b1, b2 = BASE_ENC[s_bytes[tp - 1]], BASE_ENC[s_bytes[tp]], BASE_ENC[s_bytes[tp + 1]]
            ok_tri = (b0 < 4) & (b1 < 4) & (b2 < 4)
            tp, td = tp[ok_tri], td[ok_tri]
            tri64 = (b0[ok_tri].astype(np.uint8) * 16 + b1[ok_tri].astype(np.uint8) * 4 + b2[ok_tri].astype(np.uint8))
            arm_dict[tc] = (tp, td, tri64)
            n_thinned += int(tp.size)
        out[a] = arm_dict
        qc_by_arm[a] = {
            "n_raw_hg19": int(n_raw_19),
            "n_lifted_hg38_plus": int(n_lifted),
            "n_after_base_mask": int(n_masked),
            "n_after_ref_match": int(n_refok),
            "n_after_200bp_thin": int(n_thinned),
        }
    return out, qc_by_arm


def run_a1_track1_split(
    hg_seqs: dict[str, str],
    muts_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    dyads_by_c: dict[str, np.ndarray] | None,
    mouse_tmpl_m5: dict,
    P_dpss_m5: np.ndarray,
    base_masks: dict[str, np.ndarray],
    target_split: str,
    off_dyad_only: bool,
    seed: int,
    max_n_a1: int = 120000,
) -> dict:
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng([2026, 12, 3, seed])
    all_c, all_p, all_d, all_t = [], [], [], []
    for c in tgt_list:
        if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
            continue
        mp, md, mt = muts_by_c[c]
        if mp.size == 0:
            continue
        if off_dyad_only and dyads_by_c is not None:
            dy = dyads_by_c[c]
            if dy.size > 0:
                idx = np.searchsorted(dy, mp)
                dl = np.where(idx > 0, mp - dy[np.maximum(idx - 1, 0)], 10**9)
                dr = np.where(idx < dy.size, dy[np.minimum(idx, dy.size - 1)] - mp, 10**9)
                off = np.minimum(dl, dr) > 73
            else:
                off = np.ones(mp.size, dtype=np.bool_)
            mp, md, mt = mp[off], md[off], mt[off]
        if mp.size:
            all_c.append(np.full(mp.size, c, dtype=object))
            all_p.append(mp)
            all_d.append(md)
            all_t.append(mt)
    if not all_p:
        return {"n_eligible_a1": 0, "n_paired_a1": 0}
    c_arr, p_arr, d_arr, t_arr = np.concatenate(all_c), np.concatenate(all_p), np.concatenate(all_d), np.concatenate(all_t)
    n_elig_total = int(p_arr.size)
    if n_elig_total > max_n_a1:
        sub_i = np.sort(rng.choice(n_elig_total, size=max_n_a1, replace=False))
        c_arr, p_arr, d_arr, t_arr = c_arr[sub_i], p_arr[sub_i], d_arr[sub_i], t_arr[sub_i]

    uniq_d, d_inv = np.unique(d_arr, return_inverse=True)
    D, F = uniq_d.size, ALL_FREQS.size
    donor_n = np.zeros(D, dtype=np.float64)
    donor_z = {m: np.zeros((D, F), dtype=np.complex128) for m in ("WW-SS", "3ch", "rank12")}
    w_map = {"WW-SS": mouse_tmpl_m5["w_ww"].conj(), "3ch": mouse_tmpl_m5["w3"].conj(), "rank12": mouse_tmpl_m5["w12"].conj()}
    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])

    for c in tgt_list:
        mc = (c_arr == c)
        if not np.any(mc):
            continue
        ps, ds, ts = p_arr[mc], d_inv[mc], t_arr[mc]
        s = hg_seqs[c]
        L_c = len(s)
        s_bytes = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        msk_c = base_masks[c]
        ctrl_p = np.full(ps.size, -1, dtype=np.int64)
        for i_k in range(ps.size):
            p0, t0_tri = int(ps[i_k]), int(ts[i_k])
            cand = p0 + offsets
            cand = cand[(cand >= max(75, p0 - 500)) & (cand < min(L_c - 75, p0 + 501))]
            if cand.size > 0:
                cand = cand[msk_c[cand]]
            if cand.size == 0:
                continue
            b0, b1, b2 = BASE_ENC[s_bytes[cand - 1]], BASE_ENC[s_bytes[cand]], BASE_ENC[s_bytes[cand + 1]]
            hit = np.flatnonzero((b0 * 16 + b1 * 4 + b2) == t0_tri)
            if hit.size > 0:
                ctrl_p[i_k] = int(cand[hit[rng.integers(hit.size)]])
        vp = ctrl_p >= 75
        ps, ctrl_p, ds = ps[vp], ctrl_p[vp], ds[vp]
        for st in range(0, ps.size, 20000):
            en = min(st + 20000, ps.size)
            p_b, cp_b, d_b = ps[st:en], ctrl_p[st:en], ds[st:en]
            Z16_diff = dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_b]), P_dpss_m5) - \
                       dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + 74] for p in cp_b]), P_dpss_m5)
            np.add.at(donor_n, d_b, 1.0)
            for m, w_conj in w_map.items():
                np.add.at(donor_z[m], d_b, np.tensordot(Z16_diff, w_conj, axes=([1], [0])))

    n_pairs = int(donor_n.sum())
    res = {"off_dyad_filter_used": bool(off_dyad_only and dyads_by_c is not None), "n_eligible_a1": n_elig_total, "n_paired_a1": n_pairs, "n_donors_a1": int(np.sum(donor_n > 0))}
    n_perm, n_boot = 1000, 1000
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, D))
    boot_w = np.zeros((n_boot, D), dtype=np.float64)
    if D > 0:
        b_idx = rng.integers(0, D, size=(n_boot, D))
        for bi in range(n_boot):
            boot_w[bi] = np.bincount(b_idx[bi], minlength=D)

    for m in ("WW-SS", "3ch", "rank12"):
        zm = donor_z[m]
        z_bar = zm.sum(axis=0) / max(n_pairs, 1)
        s1_spec = np.abs(z_bar) ** 2
        r_nb, _ = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_spec[:N_ON]))])
        phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
        p_s1 = np.abs((signs @ zm) / max(n_pairs, 1)) ** 2
        p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_spec[:N_ON])))) / (n_perm + 1))
        p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_spec[F0_IDX]))) / (n_perm + 1))
        if D >= 2:
            z_boot_f0 = boot_w @ zm[:, F0_IDX]
            phi_boot = np.array([wrap_deg(float(np.degrees(np.angle(zv)))) for zv in z_boot_f0])
            ci_95, ci_se = circular_phase_ci_deg(phi_pred, phi_boot)
        else:
            ci_95, ci_se = [-180.0, 180.0], 180.0
        var_don = float(np.sum(np.abs(zm[:, F0_IDX]) ** 2)) / max(n_pairs ** 2, 1.0)
        snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_don, 1e-18)))
        res[m] = {
            "P_star_bp": round(p_star, 3),
            "R_nb": round(r_nb, 3),
            "p_FWER_donor_flip_1000": round(p_fwer, 5),
            "p_f0_donor_flip_1000": round(p_f0, 5),
            "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
            "snr_z_f0": round(snr_z, 3),
            "phi_pred_rate_deg": round(phi_pred, 2),
            "phi_pred_ci95_deg": ci_95,
            "phi_pred_se_deg": ci_se,
            "sign_pred": "OUT" if abs(phi_pred) < 90.0 else "IN",
            "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 5),
        }
    return res


def run_a2_track1_split(
    hg_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    sig_by_c: dict[str, tuple[np.ndarray, np.ndarray]],
    n_donors: int,
    phi_pred_a1_deg: float,
    dev_dir_deg: float,
    dyad_ww_info: tuple,
    shift_cache: ExactOEShiftNullCacheSplit,
    target_split: str,
    seed: int,
) -> tuple[dict, np.ndarray]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng([2026, 12, 3, seed])
    _, _, _, phi_dyad_deg, m_ctx = dyad_ww_info
    d_grid = np.arange(-73, 74, dtype=np.float64)
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))

    O_don = np.zeros((n_donors, 147), dtype=np.float64)
    C_don = np.zeros((n_donors, 64), dtype=np.float64)
    for c in tgt_list:
        if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
            continue
        dy = dyads_by_c[c]
        pos_m, don_m = sig_by_c[c]
        if dy.size == 0 or pos_m.size == 0:
            continue
        idx = np.searchsorted(dy, pos_m)
        d_left = np.where(idx > 0, pos_m - dy[np.maximum(idx - 1, 0)], 10**9)
        d_right = np.where(idx < dy.size, pos_m - dy[np.minimum(idx, dy.size - 1)], -10**9)
        use_l = np.abs(d_left) <= 73
        use_r = (~use_l) & (np.abs(d_right) <= 73)
        hit = use_l | use_r
        if not np.any(hit):
            continue
        offs = np.where(use_l[hit], d_left[hit], d_right[hit]) + 73
        dons = don_m[hit]
        np.add.at(O_don, (dons, offs), 1.0)
        s_bytes = np.frombuffer(hg_seqs[c].encode("ascii"), dtype=np.uint8)
        p_hit = pos_m[hit]
        b0, b1, b2 = BASE_ENC[s_bytes[p_hit - 1]], BASE_ENC[s_bytes[p_hit]], BASE_ENC[s_bytes[p_hit + 1]]
        ok3 = (b0 < 4) & (b1 < 4) & (b2 < 4)
        if np.any(ok3):
            tri = b0[ok3].astype(np.int64) * 16 + b1[ok3].astype(np.int64) * 4 + b2[ok3].astype(np.int64)
            np.add.at(C_don, (dons[ok3], tri), 1.0)

    P_ctx_d = m_ctx.astype(np.float64) / np.maximum(m_ctx.sum(axis=1, keepdims=True).astype(np.float64), 1.0)
    E_don = C_don @ P_ctx_d
    O_tot, E_tot = O_don.sum(axis=0), E_don.sum(axis=0)
    n_in_win = int(O_tot.sum())
    r_obs = O_tot / np.maximum(E_tot, 1e-9)
    z_rate = s1_coeffs((r_obs - 1.0)[None, :], d_grid, ALL_FREQS, detrend=True)[0]
    s1_mut = np.abs(z_rate) ** 2
    p_star = float(1.0 / ON_FREQS[int(np.argmax(s1_mut[:N_ON]))])
    r_nb, d_nb = narrowband_metrics(s1_mut[:N_ON], s1_mut[N_ON:])
    obs_max_on = float(s1_mut[:N_ON].max())
    obs_s1_f0 = float(s1_mut[f0_idx])
    amp_f0 = float(abs(z_rate[f0_idx]) / DPSS0_COS_NORM_147)
    phi_rate_deg = wrap_deg(float(np.degrees(-np.angle(z_rate[f0_idx]))))

    rot_a1 = np.exp(1j * np.radians(phi_pred_a1_deg))
    rot_dev = np.exp(1j * np.radians(dev_dir_deg))
    a_rot_a1 = float(np.real(z_rate[f0_idx] * rot_a1))
    a_rot_dev = float(np.real(z_rate[f0_idx] * rot_dev))

    pts_by_c = {c: v[0] for c, v in sig_by_c.items()}
    sh_res = shift_cache.run_exact_shift_perms(pts_by_c, C_don.sum(axis=0), obs_max_on, obs_s1_f0, n_perm=1000, seed=seed + 700)

    B_all = _basis(d_grid, ALL_FREQS, nw=1.0)
    active_d = np.flatnonzero(O_don.sum(axis=1) > 0)
    n_act = active_d.size
    n_boot = 1000
    if n_act > 0:
        W_d = rng.multinomial(n_act, np.full(n_act, 1.0 / n_act), size=n_boot).astype(np.float64)
        bO, bE = W_d @ O_don[active_d], W_d @ E_don[active_d]
        bZ = detrend_quad(bO / np.maximum(bE, 1e-9) - 1.0, d_grid) @ B_all
        bS1 = np.abs(bZ) ** 2
        b_dnb = bS1[:, :N_ON].max(axis=1) - bS1[:, N_ON:].max(axis=1)
        b_arot_a1 = np.real(bZ[:, f0_idx] * rot_a1)
        b_arot_dev = np.real(bZ[:, f0_idx] * rot_dev)
        b_amp = np.abs(bZ[:, f0_idx]) / DPSS0_COS_NORM_147
        b_phi = np.degrees(-np.angle(bZ[:, f0_idx]))
    else:
        b_dnb = b_arot_a1 = b_arot_dev = b_amp = np.zeros(n_boot)
        b_phi = np.full(n_boot, phi_rate_deg)

    phi_ci, phi_se = circular_phase_ci_deg(phi_rate_deg, b_phi)
    res = {
        "n_mut_in_window_obs": n_in_win,
        "n_donors_in_window": int(n_act),
        "mean_shifted_in_win": sh_res["mean_shifted_in_win"],
        "P_star_bp": round(p_star, 4),
        "R_nb_S1_mut": round(r_nb, 3),
        "Delta_nb": round(d_nb, 6),
        "Delta_nb_boot95_ci": [round(float(np.percentile(b_dnb, 2.5)), 6), round(float(np.percentile(b_dnb, 97.5)), 6)],
        "p_FWER_shift_1000": sh_res["p_FWER_shift_1000"],
        "p_f0_shift_1000": sh_res["p_f0_shift_1000"],
        "phi_dyad_WW_deg": round(phi_dyad_deg, 2),
        "phi_rate_deg": round(phi_rate_deg, 2),
        "phi_rate_boot95_ci_deg": phi_ci,
        "phi_rate_se_deg": phi_se,
        "phi_pred_split_A1_deg": round(phi_pred_a1_deg, 2),
        "A_rot_dev_dir": round(a_rot_dev, 5),
        "A_rot_dev_dir_boot95_ci": [round(float(np.percentile(b_arot_dev, 2.5)), 5), round(float(np.percentile(b_arot_dev, 97.5)), 5)],
        "A_rot_vs_split_A1": round(a_rot_a1, 5),
        "A_rot_vs_split_A1_boot95_ci": [round(float(np.percentile(b_arot_a1, 2.5)), 5), round(float(np.percentile(b_arot_a1, 97.5)), 5)],
        "approx_rel_rate_amp_f0": round(amp_f0, 4),
        "approx_rel_rate_amp_boot95_ci": [round(float(np.percentile(b_amp, 2.5)), 4), round(float(np.percentile(b_amp, 97.5)), 4)],
    }
    return res, r_obs


def load_integration_arm_split(
    files: list[Path],
    build: str,
    center_mode: str,
    hg38_split: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit,
    target_split: str,
    seed: int,
    ledger: ProvenanceLedger | None = None,
) -> tuple[dict[str, np.ndarray], dict]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    raw_by_c: dict[str, set[int]] = {c: set() for c in tgt_list}
    n_lines = 0
    for fp in files:
        if ledger is not None:
            ledger.record_input_before_read(fp, f"track2_{center_mode}")
        seen_f = set()
        op = gzip.open if fp.suffix == ".gz" else open
        with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
                    continue
                seen_f.add(c)
                n_lines += 1
                s = int(p[1])
                pos = s if center_mode == "pfv_2bp" else (s + 1 if center_mode == "mlv_4bp" else s)
                raw_by_c[c].add(pos)
        if ledger is not None:
            ledger.update_input_chroms(fp, seen_f)

    by_c_hg38: dict[str, list[np.ndarray]] = {c: [] for c in tgt_list}
    if build == "hg38":
        for c in tgt_list:
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size:
                by_c_hg38[c].append(arr)
    else:
        for c in tgt_list:
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size == 0:
                continue
            ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(fast_lo.chrom_list):
                m = q_ci == ti
                if np.any(m):
                    by_c_hg38[tc].append(q_pos[m])

    thinned: dict[str, np.ndarray] = {}
    n_after_lo = n_valid = n_thin = 0
    for c in tgt_list:
        if not by_c_hg38[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_hg38[c]))
        n_after_lo += int(arr.size)
        L_c = len(hg38_split[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        n_valid += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
        n_thin += int(arr_t.size)
        thinned[c] = arr_t
    return thinned, {
        "n_raw_lines": int(n_lines),
        "n_after_liftover_pre_mask": int(n_after_lo),
        "n_valid_whole147bp": int(n_valid),
        "n_thinned_200bp": int(n_thin),
        "is_half_int_center": center_mode != "hiv_1bp",
    }


def run_a1_track2_split(
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    hg38_split: dict[str, str],
    win_ok: dict[str, np.ndarray],
    mouse_tmpls: dict[float, dict],
    target_split: str,
    seed: int,
    max_n_a1: int = 100000,
    return_mb: bool = False,
):
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng([2026, 12, 4, seed])
    c_to_i = {c: i for i, c in enumerate(tgt_list)}
    all_c, all_p = [], []
    for c in tgt_list:
        pa = pos_by_c[c]
        if pa.size:
            all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int16))
            all_p.append(pa)
    if not all_p:
        empty = {"n_a1_pairs": 0}
        return (empty, {}, {}) if return_mb else empty
    c_arr, p_arr = np.concatenate(all_c), np.concatenate(all_p)
    if p_arr.size > max_n_a1:
        sub = np.sort(rng.choice(p_arr.size, size=max_n_a1, replace=False))
        c_arr, p_arr = c_arr[sub], p_arr[sub]

    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    Ps = {M: build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=M, taper="dpss") for M in (12.0, 15.0)}
    F = ALL_FREQS.size
    mb_map, mb_ids_list, mb_n = {}, [], []
    mb_z = {(M, m): [] for M in (12.0, 15.0) for m in ("WW-SS", "rank12")}

    def _gbi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n)
            mb_map[mb_id] = bi
            mb_ids_list.append(mb_id)
            mb_n.append(0.0)
            for k in mb_z:
                mb_z[k].append(np.zeros(F, dtype=np.complex128))
        return bi

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    r_end = 75 if is_half else 74
    for ci, c in enumerate(tgt_list):
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s, w_ok = hg38_split[c], win_ok[c]
        L_c = len(s)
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
            ctrl_p[i_k] = int(cand[rng.integers(cand.size)])
        ok_p = ctrl_p >= 80
        ps, ctrl_p = ps[ok_p], ctrl_p[ok_p]
        for st in range(0, ps.size, 15000):
            en = min(st + 15000, ps.size)
            p_b, cp_b = ps[st:en], ctrl_p[st:en]
            mbs = ci * 1_000_000 + (p_b // 10_000)
            um, im = np.unique(mbs, return_inverse=True)
            bis = [_gbi(int(m)) for m in um]
            cnts = np.bincount(im, minlength=um.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])
            c_site = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in p_b])
            c_ctl = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in cp_b])
            for M in (12.0, 15.0):
                Z16_diff = dinuc16_gls_batch(c_site, Ps[M]) - dinuc16_gls_batch(c_ctl, Ps[M])
                for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                    zp = np.tensordot(Z16_diff, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                    gr = np.zeros((um.size, F), dtype=np.float64)
                    gi = np.zeros((um.size, F), dtype=np.float64)
                    np.add.at(gr, im, zp.real)
                    np.add.at(gi, im, zp.imag)
                    for ui, bi in enumerate(bis):
                        mb_z[(M, m_name)][bi] += gr[ui] + 1j * gi[ui]

    B, n_pairs = len(mb_n), int(sum(mb_n))
    out = {"n_a1_pairs": n_pairs, "n_macroblocks": B}
    if B < 10 or n_pairs < 100:
        return (out, {}, {}) if return_mb else out
    signs = rng.choice(np.array([-1.0, 1.0]), size=(1000, B))
    mb_n_arr = np.array(mb_n, dtype=np.float64)
    for M in (12.0, 15.0):
        m_res = {}
        for m_name in ("WW-SS", "rank12"):
            Z_mb = np.vstack(mb_z[(M, m_name)])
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
            m_res[m_name] = {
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
        out[f"M{int(M)}"] = m_res
    if return_mb:
        return out, {mb_ids_list[i]: mb_z[(12.0, "rank12")][i] for i in range(B)}, {mb_ids_list[i]: mb_n[i] for i in range(B)}
    return out


def filter_and_thin_split(
    raw_by_c: dict[str, np.ndarray],
    hg38_split: dict[str, str],
    win_ok: dict[str, np.ndarray],
    lo: FastChainLiftOverSplit | None,
    target_split: str,
    seed: int,
    max_raw_per_c: int = 800000,
) -> tuple[dict[str, np.ndarray], dict]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng(seed)
    by_c_tgt: dict[str, list[np.ndarray]] = {c: [] for c in tgt_list}
    n_raw = 0
    for c in tgt_list:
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
                m = q_ci == ti
                if np.any(m):
                    by_c_tgt[tc].append(q_pos[m])
    thinned = {}
    n_after_lo = n_val = n_thin = 0
    for c in tgt_list:
        if not by_c_tgt[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_tgt[c]))
        n_after_lo += int(arr.size)
        L_c = len(hg38_split[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        n_val += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + zlib.crc32(c.encode()) % 10000)
        n_thin += int(arr_t.size)
        thinned[c] = arr_t
    return thinned, {"n_raw": n_raw, "n_after_liftover_pre_mask": n_after_lo, "n_valid_whole147bp": n_val, "n_thinned_200bp": n_thin}


def run_a1_track4_split(
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    mask_M: float,
    hg38_split: dict[str, str],
    win_ok: dict[str, np.ndarray],
    tmpl: dict,
    match_dinuc_at_center: bool,
    target_split: str,
    seed: int,
    max_n_a1: int = 80000,
    return_mb: bool = False,
    return_spectrum: bool = False,
):
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng([2026, 12, 4, seed])
    c_to_i = {c: i for i, c in enumerate(tgt_list)}
    all_c, all_p = [], []
    for c in tgt_list:
        pa = pos_by_c[c]
        if pa.size:
            all_c.append(np.full(pa.size, c_to_i[c], dtype=np.int16))
            all_p.append(pa)
    if not all_p:
        empty = {"n_a1_pairs": 0}
        return (empty, {}, {}) if return_mb else empty
    c_arr, p_arr = np.concatenate(all_c), np.concatenate(all_p)
    if p_arr.size > max_n_a1:
        sub = np.sort(rng.choice(p_arr.size, size=max_n_a1, replace=False))
        c_arr, p_arr = c_arr[sub], p_arr[sub]

    t_coord = T_STEP_147_HALF if is_half else T_STEP_146
    P_m = build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=mask_M, taper="dpss")
    F = ALL_FREQS.size
    mb_map, mb_ids_list, mb_n = {}, [], []
    mb_z = {"WW-SS": [], "rank12": []}

    def _gbi(mid_k: int) -> int:
        bi = mb_map.get(mid_k)
        if bi is None:
            bi = len(mb_n)
            mb_map[mid_k] = bi
            mb_ids_list.append(mid_k)
            mb_n.append(0.0)
            mb_z["WW-SS"].append(np.zeros(F, dtype=np.complex128))
            mb_z["rank12"].append(np.zeros(F, dtype=np.complex128))
        return bi

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    r_end = 75 if is_half else 74
    for ci, c in enumerate(tgt_list):
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s, w_ok = hg38_split[c], win_ok[c]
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
        for st in range(0, ps.size, 15000):
            en = min(st + 15000, ps.size)
            p_b, cp_b = ps[st:en], ctrl_p[st:en]
            mbs = ci * 1_000_000 + (p_b // 10_000)
            um, im = np.unique(mbs, return_inverse=True)
            bis = [_gbi(int(m)) for m in um]
            cnts = np.bincount(im, minlength=um.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])
            Z16_d = dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in p_b]), P_m) - \
                    dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in cp_b]), P_m)
            for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                zp = np.tensordot(Z16_d, tmpl[w_key].conj(), axes=([1], [0]))
                gr = np.zeros((um.size, F), dtype=np.float64)
                gi = np.zeros((um.size, F), dtype=np.float64)
                np.add.at(gr, im, zp.real)
                np.add.at(gi, im, zp.imag)
                for ui, bi in enumerate(bis):
                    mb_z[m_name][bi] += gr[ui] + 1j * gi[ui]

    B, n_pairs = len(mb_n), int(sum(mb_n))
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
        entry = {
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
        if return_spectrum and m_name == "rank12":
            entry["s1_spectrum_all_freqs"] = [round(float(x), 8) for x in s1_spec]
            entry["all_freqs_bp_inv"] = [round(float(x), 7) for x in ALL_FREQS]
        out[m_name] = entry
    if return_mb:
        return out, {mb_ids_list[i]: mb_z["rank12"][i] for i in range(B)}, {mb_ids_list[i]: mb_n[i] for i in range(B)}
    return out


# =============================================================================
# VAULT_FINAL TRACK RUNNERS (TRACKS 1, 2, 4)
# =============================================================================

def _run_track1_vault(hg38_v, base_masks, dy_int, fast_lo, mouse_tmpl_m5, ledger: ProvenanceLedger) -> dict:
    t0 = time.time()
    print("\n=== TRACK 1 (VAULT_FINAL): 6 Carried-Forward Pan-Cancer Arms ===", flush=True)
    record_signature_table_inputs(ledger)
    hg19_v, _ = load_hg_split(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", "VAULT_FINAL", ledger, "reference_fasta_hg19")
    pcawg_lut, nonp_lut, _, aliquot_to_sp = build_signature_lookups()
    arm_names = [a for a, *_ in T1_CARRIED]
    muts_all, qc_all = parse_track1_mutations_split(hg19_v, hg38_v, base_masks, fast_lo, pcawg_lut, nonp_lut, aliquot_to_sp, "VAULT_FINAL", arm_names, ledger)
    del hg19_v, pcawg_lut, nonp_lut
    gc.collect()

    info_int = compute_dyad_ww_and_ctx64_split(hg38_v, dy_int, "VAULT_FINAL")
    print(f"   VAULT_FINAL HeLa dyads WW-SS phi(f0) = {info_int[3]}°", flush=True)
    shift_cache_3mer = ExactOEShiftNullCacheSplit(hg38_v, dy_int, "VAULT_FINAL", k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
    P_dpss_m5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
    _, vault_list = get_target_chroms("VAULT_FINAL")

    arms_out, curves = {}, {}
    for arm, tier, dev_dir, s_off, s_all, s_a2 in T1_CARRIED:
        m_dict = muts_all[arm]
        dc: dict[int, int] = defaultdict(int)
        n_mut = 0
        for c in vault_list:
            _, md, _ = m_dict[c]
            n_mut += int(md.size)
            if md.size:
                u, cnt = np.unique(md, return_counts=True)
                for ui, civ in zip(u, cnt):
                    dc[int(ui)] += int(civ)
        arr_d = np.array(list(dc.values()), dtype=np.float64)
        kish = float((arr_d.sum() ** 2) / (arr_d ** 2).sum()) if arr_d.size else 0.0

        a1_off = run_a1_track1_split(hg38_v, m_dict, dy_int, mouse_tmpl_m5, P_dpss_m5, base_masks, "VAULT_FINAL", off_dyad_only=True, seed=s_off)
        a1_all = run_a1_track1_split(hg38_v, m_dict, None, mouse_tmpl_m5, P_dpss_m5, base_masks, "VAULT_FINAL", off_dyad_only=False, seed=s_all)
        local_dids = sorted(dc.keys())
        g_to_l = {g: i for i, g in enumerate(local_dids)}
        sig_by_c = {c: (m_dict[c][0], np.fromiter((g_to_l[int(x)] for x in m_dict[c][1]), dtype=np.int32, count=m_dict[c][1].size)) for c in vault_list}
        phi_a1 = float(a1_off["rank12"]["phi_pred_rate_deg"])
        r_a2, r_obs = run_a2_track1_split(hg38_v, dy_int, sig_by_c, len(local_dids), phi_a1, dev_dir, info_int, shift_cache_3mer, "VAULT_FINAL", seed=s_a2)
        arms_out[arm] = {
            "tier": tier,
            "expected_dev_dir_deg": dev_dir,
            "n_mut_vault_thinned": int(n_mut),
            "filtering_qc": qc_all[arm],
            "n_donors_nonzero": int(arr_d.size),
            "kish_N_donors_eff": round(kish, 2),
            "A1_off_dyad_mouseMC": a1_off,
            "A1_all_VAULT_mouseMC": a1_all,
            "A2_HeLa_chem_shiftm1": r_a2,
        }
        curves[arm] = [round(float(x), 6) for x in r_obs]
        print(
            f"   [{arm:10s}] N={n_mut:7,d} (A2={r_a2['n_mut_in_window_obs']:6,d}) | A1 z={a1_off['rank12']['snr_z_f0']:4.1f} φ={phi_a1:+6.1f}° (p={a1_off['rank12']['p_FWER_donor_flip_1000']:.3f}) | "
            f"A2 amp={r_a2['approx_rel_rate_amp_f0']:.4f} R_nb={r_a2['R_nb_S1_mut']:5.1f} Δ_lo={r_a2['Delta_nb_boot95_ci'][0]:+.4f} p={r_a2['p_FWER_shift_1000']:.3f} φ={r_a2['phi_rate_deg']:+6.1f}° A_rot_lo={r_a2['A_rot_dev_dir_boot95_ci'][0]:+.3f}",
            flush=True,
        )

    out_p = RES_DIR / "audit3_vault_track1.json"
    out = {
        "track": "Track1_PanCancer_VAULT_FINAL",
        "split": "VAULT_FINAL_ONLY",
        "chroms_processed": vault_list,
        "runtime_sec": round(time.time() - t0, 1),
        "ww_dyad_curve": [round(float(x), 6) for x in info_int[0]],
        "arms": arms_out,
        "plot_curves": curves,
    }
    with open(out_p, "x", encoding="utf-8") as ofh:
        ofh.write(json.dumps(out, indent=2) + "\n")
    ledger.record_output(out_p, "audit3_track1_json")
    return out


def _run_track2_vault(hg38_v, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, sc_int, sc_half, ledger: ProvenanceLedger) -> dict:
    t0 = time.time()
    print("\n=== TRACK 2 (VAULT_FINAL): PFV WT vs Naked (+ SHL ±3.5) & MLV_K562_WT ===", flush=True)
    arm_specs = [
        ("PFV_Cellular_WT_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp", False, 180.0, 4000, 4100, 4200),
        ("PFV_InVitro_NakedDNA_hg38", [T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", True, 180.0, 4001, 4101, 4201),
        ("MLV_K562_WT", [T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp", False, 180.0, 4002, 4102, 4202),
    ]
    arms_out, curves, mb_store = {}, {}, {}
    for arm_name, files, build, cmode, is_nak, dev_dir, s_ld, s_a1, s_a2 in arm_specs:
        pos_by_c, meta = load_integration_arm_split(files, build, cmode, hg38_v, win_ok, fast_lo, "VAULT_FINAL", seed=s_ld, ledger=ledger)
        is_half = meta["is_half_int_center"]
        need_mb = arm_name in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38")
        if need_mb:
            a1, mb_z1, mb_n1 = run_a1_track2_split(pos_by_c, is_half, hg38_v, win_ok, mouse_tmpls, "VAULT_FINAL", seed=s_a1, return_mb=True)
        else:
            a1 = run_a1_track2_split(pos_by_c, is_half, hg38_v, win_ok, mouse_tmpls, "VAULT_FINAL", seed=s_a1)
        phi_p = a1.get("M12", {}).get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = sc_half if is_half else sc_int
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_generic_split(arm_name, pos_by_c, is_half, hg38_v, dy_int, m4_int, m4_half, phi_p, dev_dir, sc_use, "VAULT_FINAL", seed=s_a2, a1_mask_M_bp=12.0, return_mb=True)
            mb_store[arm_name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_p)
        else:
            a2, r_obs = run_a2_generic_split(arm_name, pos_by_c, is_half, hg38_v, dy_int, m4_int, m4_half, phi_p, dev_dir, sc_use, "VAULT_FINAL", seed=s_a2, a1_mask_M_bp=12.0)
        arms_out[arm_name] = {"build": build, "center_mode": cmode, "is_naked_control": is_nak, "n_files": len(files), "counts": meta, "A1_mapfree_mouseMC": a1, "A2_HeLa_chem_shiftm1": a2}
        curves[arm_name] = [round(float(x), 6) for x in r_obs]
        mc12 = a1.get("M12", {}).get("rank12", {})
        print(
            f"   [{arm_name:26s}] N_thin={meta['n_thinned_200bp']:7,d} | A1 M12 z={mc12.get('snr_z_f0',0):4.1f} R_nb={mc12.get('R_nb',0):4.1f} p={mc12.get('p_FWER_mb_flip_1000',1):.3f} φ={mc12.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 n={a2.get('n_in_window',0):7,d} amp={a2.get('approx_rel_rate_amp_f0',0):.4f} R_nb={a2.get('R_nb_S1_mut',0):5.1f} Δ_lo={a2.get('Delta_nb_boot95_ci',[0])[0]:+.4f} p={a2.get('p_FWER_shift_1000',1):.3f} φ={a2.get('phi_rate_deg',0):+6.1f}° SHL3.5={a2.get('shl35_docking',{}).get('excess_over_local_flank',0):+.3f}",
            flush=True,
        )

    zc1, nc1, oc2, ec2, phc = mb_store["PFV_Cellular_WT_hg38"]
    zn1, nn1, on2, en2, _ = mb_store["PFV_InVitro_NakedDNA_hg38"]
    direct_pfv = {
        "A1_M12_rank12": compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=4301),
        "A2_HeLa_chem_dev_dir_180": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, 180.0, n_perm=1000, n_boot=1000, seed=4302),
        "A2_HeLa_chem_vs_split_A1": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=4302),
    }
    rng_sh = np.random.default_rng(4303)
    all_mbs = sorted(set(oc2.keys()) | set(on2.keys()))
    z0 = np.zeros(146, dtype=np.float64)
    Oc_m, On_m = np.vstack([oc2.get(m, z0) for m in all_mbs]), np.vstack([on2.get(m, z0) for m in all_mbs])
    ec_s, en_s = ec2 / max(float(ec2.sum()), 1e-9), en2 / max(float(en2.sum()), 1e-9)
    obs_diff_shl = _compute_shl35_metric(Oc_m.sum(0) / np.maximum(Oc_m.sum() * ec_s, 1e-9), T_STEP_146)[3] - \
                   _compute_shl35_metric(On_m.sum(0) / np.maximum(On_m.sum() * en_s, 1e-9), T_STEP_146)[3]
    b_shl_d = np.empty(1000, dtype=np.float64)
    B_s = len(all_mbs)
    for bi in range(1000):
        ix = rng_sh.integers(0, B_s, size=B_s)
        boc, bon = Oc_m[ix].sum(0), On_m[ix].sum(0)
        b_shl_d[bi] = _compute_shl35_metric(boc / np.maximum(boc.sum() * ec_s, 1e-9), T_STEP_146)[3] - \
                      _compute_shl35_metric(bon / np.maximum(bon.sum() * en_s, 1e-9), T_STEP_146)[3]
    direct_pfv["SHL35_cell_minus_naked"] = {
        "excess_diff": round(float(obs_diff_shl), 4),
        "boot95_ci": [round(float(np.percentile(b_shl_d, 2.5)), 4), round(float(np.percentile(b_shl_d, 97.5)), 4)],
        "p_boot_prop_diff_gt0": round(float((1 + np.sum(b_shl_d <= 0.0)) / 1001.0), 5),
    }
    print(f"   [DIRECT PFV WT vs NAKED] A1 diff={direct_pfv['A1_M12_rank12']['amp_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A1_M12_rank12']['amp_diff_boot95_ci']} p={direct_pfv['A1_M12_rank12']['p_FWER_cell_vs_naked_swap_1000']} | A2 A_rot_diff={direct_pfv['A2_HeLa_chem_dev_dir_180']['A_rot_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A2_HeLa_chem_dev_dir_180']['A_rot_diff_boot95_ci']} p={direct_pfv['A2_HeLa_chem_dev_dir_180']['p_FWER_cell_vs_naked_swap_1000']} | SHL3.5 diff={direct_pfv['SHL35_cell_minus_naked']['excess_diff']:+.3f} CI={direct_pfv['SHL35_cell_minus_naked']['boot95_ci']}", flush=True)

    _, vault_list = get_target_chroms("VAULT_FINAL")
    out_p = RES_DIR / "audit3_vault_track2.json"
    out = {
        "track": "Track2_Retroviral_VAULT_FINAL",
        "split": "VAULT_FINAL_ONLY",
        "chroms_processed": vault_list,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
        "direct_pfv_cell_vs_naked": direct_pfv,
        "plot_curves": curves,
    }
    with open(out_p, "x", encoding="utf-8") as ofh:
        ofh.write(json.dumps(out, indent=2) + "\n")
    ledger.record_output(out_p, "audit3_track2_json")
    return out


def _load_bed_split(
    path: Path,
    shift_start: int,
    target_split: str,
    ledger: ProvenanceLedger | None = None,
    role: str = "track4_bed",
) -> dict[str, np.ndarray]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    if ledger is not None:
        ledger.record_input_before_read(path, role)
    by_c: dict[str, list[int]] = {c: [] for c in tgt_list}
    seen_c: dict[str, int] = defaultdict(int)
    sz_mb = path.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or (line[0] in ("#", "t", "b") and line.startswith(("track", "browser", "#"))):
                continue
            p = line.split("\t")
            c = p[0]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            seen_c[c] += 1
            if stride > 1 and (seen_c[c] % stride) != 0:
                continue
            by_c[c].append(int(p[1]) + shift_start)
    if ledger is not None:
        ledger.update_input_chroms(path, set(seen_c.keys()))
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def _stream_cfdna_region_split(
    source_path: str,
    c: str,
    rng_s: str,
    tgt_set: set[str],
    target_split: str,
    label: str,
) -> tuple[str, np.ndarray, set[str], int]:
    if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
        return c, np.empty(0, dtype=np.int64), set(), 0
    proc = subprocess.Popen([TABIX_BIN, source_path, f"{c}:{rng_s}"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.stdout is None:
        raise RuntimeError(f"tabix stdout pipe missing for {label} {c}:{rng_s}")
    out_c: list[int] = []
    seen_c: set[str] = set()
    n_lines = 0
    i_s = 0
    for line in proc.stdout:
        p = line.split("\t")
        if (target_split == "DEV" and is_vault_final("human", p[0])) or p[0] not in tgt_set:  # VERY FIRST PER-LINE GUARD
            continue
        seen_c.add(p[0])
        n_lines += 1
        if int(p[3]) < 30:
            continue
        s, e = int(p[1]), int(p[2])
        if 100 <= (e - s) <= 150:
            i_s += 1
            if (i_s % 3) == 0:
                st = p[4].strip()
                out_c.append(s if st == "+" else (e - 1))
    _, err_txt = proc.communicate()
    if proc.returncode != 0:
        raise RuntimeError(f"tabix failed on {label} {c}:{rng_s}: {err_txt}")
    return c, np.array(out_c, dtype=np.int64), seen_c, n_lines


def _load_cfdna_short_split(
    bgz_path: Path,
    regions: list[tuple[str, str]],
    target_split: str,
    ledger: ProvenanceLedger | None = None,
    role: str = "track4_cfdna_bgz",
) -> dict[str, np.ndarray]:
    """Steer 36 compliant local-only cfDNA loader: requires BOTH local .bgz AND .tbi and hashes BOTH before read."""
    tgt_set, tgt_list = get_target_chroms(target_split)
    tbi_path = Path(str(bgz_path) + ".tbi")
    if not bgz_path.exists():
        raise FileNotFoundError(f"REFUSED[MISSING_LOCAL_CFDNA]: download local copy before running AUDIT 3: {bgz_path}")
    if not tbi_path.exists():
        raise FileNotFoundError(f"REFUSED[MISSING_LOCAL_TBI]: download local tabix index before running AUDIT 3: {tbi_path}")
    if ledger is not None:
        ledger.record_input_before_read(bgz_path, role)
        ledger.record_input_before_read(tbi_path, f"{role}_tbi_index")
    short_5p: dict[str, np.ndarray] = {c: np.empty(0, dtype=np.int64) for c in tgt_list}
    seen_c: set[str] = set()
    with ThreadPoolExecutor(max_workers=min(5, max(1, len(regions)))) as ex:
        futs = [
            ex.submit(_stream_cfdna_region_split, str(bgz_path), c, rng_s, tgt_set, target_split, bgz_path.name)
            for c, rng_s in regions
        ]
        for fut in futs:
            c, arr, sc, _ = fut.result()
            if c in tgt_set:
                short_5p[c] = arr
                seen_c |= sc
    if ledger is not None:
        ledger.update_input_chroms(bgz_path, seen_c)
        ledger.update_input_chroms(tbi_path, seen_c)
    return short_5p


def _load_1000g_rare_noncpg_split(
    vcf_paths: list[Path],
    hg38_split: dict[str, str],
    target_split: str,
    ledger: ProvenanceLedger | None = None,
) -> dict[str, np.ndarray]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    out: dict[str, list[int]] = {c: [] for c in tgt_list}
    for vp in vcf_paths:
        if ledger is not None:
            ledger.record_input_before_read(vp, f"track4_1000g_nygc_{target_split.lower()}_vcf")
            tbi = Path(str(vp) + ".tbi")
            if tbi.exists():
                ledger.record_input_before_read(tbi, f"track4_1000g_nygc_{target_split.lower()}_vcf_tbi")
        seen_c = set()
        with gzip.open(vp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                p = line.split("\t", 8)
                c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
                if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                    continue
                if p[6] not in ("PASS", "."):
                    continue
                ref, alt = p[3], p[4]
                if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                    continue
                ac = -1
                for tok in p[7].split(";", 4):
                    if tok.startswith("AC="):
                        try:
                            ac = int(tok[3:])
                        except ValueError:
                            ac = -1
                if not (2 <= ac <= 5):
                    continue
                pos0 = int(p[1]) - 1
                s_c = hg38_split[c]
                if pos0 < 2 or pos0 >= len(s_c) - 2:
                    continue
                is_cpg = (ref == "C" and alt == "T" and s_c[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s_c[pos0 - 1] == "C")
                if not is_cpg:
                    seen_c.add(c)
                    out[c].append(pos0)
        if ledger is not None:
            ledger.update_input_chroms(vp, seen_c)
    return {c: np.array(v, dtype=np.int64) for c, v in out.items()}


def _run_track4_vault(hg38_v, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, sc_int, sc_half, ledger: ProvenanceLedger) -> dict:
    t0 = time.time()
    print("\n=== TRACK 4 (VAULT_FINAL): UV CPD Cell/Naked, GM12878, 3-Donor cfDNA, & 1000G chr16+chr20 A1 ===", flush=True)
    arms_out, curves, mb_store = {}, {}, {}

    def _run_t4(name, subarm, raw_by_c, needs_lo, is_half, mask_M, dev_dir, seed, need_mb=False, sc_ov=None, dy_ov=None, m4_ov=None, ret_spec=False):
        pos_by_c, counts = filter_and_thin_split(raw_by_c, hg38_v, win_ok, fast_lo if needs_lo else None, "VAULT_FINAL", seed=seed)
        if need_mb:
            a1, mb_z1, mb_n1 = run_a1_track4_split(pos_by_c, is_half, mask_M, hg38_v, win_ok, mouse_tmpls[mask_M], True, "VAULT_FINAL", seed=seed + 100, max_n_a1=80000, return_mb=True)
        else:
            a1 = run_a1_track4_split(pos_by_c, is_half, mask_M, hg38_v, win_ok, mouse_tmpls[mask_M], True, "VAULT_FINAL", seed=seed + 100, max_n_a1=80000, return_spectrum=ret_spec)
        phi_p = a1.get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = sc_ov if sc_ov is not None else (sc_half if is_half else sc_int)
        dy_use = dy_ov if dy_ov is not None else dy_int
        m4i_u, m4h_u = m4_ov if m4_ov is not None else (m4_int, m4_half)
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_generic_split(name, pos_by_c, is_half, hg38_v, dy_use, m4i_u, m4h_u, phi_p, dev_dir, sc_use, "VAULT_FINAL", seed=seed + 200, a1_mask_M_bp=mask_M, return_mb=True)
            mb_store[name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_p)
        else:
            a2, r_obs = run_a2_generic_split(name, pos_by_c, is_half, hg38_v, dy_use, m4i_u, m4h_u, phi_p, dev_dir, sc_use, "VAULT_FINAL", seed=seed + 200, a1_mask_M_bp=mask_M)
        arms_out[name] = {"subarm": subarm, "is_half_int": is_half, "is_naked_control": subarm == "4a_Naked", "mask_M_bp": mask_M, "counts": counts, "A1_mapfree_mouseMC": a1, "A2_chem_overlay": a2}
        curves[name] = [round(float(x), 6) for x in r_obs]
        mc = a1.get("rank12", {})
        print(
            f"   [{name:34s}] N_thin={counts['n_thinned_200bp']:7,d} | A1(M={mask_M:.0f}) z={mc.get('snr_z_f0',0):5.1f} R_nb={mc.get('R_nb',0):4.1f} p={mc.get('p_FWER_mb_flip_1000',1):.3f} φ={mc.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 n={a2.get('n_in_window',0):7,d} amp={a2.get('approx_rel_rate_amp_f0',0):.4f} R_nb={a2.get('R_nb_S1_mut',0):5.1f} Δ_lo={a2.get('Delta_nb_boot95_ci',[0])[0]:+.4f} p={a2.get('p_FWER_shift_1000',1):.3f} φ={a2.get('phi_rate_deg',0):+6.1f}°",
            flush=True,
        )

    _run_t4("UV_CPD_Cellular_GSE119249", "4a_UV", _load_bed_split(T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz", 0, "VAULT_FINAL", ledger, "track4_uv_cpd_cell"), True, True, 6.0, 0.0, 6001, need_mb=True)
    _run_t4("UV_CPD_NakedDNA_GSE119249", "4a_Naked", _load_bed_split(T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz", 0, "VAULT_FINAL", ledger, "track4_uv_cpd_naked"), True, True, 6.0, 0.0, 6002, need_mb=True)
    f_gm = T4_DIR / "GSM2585717_GCPDA36.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz"
    if not f_gm.exists():
        raise FileNotFoundError(f"Missing required GM12878 UV CPD BED: {f_gm}")
    _run_t4("UV_CPD_GM12878_GSE98025", "4a_UV", _load_bed_split(f_gm, 4, "VAULT_FINAL", ledger, "track4_uv_cpd_gm12878"), True, True, 6.0, 0.0, 6010 + zlib.crc32(b"UV_CPD_GM12878_GSE98025") % 500)

    zc1, nc1, oc2, ec2, phc = mb_store["UV_CPD_Cellular_GSE119249"]
    zn1, nn1, on2, en2, _ = mb_store["UV_CPD_NakedDNA_GSE119249"]
    direct_uv = {
        "UV_CPD_Cell_vs_Naked_GSE119249": {
            "A1_M6_rank12": compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=6501),
            "A2_HeLa_chem_dev_dir_0": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, 0.0, n_perm=1000, n_boot=1000, seed=6502),
            "A2_HeLa_chem_vs_split_A1": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=6502),
        }
    }
    d1, d2 = direct_uv["UV_CPD_Cell_vs_Naked_GSE119249"]["A1_M6_rank12"], direct_uv["UV_CPD_Cell_vs_Naked_GSE119249"]["A2_HeLa_chem_dev_dir_0"]
    print(f"   [DIRECT UV CPD Cell vs Naked] A1 diff={d1['amp_diff_cell_minus_naked']:+.4f} CI={d1['amp_diff_boot95_ci']} p={d1['p_FWER_cell_vs_naked_swap_1000']} | A2 A_rot_diff={d2['A_rot_diff_cell_minus_naked']:+.4f} CI={d2['A_rot_diff_boot95_ci']} p={d2['p_FWER_cell_vs_naked_swap_1000']}", flush=True)

    # Primary IH02 cfDNA + 2 O.J.R.-authorized Snyder-2016 deep healthy donors (IH01, BH01) — local pre-downloaded & pre-hashed ONLY (Steer 36)
    cf_ih02 = _load_cfdna_short_split(T4_DIR / "EE86275.hg38.frag.tsv.bgz", VAULT_CFDNA_REGIONS, "VAULT_FINAL", ledger, "track4_cfdna_ih02_bgz")
    _run_t4("cfDNA_Short_100_150_5pEnd", "4c_cfDNA", cf_ih02, False, False, 6.0, 0.0, 6201)
    for arm_nm, eid, _, seed_d in CFDNA_EXTRA_DONORS:
        local_bgz = T4_DIR / f"{eid}.hg38.frag.tsv.bgz"
        cf_x = _load_cfdna_short_split(local_bgz, VAULT_CFDNA_REGIONS, "VAULT_FINAL", ledger, f"track4_cfdna_{eid.lower()}_bgz")
        _run_t4(arm_nm, "4c_cfDNA_extra_donor", cf_x, False, False, 6.0, 0.0, seed_d)

    # Separate A1-only sequence-level germline cell: 1000G chr16 + chr20 Rare_AC2_5_nonCpG
    vcf16 = T4_DIR / "1kGP_high_coverage_Illumina.chr16.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    vcf20 = T4_DIR / "1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    g_rare_non = _load_1000g_rare_noncpg_split([vcf16, vcf20], hg38_v, "VAULT_FINAL", ledger)
    _, vault_list = get_target_chroms("VAULT_FINAL")
    dy_16_20 = {c: (dy_int[c] if c in ("chr16", "chr20") else np.empty(0, dtype=np.int64)) for c in vault_list}
    m4_16_20 = precompute_dyad_4mer_split(hg38_v, dy_16_20, "VAULT_FINAL")
    sc_16_20 = ExactOEShiftNullCacheSplit(hg38_v, dy_16_20, "VAULT_FINAL", k_mer=4, is_half=False, k_shifts=16, block_bp=1_000_000, seed=6650)
    _run_t4("Germline_1000G_Rare_AC2_5_nonCpG", "4d_Germline_A1_only", g_rare_non, False, False, 5.0, 180.0, 6601, sc_ov=sc_16_20, dy_ov=dy_16_20, m4_ov=m4_16_20, ret_spec=True)

    out_p = RES_DIR / "audit3_vault_track4.json"
    out = {
        "track": "Track4_Damage_cfDNA_Germline_VAULT_FINAL",
        "split": "VAULT_FINAL_ONLY",
        "chroms_processed": vault_list,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
        "direct_uv_cell_vs_naked": direct_uv,
        "plot_curves": curves,
    }
    with open(out_p, "x", encoding="utf-8") as ofh:
        ofh.write(json.dumps(out, indent=2) + "\n")
    ledger.record_output(out_p, "audit3_track4_json")
    return out


# =============================================================================
# EVALUATOR (--summarize — NO PLOTTING; PLOTS LIVE IN pilot/audit3_plot_figures.py)
# =============================================================================

def _sign_of(deg: float) -> str:
    return "OUT" if abs(wrap_deg(deg)) < 90.0 else "IN"


_RUNNER_SCRIPTS = [Path(__file__)] + [REPO_ROOT / s for s in ALL_TRANSITIVE_CORE_SCRIPTS]


def evaluate_summary_from_dicts(
    dev_t1: dict,
    dev_t2_raw: dict,
    dev_t4: dict,
    dev_1kg: dict,
    val_sum: dict,
    vt1: dict,
    vt2: dict,
    vt4: dict,
) -> dict:
    """Pure deterministic evaluator (testable on fixed PASS/FAIL fixtures in Steer 37 parity suite)."""
    dev_t2 = dev_t2_raw["arms"]
    val_by_arm = {r["arm"]: r for r in val_sum["tier1_arms"] + val_sum["tier2_arms"]}

    def _eval_std(name, track, group, exp_s, dev_phi, dev_amp, v_a2, v_a1_phi, v_a1_joint, v_n_a2):
        vp = float(v_a2["phi_rate_deg"])
        va = float(v_a2["approx_rel_rate_amp_f0"])
        pv = float(v_a2["p_FWER_shift_1000"])
        rnb = float(v_a2["R_nb_S1_mut"])
        dlo = float(v_a2["Delta_nb_boot95_ci"][0])
        alo = float(v_a2["A_rot_dev_dir_boot95_ci"][0])
        dphi = abs(wrap_deg(vp - dev_phi))
        ar = va / max(dev_amp, 1e-9)
        ci = pv <= 0.05
        cii = (rnb >= 2.0) and (dlo > 0.0)
        ciii = (_sign_of(vp) == exp_s) and (dphi <= 30.0) and (_sign_of(v_a1_phi) == _sign_of(vp))
        civ = alo > 0.0
        cv = 0.5 <= ar <= 2.0
        return {
            "arm": name, "track": track, "group": group, "expected_sign": exp_s, "vault_a2_n": int(v_n_a2),
            "dev_phi_deg": round(dev_phi, 2), "vault_phi_deg": round(vp, 2), "abs_dphi_vs_dev_deg": round(dphi, 2),
            "valdev_phi_deg": val_by_arm.get(name, {}).get("val_phi_deg"),
            "vault_a1_phi_deg": round(v_a1_phi, 2), "vault_a1_passes_joint_gate": bool(v_a1_joint),
            "dev_amp_f0": round(dev_amp, 4), "vault_amp_f0": round(va, 4), "amp_ratio_vault_over_dev": round(ar, 3),
            "valdev_amp_f0": val_by_arm.get(name, {}).get("val_amp_f0"),
            "vault_R_nb": round(rnb, 3), "vault_Delta_nb_lo95": round(dlo, 5), "vault_p_FWER": round(pv, 5),
            "vault_A_rot_dev_dir": round(float(v_a2["A_rot_dev_dir"]), 4), "vault_A_rot_dev_dir_lo95": round(alo, 4),
            "criteria": {"i_p_le_005": ci, "ii_Rnb_and_DeltaNb": cii, "iii_sign_and_phase30": ciii, "iv_Arot_lo95_gt0": civ, "v_amp_factor2": cv},
            "PASS_ALL_5": bool(ci and cii and ciii and civ and cv),
        }

    def _eval_paired(name, track, group, exp_s, dev_phi, dev_amp, vc_a2, vn_a2, vc_a1_phi, vc_a1_j, vn_a1_j, d_a1, d_a2):
        vp = float(vc_a2["phi_rate_deg"])
        va = float(vc_a2["approx_rel_rate_amp_f0"])
        p_sw = float(d_a2["p_FWER_cell_vs_naked_swap_1000"])
        p_sh = float(vc_a2["p_FWER_shift_1000"])
        rnb = float(vc_a2["R_nb_S1_mut"])
        dlo = float(vc_a2["Delta_nb_boot95_ci"][0])
        ard_lo = float(d_a2["A_rot_diff_boot95_ci"][0])
        a1d_lo = float(d_a1["amp_diff_boot95_ci"][0])
        dphi = abs(wrap_deg(vp - dev_phi))
        ar = va / max(dev_amp, 1e-9)
        ci = (p_sw <= 0.05) and (p_sh <= 0.05)
        cii = (rnb >= 2.0) and (dlo > 0.0)
        ciii = (_sign_of(vp) == exp_s) and (dphi <= 30.0) and (_sign_of(vc_a1_phi) == _sign_of(vp))
        civ = (ard_lo > 0.0) and (a1d_lo > 0.0) and (not vn_a1_j)
        cv = 0.5 <= ar <= 2.0
        return {
            "arm": name, "track": track, "group": group, "expected_sign": exp_s,
            "vault_a2_n": int(vc_a2["n_in_window"]), "vault_naked_a2_n": int(vn_a2["n_in_window"]),
            "dev_phi_deg": round(dev_phi, 2), "vault_phi_deg": round(vp, 2), "abs_dphi_vs_dev_deg": round(dphi, 2),
            "valdev_phi_deg": val_by_arm.get(name, {}).get("val_phi_deg"),
            "vault_a1_phi_deg": round(vc_a1_phi, 2), "vault_a1_passes_joint_gate": bool(vc_a1_j),
            "vault_naked_a1_passes_joint_gate": bool(vn_a1_j),
            "vault_naked_a2_summary": {
                "amp_f0": vn_a2["approx_rel_rate_amp_f0"],
                "R_nb": vn_a2["R_nb_S1_mut"],
                "p_FWER": vn_a2["p_FWER_shift_1000"],
                "phi_deg": vn_a2["phi_rate_deg"],
            },
            "dev_amp_f0": round(dev_amp, 4), "vault_amp_f0": round(va, 4), "amp_ratio_vault_over_dev": round(ar, 3),
            "valdev_amp_f0": val_by_arm.get(name, {}).get("val_amp_f0"),
            "vault_R_nb": round(rnb, 3), "vault_Delta_nb_lo95": round(dlo, 5),
            "vault_p_FWER_swap": round(p_sw, 5), "vault_p_FWER_cell_shift": round(p_sh, 5),
            "vault_A_rot_diff": round(float(d_a2["A_rot_diff_cell_minus_naked"]), 4), "vault_A_rot_diff_lo95": round(ard_lo, 4),
            "vault_A1_amp_diff": round(float(d_a1["amp_diff_cell_minus_naked"]), 5), "vault_A1_amp_diff_lo95": round(a1d_lo, 5),
            "criteria": {"i_p_le_005": ci, "ii_Rnb_and_DeltaNb": cii, "iii_sign_and_phase30": ciii, "iv_paired_contrast_and_nak_null": civ, "v_amp_factor2": cv},
            "PASS_ALL_5": bool(ci and cii and ciii and civ and cv),
        }

    physical_a2_arms = []
    for arm, grp, exp_s in [("SBS7a", "Tier1", "OUT"), ("SBS7d", "Tier1", "OUT"), ("SBS17a", "Tier1", "IN"), ("SBS17b", "Tier1", "IN"), ("SBS1", "Tier1", "OUT"), ("SBS7c", "Tier2_Replicated", "OUT")]:
        da2 = dev_t1[arm]["A2_HeLa_chem_shiftm1"]
        va = vt1["arms"][arm]
        physical_a2_arms.append(_eval_std(arm, 1, grp, exp_s, float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]), va["A2_HeLa_chem_shiftm1"], float(va["A1_off_dyad_mouseMC"]["rank12"]["phi_pred_rate_deg"]), bool(va["A1_off_dyad_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_HeLa_chem_shiftm1"]["n_mut_in_window_obs"])))

    physical_a2_arms.append(_eval_paired(
        "PFV_Cellular_WT_vs_NakedDNA", 2, "Tier1", "IN",
        float(dev_t2["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]["phi_rate_deg"]),
        float(dev_t2["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]["approx_rel_rate_amp_f0"]),
        vt2["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"],
        vt2["arms"]["PFV_InVitro_NakedDNA_hg38"]["A2_HeLa_chem_shiftm1"],
        float(vt2["arms"]["PFV_Cellular_WT_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["phi_pred_rate_deg"]),
        bool(vt2["arms"]["PFV_Cellular_WT_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]),
        bool(vt2["arms"]["PFV_InVitro_NakedDNA_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]),
        vt2["direct_pfv_cell_vs_naked"]["A1_M12_rank12"],
        vt2["direct_pfv_cell_vs_naked"]["A2_HeLa_chem_dev_dir_180"],
    ))
    da2_m = dev_t2["MLV_K562_WT"]["A2_HeLa_chem_shiftm1"]
    va_m = vt2["arms"]["MLV_K562_WT"]
    physical_a2_arms.append(_eval_std("MLV_K562_WT", 2, "Tier1", "IN", float(da2_m["phi_rate_deg"]), float(da2_m["approx_rel_rate_amp_f0"]), va_m["A2_HeLa_chem_shiftm1"], float(va_m["A1_mapfree_mouseMC"]["M12"]["rank12"]["phi_pred_rate_deg"]), bool(va_m["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]), int(va_m["A2_HeLa_chem_shiftm1"]["n_in_window"])))

    physical_a2_arms.append(_eval_paired(
        "UV_CPD_Cellular_vs_NakedDNA_GSE119249", 4, "Tier1", "OUT",
        float(dev_t4["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]["phi_rate_deg"]),
        float(dev_t4["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]["approx_rel_rate_amp_f0"]),
        vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"],
        vt4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A2_chem_overlay"],
        float(vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["phi_pred_rate_deg"]),
        bool(vt4["arms"]["UV_CPD_Cellular_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]),
        bool(vt4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]),
        vt4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]["A1_M6_rank12"],
        vt4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]["A2_HeLa_chem_dev_dir_0"],
    ))
    for arm in ("UV_CPD_GM12878_GSE98025", "cfDNA_Short_100_150_5pEnd"):
        da2 = dev_t4[arm]["A2_chem_overlay"]
        va = vt4["arms"][arm]
        physical_a2_arms.append(_eval_std(arm, 4, "Tier1", "OUT", float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]), va["A2_chem_overlay"], float(va["A1_mapfree_mouseMC"]["rank12"]["phi_pred_rate_deg"]), bool(va["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_chem_overlay"]["n_in_window"])))

    shl_v = vt2["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"]
    shl_d = dev_t2_raw["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"]
    docking_arm = {
        "arm": "SHL35_Docking_PFV_WT_vs_Naked", "track": 2, "group": "Tier2_Replicated",
        "dev_excess_diff": shl_d["excess_diff"], "dev_boot95_ci": shl_d["boot95_ci"],
        "vault_excess_diff": shl_v["excess_diff"], "vault_boot95_ci": shl_v["boot95_ci"],
        "vault_p_boot_prop_gt0": shl_v["p_boot_prop_diff_gt0"],
        "PASS_PRE_REG_RULE": bool(shl_v["boot95_ci"][0] > 0.0),
    }

    # Separate A1-only sequence-level germline arm (Steer 32/33c)
    g1_v = vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["rank12"]
    g1_a2 = vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A2_chem_overlay"]
    g1_d = dev_1kg["Rare_AC2_5_nonCpG"]["A1_M5"]["rank12"]
    germline_a1_arm = {
        "arm": "1000G_Rare_AC2_5_nonCpG_A1_M5_chr16_chr20",
        "claim_class": "A1_only_sequence_level_periodicity (NOT a physical dyad overlay claim)",
        "expected_sign": "IN",
        "dev_a1_n": int(dev_1kg["Rare_AC2_5_nonCpG"]["A1_M5"]["n_a1_pairs"]),
        "vault_a1_n": int(vt4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["n_a1_pairs"]),
        "dev_a1_z": g1_d["snr_z_f0"], "vault_a1_z": g1_v["snr_z_f0"],
        "vault_a1_R_nb": g1_v["R_nb"], "vault_a1_p_FWER": g1_v["p_FWER_mb_flip_1000"], "vault_a1_p_f0": g1_v["p_f0_mb_flip_1000"],
        "dev_a1_phi_deg": g1_d["phi_pred_rate_deg"], "vault_a1_phi_deg": g1_v["phi_pred_rate_deg"],
        "vault_a2_HeLa_descriptive": {"n": g1_a2["n_in_window"], "R_nb": g1_a2["R_nb_S1_mut"], "p_FWER": g1_a2["p_FWER_shift_1000"], "phi_deg": g1_a2["phi_rate_deg"]},
        "PASS_A1_ONLY_RULE": bool(g1_v["p_FWER_mb_flip_1000"] <= 0.05 and g1_v["R_nb"] >= 2.0 and _sign_of(g1_v["phi_pred_rate_deg"]) == "IN"),
    }

    # +2 O.J.R.-authorized Snyder-2016 deep healthy cfDNA donors evaluated on VAULT_FINAL against
    # frozen 0cce49b DEV IH02 cfDNA_Short_100_150_5pEnd reference (neither donor analyzed on DEV/VAL_DEV)
    cfdna_extra_arms = []
    da2_ih02 = dev_t4["cfDNA_Short_100_150_5pEnd"]["A2_chem_overlay"]
    for arm_nm, eid, _, _ in CFDNA_EXTRA_DONORS:
        va = vt4["arms"][arm_nm]
        cfdna_extra_arms.append(_eval_std(arm_nm, 4, "OJR_Extension_cfDNA_Donor", "OUT", float(da2_ih02["phi_rate_deg"]), float(da2_ih02["approx_rel_rate_amp_f0"]), va["A2_chem_overlay"], float(va["A1_mapfree_mouseMC"]["rank12"]["phi_pred_rate_deg"]), bool(va["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_chem_overlay"]["n_in_window"])))

    t1_phys = [r for r in physical_a2_arms if r["group"] == "Tier1"]
    t2_phys = [r for r in physical_a2_arms if r["group"] != "Tier1"]
    n_t1_pass = sum(1 for r in t1_phys if r["PASS_ALL_5"])
    n_t2_pass = sum(1 for r in t2_phys if r["PASS_ALL_5"])
    n_a2_pass = n_t1_pass + n_t2_pass
    n_cf_pass = sum(1 for r in cfdna_extra_arms if r["PASS_ALL_5"])
    return {
        "audit": "AUDIT_3_VAULT_FINAL_SINGLE_SHOT_SUMMARY",
        "split": "VAULT_FINAL_ONLY (chr2, chr8, chr10, chr16, chr20)",
        "tier1_pass_count": f"{n_t1_pass}/{len(t1_phys)}",
        "tier2_a2_pass_count": f"{n_t2_pass}/{len(t2_phys)}",
        "physical_a2_pass_count": f"{n_a2_pass}/{len(physical_a2_arms)}",
        "shl35_docking_passed": docking_arm["PASS_PRE_REG_RULE"],
        "germline_a1_only_passed": germline_a1_arm["PASS_A1_ONLY_RULE"],
        "ojr_extension_cfdna_extra_pass_count": f"{n_cf_pass}/{len(cfdna_extra_arms)}",
        "physical_a2_arms": physical_a2_arms,
        "shl35_docking_arm": docking_arm,
        "separate_germline_a1_only_arm": germline_a1_arm,
        "ojr_extension_cfdna_donors": cfdna_extra_arms,
    }


def evaluate_vault_summary(machine_label: str, git_snap: dict, lock_sha: str) -> None:
    """Evaluate all 15 pre-registered AUDIT 3 arms and write results/audit3_vault_summary.json
    plus unique exclusive raw provenance log (Steers 31, 36, 39).
    """
    log_path, _ = open_unique_raw_log(RES_DIR, "audit3_vault_summary_raw_log", machine_label, "summarize")
    log_fh = open(log_path, "x", encoding="utf-8")
    orig_out, orig_err = sys.stdout, sys.stderr
    sys.stdout = _RawTeeStream(orig_out, log_fh)
    sys.stderr = _RawTeeStream(orig_err, log_fh)
    try:
        ledger = ProvenanceLedger(
            machine_label=machine_label,
            target_split="VAULT_FINAL",
            scripts=_RUNNER_SCRIPTS,
            git_snapshot=git_snap,
            cli_argv=sys.argv,
            tabix_bin=TABIX_BIN,
            lock_file_sha256=lock_sha,
        )
        ledger.print_header_to_log()
        in_paths = [
            (RES_DIR / "sandbox_v01_pancancer_atlas.json", "dev_ref_track1"),
            (RES_DIR / "sandbox_v03_retroviral_causal.json", "dev_ref_track2"),
            (RES_DIR / "sandbox_v05_track4_atlas.json", "dev_ref_track4"),
            (RES_DIR / "sandbox_v05c_germline_1kgp.json", "dev_ref_1000g"),
            (RES_DIR / "audit2_valdev_summary.json", "valdev_descriptive_ref"),
            (RES_DIR / "audit3_vault_track1.json", "vault_track1_json"),
            (RES_DIR / "audit3_vault_track2.json", "vault_track2_json"),
            (RES_DIR / "audit3_vault_track4.json", "vault_track4_json"),
        ]
        for fp, role in in_paths:
            ledger.record_input_before_read(fp, role)

        summary = evaluate_summary_from_dicts(
            dev_t1=json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["arms"],
            dev_t2_raw=json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text()),
            dev_t4=json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())["arms"],
            dev_1kg=json.loads((RES_DIR / "sandbox_v05c_germline_1kgp.json").read_text())["arms"],
            val_sum=json.loads((RES_DIR / "audit2_valdev_summary.json").read_text()),
            vt1=json.loads((RES_DIR / "audit3_vault_track1.json").read_text()),
            vt2=json.loads((RES_DIR / "audit3_vault_track2.json").read_text()),
            vt4=json.loads((RES_DIR / "audit3_vault_track4.json").read_text()),
        )
        out_p = RES_DIR / "audit3_vault_summary.json"
        with open(out_p, "x", encoding="utf-8") as ofh:
            ofh.write(json.dumps(summary, indent=2) + "\n")
        ledger.record_output(out_p, "audit3_vault_summary_json")
        ledger.print_to_log()
        print(f"\n=== AUDIT 3 VAULT_FINAL SUMMARY WRITTEN -> {out_p.name} (sha256={sha256_file(out_p)}) ===", flush=True)
        print(
            f"Tier-1 A2: {summary['tier1_pass_count']} | Tier-2 A2 (SBS7c): {summary['tier2_a2_pass_count']} | "
            f"SHL3.5: {summary['shl35_docking_passed']} | Germline A1-only: {summary['germline_a1_only_passed']} | "
            f"+2 cfDNA donors: {summary['ojr_extension_cfdna_extra_pass_count']}",
            flush=True,
        )
    except BaseException:
        traceback.print_exc()
        raise
    finally:
        sys.stdout, sys.stderr = orig_out, orig_err
        log_fh.close()


def _collect_preflight_inputs_for_tracks(tracks: set[int]) -> tuple[list[Path], list[Path]]:
    """Explicit list of EVERY required input + mask for the requested tracks, checked BEFORE any vault read (Steer 39b)."""
    hg38_fa, rmsk_gz, umap_gz, trf_gz, chain_gz = _resolve_ref_paths()
    req_in: list[Path] = [
        hg38_fa,
        chain_gz,
        REPO_ROOT / "data/ref/mm9_dev.fa.gz",
        REPO_ROOT / "data/staged/mouse_gse82127_chem_dev_matched_dyads.tsv.gz",
        REPO_ROOT / "data/staged/mouse_gse82127_chem_dev_matched_ctrls.tsv.gz",
    ]
    if 1 in tracks:
        req_in.extend([
            DATA_DIR / "shared/pcawg/hg19.fa.gz",
            DATA_DIR / "shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
            DATA_DIR / "shared/nonpcawg/WGS_Other.20180413.simple.gz",
            REPO_ROOT / "data/shared/pcawg/pcawg_sample_sheet.tsv",
            REPO_ROOT / "data/shared/pcawg/SigProfilier_PCAWG_WGS_probabilities_SBS.csv",
            REPO_ROOT / "data/shared/nonpcawg/sigProfiler_SBS_signatures_2019_05_22.csv",
            REPO_ROOT / "data/shared/nonpcawg/nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv",
        ])
    if 2 in tracks:
        req_in.extend([
            T2_DIR / "gse97973/GSM2584469_PFV_4comp_WT_HT1080_Feb2016_hg38_2bp.bed.gz",
            T2_DIR / "gse97973/GSM2584471_PFV_4comp_WT_MRC5_July2016_PL7_2bp_hg38.bed.gz",
            T2_DIR / "gse97973/GSM2584473_PFV_4comp_WT_293T_July2016_PL5_2bp_hg38.bed.gz",
            T2_DIR / "gse97973/GSM2584475_PFV_4comp_WT_HepG2_July2016_PL9_2bp_hg38.bed.gz",
            T2_DIR / "gse97973/GSM2584477_PFV_2comp_WT_HT1080_PL1_PL3_PL4_PL14_P1_P7_SeptOct2015_hg38_2bp.bed.gz",
            T2_DIR / "gse97973/GSM2584479_PFV_2comp_WT_MRC5_July2016_PL1_PL13_combined_2bp_hg38.bed.gz",
            T2_DIR / "gse97973/GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz",
            T2_DIR / "mlv_k562_LaFave_et_al.bed",
        ])
    if 4 in tracks:
        req_in.extend([
            T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz",
            T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz",
            T4_DIR / "GSM2585717_GCPDA36.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz",
            T4_DIR / "EE86275.hg38.frag.tsv.bgz",
            T4_DIR / "EE86275.hg38.frag.tsv.bgz.tbi",
            T4_DIR / "EE86274.hg38.frag.tsv.bgz",
            T4_DIR / "EE86274.hg38.frag.tsv.bgz.tbi",
            T4_DIR / "EE86217.hg38.frag.tsv.bgz",
            T4_DIR / "EE86217.hg38.frag.tsv.bgz.tbi",
            T4_DIR / "1kGP_high_coverage_Illumina.chr16.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
            T4_DIR / "1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
        ])
    return req_in, [umap_gz, rmsk_gz, trf_gz]


def main() -> None:
    ap = argparse.ArgumentParser(description="AUDIT 3 (VAULT_FINAL) Single-Shot Confirmatory Runner (NO plotting)")
    ap.add_argument("--confirm-vault-unseal", action="store_true", help="Required safety lock before reading VAULT_FINAL")
    ap.add_argument("--expected-head", type=str, default="", help="Required 40-char registered git HEAD hash (Steer 36/39)")
    ap.add_argument("--tracks", type=str, default="", help="Comma-separated tracks: e.g. '1,2' or '4'")
    ap.add_argument("--machine", type=str, default="local", help="Machine tag ('local' or 'aws_ec2')")
    ap.add_argument("--summarize", action="store_true", help="Evaluate all VAULT_FINAL JSONs against DEV references (no plotting)")
    args = ap.parse_args()
    if not args.tracks and not args.summarize:
        ap.error("Specify --tracks (e.g. '1,2' or '4') and/or --summarize.")

    tracks: set[int] = {int(x.strip()) for x in args.tracks.split(",") if x.strip()} if args.tracks else set()
    planned_outputs: list[Path] = []
    if 1 in tracks:
        planned_outputs.append(RES_DIR / "audit3_vault_track1.json")
    if 2 in tracks:
        planned_outputs.append(RES_DIR / "audit3_vault_track2.json")
    if 4 in tracks:
        planned_outputs.append(RES_DIR / "audit3_vault_track4.json")
    if args.summarize:
        planned_outputs.append(RES_DIR / "audit3_vault_summary.json")

    req_inputs: list[Path] = []
    req_masks: list[Path] = []
    dyads_qc_check: tuple[Path, Path] | None = None
    ref_jsons: list[tuple[Path, str]] | None = None

    if tracks:
        req_inputs, req_masks = _collect_preflight_inputs_for_tracks(tracks)
        dyads_qc_check = (VAULT_DYADS_PATH, RES_DIR / "audit3_vault_dyads_qc.json")
    if args.summarize:
        ref_jsons = [
            (RES_DIR / "sandbox_v01_pancancer_atlas.json", "0cce49b"),
            (RES_DIR / "sandbox_v03_retroviral_causal.json", "0cce49b"),
            (RES_DIR / "sandbox_v05_track4_atlas.json", "0cce49b"),
            (RES_DIR / "sandbox_v05c_germline_1kgp.json", "0cce49b"),
            (RES_DIR / "audit2_valdev_summary.json", "766b81a"),
        ]
        if not tracks:
            req_inputs.extend([
                RES_DIR / "audit3_vault_track1.json",
                RES_DIR / "audit3_vault_track2.json",
                RES_DIR / "audit3_vault_track4.json",
            ])

    # Steers 36 & 39: hard-bound to splits/AUDIT3_LOCK.json; check clean tree, HEAD, script hashes,
    # all required track inputs + decompressed masks + staged dyads QC hash + ref JSON blobs, and non-existing outputs BEFORE opening ANY file
    git_snap, _, lock_sha = enforce_preflight_safeguards(
        confirm_vault_unseal=args.confirm_vault_unseal,
        expected_head=args.expected_head,
        lock_file=DEFAULT_LOCK_FILE,
        required_scripts=_RUNNER_SCRIPTS,
        planned_outputs=planned_outputs,
        required_inputs=req_inputs if req_inputs else None,
        require_registered_input_hashes=bool(tracks),
        required_decompressed_masks=req_masks if req_masks else None,
        staged_dyads_qc_check=dyads_qc_check,
        required_ref_jsons=ref_jsons,
    )

    if tracks:
        tag = "t" + "".join(str(t) for t in sorted(tracks))
        log_path, stamp = open_unique_raw_log(RES_DIR, "audit3_vault_raw_log", args.machine, tag)
        m_out = RES_DIR / f"audit3_vault_manifest_{stamp}.json"
        if m_out.exists():
            raise SystemExit(f"REFUSED[OUTPUT_EXISTS]: manifest already exists: {m_out}")
        log_fh = open(log_path, "x", encoding="utf-8")
        orig_out, orig_err = sys.stdout, sys.stderr
        sys.stdout = _RawTeeStream(orig_out, log_fh)
        sys.stderr = _RawTeeStream(orig_err, log_fh)
        try:
            t_start = time.time()
            ledger = ProvenanceLedger(
                machine_label=args.machine,
                target_split="VAULT_FINAL",
                scripts=_RUNNER_SCRIPTS,
                git_snapshot=git_snap,
                cli_argv=sys.argv,
                tabix_bin=TABIX_BIN,
                lock_file_sha256=lock_sha,
            )
            ledger.print_header_to_log()
            hg38_fa, rmsk_gz, umap_gz, trf_gz, chain_gz = _resolve_ref_paths()
            record_mouse_dev_inputs(ledger)

            radii = set()
            if 1 in tracks or 4 in tracks:
                radii.add(5.0)
            if 4 in tracks:
                radii.add(6.0)
            if 2 in tracks:
                radii.update({12.0, 15.0})
            print(f"1. Fitting universal MOUSE DEV templates at radii {sorted(radii)}...", flush=True)
            mouse_tmpls = fit_universal_mouse_templates(tuple(sorted(radii)))

            print("2. Loading hg38 VAULT_FINAL sequences, whole-147bp masks, LiftOver, & VAULT_FINAL (-1 bp) HeLa dyads...", flush=True)
            hg38_v, v_lens = load_hg_split(hg38_fa, "VAULT_FINAL", ledger, "reference_fasta_hg38")
            base_masks, win_ok = build_split_masks(hg38_v, v_lens, "VAULT_FINAL", umap_gz, rmsk_gz, trf_gz, ledger)
            dy_int, dy_qc = load_split_dyads(VAULT_DYADS_PATH, win_ok, "VAULT_FINAL", pad=80, ledger=ledger)
            print(f"   VAULT_FINAL whole-147bp-masked dyads: {dy_qc['n_dyads_after_whole147_mask']:,} / {dy_qc['n_dyads_before_mask']:,}", flush=True)

            fast_lo = FastChainLiftOverSplit(chain_gz, "VAULT_FINAL", ledger)
            verify_fast_lo_split(fast_lo, chain_gz, "chr20")

            if 1 in tracks:
                _run_track1_vault(hg38_v, base_masks, dy_int, fast_lo, mouse_tmpls[5.0], ledger)
            if tracks & {2, 4}:
                m4_int, m4_half = precompute_dyad_4mer_split(hg38_v, dy_int, "VAULT_FINAL")
                sc_int = ExactOEShiftNullCacheSplit(hg38_v, dy_int, "VAULT_FINAL", k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=4050)
                sc_half = ExactOEShiftNullCacheSplit(hg38_v, dy_int, "VAULT_FINAL", k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)
                if 2 in tracks:
                    _run_track2_vault(hg38_v, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, sc_int, sc_half, ledger)
                if 4 in tracks:
                    _run_track4_vault(hg38_v, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, sc_int, sc_half, ledger)

            with open(m_out, "x", encoding="utf-8") as mfh:
                mfh.write(json.dumps(ledger.to_dict(), indent=2) + "\n")
            ledger.record_output(m_out, f"audit3_manifest_{stamp}")
            ledger.print_to_log()
            print(f"=== FINISHED tracks={sorted(tracks)} on {args.machine} in {time.time()-t_start:.1f}s | manifest_sha256={sha256_file(m_out)} ===", flush=True)
        except BaseException:
            traceback.print_exc()
            raise
        finally:
            sys.stdout, sys.stderr = orig_out, orig_err
            log_fh.close()

    if args.summarize:
        evaluate_vault_summary(args.machine, git_snap, lock_sha)


if __name__ == "__main__":
    main()
