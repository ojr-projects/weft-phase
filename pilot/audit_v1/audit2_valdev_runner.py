#!/usr/bin/env python3
"""AUDIT 2 (`VAL_DEV`) Single-Shot Confirmatory Replication Runner — `WEFT-Phase`.

Executes EVERY pre-registered arm in `docs/AUDIT2_PREREGISTRATION.md` (Steer 28 amended,
commit `f718b07`) EXACTLY ONCE on `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`)
calling the frozen `0cce49b` mathematical primitives with ZERO modifications to any frozen
`0cce49b` file under `pilot/` or any `DEV` file under `results/`.

CLI Usage:
  python3 pilot/audit2_valdev_runner.py --tracks 1,2,3 --machine local
  python3 pilot/audit2_valdev_runner.py --tracks 4 --machine aws_ec2
  python3 pilot/audit2_valdev_runner.py --summarize

STRICT INVARIANTS:
- `if is_vault_final("human", c) or c not in VAL_DEV_H: continue` on LINE 1 of every parser/loop.
- `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) is NEVER read, staged, or touched.
- Zero re-tuning, zero threshold edits, zero hard-coded results; every pass/fail verdict is
  computed programmatically against frozen `0cce49b` DEV JSONs & `docs/AUDIT2_PREREGISTRATION.md`.
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import subprocess
import textwrap
import time
import zlib
from collections import defaultdict
from pathlib import Path
import numpy as np
from pyliftover import LiftOver
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from audit2_valdev_core import (
    DATA_DIR,
    REPO_ROOT,
    RES_DIR,
    STAGED_DIR,
    VAL_DEV_H,
    VAL_DEV_LIST,
    ExactOEShiftNullCacheValDev,
    FastChainLiftOverValDev,
    InputManifestRecorder,
    build_valdev_masks,
    compute_dyad_ww_and_ctx64_valdev,
    load_hg_valdev,
    load_valdev_dyads,
    precompute_dyad_4mer_valdev,
    run_a2_generic_valdev,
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
from sandbox_v04_pioneer_tfs import (
    T3_DIR,
    _solve_ncp_80_power_df2,
    extract_oriented_codes,
    greedy_thin_scored,
)

T4_DIR = DATA_DIR / "tracks" / "track4"
VALDEV_DYADS_PATH = STAGED_DIR / "human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz"

# Exact pre-registered Track 1 arm set (5 Tier-1 + 7 Tier-2 + 2 F1 = 14 arms)
T1_ARMS = [
    ("SBS7a", "Tier1", 0.0),
    ("SBS7d", "Tier1", 0.0),
    ("SBS17a", "Tier1", 180.0),
    ("SBS17b", "Tier1", 180.0),
    ("SBS1", "Tier1", 0.0),
    ("SBS7c", "Tier2", 0.0),
    ("SBS18", "Tier2", 180.0),
    ("SBS5", "Tier2", 180.0),
    ("SBS4_LungNonPCAWG", "Tier2", 0.0),
    ("SBS40", "Tier2", 180.0),
    ("SBS12", "Tier2", 180.0),
    ("SBS4_LiverICGC", "Tier2", 0.0),
    ("SBS2", "F1", 180.0),
    ("SBS13", "F1", 180.0),
]
T1_ARM_SET = {a for a, _, _ in T1_ARMS}

# Exact Track 3 F2 TF panel (3 DEV hits + 2 explicitly tracked)
T3_F2_PANEL = [
    ("NRF1", "MA0506.3", "NonPioneer", True),
    ("MAX", "MA0058.4", "NonPioneer", True),
    ("SPI1", "MA0080.7", "Pioneer", True),
    ("SOX2", "MA0143.5", "Pioneer", False),
    ("FOXA1", "MA0148.5", "Pioneer", False),
]


def _resolve_ref_paths() -> tuple[Path, Path, Path, Path, Path]:
    hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
    if not hg38_fa.exists():
        hg38_fa = DATA_DIR / "ref" / "hg38.fa.gz"
    rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk_gz.exists():
        rmsk_gz = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
    umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    chain_gz = DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz"
    return hg38_fa, rmsk_gz, umap_gz, trf_gz, chain_gz


def _verify_fast_lo_valdev(fast_lo: FastChainLiftOverValDev, chain_gz: Path) -> None:
    py_lo = LiftOver(str(chain_gz))
    rng_v = np.random.default_rng(42)
    test_p = rng_v.integers(15_000_000, 45_000_000, size=500, dtype=np.int64)
    f_ok, f_ci, f_pos = fast_lo.lift_batch("chr21", test_p)
    n_agree = n_both = n_py_only = n_fast_only = 0
    for i in range(500):
        res_py = py_lo.convert_coordinate("chr21", int(test_p[i]))
        py_valid_plus = bool(res_py and len(res_py) == 1 and res_py[0][0] in VAL_DEV_H and res_py[0][2] == "+")
        if f_ok[i] and py_valid_plus:
            n_both += 1
            if res_py[0][0] == fast_lo.chrom_list[f_ci[i]] and int(res_py[0][1]) == int(f_pos[i]):
                n_agree += 1
        elif py_valid_plus and not f_ok[i]:
            n_py_only += 1
        elif f_ok[i] and not py_valid_plus:
            n_fast_only += 1
    print(f"   FastChainLiftOverValDev parity (chr21): {n_agree}/{n_both} exact, py_only={n_py_only}, fast_only={n_fast_only}", flush=True)
    assert n_both > 300 and n_agree == n_both and n_py_only == 0 and n_fast_only == 0, "VAL_DEV FastChainLiftOver mismatch!"


# =============================================================================
# TRACK 1: PAN-CANCER SOMATIC SIGNATURES (14 ARMS: 5 Tier-1 + 7 Tier-2 + 2 F1)
# =============================================================================

def _parse_track1_valdev_mutations(
    hg19_val: dict[str, str],
    hg38_val: dict[str, str],
    base_masks: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverValDev,
    pcawg_lut: dict,
    nonp_lut: dict,
    aliquot_to_sp: dict[str, str],
    manifest: InputManifestRecorder,
):
    c_list = fast_lo.chrom_list
    raw_by_arm_c: dict[str, dict[str, list[tuple[int, int, str]]]] = {a: {c: [] for c in c_list} for a in T1_ARM_SET}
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
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = hdr.index("Reference_Allele"), hdr.index("Tumor_Seq_Allele2"), hdr.index("Tumor_Sample_Barcode"), hdr.index("ref_context")
        for line in fh:
            p = line.split("\t")
            c = "chr" + p[ic] if not p[ic].startswith("chr") else p[ic]
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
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
                if a in T1_ARM_SET:
                    raw_by_arm_c[a][c].append((pos0, did, rb))
            n_p_hits += 1
    manifest.record(maf_gz, "track1_pcawg_maf", seen_p)
    print(f"   PCAWG VAL_DEV streamed in {time.time()-t0:.1f}s ({n_p_hits:,} assigned SNVs)", flush=True)

    t1 = time.time()
    n_np_hits = 0
    seen_np = set()
    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            if p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            samp = p[1]
            pos0 = int(p[6]) - 1
            s19 = hg19_val[c]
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
                if a in T1_ARM_SET:
                    raw_by_arm_c[a][c].append((pos0, did, rb))
            n_np_hits += 1
    manifest.record(np_gz, "track1_nonpcawg_simple", seen_np)
    print(f"   nonPCAWG VAL_DEV streamed in {time.time()-t1:.1f}s ({n_np_hits:,} assigned SNVs)", flush=True)

    out: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    qc_by_arm: dict[str, dict[str, int]] = {}
    for a, _, _ in T1_ARMS:
        by_c_lists: dict[str, tuple[list[np.ndarray], list[np.ndarray]]] = {c: ([], []) for c in c_list}
        n_raw_19 = n_lifted = n_inb = n_masked = n_refok = 0
        for c in c_list:
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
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
            for ti, tc in enumerate(c_list):
                m_t = q_ci == ti
                if not np.any(m_t):
                    continue
                tp, td, tr = q_pos[m_t], dids[m_t], rbs[m_t]
                s38 = hg38_val[tc]
                msk = base_masks[tc]
                inb = (tp >= 75) & (tp < len(s38) - 75)
                tp, td, tr = tp[inb], td[inb], tr[inb]
                n_inb += int(tp.size)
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
        for tc in c_list:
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
            s_bytes = np.frombuffer(hg38_val[tc].encode("ascii"), dtype=np.uint8)
            b0, b1, b2 = BASE_ENC[s_bytes[tp - 1]], BASE_ENC[s_bytes[tp]], BASE_ENC[s_bytes[tp + 1]]
            ok_tri = (b0 < 4) & (b1 < 4) & (b2 < 4)
            tp, td = tp[ok_tri], td[ok_tri]
            tri64 = (b0[ok_tri].astype(np.uint8) * 16 + b1[ok_tri].astype(np.uint8) * 4 + b2[ok_tri].astype(np.uint8))
            arm_dict[tc] = (tp, td, tri64)
            n_thinned += int(tp.size)
        out[a] = arm_dict
        qc_by_arm[a] = {
            "n_raw_valdev_hg19": int(n_raw_19),
            "n_lifted_hg38_plus": int(n_lifted),
            "n_after_base_mask": int(n_masked),
            "n_after_ref_match": int(n_refok),
            "n_after_200bp_thin": int(n_thinned),
        }
    return out, qc_by_arm


def _run_a1_track1_valdev(
    hg_seqs: dict[str, str],
    muts_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    dyads_by_c: dict[str, np.ndarray] | None,
    mouse_tmpl_m5: dict,
    P_dpss_m5: np.ndarray,
    base_masks: dict[str, np.ndarray],
    off_dyad_only: bool,
    seed: int,
    max_n_a1: int = 120000,
) -> dict:
    """Exact mirror of frozen sandbox_v01.run_a1_mapfree_mc strictly on VAL_DEV_H."""
    rng = np.random.default_rng([2026, 12, 3, seed])
    all_c, all_p, all_d, all_t = [], [], [], []
    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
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
    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    d_arr = np.concatenate(all_d)
    t_arr = np.concatenate(all_t)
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
    bs = 20000

    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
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
            p0 = int(ps[i_k])
            t0_tri = int(ts[i_k])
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
        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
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


def _run_a2_track1_valdev(
    hg_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    sig_by_c: dict[str, tuple[np.ndarray, np.ndarray]],
    n_donors: int,
    phi_pred_a1_deg: float,
    dev_dir_deg: float,
    dyad_ww_info: tuple,
    shift_cache: ExactOEShiftNullCacheValDev,
    seed: int,
) -> tuple[dict, np.ndarray]:
    """Exact mirror of frozen cp1_g1a_claimA_somatic.run_a2_overlay strictly on VAL_DEV_H."""
    rng = np.random.default_rng([2026, 12, 3, seed])
    _, _, _, phi_dyad_deg, m_ctx = dyad_ww_info
    d_grid = np.arange(-73, 74, dtype=np.float64)
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))

    O_don = np.zeros((n_donors, 147), dtype=np.float64)
    C_don = np.zeros((n_donors, 64), dtype=np.float64)
    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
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
        "phi_pred_VALDEV_A1_deg": round(phi_pred_a1_deg, 2),
        "A_rot_dev_dir": round(a_rot_dev, 5),
        "A_rot_dev_dir_boot95_ci": [round(float(np.percentile(b_arot_dev, 2.5)), 5), round(float(np.percentile(b_arot_dev, 97.5)), 5)],
        "A_rot_vs_VALDEV_A1": round(a_rot_a1, 5),
        "A_rot_vs_VALDEV_A1_boot95_ci": [round(float(np.percentile(b_arot_a1, 2.5)), 5), round(float(np.percentile(b_arot_a1, 97.5)), 5)],
        "approx_rel_rate_amp_f0": round(amp_f0, 4),
        "approx_rel_rate_amp_boot95_ci": [round(float(np.percentile(b_amp, 2.5)), 4), round(float(np.percentile(b_amp, 97.5)), 4)],
    }
    return res, r_obs


def run_track1_valdev(
    hg38_val: dict[str, str],
    base_masks: dict[str, np.ndarray],
    dy_int: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverValDev,
    mouse_tmpl_m5: dict,
    manifest: InputManifestRecorder,
) -> dict:
    t0 = time.time()
    print("\n=== TRACK 1 (VAL_DEV): 14 Pre-Registered Pan-Cancer Arms ===", flush=True)
    hg19_val, _ = load_hg_valdev(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", manifest, "reference_fasta_hg19")
    pcawg_lut, nonp_lut, _, aliquot_to_sp = build_signature_lookups()
    muts_all, qc_all = _parse_track1_valdev_mutations(hg19_val, hg38_val, base_masks, fast_lo, pcawg_lut, nonp_lut, aliquot_to_sp, manifest)
    del hg19_val, pcawg_lut, nonp_lut
    gc.collect()

    info_int = compute_dyad_ww_and_ctx64_valdev(hg38_val, dy_int)
    print(f"   VAL_DEV HeLa dyads WW-SS phi(f0) = {info_int[3]}°", flush=True)
    shift_cache_3mer = ExactOEShiftNullCacheValDev(hg38_val, dy_int, k_mer=3, is_half=False, k_shifts=16, block_bp=5_000_000, seed=3201)
    P_dpss_m5 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")

    arms_out = {}
    curves = {}
    for ai, (arm, tier, dev_dir) in enumerate(T1_ARMS):
        m_dict = muts_all[arm]
        dc: dict[int, int] = defaultdict(int)
        n_mut = 0
        for c in VAL_DEV_LIST:
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            _, md, _ = m_dict[c]
            n_mut += int(md.size)
            if md.size:
                u, cnt = np.unique(md, return_counts=True)
                for ui, ci_v in zip(u, cnt):
                    dc[int(ui)] += int(ci_v)
        arr_d = np.array(list(dc.values()), dtype=np.float64)
        kish = float((arr_d.sum() ** 2) / (arr_d ** 2).sum()) if arr_d.size else 0.0

        a1_off = _run_a1_track1_valdev(hg38_val, m_dict, dy_int, mouse_tmpl_m5, P_dpss_m5, base_masks, off_dyad_only=True, seed=3100 + ai)
        a1_all = _run_a1_track1_valdev(hg38_val, m_dict, None, mouse_tmpl_m5, P_dpss_m5, base_masks, off_dyad_only=False, seed=3500 + ai)

        local_dids = sorted(dc.keys())
        g_to_l = {g: i for i, g in enumerate(local_dids)}
        sig_by_c = {
            c: (m_dict[c][0], np.fromiter((g_to_l[int(x)] for x in m_dict[c][1]), dtype=np.int32, count=m_dict[c][1].size))
            for c in VAL_DEV_LIST
        }
        phi_a1 = float(a1_off["rank12"]["phi_pred_rate_deg"])
        r_a2, r_obs = _run_a2_track1_valdev(hg38_val, dy_int, sig_by_c, len(local_dids), phi_a1, dev_dir, info_int, shift_cache_3mer, seed=3200 + ai)

        arms_out[arm] = {
            "tier": tier,
            "expected_dev_dir_deg": dev_dir,
            "n_mut_valdev_thinned": int(n_mut),
            "filtering_qc": qc_all[arm],
            "n_donors_nonzero": int(arr_d.size),
            "kish_N_donors_eff": round(kish, 2),
            "A1_off_dyad_mouseMC": a1_off,
            "A1_all_VALDEV_mouseMC": a1_all,
            "A2_HeLa_chem_shiftm1": r_a2,
        }
        if arm in ("SBS7a", "SBS17b", "SBS17a", "SBS7d", "SBS1", "SBS5", "SBS2", "SBS13"):
            curves[arm] = [round(float(x), 6) for x in r_obs]
        print(
            f"   [{arm:18s} | {tier:5s}] N={n_mut:7,d} (A2={r_a2['n_mut_in_window_obs']:6,d}) | "
            f"A1 z={a1_off['rank12']['snr_z_f0']:4.1f} φ={phi_a1:+6.1f}° (p={a1_off['rank12']['p_FWER_donor_flip_1000']:.3f}) | "
            f"A2 amp={r_a2['approx_rel_rate_amp_f0']:.4f} R_nb={r_a2['R_nb_S1_mut']:5.1f} Δ_lo={r_a2['Delta_nb_boot95_ci'][0]:+.4f} "
            f"p={r_a2['p_FWER_shift_1000']:.3f} φ={r_a2['phi_rate_deg']:+6.1f}° A_rot_dev={r_a2['A_rot_dev_dir']:+.3f} (lo={r_a2['A_rot_dev_dir_boot95_ci'][0]:+.3f})",
            flush=True,
        )

    out = {
        "track": "Track1_PanCancer_VAL_DEV",
        "split": "VAL_DEV_ONLY",
        "chroms_processed": VAL_DEV_LIST,
        "runtime_sec": round(time.time() - t0, 1),
        "ww_dyad_curve": [round(float(x), 6) for x in info_int[0]],
        "arms": arms_out,
        "plot_curves": curves,
    }
    (RES_DIR / "audit2_valdev_track1.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


# =============================================================================
# TRACK 2: RETROVIRAL INTEGRATIONS (3 Tier-1 + SHL3.5 Tier-2 + HeLa Bonus)
# =============================================================================

def _load_integration_arm_valdev(
    files: list[Path],
    build: str,
    center_mode: str,
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverValDev,
    seed: int,
    manifest: InputManifestRecorder,
) -> tuple[dict[str, np.ndarray], dict]:
    raw_by_c: dict[str, set[int]] = {c: set() for c in VAL_DEV_LIST}
    n_lines = 0
    for fp in files:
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
                if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                    continue
                seen_f.add(c)
                n_lines += 1
                s = int(p[1])
                if center_mode == "pfv_2bp":
                    pos = s
                elif center_mode == "hiv_1bp":
                    pos = s
                elif center_mode == "mlv_4bp":
                    pos = s + 1
                else:
                    raise ValueError(center_mode)
                raw_by_c[c].add(pos)
        manifest.record(fp, f"track2_{center_mode}", seen_f)

    by_c_hg38: dict[str, list[np.ndarray]] = {c: [] for c in VAL_DEV_LIST}
    if build == "hg38":
        for c in VAL_DEV_LIST:
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size:
                by_c_hg38[c].append(arr)
    else:
        for c in VAL_DEV_LIST:
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size == 0:
                continue
            ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(fast_lo.chrom_list):
                if is_vault_final("human", tc) or tc not in VAL_DEV_H:
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_hg38[tc].append(q_pos[m])

    thinned: dict[str, np.ndarray] = {}
    n_after_lo = n_valid = n_thin = 0
    for c in VAL_DEV_LIST:
        if not by_c_hg38[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_hg38[c]))
        n_after_lo += int(arr.size)
        L_c = len(hg38_val[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        n_valid += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
        n_thin += int(arr_t.size)
        thinned[c] = arr_t
    return thinned, {
        "n_raw_valdev_lines": int(n_lines),
        "n_after_liftover_pre_mask": int(n_after_lo),
        "n_valid_whole147bp": int(n_valid),
        "n_thinned_200bp": int(n_thin),
        "is_half_int_center": center_mode != "hiv_1bp",
    }


def _run_a1_track2_valdev(
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    mouse_tmpls: dict[float, dict],
    seed: int,
    max_n_a1: int = 100000,
    return_mb: bool = False,
):
    rng = np.random.default_rng([2026, 12, 4, seed])
    c_to_i = {c: i for i, c in enumerate(VAL_DEV_LIST)}
    all_c, all_p = [], []
    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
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
    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_n: list[float] = []
    mb_z: dict[tuple[float, str], list[np.ndarray]] = {(M, m): [] for M in (12.0, 15.0) for m in ("WW-SS", "rank12")}

    def _get_bi(mb_id: int) -> int:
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
    bs = 15000
    r_end = 75 if is_half else 74
    for ci, c in enumerate(VAL_DEV_LIST):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s, w_ok = hg38_val[c], win_ok[c]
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
        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
            p_b, cp_b = ps[st:en], ctrl_p[st:en]
            mbs = ci * 1_000_000 + (p_b // 10_000)
            uniq_m, inv_m = np.unique(mbs, return_inverse=True)
            bis = [_get_bi(int(m)) for m in uniq_m]
            cnts = np.bincount(inv_m, minlength=uniq_m.size)
            for ui, bi in enumerate(bis):
                mb_n[bi] += float(cnts[ui])
            c_site = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in p_b])
            c_ctl = encode_seqs([s[int(p) - 73 : int(p) + r_end] for p in cp_b])
            for M in (12.0, 15.0):
                Z16_diff = dinuc16_gls_batch(c_site, Ps[M]) - dinuc16_gls_batch(c_ctl, Ps[M])
                for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                    zp = np.tensordot(Z16_diff, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                    g_re = np.zeros((uniq_m.size, F), dtype=np.float64)
                    g_im = np.zeros((uniq_m.size, F), dtype=np.float64)
                    np.add.at(g_re, inv_m, zp.real)
                    np.add.at(g_im, inv_m, zp.imag)
                    for ui, bi in enumerate(bis):
                        mb_z[(M, m_name)][bi] += g_re[ui] + 1j * g_im[ui]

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


def run_track2_valdev(
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dy_int: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverValDev,
    mouse_tmpls: dict[float, dict],
    m4_int: np.ndarray,
    m4_half: np.ndarray,
    shift_cache_int: ExactOEShiftNullCacheValDev,
    shift_cache_half: ExactOEShiftNullCacheValDev,
    manifest: InputManifestRecorder,
) -> dict:
    t0 = time.time()
    print("\n=== TRACK 2 (VAL_DEV): 5 Pre-Registered Retroviral Arms + Paired PFV & SHL ±3.5 ===", flush=True)
    arm_specs = [
        ("PFV_Cellular_WT_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp", False, 180.0),
        ("PFV_InVitro_NakedDNA_hg38", [T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp", True, 180.0),
        ("MLV_K562_WT", [T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp", False, 180.0),
        ("HIV1_293T_WT", [T2_DIR / "gse279615" / f for f in ("GSM8576907_1.bed.gz", "GSM8576908_2.bed.gz", "GSM8576911_5.bed.gz", "GSM8576912_6.bed.gz")], "hg19", "hiv_1bp", False, 180.0),
        ("HIV1_HeLa_All_Matched", sorted((T2_DIR / "gse264150").glob("GSM*_HeLa_*.bed.gz")), "hg19", "hiv_1bp", False, 180.0),
    ]
    arms_out, curves, mb_store = {}, {}, {}
    for ai, (arm_name, files, build, cmode, is_nak, dev_dir) in enumerate(arm_specs):
        pos_by_c, meta = _load_integration_arm_valdev(files, build, cmode, hg38_val, win_ok, fast_lo, seed=4000 + ai, manifest=manifest)
        is_half = meta["is_half_int_center"]
        need_mb = arm_name in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38")
        if need_mb:
            a1, mb_z1, mb_n1 = _run_a1_track2_valdev(pos_by_c, is_half, hg38_val, win_ok, mouse_tmpls, seed=4100 + ai, return_mb=True)
        else:
            a1 = _run_a1_track2_valdev(pos_by_c, is_half, hg38_val, win_ok, mouse_tmpls, seed=4100 + ai)
        phi_p = a1.get("M12", {}).get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = shift_cache_half if is_half else shift_cache_int
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_generic_valdev(
                arm_name, pos_by_c, is_half, hg38_val, dy_int, m4_int, m4_half, phi_p, dev_dir, sc_use, seed=4200 + ai, a1_mask_M_bp=12.0, return_mb=True
            )
            mb_store[arm_name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_p)
        else:
            a2, r_obs = run_a2_generic_valdev(
                arm_name, pos_by_c, is_half, hg38_val, dy_int, m4_int, m4_half, phi_p, dev_dir, sc_use, seed=4200 + ai, a1_mask_M_bp=12.0
            )
        arms_out[arm_name] = {"build": build, "center_mode": cmode, "is_naked_control": is_nak, "n_files": len(files), "counts": meta, "A1_mapfree_mouseMC": a1, "A2_HeLa_chem_shiftm1": a2}
        curves[arm_name] = [round(float(x), 6) for x in r_obs]
        mc12 = a1.get("M12", {}).get("rank12", {})
        print(
            f"   [{arm_name:26s}] N_thin={meta['n_thinned_200bp']:7,d} | "
            f"A1 M12 z={mc12.get('snr_z_f0',0):4.1f} p={mc12.get('p_FWER_mb_flip_1000',1):.3f} φ={mc12.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 n={a2.get('n_in_window',0):7,d} amp={a2.get('approx_rel_rate_amp_f0',0):.4f} R_nb={a2.get('R_nb_S1_mut',0):5.1f} "
            f"Δ_lo={a2.get('Delta_nb_boot95_ci',[0])[0]:+.4f} p={a2.get('p_FWER_shift_1000',1):.3f} φ={a2.get('phi_rate_deg',0):+6.1f}° "
            f"SHL3.5={a2.get('shl35_docking',{}).get('excess_over_local_flank',0):+.3f}",
            flush=True,
        )

    zc1, nc1, oc2, ec2, phc = mb_store["PFV_Cellular_WT_hg38"]
    zn1, nn1, on2, en2, _ = mb_store["PFV_InVitro_NakedDNA_hg38"]
    direct_pfv = {
        "A1_M12_rank12": compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=4301),
        "A2_HeLa_chem_vs_VALDEV_A1": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=4302),
        "A2_HeLa_chem_dev_dir_180": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, 180.0, n_perm=1000, n_boot=1000, seed=4302),
    }
    rng_sh = np.random.default_rng(4303)
    all_mbs = sorted(set(oc2.keys()) | set(on2.keys()))
    z0 = np.zeros(146, dtype=np.float64)
    Oc_m = np.vstack([oc2.get(m, z0) for m in all_mbs])
    On_m = np.vstack([on2.get(m, z0) for m in all_mbs])
    ec_s = ec2 / max(float(ec2.sum()), 1e-9)
    en_s = en2 / max(float(en2.sum()), 1e-9)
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
        "p_boot_diff_gt0": round(float((1 + np.sum(b_shl_d <= 0.0)) / 1001.0), 5),
    }
    print(
        f"   [DIRECT PFV WT vs NAKED] A1 diff={direct_pfv['A1_M12_rank12']['amp_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A1_M12_rank12']['amp_diff_boot95_ci']} p={direct_pfv['A1_M12_rank12']['p_FWER_cell_vs_naked_swap_1000']} | "
        f"A2 A_rot_diff={direct_pfv['A2_HeLa_chem_dev_dir_180']['A_rot_diff_cell_minus_naked']:+.4f} CI={direct_pfv['A2_HeLa_chem_dev_dir_180']['A_rot_diff_boot95_ci']} p={direct_pfv['A2_HeLa_chem_dev_dir_180']['p_FWER_cell_vs_naked_swap_1000']} | "
        f"SHL3.5 diff={direct_pfv['SHL35_cell_minus_naked']['excess_diff']:+.3f} CI={direct_pfv['SHL35_cell_minus_naked']['boot95_ci']}",
        flush=True,
    )
    out = {
        "track": "Track2_Retroviral_VAL_DEV",
        "split": "VAL_DEV_ONLY",
        "chroms_processed": VAL_DEV_LIST,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
        "direct_pfv_cell_vs_naked": direct_pfv,
        "plot_curves": curves,
    }
    (RES_DIR / "audit2_valdev_track2.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


# =============================================================================
# TRACK 3 (FALSIFICATION F2): NRF1, MAX, SPI1 + SOX2, FOXA1 (EXACT v0.4b)
# =============================================================================

def run_track3_f2_valdev(
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dy_int: dict[str, np.ndarray],
    mouse_tmpls: dict[float, dict],
    manifest: InputManifestRecorder,
) -> dict:
    t0 = time.time()
    print("\n=== TRACK 3 F2 (VAL_DEV): NRF1, MAX, SPI1 (+ SOX2, FOXA1) via exact v0.4b ===", flush=True)
    hg38_codes = {c: BASE_ENC[np.frombuffer(hg38_val[c].encode("ascii"), dtype=np.uint8)] for c in VAL_DEV_LIST}
    c_to_i = {c: i for i, c in enumerate(VAL_DEV_LIST)}
    dev_t3 = json.loads((RES_DIR / "sandbox_v04_pioneer_tfs.json").read_text())["arms"]

    arms_out = {}
    for ti, (tf, mid, role, is_dev_hit) in enumerate(T3_F2_PANEL):
        tf_dir = T3_DIR / "unibind" / tf
        bed_files = sorted(tf_dir.glob("*.bed"))
        # Lock exact dominant motif width from DEV (and verify it matches VAL_DEV mode)
        dev_dom_w = int(dev_t3[tf]["counts"]["dominant_motif_width"])
        width_counts: dict[int, int] = {}
        for bf in bed_files:
            if bf.stat().st_size < 50:
                continue
            with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
                for idx_l, line in enumerate(fh):
                    if line.startswith(("track", "browser", "#")):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 6:
                        continue
                    c = p[0]
                    if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                        continue
                    w = int(p[2]) - int(p[1])
                    if 5 <= w <= 40:
                        width_counts[w] = width_counts.get(w, 0) + 1
                    if idx_l > 5000:
                        break
        dom_w = max(width_counts.items(), key=lambda kv: kv[1])[0]
        is_half = (dom_w % 2 == 0)

        raw_all_by_c: dict[str, list[int]] = {c: [] for c in VAL_DEV_LIST}
        best_by_c: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in VAL_DEV_LIST}
        for bf in bed_files:
            if bf.stat().st_size < 50:
                continue
            seen_bf = set()
            with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
                for line in fh:
                    if line.startswith(("track", "browser", "#")):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 6:
                        continue
                    c = p[0]
                    if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                        continue
                    seen_bf.add(c)
                    s, e = int(p[1]), int(p[2])
                    w = e - s
                    if w < 5 or w > 40:
                        continue
                    pos = (s + w // 2) if (w % 2 == 1) else (s + w // 2 - 1)
                    raw_all_by_c[c].append(pos)
                    if w != dom_w:
                        continue
                    sc = float(p[4])
                    st = 1 if p[5] == "+" else -1
                    prev = best_by_c[c].get(pos)
                    if prev is None or sc > prev[1]:
                        best_by_c[c][pos] = (st, sc)
            if seen_bf:
                manifest.record(bf, f"track3_unibind_{tf}", seen_bf)

        bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        all_bound_sorted: dict[str, np.ndarray] = {}
        n_thin_b = 0
        for c in VAL_DEV_LIST:
            all_bound_sorted[c] = np.unique(np.array(raw_all_by_c[c], dtype=np.int64)) if raw_all_by_c[c] else np.empty(0, dtype=np.int64)
            d_c = best_by_c[c]
            if not d_c:
                bound_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.int8), np.empty(0, np.float32))
                continue
            pos = np.fromiter(d_c.keys(), dtype=np.int64, count=len(d_c))
            st = np.fromiter((v[0] for v in d_c.values()), dtype=np.int8, count=len(d_c))
            sc = np.fromiter((v[1] for v in d_c.values()), dtype=np.float32, count=len(d_c))
            L_c = len(hg38_val[c])
            ok = (pos >= 80) & (pos < L_c - 80)
            pos, st, sc = pos[ok], st[ok], sc[ok]
            wm = win_ok[c][pos] & win_ok[c][pos + 1]
            pos, st, sc = pos[wm], st[wm], sc[wm]
            pt, stt, sct = greedy_thin_scored(pos, st, sc, min_dist=200)
            n_thin_b += int(pt.size)
            bound_by_c[c] = (pt, stt, sct)

        # Empirical PWM from VAL_DEV bound sites (exact v0.4b logic)
        counts = np.full((4, dom_w), 0.5, dtype=np.float64)
        left_off = (dom_w // 2 - 1) if is_half else (dom_w // 2)
        for c in VAL_DEV_LIST:
            bp, bst, _ = bound_by_c[c]
            if bp.size == 0:
                continue
            arr_c = hg38_codes[c]
            seq_m = arr_c[(bp - left_off)[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]]
            neg = bst < 0
            if np.any(neg):
                sm_neg = seq_m[neg][:, ::-1]
                seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
            for k in range(dom_w):
                col = seq_m[:, k]
                for b_i in range(4):
                    counts[b_i, k] += float(np.sum(col == b_i))
        probs = counts / counts.sum(axis=0, keepdims=True)
        pwm_fwd = np.log2(probs / 0.25).astype(np.float32)
        pwm_rev = pwm_fwd[::-1, ::-1].copy()

        bound_scores: dict[str, np.ndarray] = {}
        for c in VAL_DEV_LIST:
            bp, bst, _ = bound_by_c[c]
            if bp.size == 0:
                bound_scores[c] = np.empty(0, dtype=np.float32)
                continue
            arr_c = hg38_codes[c]
            seq_m = arr_c[(bp - left_off)[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]]
            neg = bst < 0
            if np.any(neg):
                sm_neg = seq_m[neg][:, ::-1]
                seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
            sc = np.zeros(bp.size, dtype=np.float32)
            for k in range(dom_w):
                bk = np.minimum(seq_m[:, k], 3)
                sc += np.where(seq_m[:, k] < 4, pwm_fwd[bk, k], -5.0)
            bound_scores[c] = sc

        # Local +/-2.5 kb score-matched unbound controls
        ctrl_by_c: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        n_thin_u = 0
        for c in VAL_DEV_LIST:
            bp, bsc = bound_by_c[c][0], bound_scores[c]
            if bp.size == 0:
                ctrl_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.int8))
                continue
            arr_c, w_ok, all_b = hg38_codes[c], win_ok[c], all_bound_sorted[c]
            L_c = arr_c.size
            c_pos_l, c_st_l, c_err_l = [], [], []
            for i in range(bp.size):
                p0, target_sc = int(bp[i]), float(bsc[i])
                lo, hi = max(85, p0 - 2500), min(L_c - 85 - dom_w, p0 + 2500)
                if hi - lo < 1200:
                    continue
                sub = arr_c[lo : hi + dom_w]
                n_pos = hi - lo
                centers = np.arange(lo + left_off, lo + left_off + n_pos, dtype=np.int64)
                ok = w_ok[centers] & w_ok[centers + 1] & (np.abs(centers - p0) >= 500)
                if all_b.size > 0 and np.any(ok):
                    i0 = int(np.searchsorted(all_b, lo + left_off - 500))
                    i1 = int(np.searchsorted(all_b, hi + left_off + 500, side="right"))
                    for b_near in all_b[i0:i1]:
                        lo_ex = int(b_near) - 500 - (lo + left_off)
                        hi_ex = int(b_near) + 501 - (lo + left_off)
                        if hi_ex > 0 and lo_ex < n_pos:
                            ok[max(0, lo_ex) : min(n_pos, hi_ex)] = False
                vi = np.flatnonzero(ok)
                if vi.size < 20:
                    continue
                s_f = np.zeros(vi.size, dtype=np.float32)
                s_r = np.zeros(vi.size, dtype=np.float32)
                ok_acgt = np.ones(vi.size, dtype=np.bool_)
                for k in range(dom_w):
                    bk = sub[vi + k]
                    ok_acgt &= (bk < 4)
                    bk_c = np.minimum(bk, 3)
                    s_f += pwm_fwd[bk_c, k]
                    s_r += pwm_rev[bk_c, k]
                if not np.any(ok_acgt):
                    continue
                df = np.where(ok_acgt, np.abs(s_f - target_sc), 1e9)
                dr = np.where(ok_acgt, np.abs(s_r - target_sc), 1e9)
                bf_i, br_i = int(np.argmin(df)), int(np.argmin(dr))
                if df[bf_i] <= dr[br_i]:
                    berr, bpos, bst_v = float(df[bf_i]), int(centers[vi[bf_i]]), 1
                else:
                    berr, bpos, bst_v = float(dr[br_i]), int(centers[vi[br_i]]), -1
                if berr <= 2.0:
                    c_pos_l.append(bpos)
                    c_st_l.append(bst_v)
                    c_err_l.append(berr)
            if not c_pos_l:
                ctrl_by_c[c] = (np.empty(0, np.int64), np.empty(0, np.int8))
                continue
            cp = np.array(c_pos_l, dtype=np.int64)
            cst = np.array(c_st_l, dtype=np.int8)
            cerr = np.array(c_err_l, dtype=np.float32)
            u_p, u_idx = np.unique(cp, return_index=True)
            cp_t, cst_t, _ = greedy_thin_scored(u_p, cst[u_idx], -cerr[u_idx], min_dist=200)
            n_thin_u += int(cp_t.size)
            ctrl_by_c[c] = (cp_t, cst_t)

        # A1 (M=15, M=12)
        rng1 = np.random.default_rng([2026, 12, 4, 5100 + ti])
        t_coord = T_STEP_147_HALF if is_half else T_STEP_146
        Ps = {M: build_masked_gls_matrix(t_coord, ALL_FREQS, mask_radius=M, taper="dpss") for M in (15.0, 12.0)}
        F = ALL_FREQS.size
        mb_map, mb_n1, mb_n0 = {}, [], []
        mb_z1 = {(M, m): [] for M in (15.0, 12.0) for m in ("WW-SS", "rank12")}
        mb_z0 = {(M, m): [] for M in (15.0, 12.0) for m in ("WW-SS", "rank12")}

        def _gbi(mid_k: int) -> int:
            bi = mb_map.get(mid_k)
            if bi is None:
                bi = len(mb_n1)
                mb_map[mid_k] = bi
                mb_n1.append(0.0)
                mb_n0.append(0.0)
                for k in mb_z1:
                    mb_z1[k].append(np.zeros(F, dtype=np.complex128))
                    mb_z0[k].append(np.zeros(F, dtype=np.complex128))
            return bi

        for ci, c in enumerate(VAL_DEV_LIST):
            s = hg38_val[c]
            for is_b, pa, sta in ((True, bound_by_c[c][0], bound_by_c[c][1]), (False, ctrl_by_c[c][0], ctrl_by_c[c][1])):
                for st_i in range(0, pa.size, 15000):
                    en_i = min(st_i + 15000, pa.size)
                    p_b, st_b = pa[st_i:en_i], sta[st_i:en_i]
                    mbs = ci * 1_000_000 + (p_b // 10_000)
                    um, im = np.unique(mbs, return_inverse=True)
                    bis = [_gbi(int(m)) for m in um]
                    cnts = np.bincount(im, minlength=um.size)
                    for ui, bi in enumerate(bis):
                        if is_b:
                            mb_n1[bi] += float(cnts[ui])
                        else:
                            mb_n0[bi] += float(cnts[ui])
                    codes = extract_oriented_codes(s, p_b, st_b, is_half)
                    for M in (15.0, 12.0):
                        Z16 = dinuc16_gls_batch(codes, Ps[M])
                        for m_name, w_key in (("WW-SS", "w_ww"), ("rank12", "w12")):
                            zp = np.tensordot(Z16, mouse_tmpls[M][w_key].conj(), axes=([1], [0]))
                            gr = np.zeros((um.size, F), dtype=np.float64)
                            gi = np.zeros((um.size, F), dtype=np.float64)
                            np.add.at(gr, im, zp.real)
                            np.add.at(gi, im, zp.imag)
                            tgt = mb_z1[(M, m_name)] if is_b else mb_z0[(M, m_name)]
                            for ui, bi in enumerate(bis):
                                tgt[bi] += gr[ui] + 1j * gi[ui]

        n1_tot, n0_tot, B = float(sum(mb_n1)), float(sum(mb_n0)), len(mb_n1)
        a1_out = {"n_bound_a1": int(n1_tot), "n_unbound_a1": int(n0_tot), "n_macroblocks": B}
        n1_arr, n0_arr = np.array(mb_n1), np.array(mb_n0)
        swap_chunks = [rng1.integers(0, 2, size=(200, B), dtype=np.int8) for _ in range(5)]
        for M in (15.0, 12.0):
            m_res = {}
            for m_name in ("WW-SS", "rank12"):
                Z1, Z0 = np.vstack(mb_z1[(M, m_name)]), np.vstack(mb_z0[(M, m_name)])
                z_diff = Z1.sum(axis=0) / n1_tot - Z0.sum(axis=0) / n0_tot
                s1_diff = np.abs(z_diff) ** 2
                r_nb, _ = narrowband_metrics(s1_diff[:N_ON], s1_diff[N_ON:])
                phi_pred = wrap_deg(float(np.degrees(np.angle(z_diff[F0_IDX]))))
                parts = []
                for sw_i8 in swap_chunks:
                    sw_f = sw_i8.astype(np.float64)
                    pn1 = np.maximum((1.0 - sw_f) @ n1_arr + sw_f @ n0_arr, 1.0)
                    pn0 = np.maximum((1.0 - sw_f) @ n0_arr + sw_f @ n1_arr, 1.0)
                    pz1 = ((1.0 - sw_f) @ Z1 + sw_f @ Z0) / pn1[:, None]
                    pz0 = ((1.0 - sw_f) @ Z0 + sw_f @ Z1) / pn0[:, None]
                    vs = (1.0 / n1_tot + 1.0 / n0_tot) / (1.0 / pn1 + 1.0 / pn0)
                    parts.append((np.abs(pz1 - pz0) ** 2) * vs[:, None])
                p_s1 = np.vstack(parts)
                p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_diff[:N_ON])))) / 1001.0)
                p_f0_var = float(np.mean(p_s1[:, F0_IDX]))
                snr_z = float(abs(z_diff[F0_IDX]) / np.sqrt(max(p_f0_var, 1e-18)))
                m_res[m_name] = {
                    "R_nb": round(r_nb, 3),
                    "p_FWER_mb_swap_1000": round(p_fwer, 5),
                    "passes_joint_A1_gate": bool(p_fwer <= 0.05 and r_nb >= 2.0),
                    "snr_z_f0": round(snr_z, 3),
                    "phi_pred_rate_deg": round(phi_pred, 2),
                }
            a1_out[f"M{int(M)}"] = m_res

        # A2 B/U strand-signed overlay on VAL_DEV HeLa dyads
        rng2 = np.random.default_rng([2026, 12, 4, 5200 + ti])
        L_d = 146 if is_half else 147
        d_coords = T_STEP_146 if is_half else T_BASE_147
        cos_norm = DPSS0_COS_NORM_146 if is_half else DPSS0_COS_NORM_147

        def _ov_cnt(pts_by_c):
            mm, mO = {}, []
            for ci, c in enumerate(VAL_DEV_LIST):
                dy = dy_int[c]
                pts, sts = pts_by_c[c][0], pts_by_c[c][1]
                if dy.size == 0 or pts.size == 0:
                    continue
                idx = np.searchsorted(dy, pts)
                for ci_a in (idx - 1, idx):
                    ok = (ci_a >= 0) & (ci_a < dy.size)
                    if not np.any(ok):
                        continue
                    civ, pv, sv = ci_a[ok], pts[ok], sts[ok]
                    if is_half:
                        df = sv.astype(np.float64) * ((pv.astype(np.float64) + 0.5) - dy[civ].astype(np.float64))
                        inw = (df >= -72.5) & (df <= 72.5)
                        if not np.any(inw):
                            continue
                        db = np.rint(df[inw] + 72.5).astype(np.int64)
                    else:
                        di = sv.astype(np.int64) * (pv - dy[civ])
                        inw = (di >= -73) & (di <= 73)
                        if not np.any(inw):
                            continue
                        db = (di[inw] + 73).astype(np.int64)
                    mids = ci * 1_000_000 + (dy[civ[inw]] // 10_000)
                    for ki in range(db.size):
                        mk = int(mids[ki])
                        bi = mm.get(mk)
                        if bi is None:
                            bi = len(mO)
                            mm[mk] = bi
                            mO.append(np.zeros(L_d, dtype=np.float64))
                        mO[bi][db[ki]] += 1.0
            O_tot = np.sum(mO, axis=0) if mO else np.zeros(L_d, dtype=np.float64)
            return O_tot, {k: mO[v] for k, v in mm.items()}

        O_b, mb_b_d = _ov_cnt({c: (bound_by_c[c][0], bound_by_c[c][1]) for c in VAL_DEV_LIST})
        O_u, mb_u_d = _ov_cnt(ctrl_by_c)
        n_b, n_u = int(O_b.sum()), int(O_u.sum())
        r_b = (O_b + 1.0) / np.mean(O_b + 1.0)
        r_u = (O_u + 1.0) / np.mean(O_u + 1.0)
        r_bu = r_b / np.maximum(r_u, 1e-6)
        r_bu = r_bu / np.mean(r_bu)
        z_bu = s1_coeffs((r_bu - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
        s1_bu = np.abs(z_bu) ** 2
        r_nb_bu, _ = narrowband_metrics(s1_bu[:N_ON], s1_bu[N_ON:])
        phi_bu = wrap_deg(float(-np.degrees(np.angle(z_bu[F0_IDX]))))
        amp_bu_f0 = float(abs(z_bu[F0_IDX]) / cos_norm)

        all_mbs = sorted(set(mb_b_d.keys()) | set(mb_u_d.keys()))
        B_ov = len(all_mbs)
        z0d = np.zeros(L_d, dtype=np.float64)
        Mb_B = np.vstack([mb_b_d.get(m, z0d) for m in all_mbs])
        Mb_U = np.vstack([mb_u_d.get(m, z0d) for m in all_mbs])
        s1_sw_p = []
        for _ in range(5):
            sw = rng2.integers(0, 2, size=(200, B_ov), dtype=np.int8).astype(np.float64)
            Pb = (1.0 - sw) @ Mb_B + sw @ Mb_U + 1.0
            Pu = (1.0 - sw) @ Mb_U + sw @ Mb_B + 1.0
            rbu_p = (Pb / np.mean(Pb, axis=1, keepdims=True)) / np.maximum(Pu / np.mean(Pu, axis=1, keepdims=True), 1e-6)
            rbu_p = rbu_p / np.mean(rbu_p, axis=1, keepdims=True) - 1.0
            vs = (1.0 / (n_b + L_d) + 1.0 / (n_u + L_d)) / (1.0 / Pb.sum(axis=1) + 1.0 / Pu.sum(axis=1))
            s1_sw_p.append((np.abs(s1_coeffs(rbu_p, d_coords, ALL_FREQS, detrend=True)) ** 2) * vs[:, None])
        s1_sw = np.vstack(s1_sw_p)
        p_fwer_bu = float((1 + np.sum(np.max(s1_sw[:, :N_ON], axis=1) >= float(np.max(s1_bu[:N_ON])))) / 1001.0)
        p_f0_bu = float((1 + np.sum(s1_sw[:, F0_IDX] >= float(s1_bu[F0_IDX]))) / 1001.0)
        s1_var_f0 = float(np.mean(s1_sw[:, F0_IDX]))
        c95_bu = float(np.quantile(np.max(s1_sw[:, :N_ON], axis=1), 0.95))
        mde80_bu = float(np.sqrt(_solve_ncp_80_power_df2(2.0 * c95_bu / max(s1_var_f0, 1e-18), 0.80) * max(s1_var_f0, 1e-18) / 2.0) / cos_norm)
        phi_b_p = []
        for _ in range(5):
            bw = np.zeros((200, B_ov), dtype=np.float64)
            bi_a = rng2.integers(0, B_ov, size=(200, B_ov), dtype=np.int32)
            for bi in range(200):
                bw[bi] = np.bincount(bi_a[bi], minlength=B_ov)
            Bb, Bu = bw @ Mb_B + 1.0, bw @ Mb_U + 1.0
            r_bb = (Bb / np.mean(Bb, axis=1, keepdims=True)) / np.maximum(Bu / np.mean(Bu, axis=1, keepdims=True), 1e-6)
            r_bb = r_bb / np.mean(r_bb, axis=1, keepdims=True) - 1.0
            zb = s1_coeffs(r_bb, d_coords, np.array([F0]), detrend=True)[:, 0]
            phi_b_p.append(np.array([wrap_deg(float(-np.degrees(np.angle(zv)))) for zv in zb]))
        bu_ci, bu_se = circular_phase_ci_deg(phi_bu, np.concatenate(phi_b_p))

        dev_phi_bu = float(dev_t3[tf]["A2_HeLa_chem_shiftm1"]["phi_rate_BU_deg"])
        dphi_vs_dev = abs(wrap_deg(phi_bu - dev_phi_bu))
        replicates_f2 = bool(r_nb_bu >= 2.0 and p_fwer_bu <= 0.05 and dphi_vs_dev <= 30.0)
        arms_out[tf] = {
            "role": role,
            "was_dev_A2_BU_hit": is_dev_hit,
            "dom_w_valdev": dom_w,
            "dom_w_dev": dev_dom_w,
            "n_bound_thinned": n_thin_b,
            "n_unbound_thinned": n_thin_u,
            "A1_mapfree_mouseMC": a1_out,
            "A2_HeLa_chem_shiftm1": {
                "n_bound_in_win": n_b,
                "n_unbound_in_win": n_u,
                "R_nb_Bound_over_Unbound": round(r_nb_bu, 3),
                "p_FWER_mb_swap_1000_BU": round(p_fwer_bu, 5),
                "p_f0_mb_swap_1000_BU": round(p_f0_bu, 5),
                "phi_rate_BU_deg": round(phi_bu, 2),
                "phi_rate_BU_ci95_deg": bu_ci,
                "phi_rate_BU_se_deg": bu_se,
                "approx_rel_amp_BU_f0": round(amp_bu_f0, 4),
                "MDE_80_rel_amp_BU": round(mde80_bu, 4),
                "dev_phi_rate_BU_deg": dev_phi_bu,
                "abs_dphi_vs_dev_deg": round(dphi_vs_dev, 2),
                "replicates_F2_joint_gate_same_phase": replicates_f2,
            },
        }
        print(
            f"   [F2 {tf:6s} ({role:10s})] nB={n_b:6,d} nU={n_u:6,d} | A1 M15 z={a1_out['M15']['rank12']['snr_z_f0']:4.1f} p={a1_out['M15']['rank12']['p_FWER_mb_swap_1000']:.3f} | "
            f"A2 B/U R_nb={r_nb_bu:4.2f} p={p_fwer_bu:.3f} amp={amp_bu_f0:.4f} φ={phi_bu:+6.1f}° (DEV={dev_phi_bu:+6.1f}°, |Δφ|={dphi_vs_dev:5.1f}°, rep={replicates_f2})",
            flush=True,
        )

    out = {
        "track": "Track3_F2_TFs_VAL_DEV",
        "split": "VAL_DEV_ONLY",
        "chroms_processed": VAL_DEV_LIST,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
    }
    (RES_DIR / "audit2_valdev_track3_f2.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


# =============================================================================
# TRACK 4 (VAL_DEV): UV CPD + NAKED, GM12878, cfDNA, 1000G chr18+21, F3 6-4PP
# =============================================================================

def _filter_and_thin_valdev(
    raw_by_c: dict[str, np.ndarray],
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    lo: FastChainLiftOverValDev | None,
    seed: int,
    max_raw_per_c: int = 800000,
) -> tuple[dict[str, np.ndarray], dict]:
    rng = np.random.default_rng(seed)
    by_c_tgt: dict[str, list[np.ndarray]] = {c: [] for c in VAL_DEV_LIST}
    n_raw = 0
    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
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
                if is_vault_final("human", tc) or tc not in VAL_DEV_H:
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_tgt[tc].append(q_pos[m])
    thinned = {}
    n_after_lo = n_val = n_thin = 0
    for c in VAL_DEV_LIST:
        if not by_c_tgt[c]:
            thinned[c] = np.empty(0, np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_tgt[c]))
        n_after_lo += int(arr.size)
        L_c = len(hg38_val[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        arr = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
        n_val += int(arr.size)
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=seed + zlib.crc32(c.encode()) % 10000)
        n_thin += int(arr_t.size)
        thinned[c] = arr_t
    return thinned, {"n_raw_valdev": n_raw, "n_after_liftover_pre_mask": n_after_lo, "n_valid_whole147bp": n_val, "n_thinned_200bp": n_thin}


def _load_bed_valdev(path: Path, shift_start: int, manifest: InputManifestRecorder, role: str) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in VAL_DEV_LIST}
    seen_c: dict[str, int] = defaultdict(int)
    sz_mb = path.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or (line[0] in ("#", "t", "b") and line.startswith(("track", "browser", "#"))):
                continue
            p = line.split("\t")
            c = p[0]
            if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
                continue
            seen_c[c] += 1
            if stride > 1 and (seen_c[c] % stride) != 0:
                continue
            by_c[c].append(int(p[1]) + shift_start)
    manifest.record(path, role, set(seen_c.keys()))
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def _load_cfdna_valdev_tabix(bgz_path: Path, manifest: InputManifestRecorder) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Exact mirror of frozen v0.5 load_cfdna_dev_tabix, strictly on the 6 VAL_DEV chroms."""
    short_5p: dict[str, list[int]] = {c: [] for c in VAL_DEV_LIST}
    mono_mid: dict[str, list[int]] = {c: [] for c in VAL_DEV_LIST}
    # Proportional 20 Mb windows across the 6 VAL_DEV chroms (130 Mb total ~ 0.55x of DEV's 233 Mb)
    regions = [
        ("chr4", "20000000-40000000"),
        ("chr6", "20000000-40000000"),
        ("chr12", "20000000-40000000"),
        ("chr14", "25000000-45000000"),
        ("chr18", "20000000-40000000"),
        ("chr21", "15000000-45000000"),
    ]
    seen_c = set()
    for c, rng_s in regions:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        proc = subprocess.Popen(["tabix", str(bgz_path), f"{c}:{rng_s}"], stdout=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        i_s = i_m = 0
        for line in proc.stdout:
            p = line.split("\t")
            if is_vault_final("human", p[0]) or p[0] not in VAL_DEV_H:  # VERY FIRST PER-LINE GUARD
                continue
            seen_c.add(p[0])
            if int(p[3]) < 30:
                continue
            s, e = int(p[1]), int(p[2])
            flen = e - s
            if 100 <= flen <= 150:
                i_s += 1
                if (i_s % 3) == 0:
                    st = p[4].strip()
                    short_5p[c].append(s if st == "+" else (e - 1))
            elif 160 <= flen <= 175:
                i_m += 1
                if (i_m % 8) == 0:
                    mono_mid[c].append((s + e) // 2)
        proc.wait()
    manifest.record(bgz_path, "track4_cfdna_ih02_bgz", seen_c)
    return (
        {c: np.array(v, dtype=np.int64) for c, v in short_5p.items()},
        {c: np.array(v, dtype=np.int64) for c, v in mono_mid.items()},
    )


def _load_1000g_valdev_rare_noncpg(vcf_paths: list[Path], hg38_val: dict[str, str], manifest: InputManifestRecorder) -> dict[str, np.ndarray]:
    """Exact mirror of frozen v0.5c load_1000g_rare_and_common for the single pre-registered cell: Rare_AC2_5_nonCpG."""
    out: dict[str, list[int]] = {c: [] for c in VAL_DEV_LIST}
    for vp in vcf_paths:
        seen_c = set()
        with gzip.open(vp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                p = line.split("\t", 8)
                c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
                if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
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
                s_c = hg38_val[c]
                if pos0 < 2 or pos0 >= len(s_c) - 2:
                    continue
                is_cpg = (ref == "C" and alt == "T" and s_c[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s_c[pos0 - 1] == "C")
                if not is_cpg:
                    seen_c.add(c)
                    out[c].append(pos0)
        manifest.record(vp, "track4_1000g_nygc_valdev_vcf", seen_c)
    return {c: np.array(v, dtype=np.int64) for c, v in out.items()}


def _run_a1_track4_valdev(
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    mask_M: float,
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    tmpl: dict,
    match_dinuc_at_center: bool,
    seed: int,
    max_n_a1: int = 80000,
    return_mb: bool = False,
):
    rng = np.random.default_rng([2026, 12, 4, seed])
    c_to_i = {c: i for i, c in enumerate(VAL_DEV_LIST)}
    all_c, all_p = [], []
    for c in VAL_DEV_LIST:
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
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
    for ci, c in enumerate(VAL_DEV_LIST):
        if is_vault_final("human", c) or c not in VAL_DEV_H:  # VERY FIRST GUARD
            continue
        ps = p_arr[c_arr == ci]
        if ps.size == 0:
            continue
        s, w_ok = hg38_val[c], win_ok[c]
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
        return out, {mb_ids_list[i]: mb_z["rank12"][i] for i in range(B)}, {mb_ids_list[i]: mb_n[i] for i in range(B)}
    return out


def run_track4_valdev(
    hg38_val: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dy_int: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverValDev,
    mouse_tmpls: dict[float, dict],
    m4_int: np.ndarray,
    m4_half: np.ndarray,
    shift_cache_int: ExactOEShiftNullCacheValDev,
    shift_cache_half: ExactOEShiftNullCacheValDev,
    manifest: InputManifestRecorder,
) -> dict:
    t0 = time.time()
    print("\n=== TRACK 4 (VAL_DEV): 4 Tier-1 + 1000G Tier-2 #8 + F3 Naked Controls ===", flush=True)
    arms_out, curves, mb_store = {}, {}, {}

    def _run_t4(name: str, subarm: str, raw_by_c: dict[str, np.ndarray], needs_lo: bool, is_half: bool, mask_M: float, dev_dir: float, seed: int, need_mb: bool = False, sc_override=None, dy_override=None, m4_override=None):
        pos_by_c, counts = _filter_and_thin_valdev(raw_by_c, hg38_val, win_ok, fast_lo if needs_lo else None, seed=seed)
        if need_mb:
            a1, mb_z1, mb_n1 = _run_a1_track4_valdev(pos_by_c, is_half, mask_M, hg38_val, win_ok, mouse_tmpls[mask_M], True, seed=seed + 100, max_n_a1=80000, return_mb=True)
        else:
            a1 = _run_a1_track4_valdev(pos_by_c, is_half, mask_M, hg38_val, win_ok, mouse_tmpls[mask_M], True, seed=seed + 100, max_n_a1=80000)
        phi_p = a1.get("rank12", {}).get("phi_pred_rate_deg", None)
        sc_use = sc_override if sc_override is not None else (shift_cache_half if is_half else shift_cache_int)
        dy_use = dy_override if dy_override is not None else dy_int
        m4i_use, m4h_use = m4_override if m4_override is not None else (m4_int, m4_half)
        if need_mb:
            a2, r_obs, mb_o2, e_d2 = run_a2_generic_valdev(name, pos_by_c, is_half, hg38_val, dy_use, m4i_use, m4h_use, phi_p, dev_dir, sc_use, seed=seed + 200, a1_mask_M_bp=mask_M, return_mb=True)
            mb_store[name] = (mb_z1, mb_n1, mb_o2, e_d2, phi_p)
        else:
            a2, r_obs = run_a2_generic_valdev(name, pos_by_c, is_half, hg38_val, dy_use, m4i_use, m4h_use, phi_p, dev_dir, sc_use, seed=seed + 200, a1_mask_M_bp=mask_M)
        arms_out[name] = {"subarm": subarm, "is_half_int": is_half, "is_naked_control": subarm == "4a_Naked", "mask_M_bp": mask_M, "counts": counts, "A1_mapfree_mouseMC": a1, "A2_chem_overlay": a2}
        curves[name] = [round(float(x), 6) for x in r_obs]
        mc = a1.get("rank12", {})
        print(
            f"   [{name:32s}] N_thin={counts['n_thinned_200bp']:7,d} | "
            f"A1(M={mask_M:.0f}) z={mc.get('snr_z_f0',0):5.1f} R_nb={mc.get('R_nb',0):4.1f} p={mc.get('p_FWER_mb_flip_1000',1):.3f} φ={mc.get('phi_pred_rate_deg',0):+6.1f}° | "
            f"A2 n={a2.get('n_in_window',0):7,d} amp={a2.get('approx_rel_rate_amp_f0',0):.4f} R_nb={a2.get('R_nb_S1_mut',0):5.1f} "
            f"Δ_lo={a2.get('Delta_nb_boot95_ci',[0])[0]:+.4f} p={a2.get('p_FWER_shift_1000',1):.3f} φ={a2.get('phi_rate_deg',0):+6.1f}°",
            flush=True,
        )

    # Tier 1 #9: UV CPD Cellular vs Naked (GSE119249)
    _run_t4("UV_CPD_Cellular_GSE119249", "4a_UV", _load_bed_valdev(T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz", 0, manifest, "track4_uv_cpd_cell"), True, True, 6.0, 0.0, 6001, need_mb=True)
    _run_t4("UV_CPD_NakedDNA_GSE119249", "4a_Naked", _load_bed_valdev(T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz", 0, manifest, "track4_uv_cpd_naked"), True, True, 6.0, 0.0, 6002, need_mb=True)

    # Tier 1 #10 & F3: UV CPD GM12878 & UV 6-4PP Naked (GSE98025)
    f_gm = sorted(T4_DIR.glob("GSM2585717*.bed.gz"))[0]
    f_64n = sorted(T4_DIR.glob("GSM2585711*.bed.gz"))[0]
    _run_t4("UV_CPD_GM12878_GSE98025", "4a_UV", _load_bed_valdev(f_gm, 4, manifest, "track4_uv_cpd_gm12878"), True, True, 6.0, 0.0, 6010 + zlib.crc32(b"UV_CPD_GM12878_GSE98025") % 500)
    _run_t4("UV_64PP_NakedDNA_GSE98025", "4a_Naked", _load_bed_valdev(f_64n, 4, manifest, "track4_uv_64pp_naked_f3"), True, True, 6.0, 0.0, 6010 + zlib.crc32(b"UV_64PP_NakedDNA_GSE98025") % 500)

    # Direct UV CPD Cell vs Naked swap test
    zc1, nc1, oc2, ec2, phc = mb_store["UV_CPD_Cellular_GSE119249"]
    zn1, nn1, on2, en2, _ = mb_store["UV_CPD_NakedDNA_GSE119249"]
    direct_uv = {
        "UV_CPD_Cell_vs_Naked_GSE119249": {
            "A1_M6_rank12": compare_paired_cell_vs_naked_a1(zc1, nc1, zn1, nn1, n_perm=1000, n_boot=1000, seed=6501),
            "A2_HeLa_chem_vs_VALDEV_A1": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, float(phc), n_perm=1000, n_boot=1000, seed=6502),
            "A2_HeLa_chem_dev_dir_0": compare_paired_cell_vs_naked_a2(oc2, ec2, on2, en2, T_STEP_146, 0.0, n_perm=1000, n_boot=1000, seed=6502),
        }
    }
    d1, d2 = direct_uv["UV_CPD_Cell_vs_Naked_GSE119249"]["A1_M6_rank12"], direct_uv["UV_CPD_Cell_vs_Naked_GSE119249"]["A2_HeLa_chem_dev_dir_0"]
    print(f"   [DIRECT UV CPD Cell vs Naked] A1 diff={d1['amp_diff_cell_minus_naked']:+.4f} CI={d1['amp_diff_boot95_ci']} p={d1['p_FWER_cell_vs_naked_swap_1000']} | A2 A_rot_diff={d2['A_rot_diff_cell_minus_naked']:+.4f} CI={d2['A_rot_diff_boot95_ci']} p={d2['p_FWER_cell_vs_naked_swap_1000']}", flush=True)

    # Tier 1 #11 & #12: Plasma cfDNA IH02 (native hg38, VAL_DEV tabix only)
    cf_short, cf_mono = _load_cfdna_valdev_tabix(T4_DIR / "EE86275.hg38.frag.tsv.bgz", manifest)
    _run_t4("cfDNA_Short_100_150_5pEnd", "4c_cfDNA", cf_short, False, False, 6.0, 0.0, 6201)
    _run_t4("cfDNA_Mono_160_175_Midpoint", "4c_cfDNA", cf_mono, False, False, 6.0, 180.0, 6202)

    # Tier 2 #8: 1000G NYGC 30x chr18 + chr21 Rare_AC2_5_nonCpG (1 cell ONLY, rank-12 A1 M5, cap 80,000)
    vcf18 = T4_DIR / "1kGP_high_coverage_Illumina.chr18.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    vcf21 = T4_DIR / "1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    g_rare_non = _load_1000g_valdev_rare_noncpg([vcf18, vcf21], hg38_val, manifest)
    dy_18_21 = {c: (dy_int[c] if c in ("chr18", "chr21") else np.empty(0, dtype=np.int64)) for c in VAL_DEV_LIST}
    m4_18_21 = precompute_dyad_4mer_valdev(hg38_val, dy_18_21)
    sc_18_21 = ExactOEShiftNullCacheValDev(hg38_val, dy_18_21, k_mer=4, is_half=False, k_shifts=16, block_bp=1_000_000, seed=6650)
    _run_t4("Germline_1000G_Rare_AC2_5_nonCpG", "4d_Germline", g_rare_non, False, False, 5.0, 180.0, 6601, sc_override=sc_18_21, dy_override=dy_18_21, m4_override=m4_18_21)

    out = {
        "track": "Track4_Damage_cfDNA_Germline_VAL_DEV",
        "split": "VAL_DEV_ONLY",
        "chroms_processed": VAL_DEV_LIST,
        "runtime_sec": round(time.time() - t0, 1),
        "arms": arms_out,
        "direct_uv_cell_vs_naked": direct_uv,
        "plot_curves": curves,
    }
    (RES_DIR / "audit2_valdev_track4.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


# =============================================================================
# AUTOMATIC EVALUATOR & STIPULATION-S1 PLOTTING (--summarize)
# =============================================================================

def _sign_of_deg(deg: float) -> str:
    return "OUT" if abs(wrap_deg(deg)) < 90.0 else "IN"


def evaluate_and_plot_summary() -> None:
    """Evaluate EVERY pre-registered arm against frozen DEV JSONs & docs/AUDIT2_PREREGISTRATION.md,
    merge local + EC2 input manifests, write results/audit2_valdev_summary.json, and render
    Stipulation-S1 figures. ZERO hard-coded numbers!
    """
    dev_t1 = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["arms"]
    dev_t2_raw = json.loads((RES_DIR / "sandbox_v03_retroviral_causal.json").read_text())
    dev_t2 = dev_t2_raw["arms"]
    dev_t3 = json.loads((RES_DIR / "sandbox_v04_pioneer_tfs.json").read_text())["arms"]
    dev_t4_raw = json.loads((RES_DIR / "sandbox_v05_track4_atlas.json").read_text())
    dev_t4 = dev_t4_raw["arms"]
    dev_1kg = json.loads((RES_DIR / "sandbox_v05c_germline_1kgp.json").read_text())["arms"]

    v_t1 = json.loads((RES_DIR / "audit2_valdev_track1.json").read_text())
    v_t2 = json.loads((RES_DIR / "audit2_valdev_track2.json").read_text())
    v_t3 = json.loads((RES_DIR / "audit2_valdev_track3_f2.json").read_text())
    v_t4 = json.loads((RES_DIR / "audit2_valdev_track4.json").read_text())

    def _eval_standard_arm(
        name: str,
        track: int,
        expected_sign: str,
        dev_phi: float,
        dev_amp: float,
        val_a2: dict,
        val_a1_phi: float,
        val_a1_joint: bool,
        val_n_a2: int,
    ) -> dict:
        v_phi = float(val_a2["phi_rate_deg"])
        v_amp = float(val_a2["approx_rel_rate_amp_f0"])
        v_p = float(val_a2["p_FWER_shift_1000"])
        v_rnb = float(val_a2["R_nb_S1_mut"])
        v_dnb_lo = float(val_a2["Delta_nb_boot95_ci"][0])
        v_arot_lo = float(val_a2["A_rot_dev_dir_boot95_ci"][0])
        v_sign_a2 = _sign_of_deg(v_phi)
        v_sign_a1 = _sign_of_deg(val_a1_phi)
        dphi_dev = abs(wrap_deg(v_phi - dev_phi))
        amp_ratio = v_amp / max(dev_amp, 1e-9)

        c_i = v_p <= 0.05
        c_ii = (v_rnb >= 2.0) and (v_dnb_lo > 0.0)
        c_iii = (v_sign_a2 == expected_sign) and (dphi_dev <= 30.0) and (v_sign_a1 == v_sign_a2)
        c_iv = v_arot_lo > 0.0
        c_v = (0.5 <= amp_ratio <= 2.0)
        passed = bool(c_i and c_ii and c_iii and c_iv and c_v)
        return {
            "arm": name,
            "track": track,
            "expected_sign": expected_sign,
            "val_a2_n": int(val_n_a2),
            "dev_phi_deg": round(dev_phi, 2),
            "val_phi_deg": round(v_phi, 2),
            "abs_dphi_vs_dev_deg": round(dphi_dev, 2),
            "val_a1_phi_deg": round(val_a1_phi, 2),
            "val_a1_passes_joint_gate": bool(val_a1_joint),
            "dev_amp_f0": round(dev_amp, 4),
            "val_amp_f0": round(v_amp, 4),
            "amp_ratio_val_over_dev": round(amp_ratio, 3),
            "val_R_nb": round(v_rnb, 3),
            "val_Delta_nb_lo95": round(v_dnb_lo, 5),
            "val_p_FWER": round(v_p, 5),
            "val_A_rot_dev_dir": round(float(val_a2["A_rot_dev_dir"]), 4),
            "val_A_rot_dev_dir_lo95": round(v_arot_lo, 4),
            "criteria": {"i_p_le_005": c_i, "ii_Rnb_and_DeltaNb": c_ii, "iii_sign_and_phase30": c_iii, "iv_Arot_lo95_gt0": c_iv, "v_amp_factor2": c_v},
            "PASS_ALL_5": passed,
        }

    def _eval_paired_arm(
        name: str,
        track: int,
        expected_sign: str,
        dev_phi_cell: float,
        dev_amp_cell: float,
        val_cell_a2: dict,
        val_cell_a1_phi: float,
        val_cell_a1_joint: bool,
        val_nak_a1_joint: bool,
        val_direct_a1: dict,
        val_direct_a2: dict,
    ) -> dict:
        v_phi = float(val_cell_a2["phi_rate_deg"])
        v_amp = float(val_cell_a2["approx_rel_rate_amp_f0"])
        v_p_swap = float(val_direct_a2["p_FWER_cell_vs_naked_swap_1000"])
        v_p_shift = float(val_cell_a2["p_FWER_shift_1000"])
        v_rnb = float(val_cell_a2["R_nb_S1_mut"])
        v_dnb_lo = float(val_cell_a2["Delta_nb_boot95_ci"][0])
        v_arot_diff_lo = float(val_direct_a2["A_rot_diff_boot95_ci"][0])
        v_a1_diff_lo = float(val_direct_a1["amp_diff_boot95_ci"][0])
        v_sign_a2 = _sign_of_deg(v_phi)
        v_sign_a1 = _sign_of_deg(val_cell_a1_phi)
        dphi_dev = abs(wrap_deg(v_phi - dev_phi_cell))
        amp_ratio = v_amp / max(dev_amp_cell, 1e-9)

        c_i = (v_p_swap <= 0.05) and (v_p_shift <= 0.05)
        c_ii = (v_rnb >= 2.0) and (v_dnb_lo > 0.0)
        c_iii = (v_sign_a2 == expected_sign) and (dphi_dev <= 30.0) and (v_sign_a1 == v_sign_a2)
        c_iv = (v_arot_diff_lo > 0.0) and (v_a1_diff_lo > 0.0) and (not val_nak_a1_joint)
        c_v = (0.5 <= amp_ratio <= 2.0)
        passed = bool(c_i and c_ii and c_iii and c_iv and c_v)
        return {
            "arm": name,
            "track": track,
            "expected_sign": expected_sign,
            "val_a2_n": int(val_cell_a2["n_in_window"]),
            "dev_phi_deg": round(dev_phi_cell, 2),
            "val_phi_deg": round(v_phi, 2),
            "abs_dphi_vs_dev_deg": round(dphi_dev, 2),
            "val_a1_phi_deg": round(val_cell_a1_phi, 2),
            "val_a1_passes_joint_gate": bool(val_cell_a1_joint),
            "val_naked_a1_passes_joint_gate": bool(val_nak_a1_joint),
            "dev_amp_f0": round(dev_amp_cell, 4),
            "val_amp_f0": round(v_amp, 4),
            "amp_ratio_val_over_dev": round(amp_ratio, 3),
            "val_R_nb": round(v_rnb, 3),
            "val_Delta_nb_lo95": round(v_dnb_lo, 5),
            "val_p_FWER": round(v_p_swap, 5),
            "val_p_FWER_cell_shift": round(v_p_shift, 5),
            "val_A_rot_diff": round(float(val_direct_a2["A_rot_diff_cell_minus_naked"]), 4),
            "val_A_rot_diff_lo95": round(v_arot_diff_lo, 4),
            "val_A1_amp_diff": round(float(val_direct_a1["amp_diff_cell_minus_naked"]), 5),
            "val_A1_amp_diff_lo95": round(v_a1_diff_lo, 5),
            "criteria": {"i_p_le_005": c_i, "ii_Rnb_and_DeltaNb": c_ii, "iii_sign_and_phase30": c_iii, "iv_paired_contrast_and_nak_null": c_iv, "v_amp_factor2": c_v},
            "PASS_ALL_5": passed,
        }

    # --- TIER 1 (12 Confirmatory Arms) ---
    tier1 = []
    for arm, exp_s in [("SBS7a", "OUT"), ("SBS7d", "OUT"), ("SBS17a", "IN"), ("SBS17b", "IN"), ("SBS1", "OUT")]:
        da2 = dev_t1[arm]["A2_HeLa_chem_shiftm1"]
        va = v_t1["arms"][arm]
        tier1.append(_eval_standard_arm(
            arm, 1, exp_s, float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]),
            va["A2_HeLa_chem_shiftm1"], float(va["A1_off_dyad_mouseMC"]["rank12"]["phi_pred_rate_deg"]),
            bool(va["A1_off_dyad_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_HeLa_chem_shiftm1"]["n_mut_in_window_obs"]),
        ))
    # #6 PFV Cellular WT vs Naked
    tier1.append(_eval_paired_arm(
        "PFV_Cellular_WT_vs_NakedDNA", 2, "IN",
        float(dev_t2["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]["phi_rate_deg"]),
        float(dev_t2["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"]["approx_rel_rate_amp_f0"]),
        v_t2["arms"]["PFV_Cellular_WT_hg38"]["A2_HeLa_chem_shiftm1"],
        float(v_t2["arms"]["PFV_Cellular_WT_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["phi_pred_rate_deg"]),
        bool(v_t2["arms"]["PFV_Cellular_WT_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]),
        bool(v_t2["arms"]["PFV_InVitro_NakedDNA_hg38"]["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]),
        v_t2["direct_pfv_cell_vs_naked"]["A1_M12_rank12"],
        v_t2["direct_pfv_cell_vs_naked"]["A2_HeLa_chem_dev_dir_180"],
    ))
    # #7 MLV_K562_WT, #8 HIV1_293T_WT
    for arm in ("MLV_K562_WT", "HIV1_293T_WT"):
        da2 = dev_t2[arm]["A2_HeLa_chem_shiftm1"]
        va = v_t2["arms"][arm]
        tier1.append(_eval_standard_arm(
            arm, 2, "IN", float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]),
            va["A2_HeLa_chem_shiftm1"], float(va["A1_mapfree_mouseMC"]["M12"]["rank12"]["phi_pred_rate_deg"]),
            bool(va["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_HeLa_chem_shiftm1"]["n_in_window"]),
        ))
    # #9 UV_CPD_Cellular vs Naked (GSE119249)
    tier1.append(_eval_paired_arm(
        "UV_CPD_Cellular_vs_NakedDNA_GSE119249", 4, "OUT",
        float(dev_t4["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]["phi_rate_deg"]),
        float(dev_t4["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"]["approx_rel_rate_amp_f0"]),
        v_t4["arms"]["UV_CPD_Cellular_GSE119249"]["A2_chem_overlay"],
        float(v_t4["arms"]["UV_CPD_Cellular_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["phi_pred_rate_deg"]),
        bool(v_t4["arms"]["UV_CPD_Cellular_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]),
        bool(v_t4["arms"]["UV_CPD_NakedDNA_GSE119249"]["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]),
        v_t4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]["A1_M6_rank12"],
        v_t4["direct_uv_cell_vs_naked"]["UV_CPD_Cell_vs_Naked_GSE119249"]["A2_HeLa_chem_dev_dir_0"],
    ))
    # #10 UV_CPD_GM12878, #11 cfDNA Short 5'End, #12 cfDNA Mono Midpoint
    for arm, exp_s in [
        ("UV_CPD_GM12878_GSE98025", "OUT"),
        ("cfDNA_Short_100_150_5pEnd", "OUT"),
        ("cfDNA_Mono_160_175_Midpoint", "IN"),
    ]:
        da2 = dev_t4[arm]["A2_chem_overlay"]
        va = v_t4["arms"][arm]
        tier1.append(_eval_standard_arm(
            arm, 4, exp_s, float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]),
            va["A2_chem_overlay"], float(va["A1_mapfree_mouseMC"]["rank12"]["phi_pred_rate_deg"]),
            bool(va["A1_mapfree_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_chem_overlay"]["n_in_window"]),
        ))

    # --- TIER 2 (9 Secondary / Lower-Power Arms) ---
    tier2 = []
    for arm, exp_s in [
        ("SBS7c", "OUT"), ("SBS18", "IN"), ("SBS5", "IN"), ("SBS4_LungNonPCAWG", "OUT"),
        ("SBS40", "IN"), ("SBS12", "IN"), ("SBS4_LiverICGC", "OUT"),
    ]:
        da2 = dev_t1[arm]["A2_HeLa_chem_shiftm1"]
        va = v_t1["arms"][arm]
        tier2.append(_eval_standard_arm(
            arm, 1, exp_s, float(da2["phi_rate_deg"]), float(da2["approx_rel_rate_amp_f0"]),
            va["A2_HeLa_chem_shiftm1"], float(va["A1_off_dyad_mouseMC"]["rank12"]["phi_pred_rate_deg"]),
            bool(va["A1_off_dyad_mouseMC"]["rank12"]["passes_joint_A1_gate"]), int(va["A2_HeLa_chem_shiftm1"]["n_mut_in_window_obs"]),
        ))
    # Tier 2 #8: 1000G Rare_AC2_5_nonCpG (1 cell ONLY: rank-12 A1 M5, 180°, p_FWER <= 0.05 & R_nb >= 2.0)
    g1_val = v_t4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["rank12"]
    g1_dev = dev_1kg["Rare_AC2_5_nonCpG"]["A1_M5"]["rank12"]
    g1_pass = bool(g1_val["p_FWER_mb_flip_1000"] <= 0.05 and g1_val["R_nb"] >= 2.0 and _sign_of_deg(g1_val["phi_pred_rate_deg"]) == "IN")
    tier2.append({
        "arm": "1000G_Rare_AC2_5_nonCpG_A1_M5",
        "track": 4,
        "expected_sign": "IN",
        "dev_a1_n": int(dev_1kg["Rare_AC2_5_nonCpG"]["A1_M5"]["n_a1_pairs"]),
        "val_a1_n": int(v_t4["arms"]["Germline_1000G_Rare_AC2_5_nonCpG"]["A1_mapfree_mouseMC"]["n_a1_pairs"]),
        "dev_a1_z": g1_dev["snr_z_f0"],
        "val_a1_z": g1_val["snr_z_f0"],
        "val_a1_R_nb": g1_val["R_nb"],
        "val_a1_p_FWER": g1_val["p_FWER_mb_flip_1000"],
        "dev_a1_phi_deg": g1_dev["phi_pred_rate_deg"],
        "val_a1_phi_deg": g1_val["phi_pred_rate_deg"],
        "PASS_PRE_REG_RULE": g1_pass,
    })
    # Tier 2 #9: SHL +/-3.5 Docking Contrast (PFV Cellular WT vs Naked)
    shl_v = v_t2["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"]
    shl_d = dev_t2_raw["direct_pfv_cell_vs_naked"]["SHL35_cell_minus_naked"]
    tier2.append({
        "arm": "SHL35_Docking_PFV_WT_vs_Naked",
        "track": 2,
        "dev_excess_diff": shl_d["excess_diff"],
        "dev_boot95_ci": shl_d["boot95_ci"],
        "val_excess_diff": shl_v["excess_diff"],
        "val_boot95_ci": shl_v["boot95_ci"],
        "val_p_boot_gt0": shl_v["p_boot_diff_gt0"],
        "PASS_PRE_REG_RULE": bool(shl_v["boot95_ci"][0] > 0.0),
    })

    # Bonus descriptive non-gating arm: HIV1_HeLa_All_Matched
    da2_h = dev_t2["HIV1_HeLa_All_Matched"]["A2_HeLa_chem_shiftm1"]
    va_h = v_t2["arms"]["HIV1_HeLa_All_Matched"]
    bonus_hela = _eval_standard_arm(
        "HIV1_HeLa_All_Matched_Descriptive", 2, "IN", float(da2_h["phi_rate_deg"]), float(da2_h["approx_rel_rate_amp_f0"]),
        va_h["A2_HeLa_chem_shiftm1"], float(va_h["A1_mapfree_mouseMC"]["M12"]["rank12"]["phi_pred_rate_deg"]),
        bool(va_h["A1_mapfree_mouseMC"]["M12"]["rank12"]["passes_joint_A1_gate"]), int(va_h["A2_HeLa_chem_shiftm1"]["n_in_window"]),
    )

    # --- FALSIFICATION TESTS (F1, F2, F3) ---
    f1 = {}
    for arm in ("SBS2", "SBS13"):
        va = v_t1["arms"][arm]
        a1p = float(va["A1_off_dyad_mouseMC"]["rank12"]["phi_pred_rate_deg"])
        a2r = va["A2_HeLa_chem_shiftm1"]
        anti_recurs = bool((a2r["A_rot_vs_VALDEV_A1_boot95_ci"][1] < 0.0) or (a2r["p_FWER_shift_1000"] <= 0.05 and _sign_of_deg(a2r["phi_rate_deg"]) != _sign_of_deg(a1p)))
        f1[arm] = {
            "val_a1_phi_deg": a1p,
            "val_a1_sign": _sign_of_deg(a1p),
            "val_a1_p_FWER": va["A1_off_dyad_mouseMC"]["rank12"]["p_FWER_donor_flip_1000"],
            "val_a2_n": a2r["n_mut_in_window_obs"],
            "val_a2_phi_deg": a2r["phi_rate_deg"],
            "val_a2_sign": _sign_of_deg(a2r["phi_rate_deg"]),
            "val_a2_R_nb": a2r["R_nb_S1_mut"],
            "val_a2_p_FWER": a2r["p_FWER_shift_1000"],
            "val_A_rot_vs_VALDEV_A1": a2r["A_rot_vs_VALDEV_A1"],
            "val_A_rot_vs_VALDEV_A1_ci95": a2r["A_rot_vs_VALDEV_A1_boot95_ci"],
            "antiphase_falsification_recurs": anti_recurs,
        }

    f2 = {tf: v_t3["arms"][tf]["A2_HeLa_chem_shiftm1"] for tf in v_t3["arms"]}

    f3 = {}
    for arm in ("UV_64PP_NakedDNA_GSE98025", "UV_CPD_NakedDNA_GSE119249"):
        va = v_t4["arms"][arm]
        a2r = va["A2_chem_overlay"]
        a1r = va["A1_mapfree_mouseMC"]["rank12"]
        f3[arm] = {
            "val_a1_R_nb": a1r["R_nb"],
            "val_a1_p_FWER": a1r["p_FWER_mb_flip_1000"],
            "val_a1_passes_joint_gate": a1r["passes_joint_A1_gate"],
            "val_a2_n": a2r["n_in_window"],
            "val_a2_amp_f0": a2r["approx_rel_rate_amp_f0"],
            "val_a2_R_nb": a2r["R_nb_S1_mut"],
            "val_a2_p_FWER": a2r["p_FWER_shift_1000"],
            "val_a2_phi_deg": a2r["phi_rate_deg"],
            "naked_A2_hit_recurs": bool(a2r["p_FWER_shift_1000"] <= 0.05 and a2r["R_nb_S1_mut"] >= 2.0),
        }

    # Merge local & aws input manifests
    merged_manifest = []
    for mp in sorted(RES_DIR.glob("audit2_valdev_manifest_*.json")):
        merged_manifest.extend(json.loads(mp.read_text())["inputs"])
    # Deduplicate by (path, machine)
    dedup = {}
    for row in merged_manifest:
        dedup[(row["path"], row["machine"])] = row
        assert row["vault_final_chroms_processed"] == 0, f"VAULT_FINAL leak in manifest: {row}"
    manifest_final = {
        "audit": "AUDIT_2_VAL_DEV_INPUT_MANIFEST",
        "split": "VAL_DEV_ONLY (chr4, chr6, chr12, chr14, chr18, chr21)",
        "vault_final_chroms_processed_total": 0,
        "n_input_files_audited": len(dedup),
        "inputs": [dedup[k] for k in sorted(dedup.keys())],
    }
    (RES_DIR / "audit2_valdev_input_manifest.json").write_text(json.dumps(manifest_final, indent=2) + "\n")

    n_t1_pass = sum(1 for x in tier1 if x["PASS_ALL_5"])
    n_t2_pass = sum(1 for x in tier2 if x.get("PASS_ALL_5", x.get("PASS_PRE_REG_RULE", False)))
    summary = {
        "audit": "AUDIT_2_VAL_DEV_SINGLE_SHOT_SUMMARY",
        "frozen_code_commit": "0cce49bb8092f860fb1d359a16c46ffc4e81367d",
        "prereg_commit": "f718b07",
        "split": "VAL_DEV_ONLY (chr4, chr6, chr12, chr14, chr18, chr21; VAULT_FINAL strictly sealed)",
        "tier1_pass_count": f"{n_t1_pass}/{len(tier1)}",
        "tier2_pass_count": f"{n_t2_pass}/{len(tier2)}",
        "tier1_arms": tier1,
        "tier2_arms": tier2,
        "bonus_descriptive_hiv_hela": bonus_hela,
        "falsification_F1_apobec": f1,
        "falsification_F2_track3_tfs": f2,
        "falsification_F3_naked_uv": f3,
    }
    (RES_DIR / "audit2_valdev_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print("\n================ AUDIT 2 (VAL_DEV) SINGLE-SHOT SUMMARY ================", flush=True)
    print(f"TIER 1 CONFIRMATORY: {n_t1_pass}/{len(tier1)} PASSED ALL 5 CRITERIA", flush=True)
    for r in tier1:
        st = "PASS" if r["PASS_ALL_5"] else "FAIL"
        fails = [k for k, v in r["criteria"].items() if not v]
        print(f"  [{st}] {r['arm']:38s} | amp={r['val_amp_f0']:.4f} (DEV {r['dev_amp_f0']:.4f}, {r['amp_ratio_val_over_dev']:.2f}x) | R_nb={r['val_R_nb']:5.1f} Δlo={r['val_Delta_nb_lo95']:+.4f} | p={r['val_p_FWER']:.3f} | φ={r['val_phi_deg']:+6.1f}° (DEV {r['dev_phi_deg']:+6.1f}°) | fails={fails}", flush=True)
    print(f"\nTIER 2 SECONDARY: {n_t2_pass}/{len(tier2)} PASSED", flush=True)
    for r in tier2:
        ok = r.get("PASS_ALL_5", r.get("PASS_PRE_REG_RULE", False))
        st = "PASS" if ok else "FAIL"
        print(f"  [{st}] {r['arm']:38s} | { {k: v for k, v in r.items() if k not in ('arm', 'track', 'criteria')} }", flush=True)
    print(f"\nF1 APOBEC: {json.dumps(f1)}", flush=True)
    print(f"F2 TRACK3: { {k: (v['R_nb_Bound_over_Unbound'], v['p_FWER_mb_swap_1000_BU'], v['phi_rate_BU_deg'], v['replicates_F2_joint_gate_same_phase']) for k, v in f2.items()} }", flush=True)
    print(f"F3 NAKED : { {k: (v['val_a2_amp_f0'], v['val_a2_R_nb'], v['val_a2_p_FWER'], v['naked_A2_hit_recurs']) for k, v in f3.items()} }", flush=True)

    _make_audit2_figures(summary, dev_t1, dev_t2_raw, dev_t4_raw, v_t1, v_t2, v_t4)


def _make_audit2_figures(summary: dict, dev_t1: dict, dev_t2_raw: dict, dev_t4_raw: dict, v_t1: dict, v_t2: dict, v_t4: dict) -> None:
    # Figure 1: Master DEV vs VAL_DEV Replication Audit (Phase, Amplitude, Tier-1/2 Scoreboard)
    fig = plt.figure(figsize=(17.6, 12.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.18], hspace=0.35, wspace=0.22)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

    def _unw(deg: float) -> float:
        return deg + 360.0 if deg < -90.0 else deg

    ax_a.plot([-90, 270], [-90, 270], color="#444444", lw=1.2, ls="--", label="Exact Agreement (y = x)")
    ax_a.fill_between([-90, 270], [-120, 240], [-60, 300], color="#1f77b4", alpha=0.10, label="±30° Pre-Registered Band")
    t1_list = summary["tier1_arms"]
    t2_std = [x for x in summary["tier2_arms"] if "val_phi_deg" in x]
    for r in t1_list:
        xp, yp = _unw(r["dev_phi_deg"]), _unw(r["val_phi_deg"])
        col = "#2ca02c" if r["PASS_ALL_5"] else "#d62728"
        ax_a.scatter([xp], [yp], color=col, s=75, edgecolor="k", lw=0.8, zorder=5)
    for r in t2_std:
        xp, yp = _unw(r["dev_phi_deg"]), _unw(r["val_phi_deg"])
        col = "#1f77b4" if r["PASS_ALL_5"] else "#7f7f7f"
        ax_a.scatter([xp], [yp], color=col, marker="s", s=50, edgecolor="k", lw=0.6, alpha=0.85, zorder=4)
    ax_a.scatter([], [], color="#2ca02c", s=75, edgecolor="k", label="Tier-1 PASS (all 5 criteria)")
    ax_a.scatter([], [], color="#d62728", s=75, edgecolor="k", label="Tier-1 FAIL (claim withdrawn)")
    ax_a.scatter([], [], color="#1f77b4", marker="s", s=50, edgecolor="k", label="Tier-2 PASS")
    ax_a.scatter([], [], color="#7f7f7f", marker="s", s=50, edgecolor="k", label="Tier-2 FAIL")
    ax_a.set_xlim(-60, 250)
    ax_a.set_ylim(-60, 250)
    ax_a.set_xticks([0, 90, 180])
    ax_a.set_xticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_a.set_yticks([0, 90, 180])
    ax_a.set_yticklabels(["0° (OUT)", "90°", "180° (IN)"])
    ax_a.set_xlabel("Frozen DEV A2 Phase φ̂_DEV (deg)")
    ax_a.set_ylabel("Held-Out VAL_DEV A2 Phase φ̂_VAL_DEV (deg)")
    ax_a.set_title("A. DEV vs. Held-Out VAL_DEV Rotational Phase Replication (Tier-1 & Tier-2)", fontsize=9.5)
    ax_a.legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    # Panel B: DEV vs VAL_DEV amp_f0 with factor-of-2 band
    xs_line = np.linspace(0.0, 0.45, 100)
    ax_b.plot(xs_line, xs_line, color="#444444", lw=1.2, ls="--", label="1:1 Parity (y = x)")
    ax_b.fill_between(xs_line, 0.5 * xs_line, 2.0 * xs_line, color="#ff7f0e", alpha=0.11, label="Criterion (v): 0.5×–2.0× Band")
    label_offsets_b = {
        "SBS17b": (-18, 12),
        "SBS17a": (8, -14),
        "PFV_Cellular_WT_vs_NakedDNA": (8, -12),
        "MLV_K562_WT": (-48, 10),
        "SBS7d": (8, -10),
        "SBS7a": (8, -12),
        "HIV1_293T_WT": (8, -12),
        "cfDNA_Short_100_150_5pEnd": (-48, 16),
        "SBS1": (16, 10),
        "UV_CPD_Cellular_vs_NakedDNA_GSE119249": (18, -2),
        "UV_CPD_GM12878_GSE98025": (18, -14),
        "cfDNA_Mono_160_175_Midpoint": (16, -12),
    }
    for r in t1_list:
        col = "#2ca02c" if r["PASS_ALL_5"] else "#d62728"
        ax_b.scatter([r["dev_amp_f0"]], [r["val_amp_f0"]], color=col, s=75, edgecolor="k", lw=0.8, zorder=5)
        lbl = (
            r["arm"]
            .replace("_Cellular_WT_vs_NakedDNA", " WT")
            .replace("_Cellular_vs_NakedDNA_GSE119249", " Cell")
            .replace("_GSE98025", "")
            .replace("cfDNA_Short_100_150_5pEnd", "cfDNA 5'")
            .replace("cfDNA_Mono_160_175_Midpoint", "cfDNA Mid")
        )
        dx_o, dy_o = label_offsets_b.get(r["arm"], (6, 4))
        ax_b.annotate(
            lbl, (r["dev_amp_f0"], r["val_amp_f0"]),
            xytext=(dx_o, dy_o), textcoords="offset points",
            fontsize=6.6, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.75, shrinkA=1, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.78),
        )
    for r in t2_std:
        col = "#1f77b4" if r["PASS_ALL_5"] else "#7f7f7f"
        ax_b.scatter([r["dev_amp_f0"]], [r["val_amp_f0"]], color=col, marker="s", s=46, edgecolor="k", lw=0.6, alpha=0.85, zorder=4)
    ax_b.set_xlim(0.0, 0.43)
    ax_b.set_ylim(0.0, 0.43)
    ax_b.set_xlabel("Frozen DEV Relative Cosine Amplitude amp_f0")
    ax_b.set_ylabel("Held-Out VAL_DEV Relative Cosine Amplitude amp_f0")
    ax_b.set_title("B. DEV vs. Held-Out VAL_DEV Amplitude Consistency (Criterion v: 0.5×–2.0×)", fontsize=9.5)
    ax_b.legend(fontsize=7.6, loc="upper left", framealpha=0.92)

    # Panel C: Complete Tier-1 (12) + Tier-2 Standard (7) Bar Scoreboard
    all_std = t1_list + t2_std
    xc = np.arange(len(all_std))
    w = 0.36
    dev_amps = [r["dev_amp_f0"] * 100.0 for r in all_std]
    val_amps = [r["val_amp_f0"] * 100.0 for r in all_std]
    cols_v = [("#2ca02c" if r["PASS_ALL_5"] else "#d62728") if i < len(t1_list) else ("#1f77b4" if r["PASS_ALL_5"] else "#999999") for i, r in enumerate(all_std)]
    ax_c.bar(xc - w / 2, dev_amps, width=w, color="#cccccc", edgecolor="#555555", lw=0.7, label="Frozen DEV amp_f0 (%)")
    ax_c.bar(xc + w / 2, val_amps, width=w, color=cols_v, edgecolor="k", lw=0.7, label="Held-Out VAL_DEV amp_f0 (%): Green=T1 PASS, Red=T1 FAIL, Blue=T2 PASS, Grey=T2 FAIL")
    ax_c.axvline(len(t1_list) - 0.5, color="#333333", lw=1.2, ls=":")
    for i, r in enumerate(all_std):
        top_y = max(dev_amps[i], val_amps[i]) + 0.8
        st = "PASS" if r["PASS_ALL_5"] else "FAIL"
        ax_c.text(i, top_y, f"{st}\nR={r['val_R_nb']:.1f}", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=cols_v[i])
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(
        [r["arm"].replace("_vs_NakedDNA", "\nvsNaked").replace("_GSE119249", "").replace("_GSE98025", "").replace("_", "\n") for r in all_std],
        fontsize=6.5,
    )
    ax_c.set_ylabel("Relative Cosine Amplitude amp_f0 (%)")
    ax_c.set_ylim(0, max(max(dev_amps), max(val_amps)) + 8.5)
    ax_c.set_title(f"C. Complete Single-Shot VAL_DEV Replication Scoreboard — Tier 1: {summary['tier1_pass_count']} PASS | Tier 2: {summary['tier2_pass_count']} PASS (Left: Tier 1; Right: Tier 2 Standard Arms)", fontsize=9.4)
    ax_c.legend(fontsize=7.6, loc="upper right", framealpha=0.92)

    fig.subplots_adjust(left=0.055, right=0.985, top=0.94, bottom=0.22)
    paras = [
        f"Figure Legend (Plain Language — AUDIT 2 Held-Out VAL_DEV Single-Shot Confirmatory Replication; VAULT_FINAL Strictly Sealed): Frozen 0cce49b code executed ONCE on the 6 held-out VAL_DEV autosomes (chr4, chr6, chr12, chr14, chr18, chr21; 728.4 Mb = 0.4953× DEV) against newly staged symmetry-corrected (-1 bp, WW-SS φ = 179.77°) GSE296340 HeLa chemical dyads (N = 627,865). Tier-1 pass requires ALL 5 pre-registered criteria: (i) exact O/E shift or cell-vs-naked swap p_FWER ≤ 0.05; (ii) R_nb ≥ 2.0 & cluster-bootstrap Δ_nb lo95 > 0; (iii) A2 sign matches DEV, |Δφ| ≤ 30°, & A1↔A2 sign agrees; (iv) A_rot lo95 > 0 (or paired cell−naked > 0 & naked A1 null); (v) VAL_DEV amp_f0 within 0.5×–2.0× of DEV.",
        f"Headline Tally: Tier 1 = {summary['tier1_pass_count']} PASS; Tier 2 = {summary['tier2_pass_count']} PASS (incl. 1000G chr18+21 Rare AC=2–5 non-CpG A1 M5 & SHL ±3.5 PFV docking contrast). All passes and all failures are reported verbatim with zero re-tuning or post-hoc promotion.",
    ]
    cap = "\n".join(textwrap.fill(p, width=224) for p in paras)
    fig.text(0.012, 0.010, cap, fontsize=8.1, linespacing=1.28, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))
    out1 = RES_DIR / "fig_audit2_valdev_replication.png"
    fig.savefig(out1, dpi=150)
    plt.close(fig)
    print(f"Wrote {out1}", flush=True)

    # Figure 2: Stipulation-S1 Phasing Curves Overlay (VAL_DEV Solid vs DEV Dashed + VAL_DEV WW-SS Reference)
    fig2, axes = plt.subplots(2, 2, figsize=(16.8, 11.4))
    ww = np.asarray(v_t1["ww_dyad_curve"], dtype=np.float64)
    ww_c = ww - ww.mean()
    ww_sc_1 = 1.0 + 0.12 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))
    ww_sc_2 = 1.0 + 0.08 * (ww_c / max(np.max(np.abs(ww_c)), 1e-9))

    # Panel A: Track 1 Opposite-Phase SBS7a vs SBS17b (VAL_DEV vs DEV)
    ax = axes[0, 0]
    dev_t1_curves = json.loads((RES_DIR / "sandbox_v01_pancancer_atlas.json").read_text())["plot_curves"]["arms"]
    for arm, col, lbl in [("SBS7a", "#ff7f0e", "UV SBS7a (0° OUT)"), ("SBS17b", "#1f77b4", "5-FU/Ox SBS17b (180° IN)")]:
        r2 = v_t1["arms"][arm]["A2_HeLa_chem_shiftm1"]
        ax.plot(T_BASE_147, v_t1["plot_curves"][arm], color=col, lw=1.6, label=f"{lbl} VAL_DEV: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        ax.plot(T_BASE_147, dev_t1_curves[arm], color=col, lw=1.0, ls="--", alpha=0.55, label=f"{lbl} DEV ref")
    ax.plot(T_STEP_146, ww_sc_1, color="#d62728", lw=0.9, ls=":", alpha=0.8, label="VAL_DEV GSE296340 WW-SS (φ=179.8°)")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAL_DEV HeLa chemical dyad d (bp)")
    ax.set_ylabel("3-mer context-normalized rate r(d) = O/E")
    ax.set_title("A. Track 1 Opposite-Phase Replication: SBS7a (OUT) vs. SBS17b (IN) — VAL_DEV vs. DEV", fontsize=9.2)
    ax.legend(fontsize=7.2, loc="upper right")

    # Panel B: Track 2 PFV Cellular WT vs PFV Naked + HIV1_293T_WT (VAL_DEV vs DEV)
    ax = axes[0, 1]
    dev_t2_curves = dev_t2_raw["plot_curves"]
    for arm, col, is_h, lbl in [
        ("PFV_Cellular_WT_hg38", "#1f77b4", True, "PFV Cellular WT"),
        ("PFV_InVitro_NakedDNA_hg38", "#d62728", True, "PFV Naked DNA"),
        ("MLV_K562_WT", "#2ca02c", True, "MLV K562 WT"),
        ("HIV1_293T_WT", "#ff7f0e", False, "HIV-1 293T WT"),
    ]:
        dx = T_STEP_146 if is_h else T_BASE_147
        r2 = v_t2["arms"][arm]["A2_HeLa_chem_shiftm1"]
        ax.plot(dx, v_t2["plot_curves"][arm], color=col, lw=1.5, label=f"{lbl} VAL_DEV: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        if arm in dev_t2_curves:
            ax.plot(dx, dev_t2_curves[arm], color=col, lw=0.9, ls="--", alpha=0.45)
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAL_DEV HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("B. Track 2 Retroviral Replication (Solid=VAL_DEV, Dashed=DEV): PFV WT vs. Naked, MLV, HIV-1", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    # Panel C: Track 4a UV CPD Cellular vs Naked + F3 UV 6-4PP Naked (VAL_DEV vs DEV)
    ax = axes[1, 0]
    dev_t4_curves = dev_t4_raw["plot_curves"]
    for arm, col, lbl in [
        ("UV_CPD_Cellular_GSE119249", "#ff7f0e", "UV CPD Cellular (119249)"),
        ("UV_CPD_NakedDNA_GSE119249", "#d62728", "UV CPD Naked Ctrl (119249)"),
        ("UV_CPD_GM12878_GSE98025", "#1f77b4", "UV CPD GM12878 (98025)"),
        ("UV_64PP_NakedDNA_GSE98025", "#9467bd", "F3: UV 6-4PP Naked (98025)"),
    ]:
        r2 = v_t4["arms"][arm]["A2_chem_overlay"]
        ax.plot(T_STEP_146, v_t4["plot_curves"][arm], color=col, lw=1.5, label=f"{lbl} VAL_DEV: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        if arm in dev_t4_curves:
            ax.plot(T_STEP_146, dev_t4_curves[arm], color=col, lw=0.9, ls="--", alpha=0.45)
    ax.plot(T_STEP_146, ww_sc_2, color="#2ca02c", lw=0.9, ls=":", alpha=0.8, label="VAL_DEV WW-SS ref")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAL_DEV HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("C. Track 4a UV Damage & F3 Naked Controls (Solid=VAL_DEV, Dashed=DEV)", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    # Panel D: Track 4c Plasma cfDNA Opposite-Phase Short 5'End vs Mono Midpoint (VAL_DEV vs DEV)
    ax = axes[1, 1]
    for arm, col, lbl in [
        ("cfDNA_Short_100_150_5pEnd", "#1f77b4", "cfDNA Short 5'End (0° OUT)"),
        ("cfDNA_Mono_160_175_Midpoint", "#2ca02c", "cfDNA Mono Midpoint (180° IN)"),
    ]:
        r2 = v_t4["arms"][arm]["A2_chem_overlay"]
        ax.plot(T_BASE_147, v_t4["plot_curves"][arm], color=col, lw=1.6, label=f"{lbl} VAL_DEV: φ={r2['phi_rate_deg']}°, amp={r2['approx_rel_rate_amp_f0']:.3f}, R={r2['R_nb_S1_mut']:.1f}")
        if arm in dev_t4_curves:
            ax.plot(T_BASE_147, dev_t4_curves[arm], color=col, lw=1.0, ls="--", alpha=0.55, label=f"{lbl} DEV ref")
    ax.plot(T_STEP_146, ww_sc_2, color="#d62728", lw=0.9, ls=":", alpha=0.8, label="VAL_DEV WW-SS ref")
    ax.axhline(1.0, color="k", lw=0.5, ls=":")
    ax.axvline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Offset from VAL_DEV HeLa chemical dyad d (bp)")
    ax.set_ylabel("4-mer context-normalized rate r(d) = O/E")
    ax.set_title("D. Track 4c Single-Donor IH02 cfDNA Cross-Chromosome Replication (Solid=VAL_DEV, Dashed=DEV)", fontsize=9.2)
    ax.legend(fontsize=7.1, loc="upper right")

    fig2.tight_layout(rect=[0.0, 0.14, 1.0, 1.0], h_pad=2.1, w_pad=1.8)
    cap2 = textwrap.fill(
        "Stipulation-S1 Phasing Curves Overlay (AUDIT 2 Held-Out VAL_DEV vs. Frozen DEV Reference): Solid curves show single-shot held-out VAL_DEV context-normalized rates r(d) = O(d)/E(d) around newly staged VAL_DEV GSE296340 (-1 bp) HeLa chemical dyads (N = 627,865; WW-SS φ = 179.77°); dashed curves show frozen DEV reference curves from 0cce49b. Peak-for-peak alignment across opposite-phase cancer signatures (Panel A), retroviral integrases + SHL ±3.5 docking spikes vs naked DNA (Panel B), UV CPD cellular vs naked + F3 6-4PP naked artifact check (Panel C), and cross-chromosome IH02 cfDNA 5' cleavage vs midpoint (Panel D). VAULT_FINAL remains sealed.",
        width=224,
    )
    fig2.text(0.012, 0.012, cap2, fontsize=8.1, linespacing=1.28, va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.52", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8))
    out2 = RES_DIR / "fig_audit2_valdev_curves.png"
    fig2.savefig(out2, dpi=150)
    plt.close(fig2)
    print(f"Wrote {out2}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="AUDIT 2 (VAL_DEV) Single-Shot Confirmatory Runner")
    ap.add_argument("--tracks", type=str, default="", help="Comma-separated tracks to run: e.g. '1,2,3' or '4'")
    ap.add_argument("--machine", type=str, default="local", help="Machine tag for manifest ('local' or 'aws_ec2')")
    ap.add_argument("--summarize", action="store_true", help="Evaluate all results against DEV JSONs & render Stipulation-S1 figures")
    args = ap.parse_args()

    if args.tracks:
        tracks = {int(x.strip()) for x in args.tracks.split(",") if x.strip()}
        manifest = InputManifestRecorder(machine_label=args.machine)
        t_start = time.time()
        print(f"=== AUDIT 2 VAL_DEV RUNNER START (tracks={sorted(tracks)}, machine={args.machine}) ===", flush=True)
        hg38_fa, rmsk_gz, umap_gz, trf_gz, chain_gz = _resolve_ref_paths()

        radii = set()
        if 1 in tracks or 4 in tracks:
            radii.add(5.0)
        if 4 in tracks:
            radii.add(6.0)
        if 2 in tracks or 3 in tracks:
            radii.update({12.0, 15.0})
        print(f"1. Fitting universal MOUSE DEV templates at radii {sorted(radii)} (100% human-map-free!)...", flush=True)
        mouse_tmpls = fit_universal_mouse_templates(tuple(sorted(radii)))

        print("2. Loading hg38 VAL_DEV sequences, whole-147bp masks, LiftOver, & VAL_DEV (-1 bp) HeLa dyads...", flush=True)
        hg38_val, val_lens = load_hg_valdev(hg38_fa, manifest, "reference_fasta_hg38")
        base_masks, win_ok = build_valdev_masks(hg38_val, val_lens, umap_gz, rmsk_gz, trf_gz, manifest)
        dy_int, dy_qc = load_valdev_dyads(VALDEV_DYADS_PATH, win_ok, pad=80, manifest=manifest)
        print(f"   VAL_DEV whole-147bp-masked dyads: {dy_qc['n_dyads_after_whole147_mask']:,} / {dy_qc['n_dyads_before_mask']:,}", flush=True)

        fast_lo = None
        if tracks & {1, 2, 4}:
            fast_lo = FastChainLiftOverValDev(chain_gz, manifest)
            _verify_fast_lo_valdev(fast_lo, chain_gz)

        if 1 in tracks:
            assert fast_lo is not None
            run_track1_valdev(hg38_val, base_masks, dy_int, fast_lo, mouse_tmpls[5.0], manifest)

        m4_int = m4_half = shift_cache_int = shift_cache_half = None
        if tracks & {2, 4}:
            m4_int, m4_half = precompute_dyad_4mer_valdev(hg38_val, dy_int)
            shift_cache_int = ExactOEShiftNullCacheValDev(hg38_val, dy_int, k_mer=4, is_half=False, k_shifts=16, block_bp=5_000_000, seed=4050)
            shift_cache_half = ExactOEShiftNullCacheValDev(hg38_val, dy_int, k_mer=4, is_half=True, k_shifts=16, block_bp=5_000_000, seed=4051)

        if 2 in tracks:
            assert fast_lo is not None and m4_int is not None and m4_half is not None and shift_cache_int is not None and shift_cache_half is not None
            run_track2_valdev(hg38_val, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, shift_cache_int, shift_cache_half, manifest)

        if 3 in tracks:
            run_track3_f2_valdev(hg38_val, win_ok, dy_int, mouse_tmpls, manifest)

        if 4 in tracks:
            assert fast_lo is not None and m4_int is not None and m4_half is not None and shift_cache_int is not None and shift_cache_half is not None
            run_track4_valdev(hg38_val, win_ok, dy_int, fast_lo, mouse_tmpls, m4_int, m4_half, shift_cache_int, shift_cache_half, manifest)

        m_out = RES_DIR / f"audit2_valdev_manifest_{args.machine}.json"
        m_out.write_text(json.dumps({"machine": args.machine, "tracks": sorted(tracks), "runtime_sec": round(time.time() - t_start, 1), "inputs": manifest.to_list()}, indent=2) + "\n")
        print(f"=== FINISHED tracks={sorted(tracks)} on {args.machine} in {time.time()-t_start:.1f}s (manifest -> {m_out.name}) ===", flush=True)

    if args.summarize:
        evaluate_and_plot_summary()


if __name__ == "__main__":
    main()
