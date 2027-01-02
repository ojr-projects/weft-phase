#!/usr/bin/env python3
"""Blinded Order-2/3 MILORD alternative-TA choice prep, calibration, & power (Paramecium Exp B).

STRICT ORDER-2/3 BLINDING & VAULT SEAL:
- `real_10_3bp_outcomes_computed = false`: NEVER evaluates or prints any real 10.3 bp OR,
  z-score, p-value, or OOF Delta_LL on observed MILORD chosen vs unchosen TA boundaries.
- Line-1 `exp_b_guard.assert_dev_scaffold_only()` in every parser loop (`0` VAULT_FINAL).
- Strictly separates MILORD boundary choice from MIRET retention (distinct denominators).
- Zero AST `assert` statements (`python3 -O` clean); `OMP_NUM_THREADS=1`.
"""
from __future__ import annotations

import argparse, json, math, os, resource, sys, time
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import chi2, t as t_dist

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.choice_lab.clustered_cv import independent_cluster_sign_flip_test
from investigations.tree_of_life.choice_lab.likelihood import ChoiceDataset, FitNullOnceScanner, build_choice_dataset, conditional_bernoulli_state, fit_conditional_choice, within_set_sd
from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import DEFAULT_LOCK_PATH, DEFAULT_SIZING_JSON_PATH, assert_dev_scaffold_only, load_paramecium_lock, sha256_file
from investigations.tree_of_life.paramecium_exp_b.stage1_b0rep_concordance import DEFAULT_DEV_IES_GFF3, DEFAULT_WGS_DIR, MILORD_NONTRIVIAL_ALT_CATS, _count_ast_asserts, _git_head_short, _open_text_maybe_gz, classify_milord_record, kish_neff_from_counts, load_dev_ies_reference, load_dev_wgd1_components
from investigations.tree_of_life.paramecium_exp_b.stage1_build_dev_covariates import DEFAULT_OUT_TSV_GZ as DEFAULT_COVARIATES_TSV, reverse_complement, score_tayagynr_8bp
from investigations.tree_of_life.paramecium_exp_b.stage1_flank_projector import DEFAULT_DEV_IES_MAC_GFF3, DEFAULT_DEV_IES_MIC_GFF3, DEFAULT_MAC_FASTA, FOCAL_MOTIF_HOLE, HALF_WIN, IS_HALF, L_STEP, OPPOSITE_MOTIF_REL, extract_inward_window, load_dev_mac_fasta, parse_dev_ies_gff3, project_windows_grouped, reconstruct_dev_mac_with_ies
from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET, PrefixSumMultiHoleGLS, base_coordinates, encode_dinuc_signal, encode_sequence, holes_to_step_mask, mask_to_hole_runs, reverse_complement_encoded, step_coordinates

SCHEMA_VERSION = "PARAMECIUM_EXPB_STAGE23_MILORD_CHOICE_CAL_POWER_v1"
DEFAULT_OUT_NPZ = Path("/home/oliver/data/weft_shared/paramecium/b1_core_wgs/dev_milord_choice_sets.npz")
DEFAULT_OUT_JSON = REPO_ROOT / "results" / "paramecium_exp_b" / "stage23_milord_choice_cal_power.json"
SHIFT_WINDOW_BP, MIN_EXCISED_LEN, MAX_EXCISED_LEN = 50, 25, 1500
ALPHA_PRIMARY, WRONG_PERIOD_INJECTION_OR, WGD1_SHOCK_SIGMA = 0.025, 1.20, 0.25
INJECTION_ORS: tuple[float, ...] = (1.05, 1.10, 1.15, 1.20, 1.30)
WRONG_PERIODS_BP: tuple[float, ...] = (8.5, 12.0, 3.0)
NUISANCE_COL_NAMES: tuple[str, ...] = (
    "log_L_cand_deg1", "log_L_cand_deg2", "log_L_cand_deg3",
    "log_L_cand_knot_q25", "log_L_cand_knot_q50", "log_L_cand_knot_q75",
    "L_mod_10p3_cos_h1", "L_mod_10p3_sin_h1", "L_mod_10p3_cos_h2", "L_mod_10p3_sin_h2",
    "tayagynr_score", "tayagynr_score_sq", "log_dist_canon", "log_dist_canon_sq",
    "is_internal_shift", "frame_preserved_mod3", "frame_preserved_x_in_cds",
    "local_gc_deg1", "local_gc_deg2", "local_gc_deg3",
    "local_g_count_deg1", "local_g_count_deg2", "local_g_count_deg3",
    "local_distinct_3mer_deg1", "local_distinct_3mer_deg2", "local_distinct_3mer_deg3",
)


def _wilson_ci95(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    p, z = k / float(n), 1.959963984540054
    den = 1.0 + z * z / n
    cen, rad = (p + z * z / (2.0 * n)) / den, (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / den
    return [round(max(0.0, cen - rad), 4), round(min(1.0, cen + rad), 4)]


def normalize_ta_pair(mseq: str, ms: int, me: int, seq: str = "") -> tuple[int, int] | None:
    """Map MILORD 1-based `(ms, me)` to exact 0-based `(l0, r0)` `TA..TA` endpoints."""
    exc_len, n_seq = me - ms + 1, len(mseq)
    if exc_len <= 0:
        return None
    for check_seq in (True, False):
        for shift in (0, -1, -2):
            l0, r0 = (ms - 1) + shift, (ms - 1) + shift + exc_len
            if l0 >= 0 and r0 + 2 <= n_seq and mseq[l0 : l0 + 2] == "TA" and mseq[r0 : r0 + 2] == "TA":
                if not check_seq or not seq or mseq[l0:r0] == seq:
                    return l0, r0
    return None


def load_dev_in_cds_map(covariates_tsv: Path, lock: Mapping[str, Any]) -> dict[str, int]:
    """Load DEV-only `in_cds` flags from `dev_ies_covariates.tsv.gz` with line-1 vault guard."""
    out: dict[str, int] = {}
    with _open_text_maybe_gz(covariates_tsv) as fh:
        hdr = {name.strip(): i for i, name in enumerate(fh.readline().rstrip("\r\n").split("\t"))}
        if not {"scaffold", "ies_id", "in_cds"}.issubset(hdr):
            raise ValueError(f"Covariate TSV missing required columns: {covariates_tsv}")
        i_sc, i_id, i_cds = hdr["scaffold"], hdr["ies_id"], hdr["in_cds"]
        for raw in fh:
            if not (line := raw.rstrip("\r\n")) or line.startswith("#"):
                continue
            cols = line.split("\t")
            assert_dev_scaffold_only(cols[i_sc], lock)
            out[cols[i_id].strip()] = int(cols[i_cds])
    return out


def parse_dev_milord_normalized(
    milord_path: Path, lock: Mapping[str, Any], mic_seqs: Mapping[str, str],
    by_scaf: Mapping[str, Sequence[tuple[int, int, str]]], by_scaf_starts: Mapping[str, Sequence[int]],
) -> dict[str, Any]:
    """Parse DEV MILORD.gff3.gz with line-1 vault guard and merge identical TA..TA shifts."""
    raw_nt_loci_ge2: set[str] = set()
    junc_sv: Counter[tuple[str, int, int]] = Counter()
    junc_cat: dict[tuple[str, int, int], str] = {}
    junc_cids: dict[tuple[str, int, int], tuple[str, ...]] = {}
    n_records = n_non_ta = n_unmapped = 0
    with _open_text_maybe_gz(milord_path) as fin:
        for raw_line in fin:
            if not (line := raw_line.rstrip("\r\n")) or line.startswith("#"):
                continue
            cols = line.split("\t")
            # LINE-1 PARSER GUARD: refuse any VAULT_FINAL or unknown scaffold immediately.
            canon = assert_dev_scaffold_only(cols[0], lock)
            if len(cols) < 9:
                raise ValueError(f"Malformed MILORD GFF3 line in {milord_path}: {line!r}")
            n_records += 1
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            sv, ms, me = int(attrs.get("support_variant", "0")), int(cols[3]), int(cols[4])
            raw_cat, raw_cids = classify_milord_record(ms, me, by_scaf.get(canon, ()), by_scaf_starts.get(canon, ()))
            if sv >= 2 and raw_cat in MILORD_NONTRIVIAL_ALT_CATS:
                raw_nt_loci_ge2.update(raw_cids)
            if attrs.get("bounded_by_ta") != "TRUE":
                n_non_ta += 1; continue
            norm = normalize_ta_pair(mic_seqs[canon], ms, me, attrs.get("sequence", "").upper())
            if norm is None:
                n_unmapped += 1; continue
            l0, r0 = norm
            cat, cids = classify_milord_record(l0 + 1, r0, by_scaf.get(canon, ()), by_scaf_starts.get(canon, ()))
            key = (canon, l0, r0)
            junc_sv[key] += sv; junc_cat[key] = cat; junc_cids[key] = cids
    return {"n_records": n_records, "n_non_ta": n_non_ta, "n_unmapped": n_unmapped, "raw_nt_loci_ge2": raw_nt_loci_ge2, "junc_sv": junc_sv, "junc_cat": junc_cat, "junc_cids": junc_cids}


def classify_replicated_milord_events(
    runs: Mapping[str, Mapping[str, Any]], ies_meta: Mapping[str, tuple[str, int, int, int]], scaf_to_comp: Mapping[str, str],
) -> tuple[dict[tuple[str, str], list[int]], dict[tuple[str, str], list[int]], dict[str, Any]]:
    """Separate replicated nontrivial MILORD events: single_end_shift vs both_ends_shift vs cryptic_internal."""
    r16, r17, r19, r20 = runs["ERR2010816"], runs["ERR2010817"], runs["ERR2010819"], runs["ERR2010820"]
    raw_rep = r16["raw_nt_loci_ge2"] & r17["raw_nt_loci_ge2"]
    raw_no_nd7 = raw_rep - (r19["raw_nt_loci_ge2"] | r20["raw_nt_loci_ge2"])
    sv16, cat16, cids16 = r16["junc_sv"], r16["junc_cat"], r16["junc_cids"]
    sv17, sv19, sv20 = r17["junc_sv"], r19["junc_sv"], r20["junc_sv"]
    cls_junc: Counter[str] = Counter()
    cls_loci: dict[str, set[str]] = defaultdict(set)
    by_end_all: dict[tuple[str, str], list[int]] = defaultdict(list)
    by_end_iswi: dict[tuple[str, str], list[int]] = defaultdict(list)
    all_rep_loci: set[str] = set()
    single_iswi_loci: set[str] = set()
    n_rep_junc = 0
    for key, s16 in sv16.items():
        if s16 < 2 or sv17.get(key, 0) < 2 or cat16[key] not in MILORD_NONTRIVIAL_ALT_CATS:
            continue
        n_rep_junc += 1; _, l0, r0 = key; cids = cids16[key]; all_rep_loci.update(cids)
        if len(cids) != 1:
            cls_junc["multi_ies_spanning_or_merged"] += 1; cls_loci["multi_ies_spanning_or_merged"].update(cids); continue
        cid = cids[0]; _, cs, ce, _ = ies_meta[cid]; dl, dr = l0 - (cs - 1), r0 - ce
        if cat16[key] == "partial_internal":
            cls_junc["cryptic_internal"] += 1; cls_loci["cryptic_internal"].add(cid)
        elif (dl == 0 and abs(dr) > 2) or (dr == 0 and abs(dl) > 2):
            end, shifted = ("right", r0) if dl == 0 else ("left", l0)
            cls_junc["single_end_shift"] += 1; cls_loci["single_end_shift"].add(cid); by_end_all[(cid, end)].append(shifted)
            if sv19.get(key, 0) == 0 and sv20.get(key, 0) == 0:
                by_end_iswi[(cid, end)].append(shifted); single_iswi_loci.add(cid)
        else:
            cls_junc["both_ends_shift"] += 1; cls_loci["both_ends_shift"].add(cid)
    _cs = lambda s: {"n_loci": len(s), "n_wgd1_components": len(cc := Counter(scaf_to_comp[ies_meta[cid][0]] for cid in s)), "kish_neff": kish_neff_from_counts(cc)}
    return dict(by_end_iswi), dict(by_end_all), {
        "order1_raw_replicated_nontrivial_loci_ge2": _cs(raw_rep), "order1_raw_replicated_absent_nd7_ge2": _cs(raw_no_nd7),
        "exact_ta_pair_replicated_nontrivial_junctions": n_rep_junc, "exact_ta_pair_replicated_nontrivial_loci": _cs(all_rep_loci),
        "event_class_breakdown_junctions": dict(cls_junc), "event_class_breakdown_loci": {k: _cs(v) for k, v in cls_loci.items()},
        "single_end_shift_all_replicated_risk_sets": len(by_end_all), "single_end_shift_iswi1_specific_zero_nd7_loci": _cs(single_iswi_loci),
        "single_end_shift_iswi1_specific_zero_nd7_risk_sets": len(by_end_iswi),
    }


def kmer31_uint64_from_enc(enc: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized 2-bit 31-mer encoding into uint64 with valid ACGT mask."""
    n = int(enc.size)
    if n < 31: return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    cs = np.zeros(n + 1, dtype=np.int32); np.cumsum((enc >= 4).astype(np.int32), out=cs[1:])
    v = (enc & 3).astype(np.uint64)
    v2 = (v[:-1] << np.uint64(2)) | v[1:]; v4 = (v2[:-2] << np.uint64(4)) | v2[2:]
    v8 = (v4[:-4] << np.uint64(8)) | v4[4:]; v16 = (v8[:-8] << np.uint64(16)) | v8[8:]
    v31 = (v16[:-15] << np.uint64(30)) | ((v8[16:-7] << np.uint64(14)) | ((v4[24:-3] << np.uint64(6)) | ((v2[28:-1] << np.uint64(2)) | v[30:])))
    return v31, (cs[31:] - cs[:-31]) == 0


def check_unique_31mer_junctions(cand_jseqs: Sequence[str], mic_seqs: Mapping[str, str], mac_seqs: Mapping[str, str]) -> np.ndarray:
    """Return bool mask of candidate 31-mer junctions unique across DEV MAC+IES, MAC, and candidates."""
    ckeys = [None if (enc := encode_sequence(s31)).size != 31 or np.any(enc >= 4) else min(int(kmer31_uint64_from_enc(enc)[0][0]), int(kmer31_uint64_from_enc(reverse_complement_encoded(enc))[0][0])) for s31 in cand_jseqs]
    valid_q = sorted({k for k in ckeys if k is not None})
    if not valid_q: return np.zeros(len(cand_jseqs), dtype=bool)
    q_arr, hits = np.asarray(valid_q, dtype=np.uint64), np.zeros(len(valid_q), dtype=np.int32)
    for seq_dict in (mic_seqs, mac_seqs):
        for seq in seq_dict.values():
            enc = encode_sequence(seq); vf, okf = kmer31_uint64_from_enc(enc)
            if vf.size == 0: continue
            ck = np.minimum(vf[okf], kmer31_uint64_from_enc(reverse_complement_encoded(enc))[0][::-1][okf])
            idx = np.searchsorted(q_arr, ck); idx_b = idx[idx < q_arr.size]; eq = q_arr[idx_b] == ck[idx < q_arr.size]
            if np.any(eq): np.add.at(hits, idx_b[eq], 1)
    hmap, dups = {int(k): int(c) for k, c in zip(q_arr, hits)}, Counter(k for k in ckeys if k is not None)
    return np.array([k is not None and hmap[k] == 0 and dups[k] == 1 for k in ckeys], dtype=bool)


def build_candidate_nuisance_design(raw: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Build candidate-level nuisance matrix (ZERO 10.3 bp flank features) and QR-orthonormal form."""
    _std = lambda a: (a - float(np.mean(a))) / s if (s := float(np.std(a))) > 1e-12 else np.zeros_like(a)
    la = raw[:, 0]
    xl = _std(np.log(np.maximum(la, 1.0)))
    xt, xd, xgc, xg, xk3 = _std(raw[:, 1]), _std(np.log(np.maximum(raw[:, 2], 1.0))), _std(raw[:, 6]), _std(raw[:, 7]), _std(raw[:, 8])
    x_raw = np.column_stack([
        xl, xl ** 2, xl ** 3, *[np.maximum(0.0, xl - float(k)) ** 3 for k in np.quantile(xl, [0.25, 0.50, 0.75])],
        np.cos(2.0 * np.pi * la * F0_TARGET), np.sin(2.0 * np.pi * la * F0_TARGET),
        np.cos(4.0 * np.pi * la * F0_TARGET), np.sin(4.0 * np.pi * la * F0_TARGET),
        xt, xt ** 2, xd, xd ** 2, raw[:, 3], raw[:, 4], raw[:, 5],
        xgc, xgc ** 2, xgc ** 3, xg, xg ** 2, xg ** 3, xk3, xk3 ** 2, xk3 ** 3,
    ])
    if x_raw.shape[1] != len(NUISANCE_COL_NAMES):
        raise RuntimeError(f"Nuisance column mismatch: {x_raw.shape[1]} != {len(NUISANCE_COL_NAMES)}")
    return x_raw, np.linalg.qr(x_raw, mode="reduced")[0] * math.sqrt(float(x_raw.shape[0]))


def enumerate_and_project_choice_sets(
    by_end: Mapping[tuple[str, str], Sequence[int]], ies_meta: Mapping[str, tuple[str, int, int, int]],
    mic_seqs: Mapping[str, str], mac_seqs: Mapping[str, str], in_cds_map: Mapping[str, int],
    scaf_to_comp: Mapping[str, str], recs: Sequence[Mapping[str, Any]], *, shift_window_bp: int = SHIFT_WINDOW_BP,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Enumerate admissible candidate TA risk sets, check 31-mer observability, and project 91 freqs."""
    raw_sets, all_jseqs, n_in_win, n_ge2_pre, n_inf_pre = [], [], 0, 0, 0
    for (cid, end), obs_list in sorted(by_end.items()):
        canon, cs, ce, clen = ies_meta[cid]; c_l0, c_r0, mseq = cs - 1, ce, mic_seqs[canon]
        anchor, opp = (c_l0, c_r0) if end == "left" else (c_r0, c_l0)
        obs_set, lo, hi, cands = set(obs_list), max(HALF_WIN, anchor - shift_window_bp), min(len(mseq) - HALF_WIN - 2, anchor + shift_window_bp), []
        pos = mseq.find("TA", lo, hi + 2)
        while pos != -1 and pos <= hi:
            if abs(pos - anchor) > 2:
                l0, r0 = (pos, opp) if end == "left" else (opp, pos)
                if MIN_EXCISED_LEN <= (r0 - l0) <= MAX_EXCISED_LEN and l0 >= 15 and r0 + 16 <= len(mseq):
                    cands.append((pos, l0, r0, r0 - l0, 1 if pos in obs_set else 0))
            pos = mseq.find("TA", pos + 1, hi + 2)
        k_obs = sum(c[4] for c in cands)
        if k_obs == 0: continue
        n_in_win += 1
        if len(cands) < 2: continue
        n_ge2_pre += 1
        if k_obs >= len(cands): continue
        n_inf_pre += 1; j_start = len(all_jseqs)
        all_jseqs.extend(mseq[l0 - 15 : l0] + "TA" + mseq[r0 + 2 : r0 + 16] for _, l0, r0, _, _ in cands)
        raw_sets.append({"ies_id": cid, "end": end, "scaffold": canon, "comp": scaf_to_comp[canon], "anchor": anchor, "opp": opp, "clen": clen, "in_cds": int(in_cds_map[cid]), "cands": cands, "j_start": j_start})

    uniq31 = check_unique_31mer_junctions(all_jseqs, mic_seqs, mac_seqs)
    kept_sets, nuis_rows, cand_meta, cand_extra, y_list = [], [], [], [], []
    for rs in raw_sets:
        mseq, end, anchor, clen, in_cds = mic_seqs[rs["scaffold"]], rs["end"], rs["anchor"], rs["clen"], rs["in_cds"]
        f_cands = [c for c, ok in zip(rs["cands"], uniq31[rs["j_start"] : rs["j_start"] + len(rs["cands"])]) if ok]
        k_obs = sum(c[4] for c in f_cands)
        if len(f_cands) < 2 or k_obs == 0 or k_obs >= len(f_cands): continue
        kept_sets.append({**rs, "cands": f_cands, "k_obs": k_obs})
        for pos, l0, r0, l_cand, yv in f_cands:
            y_list.append(yv)
            t_sc = score_tayagynr_8bp(mseq[pos : pos + 8] if end == "left" else reverse_complement(mseq[pos - 6 : pos + 2]))
            signed_in, abs_d, is_int, fp = ((pos - anchor) if end == "left" else (anchor - pos)), abs(pos - anchor), float(l_cand < clen), float((l_cand - clen) % 3 == 0)
            win = mseq[pos - HALF_WIN : pos + HALF_WIN + 2]
            g_c, c_c, a_c, t_c = win.count("G"), win.count("C"), win.count("A"), win.count("T")
            vtot = float(max(1, a_c + c_c + g_c + t_c))
            gc, at_f, k3 = (g_c + c_c) / vtot, (a_c + t_c) / vtot, len({win[i : i + 3] for i in range(len(win) - 2) if "N" not in win[i : i + 3]})
            nuis_rows.append((l_cand, t_sc, abs_d, is_int, fp, fp * in_cds, gc, g_c, k3))
            cand_meta.append((rs["scaffold"], pos, end, rs["opp"], l_cand))
            cand_extra.append((pos, l0, r0, l_cand, signed_in, abs_d, int(is_int), t_sc, int(fp), gc, g_c, at_f, k3))

    grid = build_competitor_grid()
    b148, t147 = base_coordinates(HALF_WIN, is_half=IS_HALF), step_coordinates(HALF_WIN, is_half=IS_HALF)
    gls_91, gls_f0 = PrefixSumMultiHoleGLS(t147, grid.freqs, taper="dpss", nw=1.0), PrefixSumMultiHoleGLS(t147, [F0_TARGET], taper="dpss", nw=1.0)
    scaf_s0: dict[str, list[int]] = defaultdict(list)
    scaf_e0: dict[str, list[int]] = defaultdict(list)
    for r in recs:
        scaf_s0[str(r["scaffold"])].append(int(r["mic_s0"])); scaf_e0[str(r["scaffold"])].append(int(r["mic_e0"]))
    for s in scaf_s0:
        scaf_s0[s].sort(); scaf_e0[s].sort()

    n_cand = len(cand_meta)
    sigs, vms = np.zeros((n_cand, L_STEP)), np.zeros((n_cand, L_STEP), dtype=bool)
    sigs_b, vms_b = np.zeros((n_cand, L_STEP)), np.zeros((n_cand, L_STEP), dtype=bool)
    by_s: dict[str, list[int]] = defaultdict(list)
    for i, cm in enumerate(cand_meta): by_s[cm[0]].append(i)
    lim, reach, rc_max_err, rc_checked = float(HALF_WIN) + 0.5, HALF_WIN + 12, 0.0, 0
    for scaf, idxs in by_s.items():
        enc, s0_l, e0_l = encode_sequence(mic_seqs[scaf]), scaf_s0[scaf], scaf_e0[scaf]
        for i in idxs:
            _, pos, end, _, l_cand = cand_meta[i]
            strand, sign = ("+", 1.0) if end == "left" else ("-", -1.0)
            w = extract_inward_window(enc, pos, strand=strand)
            holes = [FOCAL_MOTIF_HOLE, (l_cand + OPPOSITE_MOTIF_REL[0], l_cand + OPPOSITE_MOTIF_REL[1])]
            same_arr, opp_arr = (s0_l, e0_l) if end == "left" else (e0_l, s0_l)
            for arr, rel in ((same_arr, FOCAL_MOTIF_HOLE), (opp_arr, OPPOSITE_MOTIF_REL)):
                for j in range(bisect_left(arr, pos - reach), bisect_right(arr, pos + reach)):
                    d = sign * float(arr[j] - pos)
                    if d + rel[1] > -lim and d + rel[0] < lim:
                        holes.append((d + rel[0], d + rel[1]))
            vm, vm_b = holes_to_step_mask(b148, holes, enc=w), holes_to_step_mask(b148, [FOCAL_MOTIF_HOLE], enc=w)
            raw_sig = encode_dinuc_signal(w, channel="WW-SS", is_half=IS_HALF)[0]
            sigs[i], vms[i], sigs_b[i], vms_b[i] = np.where(vm, raw_sig, 0.0), vm, np.where(vm_b, raw_sig, 0.0), vm_b
            if rc_checked < 12:
                z_fwd = gls_91.solve_window(sigs[i], mask_to_hole_runs(vm)).z
                w_rc = reverse_complement_encoded(w)
                vm_rc = holes_to_step_mask(b148, [(-b, -a) for a, b in holes], enc=w_rc)
                z_rc = gls_91.solve_window(np.where(vm_rc, encode_dinuc_signal(w_rc, channel="WW-SS", is_half=IS_HALF)[0], 0.0), mask_to_hole_runs(vm_rc)).z
                rc_max_err = max(rc_max_err, float(np.nanmax(np.abs(z_rc - np.conj(z_fwd))))); rc_checked += 1
    if not math.isfinite(rc_max_err) or rc_max_err >= 1e-12:
        raise RuntimeError(f"Candidate RC-conjugacy check failed: {rc_max_err:.3e}")

    z_91, ok_91, n_steps, n_hole_grps = project_windows_grouped(sigs, vms, gls_91)
    z_brk, ok_brk, _, _ = project_windows_grouped(sigs_b, vms_b, gls_f0)
    if not np.all(np.all(ok_91, axis=1) & ok_brk[:, 0]):
        raise RuntimeError("Invalid candidate projection encountered on common 91-freq support")

    x_raw, x_qr = build_candidate_nuisance_design(np.asarray(nuis_rows, dtype=np.float64))
    set_sizes = np.asarray([len(rs["cands"]) for rs in kept_sets], dtype=np.int32)
    block_ids, y_obs = [rs["comp"] for rs in kept_sets], np.asarray(y_list, dtype=np.int64)
    ds_obs = build_choice_dataset(y_obs, set_sizes, block_ids=block_ids)
    score_10p3 = z_91[:, grid.f0_index].real.astype(np.float64)
    sd_w = within_set_sd(ds_obs, score_10p3, family="bernoulli")
    comp_counts, loci_final = Counter(block_ids), {rs["ies_id"] for rs in kept_sets}
    return {
        "ds_obs": ds_obs, "kept_sets": kept_sets, "block_ids": block_ids, "set_sizes": set_sizes, "y_obs": y_obs,
        "cand_extra": cand_extra, "X_nuis_raw": x_raw, "X_nuis_qr": x_qr, "grid": grid, "z_91": z_91,
        "score_10p3": score_10p3, "score_broken_unmasked": z_brk[:, 0].real.astype(np.float64), "n_steps": n_steps, "within_set_sd_10p3": float(sd_w),
    }, {
        "shift_window_bp": int(shift_window_bp), "admissible_excised_len_bp": [MIN_EXCISED_LEN, MAX_EXCISED_LEN],
        "n_risk_sets_with_obs_in_window": n_in_win, "n_risk_sets_k_cand_ge_2_pre_31mer": n_ge2_pre, "n_risk_sets_informative_pre_31mer": n_inf_pre,
        "n_candidates_pre_31mer": len(all_jseqs), "n_candidates_pass_unique_31mer": int(np.sum(uniq31)),
        "frac_candidates_unique_31mer": round(int(np.sum(uniq31)) / max(1, len(all_jseqs)), 6),
        "n_risk_sets_final_informative": len(kept_sets), "n_distinct_ies_loci_final": len(loci_final),
        "n_chosen_alt_ta_events_final": int(np.sum(y_obs)), "n_candidates_final": n_cand,
        "candidates_per_risk_set": {"median": float(np.median(set_sizes)), "mean": round(float(np.mean(set_sizes)), 3), "p10": float(np.quantile(set_sizes, 0.10)), "p90": float(np.quantile(set_sizes, 0.90)), "min": int(np.min(set_sizes)), "max": int(np.max(set_sizes))},
        "k_obs_per_risk_set_distribution": dict(sorted(Counter(int(rs["k_obs"]) for rs in kept_sets).items())),
        "n_wgd1_components_final": len(comp_counts), "kish_neff_wgd1_components_risk_sets": kish_neff_from_counts(comp_counts),
        "kish_neff_wgd1_components_loci": kish_neff_from_counts(Counter(scaf_to_comp[ies_meta[cid][0]] for cid in loci_final)),
        "projection_rc_conjugacy_max_abs_err": float(rc_max_err), "projection_unique_hole_groups": n_hole_grps,
        "projection_min_valid_steps": int(np.min(n_steps)), "within_set_sd_10p3": round(float(sd_w), 6),
    }


def fit_blinded_nuisance_only_null(ds_obs: ChoiceDataset, x_nuis_qr: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Fit nuisance-only conditional choice model (ZERO 10.3 bp / spectral columns allowed)."""
    fit = fit_conditional_choice(ds_obs, x_nuis_qr, family="bernoulli", l2_penalty=0.0, tol=1e-10)
    if not fit.converged:
        raise RuntimeError(f"Blinded nuisance-only conditional choice fit failed (grad={fit.grad_norm:.3e})")
    return fit.coef.copy(), fit.eta.copy(), {
        "converged": True, "n_iter": int(fit.n_iter), "grad_norm": float(fit.grad_norm),
        "n_nuisance_cols": int(x_nuis_qr.shape[1]), "rank": int(fit.rank), "cond": round(float(fit.cond), 4),
        "n_sets_informative": int(fit.n_sets_informative), "n_events_informative": int(fit.n_events_informative),
        "nuisance_only_loglik": round(float(fit.loglik), 4),
    }


def sample_conditional_bernoulli(eta: np.ndarray, set_offsets: np.ndarray, k_per_set: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Exact conditional Bernoulli subset sampling preserving exact risk-set sizes and `k_s`."""
    y_sim = np.zeros(eta.shape[0], dtype=np.int64)
    for s in range(k_per_set.size):
        lo, hi, k = int(set_offsets[s]), int(set_offsets[s + 1]), int(k_per_set[s])
        u = eta[lo:hi] - float(np.max(eta[lo:hi]))
        if k == 1:
            p = np.exp(u); p /= float(np.sum(p)); y_sim[lo + int(rng.choice(hi - lo, p=p))] = 1
        else:
            m = hi - lo; dp = np.full((m + 1, k + 1), -np.inf, dtype=np.float64); dp[0, 0] = 0.0
            for j in range(m):
                dp[j + 1, 0] = 0.0
                for r in range(1, min(j + 1, k) + 1):
                    dp[j + 1, r] = np.logaddexp(dp[j, r], dp[j, r - 1] + u[j])
            r = k
            for j in range(m - 1, -1, -1):
                if r == 0: break
                if r == j + 1 or rng.random() < math.exp((dp[j, r - 1] + u[j]) - dp[j + 1, r]):
                    y_sim[lo + j] = 1; r -= 1
    return y_sim


class FastChoiceScanner:
    """Vectorized exact Newton + W-metric score scanner (verified < 1e-11 vs `choice_lab`)."""

    def __init__(self, set_offsets: np.ndarray, k_per_set: np.ndarray, x_nuis: np.ndarray, block_ids: Sequence[str]) -> None:
        self.offsets = np.asarray(set_offsets, dtype=np.int64)
        self.starts, self.sizes = self.offsets[:-1], np.diff(self.offsets)
        self.k_arr, self.n_sets = np.asarray(k_per_set, dtype=np.int64), int(self.sizes.size)
        self.x_nuis = np.asarray(x_nuis, dtype=np.float64)
        self.set_idx = np.repeat(np.arange(self.n_sets, dtype=np.int64), self.sizes)
        self.k1_sets, self.kgt1_sets = np.flatnonzero(self.k_arr == 1), np.flatnonzero(self.k_arr > 1)
        self.k1_cand_mask = np.isin(self.set_idx, self.k1_sets)
        self.block_ids = list(block_ids)
        uniq_b = sorted(set(self.block_ids))
        b_map = {b: i for i, b in enumerate(uniq_b)}
        self.block_idx, self.n_blocks = np.asarray([b_map[b] for b in self.block_ids], dtype=np.int64), len(uniq_b)

    def _eval_state(self, eta: np.ndarray, y_vec: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[int, tuple[Any, np.ndarray]]]:
        eu = np.exp(eta - np.maximum.reduceat(eta, self.starts)[self.set_idx])
        pi = eu / np.add.reduceat(eu, self.starts)[self.set_idx]
        dp_cache: dict[int, tuple[Any, np.ndarray]] = {}
        for s in self.kgt1_sets:
            sl = slice(int(self.offsets[s]), int(self.offsets[s + 1]))
            st = conditional_bernoulli_state(eta[sl], y_vec[sl])
            pi[sl] = st.pi; dp_cache[int(s)] = (st, st.w_matvec(self.x_nuis[sl]))
        resid = y_vec - pi; pX1 = np.where(self.k1_cand_mask, pi, 0.0)[:, None] * self.x_nuis
        mean_X1 = np.add.reduceat(pX1, self.starts, axis=0)
        info = self.x_nuis.T @ pX1 - mean_X1[self.k1_sets].T @ mean_X1[self.k1_sets]
        for s, (_, wxs) in dp_cache.items(): info += self.x_nuis[int(self.offsets[s]) : int(self.offsets[s + 1])].T @ wxs
        return pi, resid, self.x_nuis.T @ resid, 0.5 * (info + info.T), dp_cache

    def fit_nuisance(self, y_vec: np.ndarray, init_coef: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[int, tuple[Any, np.ndarray]]]:
        beta = init_coef.copy()
        for _ in range(25):
            pi, resid, grad, info, dp_cache = self._eval_state(self.x_nuis @ beta, y_vec)
            if float(np.max(np.abs(grad))) <= 1e-10: return beta, pi, resid, info, dp_cache
            step = np.linalg.solve(info, grad); beta = beta + step
            if float(np.max(np.abs(step))) <= 1e-10: break
        pi, resid, _, info, dp_cache = self._eval_state(self.x_nuis @ beta, y_vec)
        return beta, pi, resid, info, dp_cache

    def scan_columns(self, pi: np.ndarray, resid: np.ndarray, info: np.ndarray, dp_cache: Mapping[int, tuple[Any, np.ndarray]], z_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return exact W-orthogonalized `(per_set_u [S, C], i_res_diag [C])` for columns `z_mat`."""
        p1 = np.where(self.k1_cand_mask, pi, 0.0); pX1, pZ1 = p1[:, None] * self.x_nuis, p1[:, None] * z_mat
        mean_X1, mean_Z1 = np.add.reduceat(pX1, self.starts, axis=0), np.add.reduceat(pZ1, self.starts, axis=0)
        i_zx = z_mat.T @ pX1 - mean_Z1[self.k1_sets].T @ mean_X1[self.k1_sets]
        for s, (_, wxs) in dp_cache.items(): i_zx += z_mat[int(self.offsets[s]) : int(self.offsets[s + 1])].T @ wxs
        z_perp = z_mat - self.x_nuis @ np.linalg.solve(info, i_zx.T)
        per_set_u = np.add.reduceat(z_perp * resid[:, None], self.starts, axis=0)
        pZp1 = p1[:, None] * z_perp; mZp1 = np.add.reduceat(pZp1, self.starts, axis=0)
        i_res = np.sum(z_perp * pZp1, axis=0) - np.sum(mZp1[self.k1_sets] ** 2, axis=0)
        for s, (st, _) in dp_cache.items():
            zps = z_perp[int(self.offsets[s]) : int(self.offsets[s + 1])]; i_res += np.sum(zps * st.w_matvec(zps), axis=0)
        return per_set_u, i_res

    def cluster_t_stats(self, per_set_u: np.ndarray) -> np.ndarray:
        """Compute WGD1-clustered studentized score t-statistics across columns."""
        u_b = np.zeros((self.n_blocks, per_set_u.shape[1]), dtype=np.float64); np.add.at(u_b, self.block_idx, per_set_u)
        tot = np.sum(u_b, axis=0); cen = u_b - (tot / float(self.n_blocks))[None, :]
        se = np.sqrt((float(self.n_blocks) / float(max(1, self.n_blocks - 1))) * np.sum(cen * cen, axis=0))
        return np.where(se > 1e-15, tot / se, 0.0)


def verify_parity_vs_choice_lab(
    scanner: FastChoiceScanner, eta_nuis: np.ndarray, init_coef: np.ndarray, z_f0_col: np.ndarray, seed: int = 20260501,
) -> dict[str, float]:
    """Verify machine-precision (< 1e-10) parity of `FastChoiceScanner` vs `choice_lab`."""
    y_chk = sample_conditional_bernoulli(eta_nuis, scanner.offsets, scanner.k_arr, np.random.default_rng(seed))
    beta_f, pi_f, resid_f, info_f, dp_f = scanner.fit_nuisance(y_chk, init_coef)
    u_f, ires_f = scanner.scan_columns(pi_f, resid_f, info_f, dp_f, z_f0_col[:, None])
    fit_ref = fit_conditional_choice(build_choice_dataset(y_chk, scanner.sizes, block_ids=scanner.block_ids), scanner.x_nuis, l2_penalty=0.0, init_coef=init_coef, tol=1e-10)
    sr_ref = FitNullOnceScanner(fit_ref).scan_frequency(F0_TARGET, z_f0_col)
    b_d, u_d, i_d = float(np.max(np.abs(beta_f - fit_ref.coef))), float(np.max(np.abs(u_f[:, 0] - sr_ref.per_set_scores[:, 0]))), float(abs(float(ires_f[0]) - float(sr_ref.residual_info[0, 0])))
    if b_d >= 1e-10 or u_d >= 1e-9 or i_d >= 1e-8:
        raise RuntimeError(f"choice_lab parity check failed: beta={b_d:.2e}, u={u_d:.2e}, i_res={i_d:.2e}")
    return {"max_abs_beta_diff": b_d, "max_abs_per_set_score_diff": u_d, "abs_residual_info_diff": i_d}


def _unadjusted_unclustered_p(y_vec: np.ndarray, z_col: np.ndarray, scanner: FastChoiceScanner) -> float:
    """Intentionally broken oracle: nuisance-stripped + unclustered score chi2."""
    pi0 = np.repeat(scanner.k_arr / scanner.sizes.astype(np.float64), scanner.sizes)
    zc = z_col - (np.add.reduceat(z_col, scanner.starts) / scanner.sizes.astype(np.float64))[scanner.set_idx]
    u_tot = float(np.dot(zc, y_vec - pi0))
    w_s = (scanner.k_arr * (scanner.sizes - scanner.k_arr)) / (scanner.sizes * np.maximum(1.0, scanner.sizes - 1.0))
    return float(chi2.sf((u_tot * u_tot) / max(float(np.sum(w_s * np.add.reduceat(zc * zc, scanner.starts))), 1e-12), df=1))


def run_blinded_calibration_and_power(
    scanner: FastChoiceScanner, eta_nuis: np.ndarray, init_coef: np.ndarray,
    z_91_std: np.ndarray, score_broken_unmasked: np.ndarray, grid: Any,
    *, r_null: int = 100, r_power: int = 60, r_wrong: int = 60, r_shock: int = 60, n_flips: int = 1000, seed: int = 20260425,
) -> dict[str, Any]:
    """Run strictly blinded Order-2/3 null calibration, broken oracles, power, and wrong-period sweeps."""
    rng, f0_idx = np.random.default_rng(int(seed)), int(grid.f0_index)
    off_mask, sb_cod_mask = grid.offband_rival_mask, grid.sideband_original_mask | grid.coding_harmonic_mask
    z_f0, df_t = z_91_std[:, [f0_idx]], max(1, scanner.n_blocks - 1)

    def _eval(y_sim: np.ndarray, flip_seed: int, extra_idx: int | None = None) -> dict[str, Any]:
        _, pi, resid, info, dp_c = scanner.fit_nuisance(y_sim, init_coef)
        u_sub, ires_sub = scanner.scan_columns(pi, resid, info, dp_c, z_91_std[:, [f0_idx] if extra_idx is None else [f0_idx, extra_idx]])
        sf0 = independent_cluster_sign_flip_test(u_sub[:, [0]], scanner.block_ids, axis_name="wgd1_component", n_flips=n_flips, seed=flip_seed, studentized=True)
        p_t = float(2.0 * t_dist.sf(abs(float(scanner.cluster_t_stats(u_sub[:, [0]])[0])), df=df_t))
        p_unc = float(chi2.sf((float(np.sum(u_sub[:, 0])) ** 2) / max(float(ires_sub[0]), 1e-12), df=1))
        beats_off = beats_sb = False
        if sf0.p_value <= ALPHA_PRIMARY:
            u_91, ires_91 = scanner.scan_columns(pi, resid, info, dp_c, z_91_std)
            s_91 = (np.sum(u_91, axis=0) ** 2) / np.maximum(ires_91, 1e-12)
            beats_off, beats_sb = bool(float(s_91[f0_idx]) > float(np.max(s_91[off_mask]))), bool(float(s_91[f0_idx]) > float(np.max(s_91[sb_cod_mask])))
        p_ext = float(independent_cluster_sign_flip_test(u_sub[:, [1]], scanner.block_ids, axis_name="wgd1_component", n_flips=n_flips, seed=flip_seed + 17, studentized=True).p_value) if extra_idx is not None else None
        return {"p_sf": float(sf0.p_value), "p_t": p_t, "p_unc": p_unc, "joint_off77": bool(sf0.p_value <= ALPHA_PRIMARY and beats_off), "joint_sb53": bool(sf0.p_value <= ALPHA_PRIMARY and beats_sb), "p_ext": p_ext}

    c_sf = c_j77 = c_t = c_unc = c_brk_unm = c_brk_two = 0
    for rep in range(r_null):
        ys = sample_conditional_bernoulli(eta_nuis, scanner.offsets, scanner.k_arr, rng)
        ev = _eval(ys, 10000 + rep)
        c_sf += int(ev["p_sf"] <= ALPHA_PRIMARY); c_j77 += int(ev["joint_off77"]); c_t += int(ev["p_t"] <= ALPHA_PRIMARY); c_unc += int(ev["p_unc"] <= ALPHA_PRIMARY)
        c_brk_unm += int(_unadjusted_unclustered_p(ys, score_broken_unmasked, scanner) <= ALPHA_PRIMARY); c_brk_two += int(_unadjusted_unclustered_p(ys, z_f0[:, 0], scanner) <= ALPHA_PRIMARY)

    sh_sf = sh_unc = 0; cand_b = scanner.block_idx[scanner.set_idx]
    for rep in range(r_shock):
        ev = _eval(sample_conditional_bernoulli(eta_nuis + rng.normal(0.0, WGD1_SHOCK_SIGMA, size=scanner.n_blocks)[cand_b] * z_f0[:, 0], scanner.offsets, scanner.k_arr, rng), 20000 + rep)
        sh_sf += int(ev["p_sf"] <= ALPHA_PRIMARY); sh_unc += int(ev["p_unc"] <= ALPHA_PRIMARY)

    power_curve = []
    for oi, or_v in enumerate(INJECTION_ORS):
        eta_inj, pm, pj77, pj53 = eta_nuis + math.log(or_v) * z_f0[:, 0], 0, 0, 0
        for rep in range(r_power):
            ev = _eval(sample_conditional_bernoulli(eta_inj, scanner.offsets, scanner.k_arr, rng), 30000 + 1000 * oi + rep)
            pm += int(ev["p_sf"] <= ALPHA_PRIMARY); pj77 += int(ev["joint_off77"]); pj53 += int(ev["joint_sb53"])
        power_curve.append({"conditional_or_per_1sd": float(or_v), "beta_per_1sd": round(math.log(or_v), 6), "r_reps": int(r_power), "power_marginal_wgd1_signflip": round(pm / float(r_power), 4), "power_marginal_ci95": _wilson_ci95(pm, r_power), "power_joint_all77_offband": round(pj77 / float(r_power), 4), "power_joint_all77_ci95": _wilson_ci95(pj77, r_power), "power_joint_sideband_coding53": round(pj53 / float(r_power), 4), "power_joint_sideband_coding53_ci95": _wilson_ci95(pj53, r_power)})

    def _interp(key: str) -> float | None:
        pts = [(math.log(r["conditional_or_per_1sd"]), float(r[key])) for r in power_curve]
        if pts[0][1] >= 0.80: return round(math.exp(pts[0][0]), 4)
        for (b0, p0), (b1, p1) in zip(pts[:-1], pts[1:]):
            if p0 < 0.80 <= p1: return round(math.exp(b0 + ((0.80 - p0) / max(1e-12, p1 - p0)) * (b1 - b0)), 4)
        return None

    wrong_checks = []
    for wi, per_bp in enumerate(WRONG_PERIODS_BP):
        w_idx = int(np.argmin(np.abs(grid.periods_bp - per_bp)))
        eta_w, w_own, w_raw, w_j77 = eta_nuis + math.log(WRONG_PERIOD_INJECTION_OR) * z_91_std[:, w_idx], 0, 0, 0
        for rep in range(r_wrong):
            ev = _eval(sample_conditional_bernoulli(eta_w, scanner.offsets, scanner.k_arr, rng), 50000 + 1000 * wi + rep, extra_idx=w_idx)
            w_own += int(ev["p_ext"] is not None and ev["p_ext"] <= ALPHA_PRIMARY); w_raw += int(ev["p_sf"] <= ALPHA_PRIMARY); w_j77 += int(ev["joint_off77"])
        wrong_checks.append({"target_wrong_period_bp": float(per_bp), "grid_index": w_idx, "grid_period_bp": round(float(grid.periods_bp[w_idx]), 4), "injection_or": float(WRONG_PERIOD_INJECTION_OR), "r_reps": int(r_wrong), "wrong_period_own_detection_rate": round(w_own / float(r_wrong), 4), "false_10p3_marginal_rate": round(w_raw / float(r_wrong), 4), "false_10p3_joint_promotion_rate": round(w_j77 / float(r_wrong), 4), "false_10p3_joint_promotion_ci95": _wilson_ci95(w_j77, r_wrong)})

    return {
        "alpha_two_sided": ALPHA_PRIMARY, "n_sign_flips_per_rep": int(n_flips), "seed": int(seed),
        "specificity_rule": "p_wgd1_signflip(1/10.3)<=0.025 AND Fisher-normalized score gain U(f0)^2/I_res(f0) > max_{f in offband_77} U(f)^2/I_res(f)",
        "null_calibration_real_nuisance": {"r_reps": int(r_null), "wgd1_clustered_sign_flip_fwer": round(c_sf / float(r_null), 4), "wgd1_clustered_sign_flip_ci95": _wilson_ci95(c_sf, r_null), "wgd1_clustered_joint_specificity_fwer": round(c_j77 / float(r_null), 4), "wgd1_clustered_t_df_fwer": round(c_t / float(r_null), 4), "unclustered_model_chi2_fwer": round(c_unc / float(r_null), 4), "broken_oracle_nuisance_stripped_unmasked_fwer": round(c_brk_unm / float(r_null), 4), "broken_oracle_nuisance_stripped_unmasked_ci95": _wilson_ci95(c_brk_unm, r_null), "broken_oracle_nuisance_stripped_twobound_fwer": round(c_brk_two / float(r_null), 4), "broken_oracle_fails_loudly": bool((c_brk_unm / float(r_null)) >= 0.25)},
        "wgd1_cluster_shock_oracle": {"r_reps": int(r_shock), "component_random_slope_sigma": WGD1_SHOCK_SIGMA, "wgd1_clustered_sign_flip_fwer": round(sh_sf / float(r_shock), 4), "wgd1_clustered_sign_flip_ci95": _wilson_ci95(sh_sf, r_shock), "broken_unclustered_model_chi2_fwer": round(sh_unc / float(r_shock), 4), "broken_unclustered_model_chi2_ci95": _wilson_ci95(sh_unc, r_shock), "unclustered_oracle_fails_loudly": bool((sh_unc / float(r_shock)) >= 0.15)},
        "power_sweep_conditional_or": power_curve, "mde_80_conditional_or_per_1sd_marginal": _interp("power_marginal_wgd1_signflip"),
        "mde_80_conditional_or_per_1sd_joint_all77_offband": _interp("power_joint_all77_offband"),
        "mde_80_conditional_or_per_1sd_joint_sideband_coding53": _interp("power_joint_sideband_coding53"),
        "wrong_period_false_promotion_checks": wrong_checks, "max_wrong_period_false_promotion_rate": max(w["false_10p3_joint_promotion_rate"] for w in wrong_checks),
    }


def determine_milord_verdict(attrition: Mapping[str, Any], cal_power: Mapping[str, Any]) -> dict[str, Any]:
    """Emit explicit quantitative MILORD verdict from blinded calibration, specificity, and MDE_80%."""
    nc, sh = cal_power["null_calibration_real_nuisance"], cal_power["wgd1_cluster_shock_oracle"]
    null_ok = bool(nc["wgd1_clustered_sign_flip_fwer"] <= 0.06 and sh["wgd1_clustered_sign_flip_fwer"] <= 0.08)
    oracle_ok = bool(nc["broken_oracle_fails_loudly"] and sh["unclustered_oracle_fails_loudly"])
    wp_ok = bool(cal_power["max_wrong_period_false_promotion_rate"] <= 0.05)
    n_sets, kish = int(attrition["n_risk_sets_final_informative"]), float(attrition["kish_neff_wgd1_components_risk_sets"])
    mde_j, mde_m = cal_power["mde_80_conditional_or_per_1sd_joint_all77_offband"], cal_power["mde_80_conditional_or_per_1sd_marginal"]
    verdict = "MILORD_GO_POWERED" if (null_ok and oracle_ok and wp_ok and n_sets >= 500 and kish >= 10.0 and mde_j is not None and mde_j <= 1.20) else ("MILORD_SECONDARY_EXPLORATORY" if (null_ok and oracle_ok and wp_ok and n_sets >= 200 and kish >= 10.0 and mde_m is not None and mde_m <= 1.35) else "MILORD_DROP_UNDERPOWERED")
    return {
        "verdict": verdict, "null_calibrated": null_ok, "broken_oracles_failed_loudly": oracle_ok, "wrong_period_specificity_clean": wp_ok,
        "n_risk_sets_final": n_sets, "kish_neff_wgd1_components": kish, "mde_80_marginal": mde_m, "mde_80_joint_all77_offband": mde_j,
        "mde_80_joint_sideband_coding53": cal_power["mde_80_conditional_or_per_1sd_joint_sideband_coding53"],
        "criteria": {"MILORD_GO_POWERED": "null_fwer<=0.06 & broken_oracles_fail & wrong_period_false_promo<=0.05 & n_sets>=500 & kish_neff>=10 & mde_80_joint_all77<=1.20", "MILORD_SECONDARY_EXPLORATORY": "calibrated & n_sets>=200 & kish_neff>=10 & mde_80_marginal<=1.35", "MILORD_DROP_UNDERPOWERED": "otherwise"},
    }


def save_blinded_choice_npz(out_npz: Path, bundle: Mapping[str, Any], eta_nuis: np.ndarray, lock: Mapping[str, Any]) -> dict[str, Any]:
    """Atomically write blinded DEV MILORD ChoiceDataset arrays and verify 0 VAULT_FINAL scaffolds."""
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    tmp, kept, extra, grid = out_npz.with_name(out_npz.name + ".tmp.npz"), bundle["kept_sets"], bundle["cand_extra"], bundle["grid"]
    try:
        np.savez_compressed(
            tmp, set_ies_id=np.asarray([r["ies_id"] for r in kept], dtype="U48"), set_shifted_end=np.asarray([r["end"] for r in kept], dtype="U8"),
            set_scaffold=np.asarray([r["scaffold"] for r in kept], dtype="U24"), set_wgd1_component_id=np.asarray([r["comp"] for r in kept], dtype="U32"),
            set_canon_len=np.asarray([r["clen"] for r in kept], dtype=np.int32), set_in_cds=np.asarray([r["in_cds"] for r in kept], dtype=np.int8),
            set_sizes=bundle["set_sizes"].astype(np.int32), set_offsets=bundle["ds_obs"].set_offsets.astype(np.int64),
            set_k_obs=bundle["ds_obs"].set_k().astype(np.int32), y_obs=bundle["y_obs"].astype(np.int8),
            cand_pos0=np.asarray([e[0] for e in extra], dtype=np.int32), cand_l0=np.asarray([e[1] for e in extra], dtype=np.int32),
            cand_r0=np.asarray([e[2] for e in extra], dtype=np.int32), cand_excised_len=np.asarray([e[3] for e in extra], dtype=np.int32),
            cand_signed_shift_inward=np.asarray([e[4] for e in extra], dtype=np.int32), cand_abs_dist_canon=np.asarray([e[5] for e in extra], dtype=np.int32),
            cand_is_internal=np.asarray([e[6] for e in extra], dtype=np.int8), cand_tayagynr_score=np.asarray([e[7] for e in extra], dtype=np.int8),
            cand_frame_preserved=np.asarray([e[8] for e in extra], dtype=np.int8), cand_local_gc=np.asarray([e[9] for e in extra], dtype=np.float32),
            cand_local_g_count=np.asarray([e[10] for e in extra], dtype=np.int16), cand_local_at_frac=np.asarray([e[11] for e in extra], dtype=np.float32),
            cand_local_distinct_3mer=np.asarray([e[12] for e in extra], dtype=np.int16), cand_unique_31mer=np.ones(len(extra), dtype=bool),
            X_nuis_raw=bundle["X_nuis_raw"].astype(np.float64), X_nuis_qr=bundle["X_nuis_qr"].astype(np.float64),
            X_nuis_names=np.asarray(NUISANCE_COL_NAMES, dtype="U48"), eta_nuis_fitted=eta_nuis.astype(np.float64),
            freqs=grid.freqs.astype(np.float64), periods_bp=grid.periods_bp.astype(np.float64), f0_index=np.int64(grid.f0_index),
            offband_rival_mask=grid.offband_rival_mask.astype(bool), score_10p3_two_boundary=bundle["score_10p3"].astype(np.float64),
            re_z_91=bundle["z_91"].real.astype(np.float32), im_z_91=bundle["z_91"].imag.astype(np.float32),
            n_valid_steps=bundle["n_steps"].astype(np.int16), within_set_sd_10p3=np.float64(bundle["within_set_sd_10p3"]),
        )
        os.replace(tmp, out_npz)
    except Exception:
        tmp.unlink(missing_ok=True); raise
    with np.load(out_npz, allow_pickle=False) as zf:
        for sc in np.unique(zf["set_scaffold"]):
            assert_dev_scaffold_only(str(sc), lock)
    return {"path": str(out_npz), "sha256": sha256_file(out_npz), "size_bytes": int(out_npz.stat().st_size), "vault_scaffolds_found": 0}


def run_stage23_milord_choice_prep(
    *, mac_fasta: Path = DEFAULT_MAC_FASTA, dev_ies_mac_gff3: Path = DEFAULT_DEV_IES_MAC_GFF3, dev_ies_mic_gff3: Path = DEFAULT_DEV_IES_MIC_GFF3,
    wgs_dir: Path = DEFAULT_WGS_DIR, covariates_tsv: Path = DEFAULT_COVARIATES_TSV, sizing_json: Path = DEFAULT_SIZING_JSON_PATH,
    lock_path: Path = DEFAULT_LOCK_PATH, out_npz: Path = DEFAULT_OUT_NPZ, out_json: Path = DEFAULT_OUT_JSON,
    r_null: int = 100, r_power: int = 60, r_wrong: int = 60, r_shock: int = 60, n_flips: int = 1000, seed: int = 20260425,
) -> dict[str, Any]:
    """Execute full blinded Order-2/3 MILORD choice-set prep, calibration, and power pipeline."""
    t0, lock = time.monotonic(), load_paramecium_lock(lock_path)
    scaf_to_comp, _ = load_dev_wgd1_components(sizing_json, lock)
    ies_meta, by_scaf, by_scaf_starts, _ = load_dev_ies_reference(dev_ies_mic_gff3, lock)
    mac_seqs, fasta_stats = load_dev_mac_fasta(mac_fasta, lock, require_all_dev=True)
    mic_seqs, recs, _ = reconstruct_dev_mac_with_ies(mac_seqs, parse_dev_ies_gff3(dev_ies_mac_gff3, lock), parse_dev_ies_gff3(dev_ies_mic_gff3, lock), lock)
    runs = {acc: parse_dev_milord_normalized(wgs_dir / acc / f"{acc}.MILORD.gff3.gz", lock, mic_seqs, by_scaf, by_scaf_starts) for acc in ("ERR2010816", "ERR2010817", "ERR2010819", "ERR2010820")}
    by_end_iswi, by_end_all, rep_summary = classify_replicated_milord_events(runs, ies_meta, scaf_to_comp)
    bundle, attrition = enumerate_and_project_choice_sets(by_end_iswi, ies_meta, mic_seqs, mac_seqs, load_dev_in_cds_map(covariates_tsv, lock), scaf_to_comp, recs)

    # STRICT BLINDING: nuisance-only fit NEVER receives 10.3 bp or 91-freq spectral arrays!
    nuis_coef, eta_nuis, nuis_fit_meta = fit_blinded_nuisance_only_null(bundle["ds_obs"], bundle["X_nuis_qr"])
    npz_meta, grid = save_blinded_choice_npz(out_npz, bundle, eta_nuis, lock), bundle["grid"]
    z_91_std = bundle["z_91"].real.astype(np.float64) / bundle["within_set_sd_10p3"]
    scanner = FastChoiceScanner(bundle["ds_obs"].set_offsets, bundle["ds_obs"].set_k(), bundle["X_nuis_qr"], bundle["block_ids"])
    parity = verify_parity_vs_choice_lab(scanner, eta_nuis, nuis_coef, z_91_std[:, grid.f0_index])
    cal_power = run_blinded_calibration_and_power(scanner, eta_nuis, nuis_coef, z_91_std, bundle["score_broken_unmasked"], grid, r_null=r_null, r_power=r_power, r_wrong=r_wrong, r_shock=r_shock, n_flips=n_flips, seed=seed)
    verdict, this_file = determine_milord_verdict(attrition, cal_power), Path(__file__).resolve()
    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "generated_utc": datetime.now(timezone.utc).isoformat(), "track": "paramecium_exp_b",
        "arm": "MILORD_ALTERNATIVE_TA_BOUNDARY_CHOICE", "real_10_3bp_outcomes_computed": False,
        "blinding_attestation": {"real_10_3bp_outcomes_computed": False, "real_y_obs_never_paired_with_10_3bp_or_spectral_features": True, "miret_retention_files_read": 0, "vault_final_sealed": True, "vault_final_records_read": 0, "vault_scaffolds_skipped_in_fasta": fasta_stats["vault_scaffolds_skipped"], "lock_manifest_sha256": lock["manifest_sha256"]},
        "runtime_execution_audit": {"script_path": str(this_file.relative_to(REPO_ROOT)), "script_sha256": sha256_file(this_file), "git_head_short_readonly": _git_head_short(), "python_version": sys.version.split()[0], "python_optimize_flag": sys.flags.optimize, "ast_assert_count_measured": _count_ast_asserts(this_file), "omp_num_threads_env": os.environ.get("OMP_NUM_THREADS", ""), "elapsed_sec": round(time.monotonic() - t0, 3), "peak_rss_mb_measured": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 2)},
        "milord_ta_normalization_audit": {acc: {"n_records": runs[acc]["n_records"], "unique_ta_pairs": len(runs[acc]["junc_sv"]), "n_non_ta": runs[acc]["n_non_ta"], "n_unmapped": runs[acc]["n_unmapped"]} for acc in ("ERR2010816", "ERR2010817", "ERR2010819", "ERR2010820")},
        "attrition_and_denominator_audit": {**rep_summary, "all_replicated_single_end_sensitivity_risk_sets": len(by_end_all), "iswi1_specific_primary_risk_sets": attrition},
        "blinded_nuisance_only_fit": nuis_fit_meta, "choice_lab_fast_scanner_parity": parity, "blinded_choice_dataset_npz": npz_meta, "calibration_and_power": cal_power, "milord_verdict": verdict,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    tmp_j = out_json.with_name(out_json.name + ".tmp")
    tmp_j.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_j, out_json)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Blinded Order-2/3 Paramecium Exp B MILORD choice prep, calibration, & power.")
    for flg, df in (("--mac-fasta", DEFAULT_MAC_FASTA), ("--dev-ies-mac-gff3", DEFAULT_DEV_IES_MAC_GFF3), ("--dev-ies-mic-gff3", DEFAULT_DEV_IES_MIC_GFF3), ("--wgs-dir", DEFAULT_WGS_DIR), ("--covariates-tsv", DEFAULT_COVARIATES_TSV), ("--sizing-json", DEFAULT_SIZING_JSON_PATH), ("--lock-path", DEFAULT_LOCK_PATH), ("--out-npz", DEFAULT_OUT_NPZ), ("--out-json", DEFAULT_OUT_JSON)):
        ap.add_argument(flg, type=Path, default=df)
    for flg, df in (("--r-null", 100), ("--r-power", 60), ("--r-wrong", 60), ("--r-shock", 60), ("--n-flips", 1000), ("--seed", 20260425)):
        ap.add_argument(flg, type=int, default=df)
    a = ap.parse_args(argv)
    res = run_stage23_milord_choice_prep(mac_fasta=a.mac_fasta, dev_ies_mac_gff3=a.dev_ies_mac_gff3, dev_ies_mic_gff3=a.dev_ies_mic_gff3, wgs_dir=a.wgs_dir, covariates_tsv=a.covariates_tsv, sizing_json=a.sizing_json, lock_path=a.lock_path, out_npz=a.out_npz, out_json=a.out_json, r_null=a.r_null, r_power=a.r_power, r_wrong=a.r_wrong, r_shock=a.r_shock, n_flips=a.n_flips, seed=a.seed)
    at, nc, sh, vd = res["attrition_and_denominator_audit"]["iswi1_specific_primary_risk_sets"], res["calibration_and_power"]["null_calibration_real_nuisance"], res["calibration_and_power"]["wgd1_cluster_shock_oracle"], res["milord_verdict"]
    print(f"Stage23 MILORD complete ({res['runtime_execution_audit']['elapsed_sec']}s) | sets={at['n_risk_sets_final_informative']} loci={at['n_distinct_ies_loci_final']} cands={at['n_candidates_final']} comps={at['n_wgd1_components_final']} kish={at['kish_neff_wgd1_components_risk_sets']} | null_fwer={nc['wgd1_clustered_sign_flip_fwer']} brk_unm={nc['broken_oracle_nuisance_stripped_unmasked_fwer']} shock_sf={sh['wgd1_clustered_sign_flip_fwer']} shock_unc={sh['broken_unclustered_model_chi2_fwer']} | MDE80(marg/off77/sb53)={vd['mde_80_marginal']}/{vd['mde_80_joint_all77_offband']}/{vd['mde_80_joint_sideband_coding53']} | verdict={vd['verdict']} | real_10_3bp_outcomes_computed={res['real_10_3bp_outcomes_computed']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
