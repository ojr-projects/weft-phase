"""Blinded Order-1 Paramecium Exp B pre-excision & MAC-flank 1/10.3 bp^-1 projector.

Strictly sequence-only (ZERO MIRET/MILORD outcomes read) and strictly DEV-only
(`exp_b_guard.load_paramecium_lock()` + `assert_dev_scaffold_only` at line 1 of every
parser loop; 0 VAULT_FINAL scaffolds/IESs ever read). Zero AST `assert` (`python3 -O`).
"""
from __future__ import annotations

import argparse, gzip, json, math, os, time
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import stats

from investigations.tree_of_life.choice_lab.projector import build_competitor_grid
from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    EXPECTED_DEV_COUNT, REPO_ROOT, assert_dev_scaffold_only, extract_scaffold_from_ies_id,
    is_dev_scaffold, load_paramecium_lock, normalize_scaffold_name, sha256_file, verify_table_dev_only,
)
from investigations.tree_of_life.pos_lab.masking_gls import (
    F0_TARGET, PrefixSumMultiHoleGLS, base_coordinates, encode_dinuc_signal, encode_sequence,
    holes_to_step_mask, mask_to_hole_runs, reverse_complement_encoded, step_coordinates,
)

SCHEMA_VERSION = "PARAMECIUM_EXPB_STAGE1_FLANK_GEOMETRY_v1"
EXPECTED_DEV_IESS, EXPECTED_LONG_ISOLATED_DEV = 33987, 461
HALF_WIN, IS_HALF = 73, True
L_BASE, L_STEP, L_FLANK_BASE, L_FLANK_STEP = 2 * HALF_WIN + 2, 2 * HALF_WIN + 1, HALF_WIN - 1, HALF_WIN - 2
FOCAL_MOTIF_HOLE: tuple[float, float] = (-2.0, 9.0)
OPPOSITE_MOTIF_REL: tuple[float, float] = (-9.0, 2.0)
NEIGHBOR_MAC_TA_REL: tuple[float, float] = (-2.0, 2.0)
OPPOSITE_IN_WINDOW_MAX_LEN, LONG_ISOLATED_MIN_LEN, LONG_ISOLATED_MIN_DIST = 82, 300, 250
ACF_LAG_BINS_BP: tuple[tuple[int, int], ...] = (
    (40, 100), (100, 200), (200, 400), (400, 750), (750, 1500), (1500, 3000), (3000, 5000),
)
_FORBIDDEN_OUTCOME_TOKENS = (
    "miret", "milord", "err2010816", "err2010817", "err2010819", "err2010820",
    "err12053504", "err12053505", "err12053506", "err12053507", "delta_irs",
    "support_ies", "support_mac", "iswi1_irs", "nd7_irs", "icop",
)
DEFAULT_MAC_FASTA = Path("/home/oliver/data/weft_shared/paramecium/ptetraurelia_mac_51.fa")
DEFAULT_DEV_IES_MAC_GFF3 = Path("/home/oliver/data/weft_shared/paramecium/refs/dev_ies_mac.gff3")
DEFAULT_DEV_IES_MIC_GFF3 = Path("/home/oliver/data/weft_shared/paramecium/refs/dev_ies_mac_with_ies.gff3")
DEFAULT_COVARIATES_TSV = Path("/home/oliver/data/weft_shared/paramecium/b1_core_wgs/dev_ies_covariates.tsv.gz")
DEFAULT_OUT_NPZ = Path("/home/oliver/data/weft_shared/paramecium/b1_core_wgs/dev_ies_flank_features.npz")
DEFAULT_OUT_JSON = REPO_ROOT / "results" / "paramecium_exp_b" / "stage1_flank_geometry_audit.json"
DEFAULT_SIZING_JSON = REPO_ROOT / "results" / "aws_plan_paramecium_sizing.json"


def _open_text_maybe_gz(path: Path) -> Any:
    with path.open("rb") as fb:
        return gzip.open(path, mode="rt", encoding="utf-8") if fb.read(2) == b"\x1f\x8b" else path.open("r", encoding="utf-8")


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    try:
        tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp, path)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return sha256_file(path)


def load_dev_mac_fasta(fasta_path: Path | str, lock: Mapping[str, Any], *, require_all_dev: bool = True) -> tuple[dict[str, str], dict[str, int]]:
    """Load ONLY locked DEV MAC scaffolds from FASTA (0 VAULT_FINAL bases stored)."""
    p = Path(fasta_path)
    if not p.is_file():
        raise FileNotFoundError(f"MAC FASTA not found: {p}")
    seqs, cur_canon, chunks, vault_skipped, other_skipped, vault_set = {}, None, [], 0, 0, lock["vault_final_scaffold_set"]
    with _open_text_maybe_gz(p) as fin:
        for raw in fin:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_canon is not None:
                    seqs[cur_canon] = "".join(chunks)
                tok = (line[1:].strip().split() or [""])[0]
                if not is_dev_scaffold(tok, lock):
                    in_v = normalize_scaffold_name(tok) in vault_set
                    vault_skipped, other_skipped, cur_canon, chunks = vault_skipped + int(in_v), other_skipped + int(not in_v), None, []
                    continue
                cur_canon = assert_dev_scaffold_only(tok, lock)
                if cur_canon in seqs:
                    raise ValueError(f"Duplicate DEV scaffold in FASTA: {cur_canon}")
                chunks = []
            elif cur_canon is not None:
                chunks.append(line.upper())
        if cur_canon is not None:
            seqs[cur_canon] = "".join(chunks)
    if require_all_dev and len(seqs) != EXPECTED_DEV_COUNT:
        raise RuntimeError(f"Expected {EXPECTED_DEV_COUNT} DEV scaffolds, loaded {len(seqs)}")
    return seqs, {"n_dev_scaffolds": len(seqs), "dev_mac_bp": sum(len(s) for s in seqs.values()), "vault_scaffolds_skipped": vault_skipped, "other_scaffolds_skipped": other_skipped}


def parse_dev_ies_gff3(gff3_path: Path | str, lock: Mapping[str, Any]) -> dict[str, list[dict[str, Any]]]:
    """Parse DEV-only IES GFF3 enforcing `assert_dev_scaffold_only` at line 1 of every record."""
    p = Path(gff3_path)
    if not p.is_file():
        raise FileNotFoundError(f"IES GFF3 not found: {p}")
    by_scaf: dict[str, list[dict[str, Any]]] = {}
    with _open_text_maybe_gz(p) as fin:
        for raw in fin:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                raise ValueError(f"Malformed GFF3 line in {p}: {line!r}")
            canon = assert_dev_scaffold_only(cols[0], lock)
            attr_scaf = extract_scaffold_from_ies_id(cols[8])
            if attr_scaf is not None:
                assert_dev_scaffold_only(attr_scaf, lock)
            attrs = {k.strip(): v.strip() for item in cols[8].split(";") if "=" in item for k, v in (item.split("=", 1),)}
            ies_id, seq, jseq = attrs.get("ID", ""), attrs.get("sequence", "").upper(), attrs.get("junction_seq", "").upper()
            if not ies_id or not seq:
                raise ValueError(f"Missing ID or sequence in GFF3 line: {line!r}")
            by_scaf.setdefault(canon, []).append({"ies_id": ies_id, "scaffold": canon, "start": int(cols[3]), "end": int(cols[4]), "sequence": seq, "junction_seq": jseq})
    return by_scaf


def reconstruct_dev_mac_with_ies(
    mac_seqs: Mapping[str, str], mac_gff_by_scaf: Mapping[str, Sequence[Mapping[str, Any]]],
    mic_gff_by_scaf: Mapping[str, Sequence[Mapping[str, Any]]], lock: Mapping[str, Any],
) -> tuple[dict[str, str], list[dict[str, Any]], dict[str, Any]]:
    """Reconstruct exact DEV MAC+IES sequences in memory and verify 100.0% TA parity."""
    mic_seqs, records = {}, []
    n_total = coord_exact = seq_exact = junc_exact = left_ta_ok = right_ta_ok = n_long_iso = 0
    for scaf in sorted(mac_seqs):
        canon = assert_dev_scaffold_only(scaf, lock)
        mac = mac_seqs[canon]
        mac_rows = sorted(mac_gff_by_scaf.get(canon, ()), key=lambda r: (r["start"], r["ies_id"]))
        mic_rows = sorted(mic_gff_by_scaf.get(canon, ()), key=lambda r: (r["start"], r["ies_id"]))
        if len(mac_rows) != len(mic_rows):
            raise RuntimeError(f"MAC vs MIC IES count mismatch on {canon}: {len(mac_rows)} vs {len(mic_rows)}")
        if not mac_rows:
            mic_seqs[canon] = mac
            continue
        parts, prev, cum_ins, scaf_recs, m_cnt = [], 0, 0, [], len(mac_rows)
        for idx, (mr, gr) in enumerate(zip(mac_rows, mic_rows)):
            mac_pos, seq = int(mr["start"]), str(mr["sequence"])
            ies_len, idx0 = len(seq), mac_pos - 1
            if idx0 < prev or idx0 > len(mac):
                raise RuntimeError(f"Out-of-order/bounds MAC splice pos {mac_pos} on {canon}")
            parts.extend((mac[prev:idx0], seq)); prev = idx0
            ms, me = mac_pos + cum_ins, mac_pos + cum_ins + ies_len - 1
            coord_exact += int((ms, me, mr["ies_id"]) == (gr["start"], gr["end"], gr["ies_id"]))
            junc_exact += int(len(mr["junction_seq"]) == 32 and idx0 >= 15 and idx0 + 17 <= len(mac) and mac[idx0 - 15 : idx0 + 17] == mr["junction_seq"])
            dp = (mac_pos - int(mac_rows[idx - 1]["start"])) if idx > 0 else 10**9
            dn = (int(mac_rows[idx + 1]["start"]) - mac_pos) if idx + 1 < m_cnt else 10**9
            min_d = min(dp, dn)
            long_iso = bool(ies_len >= LONG_ISOLATED_MIN_LEN and min_d > LONG_ISOLATED_MIN_DIST)
            n_long_iso += int(long_iso)
            scaf_recs.append({"ies_id": str(mr["ies_id"]), "scaffold": canon, "mac_pos": mac_pos, "mac_p0": idx0, "mic_start": ms, "mic_end": me, "mic_s0": ms - 1, "mic_e0": me, "ies_len": ies_len, "dist_prev_ies_mac": dp, "dist_next_ies_mac": dn, "min_neighbor_dist_mac": min_d, "is_long_isolated_300": long_iso, "opposite_end_in_window": bool(ies_len <= OPPOSITE_IN_WINDOW_MAX_LEN), "expected_seq": str(gr["sequence"])})
            cum_ins += ies_len; n_total += 1
        parts.append(mac[prev:])
        mic_seq = "".join(parts); mic_seqs[canon] = mic_seq
        for rec in scaf_recs:
            s0, e0 = int(rec["mic_s0"]), int(rec["mic_e0"])
            seq_exact += int(mic_seq[s0:e0] == rec.pop("expected_seq"))
            left_ta_ok += int(mic_seq[s0 : s0 + 2] == "TA"); right_ta_ok += int(mic_seq[e0 : e0 + 2] == "TA")
            records.append(rec)
    if n_total == 0 or min(coord_exact, seq_exact, left_ta_ok, right_ta_ok) != n_total:
        raise RuntimeError(f"MAC+IES parity failure: total={n_total}, coord={coord_exact}, seq={seq_exact}, left_ta={left_ta_ok}, right_ta={right_ta_ok}")
    return mic_seqs, records, {"n_dev_scaffolds_reconstructed": len(mic_seqs), "dev_mac_with_ies_bp": sum(len(s) for s in mic_seqs.values()), "n_dev_ies_total": n_total, "coord_exact_match": coord_exact, "sequence_exact_match": seq_exact, "mac_junction_32bp_exact_match": junc_exact, "left_ta_parity_exact": left_ta_ok, "right_ta_parity_exact": right_ta_ok, "ta_parity_both_ends_pct": round(100.0 * min(left_ta_ok, right_ta_ok) / n_total, 6), "n_long_isolated_300": n_long_iso, "n_opposite_end_in_window": sum(1 for r in records if r["opposite_end_in_window"])}


def extract_inward_window(seq_enc: np.ndarray, ta_pos0: int, *, strand: str, half_win: int = HALF_WIN) -> np.ndarray:
    """Extract 148-bp half-integer window centered on 2-bp TA `[ta_pos0, ta_pos0+1]`, inward-oriented."""
    wb, start = 2 * int(half_win) + 2, int(ta_pos0) - int(half_win)
    out = np.full(wb, 4, dtype=np.uint8)
    src_lo, src_hi = max(0, start), min(seq_enc.size, start + wb)
    if src_lo < src_hi:
        out[src_lo - start : src_hi - start] = seq_enc[src_lo:src_hi]
    if strand == "-":
        return reverse_complement_encoded(out)
    if strand != "+":
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    return out


def collect_two_boundary_holes_for_end(
    ies_idx: int, end: str, scaf_s0: Sequence[int], scaf_e0: Sequence[int], *, half_win: int = HALF_WIN,
) -> list[tuple[float, float]]:
    """Collect focal `[-2,+9)` + opposite-end + all neighbor IES terminal motif holes."""
    lim, reach, holes = float(half_win) + 0.5, int(half_win) + 12, []
    if end == "left":
        c0, sign, same_arr, opp_arr = int(scaf_s0[ies_idx]), 1.0, scaf_s0, scaf_e0
    elif end == "right":
        c0, sign, same_arr, opp_arr = int(scaf_e0[ies_idx]), -1.0, scaf_e0, scaf_s0
    else:
        raise ValueError(f"end must be 'left' or 'right', got {end!r}")
    for arr, rel in ((same_arr, FOCAL_MOTIF_HOLE), (opp_arr, OPPOSITE_MOTIF_REL)):
        for j in range(bisect_left(arr, c0 - reach), bisect_right(arr, c0 + reach)):
            d = sign * float(arr[j] - c0)
            a, b = d + rel[0], d + rel[1]
            if b > -lim and a < lim:
                holes.append((a, b))
    return holes


def collect_mac_flank_neighbor_holes(
    ies_idx: int, end: str, scaf_p0: Sequence[int], *, half_win: int = HALF_WIN,
) -> list[tuple[float, float]]:
    """Collect holes `[-2,+2)` around any neighboring IES TA falling in external MAC flank `[-73.5, -2.5]`."""
    c0, reach, lo_b, hi_b = int(scaf_p0[ies_idx]), int(half_win) + 4, -(float(half_win) + 0.5), -2.0
    sign = 1.0 if end == "left" else -1.0
    return [
        (d + NEIGHBOR_MAC_TA_REL[0], d + NEIGHBOR_MAC_TA_REL[1])
        for j in range(bisect_left(scaf_p0, c0 - reach), bisect_right(scaf_p0, c0 + reach))
        if j != ies_idx
        for d in (sign * float(scaf_p0[j] - c0),)
        if d + NEIGHBOR_MAC_TA_REL[1] > lo_b and d + NEIGHBOR_MAC_TA_REL[0] < hi_b
    ]


def project_windows_grouped(
    signals: np.ndarray, valid_masks: np.ndarray, gls: PrefixSumMultiHoleGLS, *,
    min_steps: int = 15, min_valid_frac: float = 0.35, max_cond_g2: float = 10.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Group windows by exact step-hole signature and solve via exact `PrefixSumMultiHoleGLS`."""
    n_win = int(signals.shape[0])
    groups: dict[tuple[tuple[int, int], ...], list[int]] = {}
    for i in range(n_win):
        groups.setdefault(tuple(mask_to_hole_runs(valid_masks[i])), []).append(i)
    z_out = np.full((n_win, gls.F), np.nan + 1j * np.nan, dtype=np.complex128)
    valid_out, n_steps_out = np.zeros((n_win, gls.F), dtype=bool), np.zeros(n_win, dtype=np.int16)
    for hole_sig, idxs in groups.items():
        ia = np.asarray(idxs, dtype=np.intp)
        res = gls.solve_batch(signals[ia], hole_sig, min_steps=min_steps, min_valid_frac=min_valid_frac, max_cond_g2=max_cond_g2)
        z_out[ia], valid_out[ia], n_steps_out[ia] = res.z, res.valid_mask[None, :], np.int16(res.m_keep)
    return z_out, valid_out, n_steps_out, len(groups)


def verify_rc_conjugacy(
    mic_enc: np.ndarray, scaf_s0: Sequence[int], scaf_e0: Sequence[int],
    gls_full: PrefixSumMultiHoleGLS, sample_indices: Sequence[int],
) -> float:
    """Verify exact `< 1e-12` global-RC symmetry & single-window complex conjugacy."""
    b148, n_len, m = base_coordinates(HALF_WIN, is_half=IS_HALF), int(mic_enc.size), len(scaf_s0)
    rc_enc = reverse_complement_encoded(mic_enc)
    rc_s0, rc_e0 = [n_len - int(e0) - 2 for e0 in reversed(scaf_e0)], [n_len - int(s0) - 2 for s0 in reversed(scaf_s0)]
    def _solve_one(w: np.ndarray, h: Sequence[tuple[float, float]]) -> np.ndarray:
        return gls_full.solve_window(encode_dinuc_signal(w, channel="WW-SS", is_half=IS_HALF)[0], mask_to_hole_runs(holes_to_step_mask(b148, h, enc=w))).z
    max_err = 0.0
    for idx in sample_indices:
        wl, wr = extract_inward_window(mic_enc, scaf_s0[idx], strand="+"), extract_inward_window(mic_enc, scaf_e0[idx], strand="-")
        hl, hr = collect_two_boundary_holes_for_end(idx, "left", scaf_s0, scaf_e0), collect_two_boundary_holes_for_end(idx, "right", scaf_s0, scaf_e0)
        zl, zr = _solve_one(wl, hl), _solve_one(wr, hr)
        rci = m - 1 - idx
        zlr = _solve_one(extract_inward_window(rc_enc, rc_s0[rci], strand="+"), collect_two_boundary_holes_for_end(rci, "left", rc_s0, rc_e0))
        zrr = _solve_one(extract_inward_window(rc_enc, rc_e0[rci], strand="-"), collect_two_boundary_holes_for_end(rci, "right", rc_s0, rc_e0))
        z_flip = _solve_one(reverse_complement_encoded(wl), [(-b, -a) for a, b in hl])
        max_err = max(max_err, float(np.nanmax(np.abs(zlr - zr))), float(np.nanmax(np.abs(zrr - zl))), float(np.nanmax(np.abs(z_flip - np.conj(zl)))))
    if not math.isfinite(max_err) or max_err >= 1e-12:
        raise RuntimeError(f"RC-conjugacy check failed: max_abs_err={max_err:.3e} >= 1e-12")
    return max_err


def score_ies_catalog(
    mac_seqs: Mapping[str, str], mic_seqs: Mapping[str, str],
    records: Sequence[Mapping[str, Any]], freqs: np.ndarray, f0_index: int,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Compute Primary Two-Boundary-Masked (MAC+IES) and MAC-Flank-Only scores across all 91 freqs."""
    n_ies = len(records)
    b148, t147 = base_coordinates(HALF_WIN, is_half=IS_HALF), step_coordinates(HALF_WIN, is_half=IS_HALF)
    b_flank, t_flank = b148[:L_FLANK_BASE], t147[:L_FLANK_STEP]
    gls_full, gls_flank = PrefixSumMultiHoleGLS(t147, freqs, taper="dpss", nw=1.0), PrefixSumMultiHoleGLS(t_flank, freqs, taper="dpss", nw=1.0)
    sig_pl, sig_pr = np.zeros((n_ies, L_STEP)), np.zeros((n_ies, L_STEP))
    vm_pl, vm_pr = np.zeros((n_ies, L_STEP), dtype=bool), np.zeros((n_ies, L_STEP), dtype=bool)
    sig_fl, sig_fr = np.zeros((n_ies, L_FLANK_STEP)), np.zeros((n_ies, L_FLANK_STEP))
    vm_fl, vm_fr = np.zeros((n_ies, L_FLANK_STEP), dtype=bool), np.zeros((n_ies, L_FLANK_STEP), dtype=bool)
    by_scaf: dict[str, list[int]] = {}
    for gi, rec in enumerate(records):
        by_scaf.setdefault(str(rec["scaffold"]), []).append(gi)
    rc_max_err, rc_checked = 0.0, 0
    for scaf, g_idxs in by_scaf.items():
        mic_enc, mac_enc = encode_sequence(mic_seqs[scaf]), encode_sequence(mac_seqs[scaf])
        s0_l, e0_l, p0_l = [int(records[gi]["mic_s0"]) for gi in g_idxs], [int(records[gi]["mic_e0"]) for gi in g_idxs], [int(records[gi]["mac_p0"]) for gi in g_idxs]
        if rc_checked < 12 and len(g_idxs) >= 5:
            sample = list(range(min(6, len(g_idxs))))
            rc_max_err = max(rc_max_err, verify_rc_conjugacy(mic_enc, s0_l, e0_l, gls_full, sample))
            rc_checked += len(sample)
        for li, gi in enumerate(g_idxs):
            wl, wr = extract_inward_window(mic_enc, s0_l[li], strand="+"), extract_inward_window(mic_enc, e0_l[li], strand="-")
            vml, vmr = holes_to_step_mask(b148, collect_two_boundary_holes_for_end(li, "left", s0_l, e0_l), enc=wl), holes_to_step_mask(b148, collect_two_boundary_holes_for_end(li, "right", s0_l, e0_l), enc=wr)
            sig_pl[gi], sig_pr[gi] = np.where(vml, encode_dinuc_signal(wl, channel="WW-SS", is_half=IS_HALF)[0], 0.0), np.where(vmr, encode_dinuc_signal(wr, channel="WW-SS", is_half=IS_HALF)[0], 0.0)
            vm_pl[gi], vm_pr[gi] = vml, vmr
            wfl, wfr = extract_inward_window(mac_enc, p0_l[li], strand="+")[:L_FLANK_BASE], extract_inward_window(mac_enc, p0_l[li], strand="-")[:L_FLANK_BASE]
            vmfl, vmfr = holes_to_step_mask(b_flank, collect_mac_flank_neighbor_holes(li, "left", p0_l), enc=wfl), holes_to_step_mask(b_flank, collect_mac_flank_neighbor_holes(li, "right", p0_l), enc=wfr)
            sig_fl[gi], sig_fr[gi] = np.where(vmfl, encode_dinuc_signal(wfl, channel="WW-SS", is_half=IS_HALF)[0], 0.0), np.where(vmfr, encode_dinuc_signal(wfr, channel="WW-SS", is_half=IS_HALF)[0], 0.0)
            vm_fl[gi], vm_fr[gi] = vmfl, vmfr
    z_pl, ok_pl, n_pl, grp_pl = project_windows_grouped(sig_pl, vm_pl, gls_full)
    z_pr, ok_pr, n_pr, grp_pr = project_windows_grouped(sig_pr, vm_pr, gls_full)
    z_fl, ok_fl, n_fl, grp_fl = project_windows_grouped(sig_fl, vm_fl, gls_flank)
    z_fr, ok_fr, n_fr, grp_fr = project_windows_grouped(sig_fr, vm_fr, gls_flank)
    z_p = np.where(ok_pl & ok_pr, 0.5 * (z_pl + z_pr), np.nan + 1j * np.nan)
    z_f = np.where(ok_fl & ok_fr, 0.5 * (z_fl + z_fr), np.nan + 1j * np.nan)
    arrays = {
        "score_primary_two_boundary": z_p[:, f0_index].real.astype(np.float64),
        "score_mac_flank_only": z_f[:, f0_index].real.astype(np.float64),
        "n_valid_steps_left": n_pl, "n_valid_steps_right": n_pr, "n_valid_steps_flank_left": n_fl, "n_valid_steps_flank_right": n_fr,
        "primary_re_z_91": z_p.real.astype(np.float32), "primary_im_z_91": z_p.imag.astype(np.float32), "primary_abs_z_91": np.abs(z_p).astype(np.float32),
        "flank_re_z_91": z_f.real.astype(np.float32), "flank_im_z_91": z_f.imag.astype(np.float32), "flank_abs_z_91": np.abs(z_f).astype(np.float32),
    }
    return arrays, {
        "rc_conjugacy_windows_checked": rc_checked, "rc_conjugacy_max_abs_err": float(rc_max_err),
        "unique_hole_groups": {"primary_left": grp_pl, "primary_right": grp_pr, "flank_left": grp_fl, "flank_right": grp_fr},
        "n_valid_f0_primary": int(np.sum(np.isfinite(arrays["score_primary_two_boundary"]))),
        "n_valid_f0_mac_flank": int(np.sum(np.isfinite(arrays["score_mac_flank_only"]))),
    }


def _summarize_harmonic_wave(scores: np.ndarray, lengths: np.ndarray) -> dict[str, Any]:
    ok = np.isfinite(scores)
    y, lv = scores[ok], lengths[ok].astype(np.float64)
    n = int(y.size)
    cos_l, sin_l = np.cos(2.0 * np.pi * lv * F0_TARGET), np.sin(2.0 * np.pi * lv * F0_TARGET)
    r_cos, p_cos = stats.pearsonr(y, cos_l)
    x_mat = np.column_stack([np.ones(n, dtype=np.float64), cos_l, sin_l])
    beta, *_ = np.linalg.lstsq(x_mat, y, rcond=None)
    ss_res, ss_tot = float(np.sum((y - x_mat @ beta) ** 2)), float(np.sum((y - float(np.mean(y))) ** 2))
    r2 = max(0.0, 1.0 - ss_res / ss_tot) if ss_tot > 0.0 else 0.0
    f_stat = ((ss_tot - ss_res) / 2.0) / (ss_res / max(n - 3, 1)) if ss_res > 0.0 else float("inf")
    return {
        "n": n, "mean": round(float(np.mean(y)), 6), "sd": round(float(np.std(y, ddof=1)), 6),
        "pearson_r_cos_L_mod_10p3": round(float(r_cos), 6), "pearson_p": float(p_cos),
        "harmonic_2df_amplitude": round(float(math.hypot(float(beta[1]), float(beta[2]))), 6),
        "harmonic_2df_r2": round(r2, 6), "harmonic_2df_f_stat": round(float(f_stat), 4),
        "harmonic_2df_p": float(stats.f.sf(f_stat, 2, max(n - 3, 1))),
    }


def run_paired_ta_oracle_control(
    mac_seqs: Mapping[str, str], records: Sequence[Mapping[str, Any]], *,
    n_windows: int = 10000, seed: int = 20260424, min_ies_clearance_bp: int = 200,
) -> dict[str, Any]:
    """Real-sequence DEV MAC-only paired-TA oracle-fail control matched to empirical L_IES [26, 150]."""
    emp_lens = np.array([int(r["ies_len"]) for r in records if 26 <= int(r["ies_len"]) <= 150], dtype=np.int32)
    if emp_lens.size == 0:
        raise RuntimeError("No empirical IES lengths in [26, 150] for paired-TA oracle.")
    ies_by_scaf: dict[str, list[int]] = {}
    for r in records:
        ies_by_scaf.setdefault(str(r["scaffold"]), []).append(int(r["mac_p0"]))
    clean_segs: list[tuple[str, int, int]] = []
    for scaf in sorted(mac_seqs):
        n_s = len(mac_seqs[scaf])
        if n_s < 400:
            continue
        prev = HALF_WIN + 10
        for p0 in sorted(ies_by_scaf.get(scaf, ())):
            if (p0 - min_ies_clearance_bp) - prev >= 220:
                clean_segs.append((scaf, prev, p0 - min_ies_clearance_bp))
            prev = max(prev, p0 + min_ies_clearance_bp)
        if (n_s - HALF_WIN - 10) - prev >= 220:
            clean_segs.append((scaf, prev, n_s - HALF_WIN - 10))
    if not clean_segs:
        raise RuntimeError("No clean DEV MAC-only background segments found for paired-TA oracle.")
    seg_w = np.array([hi - lo for _, lo, hi in clean_segs], dtype=np.float64)
    seg_probs, rng = seg_w / float(np.sum(seg_w)), np.random.default_rng(int(seed))
    target_ls = rng.choice(emp_lens, size=int(n_windows), replace=True)
    b148, t147 = base_coordinates(HALF_WIN, is_half=IS_HALF), step_coordinates(HALF_WIN, is_half=IS_HALF)
    gls_full, gls_flank = PrefixSumMultiHoleGLS(t147, [F0_TARGET], taper="dpss", nw=1.0), PrefixSumMultiHoleGLS(t147[:L_FLANK_STEP], [F0_TARGET], taper="dpss", nw=1.0)
    sig_l, sig_r = np.zeros((n_windows, L_STEP)), np.zeros((n_windows, L_STEP))
    vm_one, vm_two = np.zeros((n_windows, L_STEP), dtype=bool), np.zeros((n_windows, L_STEP), dtype=bool)
    sig_fl, sig_fr, vm_fl = np.zeros((n_windows, L_FLANK_STEP)), np.zeros((n_windows, L_FLANK_STEP)), np.ones((n_windows, L_FLANK_STEP), dtype=bool)
    vm_one_base, vm_two_cache, drawn_ls, scafs_used = holes_to_step_mask(b148, [FOCAL_MOTIF_HOLE]), {}, np.zeros(n_windows, dtype=np.int32), set()
    for idx in range(int(n_windows)):
        lv, found = int(target_ls[idx]), False
        for _ in range(500):
            scaf, lo, hi = clean_segs[int(rng.choice(len(clean_segs), p=seg_probs))]
            if hi - lo <= lv + 10:
                continue
            seq, p_start = mac_seqs[scaf], int(rng.integers(lo, hi - lv - 2))
            scan_hi = min(p_start + 160, hi - lv - 1)
            pos = seq.find("TA", p_start, scan_hi)
            while pos != -1:
                if seq[pos + lv : pos + lv + 2] == "TA":
                    span = seq[pos - HALF_WIN : pos + lv + HALF_WIN + 2]
                    if len(span) == lv + L_BASE and "N" not in span:
                        wl, wr = encode_sequence(span[:L_BASE]), reverse_complement_encoded(encode_sequence(span[lv : lv + L_BASE]))
                        if np.all(wl < 4) and np.all(wr < 4):
                            sl, sr = encode_dinuc_signal(wl, channel="WW-SS", is_half=IS_HALF)[0], encode_dinuc_signal(wr, channel="WW-SS", is_half=IS_HALF)[0]
                            vm_two_cache.setdefault(lv, holes_to_step_mask(b148, [FOCAL_MOTIF_HOLE, (lv + OPPOSITE_MOTIF_REL[0], lv + OPPOSITE_MOTIF_REL[1])]))
                            sig_l[idx], sig_r[idx], vm_one[idx], vm_two[idx] = sl, sr, vm_one_base, vm_two_cache[lv]
                            sig_fl[idx], sig_fr[idx], drawn_ls[idx] = sl[:L_FLANK_STEP], sr[:L_FLANK_STEP], lv
                            scafs_used.add(scaf); found = True; break
                pos = seq.find("TA", pos + 1, scan_hi)
            if found:
                break
        if not found:
            raise RuntimeError(f"Failed to sample clean real DEV MAC TA...TA pair for L={lv}")
    s_broken = 0.5 * (project_windows_grouped(np.where(vm_one, sig_l, 0.0), vm_one, gls_full)[0][:, 0].real + project_windows_grouped(np.where(vm_one, sig_r, 0.0), vm_one, gls_full)[0][:, 0].real)
    s_two = 0.5 * (project_windows_grouped(np.where(vm_two, sig_l, 0.0), vm_two, gls_full)[0][:, 0].real + project_windows_grouped(np.where(vm_two, sig_r, 0.0), vm_two, gls_full)[0][:, 0].real)
    s_flank = 0.5 * (project_windows_grouped(sig_fl, vm_fl, gls_flank)[0][:, 0].real + project_windows_grouped(sig_fr, vm_fl, gls_flank)[0][:, 0].real)
    in_win = drawn_ls <= OPPOSITE_IN_WINDOW_MAX_LEN
    est_res = {k: {"all_windows": _summarize_harmonic_wave(a, drawn_ls), "opposite_end_in_window_L_le_82": _summarize_harmonic_wave(a[in_win], drawn_ls[in_win])} for k, a in (("ORACLE_BROKEN_UNMASKED_ONE_BOUNDARY", s_broken), ("score_primary_two_boundary", s_two), ("score_mac_flank_only", s_flank))}
    b_in, t_in, f_in = (est_res[k]["opposite_end_in_window_L_le_82"] for k in ("ORACLE_BROKEN_UNMASKED_ONE_BOUNDARY", "score_primary_two_boundary", "score_mac_flank_only"))
    r_tol = 0.03 if int(np.sum(in_win)) >= 5000 else max(0.03, 3.0 / math.sqrt(max(int(np.sum(in_win)), 1)))
    bf, tp, fp_ok = bool(b_in["harmonic_2df_p"] < 1e-10 and abs(b_in["pearson_r_cos_L_mod_10p3"]) > 0.08), bool(t_in["harmonic_2df_p"] > 0.01 and abs(t_in["pearson_r_cos_L_mod_10p3"]) < r_tol), bool(f_in["harmonic_2df_p"] > 0.01 and abs(f_in["pearson_r_cos_L_mod_10p3"]) < r_tol)
    return {"n_windows": int(n_windows), "seed": int(seed), "min_ies_clearance_bp": int(min_ies_clearance_bp), "n_clean_dev_mac_segments": len(clean_segs), "n_unique_dev_scaffolds_sampled": len(scafs_used), "l_range_bp": [int(drawn_ls.min()), int(drawn_ls.max())], "n_opposite_end_in_window_L_le_82": int(np.sum(in_win)), "estimators": est_res, "verdict": {"oracle_broken_fails_loudly": bf, "primary_two_boundary_passes": tp, "mac_flank_only_passes": fp_ok, "overall_oracle_control_passed": bool(bf and tp and fp_ok)}}


def load_wgd1_component_map(sizing_json_path: Path | str, lock: Mapping[str, Any]) -> dict[str, str]:
    """Load exact 400 DEV WGD1 connected-component IDs per scaffold from locked sizing JSON."""
    data = json.loads(Path(sizing_json_path).read_text(encoding="utf-8"))
    s2c = {assert_dev_scaffold_only(s, lock): str(b["component_id"]) for b in data["assembly_and_wgd_safe_75_25_split"]["locked_partition_manifest"]["multi_scaffold_wgd1_blocks"] if b.get("split") == "DEV" for s in b["scaffolds"]}
    for scaf in sorted(lock["dev_scaffold_set"]):
        s2c.setdefault(scaf, f"singleton_{scaf}")
    return s2c


def compute_spatial_acf(records: Sequence[Mapping[str, Any]], scores: np.ndarray, lag_bins: Sequence[tuple[int, int]] = ACF_LAG_BINS_BP) -> list[dict[str, Any]]:
    """Compute within-scaffold spatial autocorrelation across MAC distance bins (`40-5000 bp`)."""
    ok = np.isfinite(scores)
    mu, sd = float(np.mean(scores[ok])), float(np.std(scores[ok], ddof=1))
    if sd <= 0.0:
        raise RuntimeError("Zero score variance in spatial ACF calculation.")
    z, max_lag, by_scaf = (scores - mu) / sd, max(hi for _, hi in lag_bins), {}
    for i, rec in enumerate(records):
        if ok[i]:
            by_scaf.setdefault(str(rec["scaffold"]), []).append((int(rec["mac_pos"]), float(z[i])))
    sums, cnts = [0.0] * len(lag_bins), [0] * len(lag_bins)
    for pts in by_scaf.values():
        pts.sort(key=lambda t: t[0])
        m = len(pts)
        for i in range(m):
            pi, zi = pts[i]
            for j in range(i + 1, m):
                d = pts[j][0] - pi
                if d >= max_lag:
                    break
                for bi, (lo, hi) in enumerate(lag_bins):
                    if lo <= d < hi:
                        sums[bi] += zi * pts[j][1]; cnts[bi] += 1; break
    return [{"lag_lo_bp": int(lo), "lag_hi_bp": int(hi), "n_pairs": int(cnts[bi]), "acf_r": round(sums[bi] / cnts[bi], 6) if cnts[bi] > 0 else None, "approx_se": round(1.0 / math.sqrt(cnts[bi]), 6) if cnts[bi] > 0 else None} for bi, (lo, hi) in enumerate(lag_bins)]


def compute_component_icc_and_neff(comp_ids: Sequence[str], scores: np.ndarray) -> dict[str, Any]:
    """One-way random-effects ANOVA ICC(1), cluster Kish N_eff, and ICC-adjusted N_eff."""
    groups: dict[str, list[float]] = {}
    for cid, val in zip(comp_ids, scores):
        if math.isfinite(float(val)):
            groups.setdefault(str(cid), []).append(float(val))
    k, ns = len(groups), np.array([len(v) for v in groups.values()], dtype=np.float64)
    n_tot = float(np.sum(ns))
    if k < 2 or n_tot <= k:
        raise RuntimeError(f"Insufficient components for ICC: k={k}, N={int(n_tot)}")
    sum_n2 = float(np.sum(ns * ns))
    kish_neff, m_kish = (n_tot * n_tot) / sum_n2, sum_n2 / n_tot
    n0, means = (n_tot - m_kish) / float(k - 1), np.array([float(np.mean(v)) for v in groups.values()], dtype=np.float64)
    grand = float(np.sum(ns * means) / n_tot)
    msb = float(np.sum(ns * ((means - grand) ** 2))) / float(k - 1)
    msw = float(sum(float(np.sum((np.asarray(v) - m) ** 2)) for v, m in zip(groups.values(), means))) / float(n_tot - k)
    raw_icc = (msb - msw) / (msb + (n0 - 1.0) * msw) if (msb + (n0 - 1.0) * msw) > 0.0 else 0.0
    var_b = max(0.0, (msb - msw) / n0)
    icc = var_b / (var_b + msw) if (var_b + msw) > 0.0 else 0.0
    deff = 1.0 + max(0.0, m_kish - 1.0) * icc
    return {"n_valid_ies": int(n_tot), "n_components_with_ies": int(k), "kish_neff_components": round(kish_neff, 4), "icc_clamped": round(icc, 6), "icc_raw": round(raw_icc, 6), "design_effect_icc": round(deff, 6), "n_eff_icc_adjusted": round(n_tot / deff, 2)}


def _std_col(arr: np.ndarray) -> np.ndarray:
    s = float(np.std(arr))
    return (arr - float(np.mean(arr))) / s if s > 1e-12 else np.zeros_like(arr)


def _build_nuisance_design(rows_aligned: Sequence[Mapping[str, str]], headers: Sequence[str]) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Build blinded nuisance OLS matrix (length spline, L mod 10.3, TIR, GC cubic, 3-mer, coding, age, cov)."""
    n, cols, names, complete = len(rows_aligned), [np.ones(len(rows_aligned), dtype=np.float64)], ["intercept"], np.ones(len(rows_aligned), dtype=bool)
    skip = {"ies_id", "scaffold", "wgd1_component_id", "mac_pos", "mic_start", "mic_end", "dist_prev_ies_mac", "dist_next_ies_mac", "min_neighbor_dist_mac", "is_long_isolated_300"}
    cubic, cat_force = {"mac_flank_gc", "mac_flank_g_count", "mac_flank_at_frac", "mac_flank_distinct_3mer"}, {"coding_frame", "ies_age_sellis"}
    for h in headers:
        hl = h.lower()
        if any(tok in hl for tok in _FORBIDDEN_OUTCOME_TOKENS):
            raise PermissionError(f"BLINDING VIOLATION: forbidden outcome column {h!r} in covariates table.")
        if h in skip:
            continue
        raw = [r.get(h, "") for r in rows_aligned]
        miss = np.array([v.strip() == "" or v.strip().lower() in ("na", "nan", "none", "null", ".") for v in raw], dtype=bool)
        if np.all(miss):
            continue
        complete &= ~miss
        is_num, num = h not in cat_force, np.zeros(n, dtype=np.float64)
        if is_num:
            for i, v in enumerate(raw):
                if not miss[i]:
                    vl = v.strip().lower()
                    if vl in ("true", "t", "false", "f"):
                        num[i] = 1.0 if vl in ("true", "t") else 0.0
                    else:
                        try: num[i] = float(v)
                        except ValueError: is_num = False; break
        if is_num:
            filled = np.where(~miss, num, float(np.mean(num[~miss])))
            if h == "ies_len":
                xs = _std_col(np.log(np.maximum(filled, 1.0)))
                knots = np.unique(np.quantile(xs, np.linspace(0.1, 0.9, 5)))
                for ki, c in enumerate([xs, xs ** 2, xs ** 3, *(np.maximum(0.0, xs - float(k)) ** 3 for k in knots)]):
                    cols.append(c); names.append(f"log_ies_len_spline_{ki}")
                for harm in (1, 2):
                    cols.extend((np.cos(2.0 * np.pi * harm * filled * F0_TARGET), np.sin(2.0 * np.pi * harm * filled * F0_TARGET)))
                    names.extend((f"len_mod_10p3_cos_h{harm}", f"len_mod_10p3_sin_h{harm}"))
            elif h in cubic:
                z = _std_col(filled)
                cols.extend((z, z ** 2, z ** 3)); names.extend((f"{h}_deg1", f"{h}_deg2", f"{h}_deg3"))
            elif "cov" in hl:
                cols.append(_std_col(np.log1p(np.maximum(filled, 0.0)))); names.append(f"log1p_{h}")
            else:
                cols.append(_std_col(filled)); names.append(h)
        else:
            for lv in sorted({v.strip() for v, m in zip(raw, miss) if not m})[1:]:
                cols.append(np.array([1.0 if (not m and v.strip() == lv) else 0.0 for v, m in zip(raw, miss)]))
                names.append(f"{h}=={lv}")
        if np.any(miss):
            cols.append(miss.astype(np.float64)); names.append(f"{h}__is_missing")
    return np.column_stack(cols), names, complete


def _ols_r2_summary(x_mat: np.ndarray, y: np.ndarray, mask: np.ndarray) -> dict[str, Any]:
    use = mask & np.isfinite(y)
    xm, ym = x_mat[use], y[use]
    n = int(ym.size)
    if n < 20:
        return {"n": n, "error": "insufficient_rows"}
    beta, _, rank, _ = np.linalg.lstsq(xm, ym, rcond=None)
    resid = ym - (xm @ beta)
    ss_res, ss_tot = float(np.sum(resid ** 2)), float(np.sum((ym - float(np.mean(ym))) ** 2))
    r2 = max(0.0, 1.0 - ss_res / ss_tot) if ss_tot > 0.0 else 0.0
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(n - max(int(rank) - 1, 0) - 1, 1)
    return {"n": n, "design_rank": int(rank), "raw_sd": round(float(np.std(ym, ddof=1)), 6), "resid_sd": round(float(np.std(resid, ddof=1)), 6), "r2_nuis": round(r2, 6), "adj_r2_nuis": round(adj_r2, 6), "variance_retained_frac": round(1.0 - r2, 6)}


def compute_nuisance_residual_variance(
    covariates_tsv: Path | str, ies_ids: Sequence[str], scores_dict: Mapping[str, np.ndarray],
    is_long_iso: np.ndarray, lock: Mapping[str, Any],
) -> dict[str, Any]:
    """Compute blinded OLS R^2_nuis and residual SD against locked DEV nuisance covariates."""
    p = Path(covariates_tsv)
    if "miret" in p.name.lower() or "milord" in p.name.lower():
        raise PermissionError(f"BLINDING VIOLATION: outcome file rejected: {p}")
    v_res = verify_table_dev_only(p, scaffold_col="scaffold", ies_id_col="ies_id", lock=lock)
    by_id, headers = {}, []
    with _open_text_maybe_gz(p) as fin:
        for raw in fin:
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if not headers:
                headers = [c.strip() for c in cols]
                if "scaffold" not in headers or "ies_id" not in headers:
                    raise ValueError(f"Covariate table missing scaffold/ies_id header: {headers}")
                s_idx, id_idx = headers.index("scaffold"), headers.index("ies_id")
                continue
            assert_dev_scaffold_only(cols[s_idx], lock)
            by_id[cols[id_idx].strip()] = dict(zip(headers, cols))
    if len(by_id) != len(ies_ids):
        raise RuntimeError(f"Covariate row count {len(by_id)} != expected {len(ies_ids)}")
    x_mat, col_names, complete = _build_nuisance_design([by_id[iid] for iid in ies_ids], headers)
    all_mask = np.ones(len(ies_ids), dtype=bool)
    return {
        "covariates_tsv": str(p), "covariates_sha256": sha256_file(p), "verify_table_dev_only": v_res,
        "n_design_cols": len(col_names), "design_col_names": col_names, "n_complete_case_rows": int(np.sum(complete)),
        "scores": {sn: {"all_dev_missing_indicator_coded": _ols_r2_summary(x_mat, sa, all_mask), "complete_case": _ols_r2_summary(x_mat, sa, complete), "long_isolated_300": _ols_r2_summary(x_mat, sa, is_long_iso)} for sn, sa in scores_dict.items()},
    }


def _score_summary(arr: np.ndarray, n_left: np.ndarray, n_right: np.ndarray, mask: np.ndarray | None = None) -> dict[str, Any]:
    sub, nl, nr = (arr, n_left, n_right) if mask is None else (arr[mask], n_left[mask], n_right[mask])
    v = sub[np.isfinite(sub)]
    return {"n_total": int(sub.size), "n_valid": int(v.size), "mean": round(float(np.mean(v)), 6), "sd": round(float(np.std(v, ddof=1)), 6), "median": round(float(np.median(v)), 6), "p05": round(float(np.quantile(v, 0.05)), 6), "p95": round(float(np.quantile(v, 0.95)), 6), "median_valid_steps_left": int(np.median(nl)), "median_valid_steps_right": int(np.median(nr)), "min_valid_steps_both": int(min(int(np.min(nl)), int(np.min(nr))))}


def run_stage1_flank_geometry_audit(
    *, mac_fasta: Path = DEFAULT_MAC_FASTA, dev_ies_mac_gff3: Path = DEFAULT_DEV_IES_MAC_GFF3,
    dev_ies_mic_gff3: Path = DEFAULT_DEV_IES_MIC_GFF3, sizing_json: Path = DEFAULT_SIZING_JSON,
    covariates_tsv: Path | None = DEFAULT_COVARIATES_TSV, out_npz: Path = DEFAULT_OUT_NPZ,
    out_json: Path = DEFAULT_OUT_JSON, oracle_n_windows: int = 10000, oracle_seed: int = 20260424,
) -> dict[str, Any]:
    """Execute full blinded Order-1 Paramecium Exp B flank geometry & oracle-fail pipeline."""
    t0, lock = time.monotonic(), load_paramecium_lock()
    mac_seqs, fasta_stats = load_dev_mac_fasta(mac_fasta, lock, require_all_dev=True)
    mic_seqs, records, recon = reconstruct_dev_mac_with_ies(mac_seqs, parse_dev_ies_gff3(dev_ies_mac_gff3, lock), parse_dev_ies_gff3(dev_ies_mic_gff3, lock), lock)
    if len(records) != EXPECTED_DEV_IESS or recon["n_long_isolated_300"] != EXPECTED_LONG_ISOLATED_DEV:
        raise RuntimeError(f"DEV count mismatch: ies={len(records)}, long_iso={recon['n_long_isolated_300']}")
    scaf_to_comp = load_wgd1_component_map(sizing_json, lock)
    ies_ids, scaffolds = [str(r["ies_id"]) for r in records], [str(r["scaffold"]) for r in records]
    comp_ids = [scaf_to_comp[s] for s in scaffolds]
    is_long, opp_win = np.array([bool(r["is_long_isolated_300"]) for r in records], dtype=bool), np.array([bool(r["opposite_end_in_window"]) for r in records], dtype=bool)
    grid = build_competitor_grid()
    arrays, proj_meta = score_ies_catalog(mac_seqs, mic_seqs, records, grid.freqs, grid.f0_index)
    oracle = run_paired_ta_oracle_control(mac_seqs, records, n_windows=oracle_n_windows, seed=oracle_seed)
    s_prim, s_flank = arrays["score_primary_two_boundary"], arrays["score_mac_flank_only"]
    ok_both = np.isfinite(s_prim) & np.isfinite(s_flank)
    nuis_audit = compute_nuisance_residual_variance(covariates_tsv, ies_ids, {"score_primary_two_boundary": s_prim, "score_mac_flank_only": s_flank}, is_long, lock) if covariates_tsv is not None and Path(covariates_tsv).is_file() else None
    out_npz_p = Path(out_npz); out_npz_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_npz = out_npz_p.with_name(out_npz_p.name + ".tmp.npz")
    try:
        np.savez_compressed(
            tmp_npz, ies_id=np.asarray(ies_ids, dtype="U48"), scaffold=np.asarray(scaffolds, dtype="U24"), wgd1_component_id=np.asarray(comp_ids, dtype="U32"),
            mac_pos=np.asarray([int(r["mac_pos"]) for r in records], dtype=np.int32), mic_start=np.asarray([int(r["mic_start"]) for r in records], dtype=np.int32),
            mic_end=np.asarray([int(r["mic_end"]) for r in records], dtype=np.int32), ies_len=np.asarray([int(r["ies_len"]) for r in records], dtype=np.int32),
            is_long_isolated_300=is_long, opposite_end_in_window=opp_win, freqs=grid.freqs.astype(np.float64), f0_index=np.int64(grid.f0_index), **arrays,
        )
        os.replace(tmp_npz, out_npz_p)
    except Exception:
        tmp_npz.unlink(missing_ok=True); raise
    with np.load(out_npz_p, allow_pickle=False) as zf:
        for sc in np.unique(zf["scaffold"]):
            assert_dev_scaffold_only(str(sc), lock)
    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "blinding_status": "STRICT_ORDER1_SEQUENCE_ONLY_ZERO_MIRET_MILORD",
        "vault_guard": {"lock_manifest_sha256": lock["manifest_sha256"], "vault_final_sealed": True, "vault_scaffolds_read": 0, "vault_scaffolds_skipped_in_fasta": fasta_stats["vault_scaffolds_skipped"]},
        "inputs": {"mac_fasta": str(mac_fasta), "mac_fasta_sha256": sha256_file(mac_fasta), "dev_ies_mac_gff3": str(dev_ies_mac_gff3), "dev_ies_mac_gff3_sha256": sha256_file(dev_ies_mac_gff3), "dev_ies_mic_gff3": str(dev_ies_mic_gff3), "dev_ies_mic_gff3_sha256": sha256_file(dev_ies_mic_gff3), "sizing_json": str(sizing_json), "sizing_json_sha256": sha256_file(sizing_json)},
        "geometry_contract": {"channel": "WW-SS", "half_win": HALF_WIN, "is_half": IS_HALF, "l_base": L_BASE, "l_step": L_STEP, "l_flank_base": L_FLANK_BASE, "l_flank_step": L_FLANK_STEP, "orientation": "inward_MAC_minus_to_IES_plus_fixed_zero_sign_claim", "taper": "dpss_nw1.0_k1", "focal_motif_hole": list(FOCAL_MOTIF_HOLE), "opposite_motif_rel": list(OPPOSITE_MOTIF_REL), "neighbor_mac_ta_rel": list(NEIGHBOR_MAC_TA_REL), "n_competitor_freqs": int(grid.n_freqs), "f0_index": int(grid.f0_index), "f0_bp_inv": float(F0_TARGET)},
        "reconstruction_and_ta_parity": {**fasta_stats, **recon},
        "projection_summary": {**proj_meta, "pearson_r_primary_vs_mac_flank_all": round(float(stats.pearsonr(s_prim[ok_both], s_flank[ok_both])[0]), 6), "pearson_r_primary_vs_mac_flank_long_isolated": round(float(stats.pearsonr(s_prim[ok_both & is_long], s_flank[ok_both & is_long])[0]), 6), "score_primary_two_boundary_all": _score_summary(s_prim, arrays["n_valid_steps_left"], arrays["n_valid_steps_right"]), "score_mac_flank_only_all": _score_summary(s_flank, arrays["n_valid_steps_flank_left"], arrays["n_valid_steps_flank_right"]), "long_isolated_300_subset": {"n_ies": int(np.sum(is_long)), "opposite_end_in_window_count": int(np.sum(opp_win & is_long)), "score_primary_two_boundary": _score_summary(s_prim, arrays["n_valid_steps_left"], arrays["n_valid_steps_right"], is_long), "score_mac_flank_only": _score_summary(s_flank, arrays["n_valid_steps_flank_left"], arrays["n_valid_steps_flank_right"], is_long)}},
        "paired_ta_oracle_fail_control": oracle,
        "spatial_acf_40_5000bp": {"score_primary_two_boundary": compute_spatial_acf(records, s_prim), "score_mac_flank_only": compute_spatial_acf(records, s_flank)},
        "wgd1_component_icc_and_neff": {"score_primary_two_boundary": compute_component_icc_and_neff(comp_ids, s_prim), "score_mac_flank_only": compute_component_icc_and_neff(comp_ids, s_flank)},
        "nuisance_adjusted_residual_variance": nuis_audit,
        "feature_cache_npz": {"path": str(out_npz_p), "sha256": sha256_file(out_npz_p), "size_bytes": int(out_npz_p.stat().st_size), "n_rows": len(records), "n_freqs": int(grid.n_freqs)},
        "runtime_sec": round(time.monotonic() - t0, 3),
    }
    _atomic_write_json(Path(out_json), payload)
    return payload


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Paramecium Exp B Order-1 blinded flank geometry projector.")
    for flg, df in (("--mac-fasta", DEFAULT_MAC_FASTA), ("--dev-ies-mac-gff3", DEFAULT_DEV_IES_MAC_GFF3), ("--dev-ies-mic-gff3", DEFAULT_DEV_IES_MIC_GFF3), ("--sizing-json", DEFAULT_SIZING_JSON), ("--covariates-tsv", DEFAULT_COVARIATES_TSV), ("--out-npz", DEFAULT_OUT_NPZ), ("--out-json", DEFAULT_OUT_JSON)):
        ap.add_argument(flg, type=Path, default=df)
    ap.add_argument("--oracle-n-windows", type=int, default=10000); ap.add_argument("--oracle-seed", type=int, default=20260424)
    a = ap.parse_args(argv)
    res = run_stage1_flank_geometry_audit(mac_fasta=a.mac_fasta, dev_ies_mac_gff3=a.dev_ies_mac_gff3, dev_ies_mic_gff3=a.dev_ies_mic_gff3, sizing_json=a.sizing_json, covariates_tsv=a.covariates_tsv, out_npz=a.out_npz, out_json=a.out_json, oracle_n_windows=a.oracle_n_windows, oracle_seed=a.oracle_seed)
    print(f"Stage-1 Flank Geometry Audit complete in {res['runtime_sec']}s | IES={res['reconstruction_and_ta_parity']['n_dev_ies_total']} | RC_err={res['projection_summary']['rc_conjugacy_max_abs_err']:.2e} | OraclePass={res['paired_ta_oracle_fail_control']['verdict']['overall_oracle_control_passed']} | NuisanceAudit={'OK' if res['nuisance_adjusted_residual_variance'] is not None else 'PENDING_COVARIATES'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
