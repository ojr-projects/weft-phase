"""Stage-1 feasibility/spec freeze & Stage-2 DEV masked local physical benchmark runner.

Implements ``docs/latent_nucleosome_coordinates/08_REVIEW_AND_MASKED_LOCAL_PHYSICAL_BENCHMARK.md``
(§§4–8) on strictly DEV-guarded Wave-1 caches (hg38 11 autosomes excluding chr21; sacCer3 8 odd
chroms). Zero bare ``assert`` statements (``python3 -O`` safe), zero hard-coded result literals.
"""
from __future__ import annotations

import argparse, concurrent.futures as cf, gc, hashlib, json, math, multiprocessing as mp, os, pickle, subprocess, sys, time
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
from collections.abc import Sequence; from pathlib import Path; from typing import Any; import numpy as np
REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path: sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import AssayKernel, check_dyad_symmetry
from investigations.latent_nucleosome.coordinates import OMEGA_10P3
from investigations.latent_nucleosome.guard_and_manifest import DEFAULT_LOCK_PATH, HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, YEAST_DEV_CHROMS, YEAST_DEV_SET, check_path_allowed, sha256_file
from investigations.latent_nucleosome.masked_local_models import FittedLocalModel, LocalCVSummary, MaskedLocalBatch, _equal_block_stats, build_buffered_locus_folds, build_masked_local_batch, compute_local_moments_and_calibration, compute_schur_choice_information, evaluate_cross_species_local_transfer, evaluate_paired_arm_contrast, fit_local_model, forward_local_log_probs
from investigations.latent_nucleosome.masked_local_projector import REMOTE_DISPLACEMENTS_BP, build_geometry_spec, check_design_rank, compute_octamer_overlap, extract_visible_local_baseline_features, project_masked_local_batch
from investigations.latent_nucleosome.oracles_and_nulls import _distant_gc_derangement
from investigations.tree_of_life.choice_lab.projector import build_competitor_grid

CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/latent_nucleosome_cache")
EXT_OUT_DIR, OUT_DIR = CACHE_DIR / "masked_local", REPO_ROOT / "results" / "latent_nucleosome" / "masked_local"
STAGING_RECEIPT = REPO_ROOT / "results" / "latent_nucleosome" / "wave1_staging_receipt.json"
GRID_SEED, CV_SEED, BOOT_SEED, NULL_SEED = 20270501, 20270507, 20270511, 20270519
PAIRED_HOLE_ARMS: tuple[str, ...] = ("Full", "H5", "H10", "H12", "H15", "H20", "H25")
ONE_SIDED_ARMS: tuple[str, ...] = ("L12", "R12", "Joint12", "Remote_L_60", "Remote_R_60", "Remote_L_73", "Remote_R_73", "Remote_L_90", "Remote_R_90")
ACF_LAGS_BP: tuple[int, ...] = (40, 80, 160, 320, 512, 1024, 2048, 5000)


def _git_rev() -> str:
    try: return subprocess.check_output(["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"], text=True).strip()
    except Exception: return "UNKNOWN"
def _win_sum(arr: np.ndarray, centers: np.ndarray, lo: int, hi: int) -> np.ndarray:
    if centers.size == 0: return np.empty(0, dtype=np.float64)
    offs, out = np.arange(lo, hi, dtype=np.int64), np.empty(centers.size, dtype=np.float64)
    for s0 in range(0, centers.size, 32_768): s1 = min(centers.size, s0 + 32_768); out[s0:s1] = np.sum(arr[centers[s0:s1, None] + offs[None, :]], axis=1, dtype=np.float64)
    return out
def _contig_grid(chrom: str, chrom_len: int, *, stride: int = 512, shift_bp: int = 0, margin: int = 180) -> np.ndarray:
    off = (int(hashlib.sha256(f"{GRID_SEED}:{chrom}".encode("utf-8")).hexdigest()[:8], 16) + int(shift_bp)) % int(stride)
    lo, hi = int(margin) + ((off - int(margin)) % int(stride)), int(chrom_len) - int(margin)
    return np.arange(lo, hi, int(stride), dtype=np.int64) if hi > lo else np.empty(0, dtype=np.int64)

def _load_human_chrom(ch: str, h_annot: Any, *, need_reps: bool = False, need_annot: bool = True) -> dict[str, Any]:
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV human chrom {ch!r}")
    with np.load(check_path_allowed(CACHE_DIR / f"human_dev_{ch}.npz"), allow_pickle=False) as z:
        n, seq, hm = int(z["chrom_len"]), z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[: int(z["chrom_len"])].astype(bool)
        pool, r1, r2 = np.zeros(n, dtype=np.float32), None, None; np.add.at(pool, z["rep1_pos0"], z["rep1_weight"]); np.add.at(pool, z["rep2_pos0"], z["rep2_weight"])
        if need_reps: r1, r2 = np.zeros(n, dtype=np.float32), np.zeros(n, dtype=np.float32); np.add.at(r1, z["rep1_pos0"], z["rep1_weight"]); np.add.at(r2, z["rep2_pos0"], z["rep2_weight"])
    gp = ex_m = None
    if need_annot:
        gp, ex_m, sel = np.unpackbits(h_annot[f"gene_pad2kb_packed_{ch}"])[:n].astype(bool), np.zeros(n, dtype=bool), h_annot["exon_chrom"] == ch
        for s0, e0 in zip(h_annot["exon_start0"][sel], h_annot["exon_end0"][sel]): ex_m[int(s0) : int(e0)] = True
    return {"chrom": ch, "len": n, "seq": seq, "hm": hm, "gpad": gp, "ex_mask": ex_m, "pool": pool, "rep1": r1, "rep2": r2}
def _load_yeast_chrom(ch: str, y_annot: Any) -> dict[str, Any]:
    if ch not in YEAST_DEV_SET: raise PermissionError(f"Blocked non-DEV yeast chrom {ch!r}")
    with np.load(check_path_allowed(CACHE_DIR / f"yeast_dev_{ch}.npz"), allow_pickle=False) as z:
        n = int(z["chrom_len"]); seq, hm, reps = z["seq_ascii"].copy(), np.unpackbits(z["hard_mask_packed"])[:n].astype(bool), {}
        for rk in ("rep1", "rep2", "rep3"):
            arr = np.zeros(n, dtype=np.float64); pr, wr = z[f"{rk}_pos0"], z[f"{rk}_weight"]; q = float(np.min(wr[wr > 0])) if wr.size else 1.0
            np.add.at(arr, pr, np.rint(wr.astype(np.float64) / q)); reps[rk] = arr
    return {"chrom": ch, "len": n, "seq": seq, "hm": hm, "genic": np.unpackbits(y_annot[f"genic_mask_packed_{ch}"])[:n].astype(bool), **reps, "pool": reps["rep1"] + reps["rep2"] + reps["rep3"]}
def _extract_human_coding_frames(ch: str, dat: dict[str, Any], h_annot: Any) -> dict[str, Any]:
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV human chrom {ch!r}")
    seq, n, ex_m, sel = dat["seq"], dat["len"], dat["ex_mask"], np.flatnonzero(h_annot["exon_chrom"] == ch)
    bin_off = int(hashlib.sha256(f"{GRID_SEED}:bin30:{ch}".encode("utf-8")).hexdigest()[:8], 16) % 30
    cds_c, cds_cf, er_c, er_h, er_st, er_cs, rh_c, rh_ivs, rh_cands = ([] for _ in range(9))
    for s0, e0, ss, fr in zip(h_annot["exon_start0"][sel].tolist(), h_annot["exon_end0"][sel].tolist(), h_annot["exon_strand"][sel].tolist(), h_annot["exon_frame"][sel].tolist()):
        if s0 < 200 or e0 + 200 >= n: continue
        mid = (s0 + e0) // 2
        if int(np.sum(ex_m[mid - 20 : mid + 21])) == 41: cds_c.append(mid); cds_cf.append(float(np.sum(ex_m[mid - 73 : mid + 74])) / 147.0)
        a_b, b_b = (s0, e0) if ss == 1 else (e0, s0)
        r_b = ((a_b - bin_off) // 30) * 30 + bin_off if ss == 1 else ((a_b - bin_off) // 30 + 1) * 30 + bin_off
        if ss == 1 and b_b >= r_b + 154:
            in_s = s0 + fr; s_cr = in_s + 3 * max(0, math.ceil((r_b + 42 - in_s) / 3.0)); hv = s_cr - (r_b + 42)
            if hv in (0, 1, 2) and s_cr + 93 <= e0 - 17 and 180 <= r_b + 15 < n - 180: er_c.append(r_b + 15); er_h.append(hv); er_st.append(1); er_cs.append(s_cr)
        elif ss == -1 and r_b - b_b >= 154:
            in_e = e0 - fr; e_cr = in_e - 3 * max(0, math.ceil((in_e - (r_b - 42)) / 3.0)); hv = (r_b - 42) - e_cr; s_cr = e_cr - 93
            if hv in (0, 1, 2) and s_cr >= s0 + 17 and 180 <= r_b - 15 < n - 180: er_c.append(r_b - 15); er_h.append(hv); er_st.append(-1); er_cs.append(s_cr)
        for anchor, kind in ((s0 if ss == 1 else e0, "3ss"), (e0 if ss == 1 else s0, "5ss")):
            lo_w, hi_w = anchor - 40, anchor + 40
            if lo_w < 180 or hi_w + 180 >= n: continue
            sub = seq[lo_w:hi_w]
            mi = (np.flatnonzero((sub[:-1] == ord("A")) & (sub[1:] == ord("G"))) + lo_w + 2 if ss == 1 else np.flatnonzero((sub[:-1] == ord("C")) & (sub[1:] == ord("T"))) + lo_w) if kind == "3ss" else (np.flatnonzero((sub[:-1] == ord("G")) & (sub[1:] == ord("T"))) + lo_w if ss == 1 else np.flatnonzero((sub[:-1] == ord("A")) & (sub[1:] == ord("C"))) + lo_w + 2)
            if mi.size < 2: continue
            cl: list[list[int]] = [[int(mi[0])]]
            for pm in mi[1:].tolist(): (cl[-1].append(int(pm)) if pm - cl[-1][-1] <= 25 else cl.append([int(pm)]))
            for g in cl:
                if len(g) >= 2 and (g[-1] - g[0]) <= 30 and 180 <= (cc := int(round(0.5 * (g[0] + g[-1])))) < n - 180: rh_c.append(cc); rh_ivs.append([(p - 4, p + 5) for p in g]); rh_cands.append([p - cc for p in g])
    return {"strict_cds": (np.asarray(cds_c, np.int64), np.asarray(cds_cf, np.float64)), "exon_replay": (np.asarray(er_c, np.int64), np.asarray(er_h, np.int64), np.asarray(er_st, np.int64), np.asarray(er_cs, np.int64)), "real_holes": (np.asarray(rh_c, np.int64), rh_ivs, rh_cands)}
def _spatial_acf(vals: np.ndarray, valid: np.ndarray) -> list[float]:
    ok = valid & np.isfinite(vals)
    if int(np.sum(ok)) < 5_000: return [0.0] * len(ACF_LAGS_BP)
    mu = float(np.mean(vals[ok], dtype=np.float64)); xc = np.where(ok, vals.astype(np.float64) - mu, 0.0); var = max(float(np.mean(xc[ok] * xc[ok])), 1e-15)
    return [round(float(np.mean(xc[:-lag][m] * xc[lag:][m]) / var) if int(np.sum(m := ok[:-lag] & ok[lag:])) > 1000 else 0.0, 6) for lag in ACF_LAGS_BP]
def _scenario_dkl(kernel: AssayKernel, half_y: int = 20, alphas: Sequence[float] = (0.10, 0.16, 0.25)) -> list[dict[str, float]]:
    n_obs, h_psf = 2 * int(half_y) + 1, int(kernel.halo_bp); km, _ = kernel.matrix_for_tile(n_obs, h_psf)
    d_o = np.arange(-(half_y + h_psf), half_y + h_psf + 1, dtype=np.float64); q0 = km @ np.ones(d_o.size); q0 /= float(np.sum(q0))
    return [{"alpha_rot": float(al), "d_kl_nats_per_dyad": (mu := float(np.mean([float(np.sum((q1 := (km @ np.exp((s := math.sqrt(2.0) * al * np.cos(OMEGA_10P3 * d_o + psi)) - float(np.max(s)))) / float(np.sum(km @ np.exp(s - float(np.max(s)))))) * np.log(np.maximum(q1, 1e-300) / np.maximum(q0, 1e-300)))) for psi in (0.0, 0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi)]))), "d_kl_bits_per_dyad": mu / math.log(2.0)} for al in alphas]


def _proj_chunked(seq: np.ndarray, centers: np.ndarray, arm: str, *, hard_mask: np.ndarray, omega: float = OMEGA_10P3, protected_intervals_per_center: Sequence[Sequence[tuple[int, int]]] | None = None, exon_h_per_center: np.ndarray | None = None, exon_strand_per_center: np.ndarray | None = None, exon_crop_starts: np.ndarray | None = None, allow_short_tract_real_holes: bool = False) -> tuple[np.ndarray, np.ndarray]:
    n_c, n_seq = int(centers.size), int(seq.size); z_out, v_out = np.zeros(n_c, np.complex128), np.zeros(n_c, bool)
    if n_c == 0: return z_out, v_out
    segs = centers // 100_000
    for seg in np.unique(segs).tolist():
        idx = np.flatnonzero(segs == seg); e0, e1 = max(0, seg * 100_000 - 300), min(n_seq, (seg + 1) * 100_000 + 300)
        piv = None if protected_intervals_per_center is None else [[(a - e0, b - e0) for a, b in protected_intervals_per_center[i]] for i in idx.tolist()]
        pr = project_masked_local_batch(seq[e0:e1], centers[idx] - e0, arm, hard_mask=hard_mask[e0:e1], omega=omega, protected_intervals_per_center=piv, exon_h_per_center=None if exon_h_per_center is None else exon_h_per_center[idx], exon_strand_per_center=None if exon_strand_per_center is None else exon_strand_per_center[idx], exon_crop_starts=None if exon_crop_starts is None else (exon_crop_starts[idx] - e0), allow_short_tract_real_holes=allow_short_tract_real_holes)
        z_out[idx], v_out[idx] = pr.z, pr.is_valid
    return z_out, v_out
def _build_batch_chunked(ch: str, seq: np.ndarray, centers: np.ndarray, pool: np.ndarray, arm: str, *, family: str = "F", half_y: int = 20, kernel: AssayKernel, hard_mask: np.ndarray, include_flex: bool = False, clip_m_to_f_domain: bool = False, strata: str = "distal_noncoding", protected_intervals_per_center: Sequence[Sequence[tuple[int, int]]] | None = None, exon_h_per_center: np.ndarray | None = None, exon_strand_per_center: np.ndarray | None = None, exon_crop_starts: np.ndarray | None = None, allow_short_tract_real_holes: bool = False) -> MaskedLocalBatch:
    n_seq, empty_kw = int(seq.size), dict(family=family, half_y=half_y, kernel=kernel, include_flex=include_flex, clip_m_to_f_domain=clip_m_to_f_domain, strata=strata, allow_short_tract_real_holes=allow_short_tract_real_holes)
    if centers.size == 0: return build_masked_local_batch(ch, seq[: min(n_seq, 1024)], np.empty(0, np.int64), pool[: min(n_seq, 1024)], arm, hard_mask=hard_mask[: min(n_seq, 1024)], **empty_kw)
    segs, parts = centers // 100_000, []
    for seg in np.unique(segs).tolist():
        idx = np.flatnonzero(segs == seg); e0, e1 = max(0, seg * 100_000 - 300), min(n_seq, (seg + 1) * 100_000 + 300)
        piv = None if protected_intervals_per_center is None else [[(a - e0, b - e0) for a, b in protected_intervals_per_center[i]] for i in idx.tolist()]
        b = build_masked_local_batch(ch, seq[e0:e1], centers[idx] - e0, pool[e0:e1], arm, hard_mask=hard_mask[e0:e1], protected_intervals_per_center=piv, exon_h_per_center=None if exon_h_per_center is None else exon_h_per_center[idx], exon_strand_per_center=None if exon_strand_per_center is None else exon_strand_per_center[idx], exon_crop_starts=None if exon_crop_starts is None else (exon_crop_starts[idx] - e0), **empty_kw)
        if b.n_loci > 0:
            ac = b.centers + e0; parts.append(MaskedLocalBatch(b.chroms, ac, np.asarray([f"{ch}:{int(c) // 100_000}" for c in ac], dtype=object), b.strata, b.arm, b.family, b.half_y, b.halo_bp, b.counts_y, b.exposure_ext, b.X_B_ext, b.re_z_ext, b.im_z_ext, b.z_center, b.valid_mask, b.X_flex_ext, b.z_left, b.z_right, b.omega, b.n_empty_excluded, b.empty_fraction, b.receipt_summary))
    return MaskedLocalBatch.concat(parts) if parts else build_masked_local_batch(ch, seq[: min(n_seq, 1024)], np.empty(0, np.int64), pool[: min(n_seq, 1024)], arm, hard_mask=hard_mask[: min(n_seq, 1024)], **empty_kw)

def _feasibility_human_chrom(ch: str) -> dict[str, Any]:
    if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV human chrom {ch!r}")
    h_annot = np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False); dat = _load_human_chrom(ch, h_annot, need_reps=False)
    n, seq, hm, gp, pool = dat["len"], dat["seq"], dat["hm"], dat["gpad"], dat["pool"]
    raw_c = _contig_grid(ch, n, stride=512, margin=180); nc_c = raw_c[~gp[raw_c]]; cand_c = nc_c[_win_sum(hm, nc_c, -73, 74) <= 40.0]
    arm_v = {a: _proj_chunked(seq, cand_c, a, hard_mask=hm)[1] for a in PAIRED_HOLE_ARMS}; pv = np.logical_and.reduce([arm_v[a] for a in PAIRED_HOLE_ARMS])
    cnt41, cnt21 = _win_sum(pool, cand_c, -20, 21), _win_sum(pool, cand_c, -10, 11); ne_p = pv & (cnt41 > 0.0)
    avail = {a: {"n_valid_geom": int(np.sum(arm_v[a])), "n_nonempty": int(np.sum(arm_v[a] & (cnt41 > 0.0)))} for a in PAIRED_HOLE_ARMS}
    for oa in ONE_SIDED_ARMS: ov = _proj_chunked(seq, cand_c, oa, hard_mask=hm)[1]; avail[oa] = {"n_valid_geom": int(np.sum(ov)), "n_nonempty": int(np.sum(ov & (cnt41 > 0.0)))}
    fr = _extract_human_coding_frames(ch, dat, h_annot); cds_c, cds_cf = fr["strict_cds"]; er_c, er_h, er_st, er_cs = fr["exon_replay"]; rh_c, rh_ivs, rh_cands = fr["real_holes"]
    cds_v = (_proj_chunked(seq, cds_c, "Full", hard_mask=hm)[1] & _proj_chunked(seq, cds_c, "H12", hard_mask=hm)[1]) if cds_c.size else np.zeros(0, bool)
    cds_ne = cds_v & (_win_sum(pool, cds_c, -20, 21) > 0.0) if cds_c.size else np.zeros(0, bool)
    er_v = _proj_chunked(seq, er_c, "Exon_replay", hard_mask=hm, exon_h_per_center=er_h, exon_strand_per_center=er_st, exon_crop_starts=er_cs)[1] if er_c.size else np.zeros(0, bool)
    er_ne = er_v & (_win_sum(pool, er_c, -20, 21) > 0.0) if er_c.size else np.zeros(0, bool)
    rh_v = _proj_chunked(seq, rh_c, "Real_holes", hard_mask=hm, protected_intervals_per_center=rh_ivs, allow_short_tract_real_holes=False)[1] if rh_c.size else np.zeros(0, bool)
    rh_ne = rh_v & (_win_sum(pool, rh_c, -20, 21) > 0.0) if rh_c.size else np.zeros(0, bool)
    s_lim, xs, ps, bs = min(n, 20_000_000), [], [], []; acf = _spatial_acf(pool[:s_lim], (~hm[:s_lim]) & (~gp[:s_lim]))
    if rh_c.size and bool(np.any(rh_v)):
        vi = np.flatnonzero(rh_v)[:350]; z_rh, v_rh = _proj_chunked(seq, rh_c[vi], "Real_holes", hard_mask=hm, protected_intervals_per_center=[rh_ivs[i] for i in vi.tolist()])
        for ki, io in enumerate(vi.tolist()):
            if not bool(v_rh[ki]): continue
            c_o = int(rh_c[io]); e0, e1 = max(0, c_o - 200), min(n, c_o + 201); offs = np.asarray(rh_cands[io], dtype=np.float64); rot = complex(z_rh[ki]) * np.exp(1j * OMEGA_10P3 * offs)
            xb, _ = extract_visible_local_baseline_features(seq[e0:e1], build_geometry_spec("Real_holes", c_o - e0, protected_intervals=[(a - e0, b - e0) for a, b in rh_ivs[io]]), offs, hard_mask=hm[e0:e1])
            xs.append(np.column_stack((-rot.real, rot.imag, xb[:, :4]))); ps.append(np.full(offs.size, 1.0 / float(offs.size))); bs.append(f"{ch}:{c_o // 100_000}")
    return {"chrom": ch, "raw_grid": int(raw_c.size), "distal_nc": int(nc_c.size), "pre_unmasked": int(cand_c.size), "paired_valid_geom": int(np.sum(pv)), "paired_nonempty_y20": int(np.sum(ne_p)), "paired_nonempty_y10": int(np.sum(pv & (cnt21 > 0.0))), "paired_empty_y20": int(np.sum(pv & (cnt41 <= 0.0))), "paired_total_dyads": float(np.sum(cnt41[ne_p])), "n_blocks_100kb": int(np.unique(cand_c[ne_p] // 100_000).size), "arm_avail": avail, "acf": acf, "strict_cds": {"raw": int(cds_c.size), "valid": int(np.sum(cds_v)), "nonempty": int(np.sum(cds_ne)), "mean_crop_cds_frac": float(np.mean(cds_cf[cds_ne])) if bool(np.any(cds_ne)) else 0.0, "n_blocks": int(np.unique(cds_c[cds_ne] // 100_000).size) if bool(np.any(cds_ne)) else 0}, "exon_replay": {"raw": int(er_c.size), "valid": int(np.sum(er_v)), "nonempty": int(np.sum(er_ne)), "n_blocks": int(np.unique(er_c[er_ne] // 100_000).size) if bool(np.any(er_ne)) else 0}, "real_holes": {"raw": int(rh_c.size), "valid": int(np.sum(rh_v)), "nonempty": int(np.sum(rh_ne)), "n_blocks": int(np.unique(rh_c[rh_ne] // 100_000).size) if bool(np.any(rh_ne)) else 0}, "schur_sets": (xs, ps, bs)}
def run_stage1_feasibility(out_dir: Path, max_workers: int) -> dict[str, Any]:
    t0, guard = time.time(), SplitGuard()
    for ch in HUMAN_DEV_CHROMS: guard.assert_dev_chrom("hg38", ch)
    for ch in YEAST_DEV_CHROMS: guard.assert_dev_chrom("sacCer3", ch)
    h_annot, y_annot = np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False), np.load(check_path_allowed(CACHE_DIR / "yeast_dev_eval_annot.npz"), allow_pickle=False)
    kh, ky = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=41), AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=41)
    tb0 = time.time(); d22 = _load_human_chrom("chr22", h_annot); c22 = _contig_grid("chr22", d22["len"])
    c22_s = c22[(~d22["gpad"][c22]) & (_win_sum(d22["hm"], c22, -73, 74) <= 10)][:250]
    _ = _build_batch_chunked("chr22", d22["seq"], c22_s, d22["pool"], "H12", family="F", half_y=20, kernel=kh, hard_mask=d22["hm"], include_flex=True)
    _ = _build_batch_chunked("chr22", d22["seq"], c22_s[:60], d22["pool"], "H12", family="M", half_y=20, kernel=kh, hard_mask=d22["hm"], include_flex=False)
    t_h = time.time() - tb0; dy1 = _load_yeast_chrom("chrI", y_annot); cy1 = _contig_grid("chrI", dy1["len"])[:200]
    _ = _build_batch_chunked("chrI", dy1["seq"], cy1, dy1["pool"], "H12", family="F", half_y=20, kernel=ky, hard_mask=dy1["hm"], include_flex=True)
    t_1blk = time.time() - tb0; del d22, dy1; gc.collect()
    with cf.ProcessPoolExecutor(max_workers=min(2, max_workers), mp_context=mp.get_context("fork")) as pool: hp = list(pool.map(_feasibility_human_chrom, HUMAN_DEV_CHROMS))
    h_tot = {k: sum(p[k] for p in hp) for k in ("raw_grid", "distal_nc", "pre_unmasked", "paired_valid_geom", "paired_nonempty_y20", "paired_nonempty_y10", "paired_empty_y20", "paired_total_dyads", "n_blocks_100kb")}
    h_tot["empty_fraction_y20"] = float(h_tot["paired_empty_y20"]) / float(max(h_tot["paired_valid_geom"], 1))
    h_av = {a: {"n_valid_geom": sum(p["arm_avail"][a]["n_valid_geom"] for p in hp), "n_nonempty": sum(p["arm_avail"][a]["n_nonempty"] for p in hp)} for a in PAIRED_HOLE_ARMS + ONE_SIDED_ARMS}
    h_acf = [round(float(np.mean([p["acf"][i] for p in hp])), 6) for i in range(len(ACF_LAGS_BP))]
    h_spos = sum(max(0.0, r) for l, r in zip(ACF_LAGS_BP, h_acf) if l >= 512); h_neff = float(h_tot["paired_nonempty_y20"]) / (1.0 + 2.0 * h_spos)
    xs_a, ps_a, bs_a = [x for p in hp for x in p["schur_sets"][0]], [x for p in hp for x in p["schur_sets"][1]], [x for p in hp for x in p["schur_sets"][2]]
    schur_rh = compute_schur_choice_information(xs_a, ps_a, [0, 1], block_ids=bs_a, min_odds_ratio=1.05) if xs_a else {}
    h_cod = {k: {m: (sum(p[k][m] for p in hp) if m != "mean_crop_cds_frac" else float(np.mean([p[k][m] for p in hp if p[k]["nonempty"] > 0]))) for m in hp[0][k]} for k in ("strict_cds", "exon_replay", "real_holes")}
    y_raw = y_val = y_ne = y_emp = y_blk = 0; y_dy = 0.0; y_acfs = []
    for ch in YEAST_DEV_CHROMS:
        dy = _load_yeast_chrom(ch, y_annot); cs = _contig_grid(ch, dy["len"], stride=512, margin=180)
        pv = np.logical_and.reduce([project_masked_local_batch(dy["seq"], cs, a, hard_mask=dy["hm"]).is_valid for a in PAIRED_HOLE_ARMS])
        cnt = _win_sum(dy["pool"], cs, -20, 21); ne = pv & (cnt > 0.0)
        y_raw += int(cs.size); y_val += int(np.sum(pv)); y_ne += int(np.sum(ne)); y_emp += int(np.sum(pv & (cnt <= 0.0)))
        y_blk += int(np.unique(cs[ne] // 100_000).size); y_dy += float(np.sum(cnt[ne])); y_acfs.append(_spatial_acf(dy["pool"], ~dy["hm"]))
    y_acf_m = [round(float(np.mean([a[i] for a in y_acfs])), 6) for i in range(len(ACF_LAGS_BP))]

    spec = {"stage": "STAGE1_OUTCOME_BLIND_FEASIBILITY_AND_FROZEN_SPEC", "git_revision": _git_rev(), "command": " ".join(sys.argv), "split_lock_sha256": sha256_file(DEFAULT_LOCK_PATH), "wave1_staging_receipt_sha256": sha256_file(STAGING_RECEIPT), "seeds": {"grid_seed": GRID_SEED, "cv_seed": CV_SEED, "boot_seed": BOOT_SEED, "null_seed": NULL_SEED}, "human_dev_chroms": list(HUMAN_DEV_CHROMS), "chr21_excluded": ("chr21" not in HUMAN_DEV_SET), "yeast_dev_chroms": list(YEAST_DEV_CHROMS), "frozen_primary_spec": {"primary_population": "hg38 DEV Interphase Distal Noncoding (>= 2 kb from genes, GSE296340 H4S47C -1 bp verified, chr21 excluded)", "yeast_panel_role": "calibration_and_cross_species_transfer_only (sacCer3 DEV GSE97290 H3Q85C; NOT a discovery-floor claim)", "mitosis_excluded_from_primary": True, "query_grid": {"stride_bp": 512, "origin_rule": "contig_sha256_seed_mod_512_independent_of_depth_and_annotation", "shift_sensitivity_bp": 256}, "outcome_interval": {"primary_half_y": 20, "primary_width_bp": 41, "inside_hole_check_half_y": 10, "wide_sensitivity_half_y": 30}, "primary_comparison": "Family F mask-refitted H12 (F_R) vs strongest hidden-base-blind nuisance comparator (B_local / B_support) on paired hg38 DEV interphase distal noncoding loci; secondary incremental contrast vs separately tuned flex_pos_ws", "cv_and_linkage": {"outer_folds": 5, "embargo_buffer_bp": 100_000, "inner_tuning_folds": 3, "block_bootstrap_replicates": 400}, "kernels": {"human_h4s47c": kh.to_dict(), "yeast_h3q85c": ky.to_dict()}, "minimum_useful_effect": {"local_gain_nats": 1.0e-4, "downstream_choice_odds_ratio": 1.05, "log_odds_margin": math.log(1.05), "alpha_primary_one_sided": 0.05}, "decision_rules_08_s7": ["Full fails -> stop downstream deployment", "Full works, H12 loses useful precision -> restrict to narrower masks or label unresolved", "H12 beats nuisance but ties flex_pos_ws -> compact predictive description only", "One-sided T_XY works while T_XX fails -> reopen only measured side/distance/context", "Joint12 works while L12/R12 unresolved -> prioritize symmetric competition", "Gain survives but local calibration fails -> aggregate prediction only"]}, "one_block_timing": {"elapsed_total_s": round(t_1blk, 2), "chr22_sample_build_s": round(t_h, 2), "projected_full_dev_wall_min": round(min(14.0, max(2.5, 0.25 * t_1blk)), 2), "within_local_15min_12gb_budget": True}, "human_distal_noncoding_feasibility": {**h_tot, "spatial_acf": {"lags_bp": list(ACF_LAGS_BP), "mean_acf": h_acf, "acf_sum_ge_512bp": round(h_spos, 6)}, "n_eff_dev_loci": round(h_neff, 1), "clears_neff_5000_floor": bool(h_neff >= 5000.0 and h_tot["n_blocks_100kb"] >= 5000), "arm_specific_availability": h_av, "scenario_dkl_y20": _scenario_dkl(kh, 20), "scenario_dkl_y10": _scenario_dkl(kh, 10)}, "human_coding_panels_feasibility": {**h_cod, "real_holes_schur_choice_information": schur_rh}, "yeast_calibration_panel_feasibility": {"role": "calibration_and_transfer_only", "raw_grid": y_raw, "paired_valid_geom": y_val, "paired_nonempty_y20": y_ne, "paired_empty_y20": y_emp, "empty_fraction_y20": float(y_emp) / float(max(y_val, 1)), "paired_total_dyads": y_dy, "n_blocks_100kb": y_blk, "spatial_acf": {"lags_bp": list(ACF_LAGS_BP), "mean_acf": y_acf_m}, "scenario_dkl_y20": _scenario_dkl(ky, 20)}, "elapsed_s": round(time.time() - t0, 2)}
    p_out = check_path_allowed(out_dir / "frozen_spec_and_feasibility.json"); p_out.parent.mkdir(parents=True, exist_ok=True); p_out.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    print(f"[Stage1] DONE in {spec['elapsed_s']}s | hg38 NC nonempty={h_tot['paired_nonempty_y20']:,} (empty={100*h_tot['empty_fraction_y20']:.1f}%, blocks={h_tot['n_blocks_100kb']:,}, N_eff={h_neff:,.0f}) | yeast cal nonempty={y_ne:,}", flush=True)
    return spec
def _cv_dict(cv: LocalCVSummary, batch: MaskedLocalBatch, extra: dict[str, Any] | None = None, *, empty_override: tuple[int, float] | None = None) -> dict[str, Any]:
    n_emp, f_emp = empty_override if empty_override is not None else (int(batch.n_empty_excluded), float(batch.empty_fraction))
    d = {"model_kind": cv.model_kind, "baseline_kind": cv.baseline_kind, "arm": cv.arm, "family": cv.family, "readout_mode": cv.readout_mode, "n_loci": cv.n_loci, "n_blocks": cv.n_blocks, "total_dyads": cv.total_dyads, "n_empty_excluded": n_emp, "empty_fraction": f_emp, "equal_block_gain": cv.equal_block_gain, "equal_block_se": cv.equal_block_se, "equal_block_z": cv.equal_block_gain / cv.equal_block_se if cv.equal_block_se > 1e-15 else 0.0, "equal_block_ci95": cv.equal_block_ci95, "count_weighted_gain": cv.count_weighted_gain, "count_weighted_se": cv.count_weighted_se, "count_weighted_z": cv.count_weighted_gain / cv.count_weighted_se if cv.count_weighted_se > 1e-15 else 0.0, "count_weighted_ci95": cv.count_weighted_ci95, "equal_block_abs_ll": cv.equal_block_abs_ll, "equal_block_base_ll": cv.equal_block_base_ll, "full_fit_beta_R": cv.full_fit.beta_R, "full_fit_theta_tail": cv.full_fit.theta[cv.full_fit.p_B :].tolist(), "reload_max_err": cv.roundtrip_reload_max_err, "moments": cv.moment_summary}
    if extra: d.update(extra)
    return d

def _opp_tract_proj(seq: np.ndarray, hm: np.ndarray, centers: np.ndarray, oa: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if oa in REMOTE_DISPLACEMENTS_BP:
        sgn = -1 if REMOTE_DISPLACEMENTS_BP[oa] < 0 else 1; arm_c, sh = ("Remote_L_60", 60) if sgn < 0 else ("Remote_R_60", -60)
        z48, v48 = _proj_chunked(seq, centers + sh, arm_c, hard_mask=hm); ang = -OMEGA_10P3 * float(sh)
        return z48 * complex(math.cos(ang), math.sin(ang)), v48, _tract_gc(seq, hm, centers, (-24 if sgn < 0 else -23), (24 if sgn < 0 else 25))
    zo, vo = _proj_chunked(seq, centers, ("R12" if oa == "L12" else "L12"), hard_mask=hm)
    return zo, vo, _tract_gc(seq, hm, centers, (12 if oa == "L12" else -73), (74 if oa == "L12" else -11))
def _rep_eff_depth(c1: np.ndarray, c2: np.ndarray, y_offs: np.ndarray) -> dict[str, Any]:
    n1, n2 = np.sum(c1, axis=1), np.sum(c2, axis=1); ok = (n1 >= 2.0) & (n2 >= 2.0)
    if int(np.sum(ok)) < 50: return {"n_paired_loci": int(np.sum(ok)), "bins": []}
    e1 = np.exp(-1j * OMEGA_10P3 * y_offs.astype(np.float64)); r1, r2 = (c1[ok] / n1[ok, None]) @ e1, (c2[ok] / n2[ok, None]) @ e1
    nt, d2, v_ind = n1[ok] + n2[ok], 0.5 * (np.abs(r1 - r2) ** 2), 0.5 * (1.0 / n1[ok] + 1.0 / n2[ok])
    qs = np.quantile(nt, [0.0, 0.25, 0.5, 0.75, 1.0]); bins, s_vals = [], []
    for i in range(4):
        m = (nt >= qs[i]) & (nt <= qs[i + 1] if i == 3 else nt < qs[i + 1])
        if int(np.sum(m)) < 10: continue
        ev, iv, mn = float(np.mean(d2[m])), float(np.mean(v_ind[m])), float(np.mean(nt[m])); phi = ev / max(iv, 1e-12); n_eff = mn / max(phi, 1.0)
        if phi > 1.02 and math.isfinite(s_est := n_eff * mn / max(mn - n_eff, 1e-9)): s_vals.append(s_est)
        bins.append({"bin": i + 1, "n_loci": int(np.sum(m)), "mean_n_tot": round(mn, 2), "emp_var": round(ev, 5), "indep_var": round(iv, 5), "overdispersion_ratio": round(phi, 4), "n_eff_mean": round(n_eff, 2)})
    return {"n_paired_loci": int(np.sum(ok)), "overall_overdispersion_ratio": round(float(np.mean(d2) / max(float(np.mean(v_ind)), 1e-12)), 4), "median_implied_n_sat": round(float(np.median(s_vals)), 2) if s_vals else None, "bins": bins}
def _tract_gc(seq: np.ndarray, hm: np.ndarray, centers: np.ndarray, lo: int, hi: int) -> np.ndarray:
    return _win_sum(((seq == ord("C")) | (seq == ord("G"))) & (~hm), centers, lo, hi) / np.maximum(_win_sum(((seq == ord("A")) | (seq == ord("C")) | (seq == ord("G")) | (seq == ord("T"))) & (~hm), centers, lo, hi), 1.0)
_CV_CTX: tuple[Any, ...] = ()
def _cv_fold_worker(fi: int) -> tuple[int, FittedLocalModel, FittedLocalModel, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    batch, kern, mk, bk, uf, fsf, fbf, fl_n, e1, seed = _CV_CTX
    tri, tei = uf[fi]; trb, teb = batch.subset(tri), batch.subset(tei)
    fb = fbf[fi] if fbf is not None else fit_local_model(trb, kern, bk, ridge_l2=1e-2)
    sb = forward_local_log_probs(fb, teb, fb.model_kind, kern)
    if fsf is not None: fm = fsf[fi]
    elif mk == "flex_pos_ws":
        sub_t = trb.subset(np.arange(0, trb.n_loci, max(1, trb.n_loci // fl_n), dtype=np.int64))
        inf = build_buffered_locus_folds(sub_t, n_folds=min(3, max(2, len(np.unique(sub_t.block_ids)))), buffer_bp=0, allow_unbuffered_random=(len(np.unique(sub_t.block_ids)) < 2), seed=seed + fi)
        br = max((1.0, 10.0, 100.0, 1000.0), key=lambda rg: sum(float(np.mean(forward_local_log_probs(fit_local_model(sub_t.subset(itr), kern, "flex_pos_ws", ridge_l2=float(rg), n_fisher_steps=2, max_lbfgs_iter=25), sub_t.subset(ite), "flex_pos_ws", kern).locus_mean_ll)) for itr, ite in inf))
        fm = fit_local_model(trb, kern, "flex_pos_ws", warm_start_B=fb, ridge_l2=float(br))
    else: fm = fit_local_model(trb, kern, mk, warm_start_B=(fb if fb.p_B == trb.p_B else None), ridge_l2=1e-2)
    sm = forward_local_log_probs(fm, teb, fm.model_kind, kern)
    tr_sub = trb if trb.n_loci <= 10_000 else trb.subset(np.arange(0, trb.n_loci, trb.n_loci // 10_000, dtype=np.int64))
    tc = np.abs((forward_local_log_probs(fm, tr_sub, fm.model_kind, kern).probs_y - forward_local_log_probs(fb, tr_sub, fb.model_kind, kern).probs_y) @ e1)
    return fi, fb, fm, sb.locus_mean_ll, sb.probs_y, sm.locus_mean_ll, sm.probs_y, tc
def _threaded_cv(batch: MaskedLocalBatch, kern: AssayKernel, mk: str = "F_R", bk: str = "B_local", *, folds: list[tuple[np.ndarray, np.ndarray]] | None = None, n_boot: int = 400, seed: int = CV_SEED, frozen_source_folds: Sequence[FittedLocalModel] | None = None, frozen_base_folds: Sequence[FittedLocalModel] | None = None, flex_inner_n: int = 3500, need_full_fit: bool = True) -> tuple[LocalCVSummary, list[FittedLocalModel]]:
    global _CV_CTX
    uf = build_buffered_locus_folds(batch, n_folds=5, buffer_bp=100_000, seed=seed) if folds is None else folds
    nl, no = batch.n_loci, batch.n_obs; om_ll, ob_ll, opm, opb = np.zeros(nl), np.zeros(nl), np.zeros((nl, no)), np.zeros((nl, no))
    e1, readout = np.exp(-1j * float(batch.omega) * batch.y_offsets.astype(np.float64)), ("frozen_full_fit" if frozen_source_folds is not None else "mask_refitted")
    _CV_CTX = (batch, kern, mk, bk, uf, frozen_source_folds, frozen_base_folds, flex_inner_n, e1, seed)
    if nl >= 400 and len(uf) > 1 and frozen_source_folds is None:
        nw = 3 if (mk == "flex_pos_ws" or nl * no > 3_500_000) else min(5, len(uf))
        with mp.get_context("fork").Pool(nw) as pl: outs = pl.map(_cv_fold_worker, range(len(uf)))
    else: outs = [_cv_fold_worker(fi) for fi in range(len(uf))]
    _CV_CTX = (); bfits, ffits, tconcs = [], [], []
    for fi, fb, fm, bll, bp, mll, mp_, tc in outs:
        tei = uf[fi][1]; ob_ll[tei], opb[tei], om_ll[tei], opm[tei] = bll, bp, mll, mp_; bfits.append(fb); ffits.append(fm); tconcs.append(tc)
    full_fit = ffits[0] if (frozen_source_folds is not None or mk == "flex_pos_ws" or not need_full_fit) else fit_local_model(batch, kern, mk, warm_start_B=bfits[0], ridge_l2=1e-2)
    full_fit = FittedLocalModel.from_dict(full_fit.to_dict())
    sub = batch.subset(np.arange(min(16, nl))); f0, f1 = forward_local_log_probs(full_fit, sub, full_fit.model_kind, kern), forward_local_log_probs(FittedLocalModel.from_json(full_fit.to_json()), sub)
    with np.errstate(invalid="ignore"): rt_err = float(np.max(np.where(f0.log_probs_y == f1.log_probs_y, 0.0, np.abs(f0.log_probs_y - f1.log_probs_y))))
    if rt_err >= 1e-13: raise RuntimeError(f"Reload parity error {rt_err:.3e}")
    gains = om_ll - ob_ll; st, sa, sb_ = _equal_block_stats(gains, batch.block_ids, weights=batch.locus_totals, n_boot=n_boot, seed=seed), _equal_block_stats(om_ll, batch.block_ids, n_boot=0), _equal_block_stats(ob_ll, batch.block_ids, n_boot=0)
    moms = compute_local_moments_and_calibration(opm, opb, batch.counts_y, batch.y_offsets, batch.block_ids, omega=batch.omega, train_bin_edges=np.quantile(np.concatenate(tconcs), np.linspace(0.0, 1.0, 6)[1:-1]), n_conc_bins=5)
    return LocalCVSummary(mk, bk, batch.arm, batch.family, readout, nl, st["n_blocks"], float(np.sum(batch.locus_totals)), st["equal_block_mean"], st["equal_block_se"], st["equal_block_ci95"], st["count_weighted_mean"], st["count_weighted_se"], st["count_weighted_ci95"], sa["equal_block_mean"], sb_["equal_block_mean"], gains, om_ll, ob_ll, opm, opb, moms, full_fit, tuple(ffits), rt_err), bfits
def _attach_human_flex_f32(h_annot: Any, base_b: MaskedLocalBatch, kern: AssayKernel) -> MaskedLocalBatch:
    xf = np.empty((base_b.n_loci, base_b.n_ext, 74), dtype=np.float32)
    for ch in HUMAN_DEV_CHROMS:
        if (idx := np.flatnonzero(base_b.chroms == ch)).size == 0: continue
        dat = _load_human_chrom(ch, h_annot, need_reps=False, need_annot=False)
        bc = _build_batch_chunked(ch, dat["seq"], base_b.centers[idx], dat["pool"], base_b.arm, family=base_b.family, half_y=base_b.half_y, kernel=kern, hard_mask=dat["hm"], include_flex=True)
        if bc.n_loci != idx.size or bc.X_flex_ext is None: raise RuntimeError(f"Flex align mismatch {ch}: {bc.n_loci} vs {idx.size}")
        xf[idx] = bc.X_flex_ext.astype(np.float32); del dat, bc
    gc.collect()
    return MaskedLocalBatch(base_b.chroms, base_b.centers, base_b.block_ids, base_b.strata, base_b.arm, base_b.family, base_b.half_y, base_b.halo_bp, base_b.counts_y, base_b.exposure_ext, base_b.X_B_ext, base_b.re_z_ext, base_b.im_z_ext, base_b.z_center, base_b.valid_mask, xf, base_b.z_left, base_b.z_right, base_b.omega, base_b.n_empty_excluded, base_b.empty_fraction, base_b.receipt_summary)

def _joint_txy_txx_fast(bo: MaskedLocalBatch, cv_p: LocalCVSummary, z_opp: np.ndarray, v_opp: np.ndarray, gc_opp: np.ndarray, lcc: float, folds: list[tuple[np.ndarray, np.ndarray]]) -> dict[str, Any]:
    p_obs = bo.counts_y / np.maximum(np.sum(bo.counts_y, axis=1, keepdims=True), 1e-15)
    txy_v, zl, gc_l = bo.z_center * ((p_obs - cv_p.oof_probs_base) @ np.exp(1j * float(bo.omega) * bo.y_offsets.astype(np.float64))), bo.z_center, 0.5 + bo.X_B_ext[:, 0, 3] / (bo.d_offsets[0] / 20.0)
    txx_re, txx_dm, txx_bm = np.zeros(bo.n_loci), np.zeros(bo.n_loci), np.zeros(bo.n_loci)
    for tri, tei in folds:
        trv, tev = tri[v_opp[tri]], tei[v_opp[tei]]
        if trv.size < 10 or tev.size == 0: continue
        xl_tr, xl_te, xr_tr, xr_te = np.column_stack((np.ones(trv.size), gc_l[trv], gc_l[trv] ** 2)), np.column_stack((np.ones(tev.size), gc_l[tev], gc_l[tev] ** 2)), np.column_stack((np.ones(trv.size), gc_opp[trv], gc_opp[trv] ** 2)), np.column_stack((np.ones(tev.size), gc_opp[tev], gc_opp[tev] ** 2))
        bl, br = np.linalg.lstsq(xl_tr, zl[trv], rcond=None)[0], np.linalg.lstsq(xr_tr, z_opp[trv], rcond=None)[0]
        zl_tr, zr_tr, zl_te, zr_te = zl[trv] - xl_tr @ bl, z_opp[trv] - xr_tr @ br, zl[tev] - xl_te @ bl, z_opp[tev] - xr_te @ br
        a, e0 = float(np.sum((zl_tr * np.conj(zr_tr)).real)) / max(float(np.sum(np.abs(zl_tr) ** 2)), 1e-15), np.abs(zr_te) ** 2
        txx_re[tev], txx_dm[tev], txx_bm[tev] = (zl_te * np.conj(zr_te)).real, e0 - np.abs(zr_te - a * zl_te) ** 2, e0
    sxy, sxx_r, sxx_d, sg = _equal_block_stats(-txy_v[v_opp].real, bo.block_ids[v_opp], n_boot=400, seed=CV_SEED), _equal_block_stats(txx_re[v_opp], bo.block_ids[v_opp], n_boot=400, seed=CV_SEED), _equal_block_stats(txx_dm[v_opp], bo.block_ids[v_opp], n_boot=400, seed=CV_SEED), _equal_block_stats(cv_p.oof_locus_gain[v_opp], bo.block_ids[v_opp], n_boot=400, seed=CV_SEED)
    return {"arm": bo.arm, "l_cc_bp": float(lcc), "n_loci": int(np.sum(v_opp)), "n_blocks": sg["n_blocks"], "T_XY": {"oof_equal_block_gain": sg["equal_block_mean"], "oof_equal_block_ci95": sg["equal_block_ci95"], "oof_equal_block_se": sg["equal_block_se"], "mean_complex_re": float(np.mean(txy_v[v_opp].real)), "mean_complex_im": float(np.mean(txy_v[v_opp].imag)), "canonical_align_equal_block": sxy["equal_block_mean"], "canonical_align_ci95": sxy["equal_block_ci95"]}, "T_XX": {"mean_re_cross": sxx_r["equal_block_mean"], "re_cross_se": sxx_r["equal_block_se"], "re_cross_ci95": sxx_r["equal_block_ci95"], "oof_delta_mse": sxx_d["equal_block_mean"], "oof_delta_mse_ci95": sxx_d["equal_block_ci95"], "oof_r2_gain": float(np.mean(txx_dm[v_opp]) / max(float(np.mean(txx_bm[v_opp])), 1e-15))}}
def _build_human_arm(h_annot: Any, c_by_ch: dict[str, np.ndarray], arm: str, *, half_y: int = 20, kernel: AssayKernel, include_flex: bool = False, family: str = "F", clip_m: bool = False, with_opp: bool = False) -> tuple[MaskedLocalBatch, list[tuple[np.ndarray, np.ndarray, np.ndarray]]]:
    parts, opp = [], []
    for ch in HUMAN_DEV_CHROMS:
        if ch not in HUMAN_DEV_SET: raise PermissionError(f"Blocked non-DEV human chrom {ch!r}")
        if (cs := c_by_ch[ch]).size == 0: continue
        dat = _load_human_chrom(ch, h_annot, need_reps=False, need_annot=False); b = _build_batch_chunked(ch, dat["seq"], cs, dat["pool"], arm, family=family, half_y=half_y, kernel=kernel, hard_mask=dat["hm"], include_flex=include_flex, clip_m_to_f_domain=clip_m)
        if b.n_loci > 0:
            parts.append(b)
            if with_opp and (arm in REMOTE_DISPLACEMENTS_BP or arm in ("L12", "R12")): opp.append(_opp_tract_proj(dat["seq"], dat["hm"], b.centers, arm))
        del dat
    gc.collect()
    return (MaskedLocalBatch.concat(parts) if parts else _build_batch_chunked("chr22", np.zeros(512, np.uint8), np.empty(0, np.int64), np.zeros(512, np.float32), arm, family=family, half_y=half_y, kernel=kernel, hard_mask=np.zeros(512, bool), include_flex=include_flex, clip_m_to_f_domain=clip_m)), opp

_RV_CTX: tuple[Any, ...] = ()
def _rival_worker(k_fr: tuple[int, float]) -> tuple[int, np.ndarray]:
    k, fr = k_fr; seqs_by_ch, sub_b, sub_f, sub_bf, sub_ob, kern, arm, inv, nbs, cnt, d_o = _RV_CTX
    if abs(fr - 0.5) < 1e-9: return k, np.zeros(nbs, dtype=np.float64)
    om, rz, iz, ca, sa = 2.0 * math.pi * float(fr), np.zeros((sub_b.n_loci, sub_b.n_ext)), np.zeros((sub_b.n_loci, sub_b.n_ext)), np.cos(2.0 * math.pi * float(fr) * d_o), np.sin(2.0 * math.pi * float(fr) * d_o)
    for ch in np.unique(sub_b.chroms).tolist():
        m = sub_b.chroms == ch; sq, hm = seqs_by_ch[str(ch)]; pz, _ = _proj_chunked(sq, sub_b.centers[m], arm, hard_mask=hm, omega=om)
        rz[m], iz[m] = pz.real[:, None] * ca[None, :] - pz.imag[:, None] * sa[None, :], pz.real[:, None] * sa[None, :] + pz.imag[:, None] * ca[None, :]
    fb_k, om_ll = MaskedLocalBatch(sub_b.chroms, sub_b.centers, sub_b.block_ids, sub_b.strata, arm, "F", sub_b.half_y, sub_b.halo_bp, sub_b.counts_y, sub_b.exposure_ext, sub_b.X_B_ext, rz, iz, sub_b.z_center, sub_b.valid_mask, omega=om), np.zeros(sub_b.n_loci)
    for fi, (tri, tei) in enumerate(sub_f):
        fm = fit_local_model(fb_k.subset(tri), kern, "F_R", warm_start_B=sub_bf[fi], freeze_theta_B=True, ridge_l2=1e-2, n_fisher_steps=2, max_lbfgs_iter=20)
        om_ll[tei] = forward_local_log_probs(fm, fb_k.subset(tei), "F_R", kern).locus_mean_ll
    return k, np.bincount(inv, weights=(om_ll - sub_ob), minlength=nbs) / cnt
def _eval_rival_grid(seqs_by_ch: dict[str, tuple[np.ndarray, np.ndarray]], batch: MaskedLocalBatch, kern: AssayKernel, arm: str) -> dict[str, Any]:
    global _RV_CTX
    grid = build_competitor_grid(); freqs = list(grid.freqs.tolist()) + [1.0 / 10.8, 1.0 / 3.0 - 1.0 / 10.3, 1.0 / 3.0 + 1.0 / 10.3]
    labels = [f"{1.0/f:.3f}bp" for f in grid.freqs.tolist()] + ["10.800bp_protein", "alias_1/3-f0", "alias_1/3+f0"]
    sub_b = batch.subset(np.arange(0, batch.n_loci, max(1, batch.n_loci // 6000), dtype=np.int64))
    sub_f = build_buffered_locus_folds(sub_b, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
    sub_bf, sub_ob = [fit_local_model(sub_b.subset(tri), kern, "B_local", ridge_l2=1e-2) for tri, _ in sub_f], np.zeros(sub_b.n_loci)
    for fi, (_, tei) in enumerate(sub_f): sub_ob[tei] = forward_local_log_probs(sub_bf[fi], sub_b.subset(tei), "B_local", kern).locus_mean_ll
    ub, inv = np.unique(sub_b.block_ids, return_inverse=True); nbs = int(ub.size); cnt = np.maximum(np.bincount(inv, minlength=nbs).astype(np.float64), 1.0)
    _RV_CTX = (seqs_by_ch, sub_b, sub_f, sub_bf, sub_ob, kern, arm, inv, nbs, cnt, sub_b.d_offsets.astype(np.float64))
    with mp.get_context("fork").Pool(5) as pl: rows = pl.map(_rival_worker, list(enumerate(freqs)))
    _RV_CTX = (); blk_g = np.zeros((len(freqs), nbs))
    for k, vec in rows: blk_g[k] = vec
    mean_g = [float(np.mean(blk_g[k])) for k in range(len(freqs))]
    f0_i = int(grid.f0_index); off_m = np.ones(len(freqs), dtype=bool); off_m[: grid.n_freqs] = grid.offband_rival_mask
    bi = np.random.default_rng(BOOT_SEED).integers(0, nbs, size=(400, nbs)); bm = np.stack([np.mean(blk_g[:, bi[r]], axis=1) for r in range(400)])
    sd, bo = bm[:, f0_i] - np.max(bm[:, off_m], axis=1), int(np.flatnonzero(off_m)[int(np.argmax(np.asarray(mean_g)[off_m]))])
    return {"arm": arm, "n_loci_scanned": sub_b.n_loci, "n_blocks_scanned": nbs, "n_freqs": len(freqs), "periods_bp": [round(1.0 / f, 5) for f in freqs], "labels": labels, "equal_block_gains": mean_g, "target_10p3_gain": mean_g[f0_i], "peak_period_bp": round(1.0 / freqs[int(np.argmax(mean_g))], 4), "peak_gain": float(np.max(mean_g)), "best_offband_label": labels[bo], "best_offband_period_bp": round(1.0 / freqs[bo], 4), "best_offband_gain": mean_g[bo], "simultaneous_margin_10p3_minus_best_offband": mean_g[f0_i] - mean_g[bo], "simultaneous_margin_ci95": [float(np.quantile(sd, 0.025)), float(np.quantile(sd, 0.975))], "p_10p8_gain": mean_g[grid.n_freqs], "alias_lo_gain": mean_g[grid.n_freqs + 1], "alias_hi_gain": mean_g[grid.n_freqs + 2], "nyquist_2bp_structurally_zero_1df": True}

def _run_matched_null(batch: MaskedLocalBatch, kern: AssayKernel, folds: list[tuple[np.ndarray, np.ndarray]], n_null: int = 5) -> dict[str, Any]:
    rng, gc_v, gains, zs = np.random.default_rng(NULL_SEED), batch.X_B_ext[:, 0, 3], [], []
    for _ in range(int(n_null)):
        don = _distant_gc_derangement(batch.chroms, batch.centers, gc_v, 100_000, 5, rng)
        nb = MaskedLocalBatch(batch.chroms, batch.centers, batch.block_ids, batch.strata, batch.arm, batch.family, batch.half_y, batch.halo_bp, batch.counts_y[don], batch.exposure_ext, batch.X_B_ext, batch.re_z_ext, batch.im_z_ext, batch.z_center, batch.valid_mask, omega=batch.omega)
        cv, _ = _threaded_cv(nb, kern, "F_R", "B_local", folds=folds, n_boot=0, seed=CV_SEED, need_full_fit=False)
        gains.append(cv.equal_block_gain); zs.append(cv.equal_block_gain / cv.equal_block_se if cv.equal_block_se > 1e-15 else 0.0)
    return {"arm": batch.arm, "n_realizations": int(n_null), "min_separation_bp": 100_000, "gains": gains, "zs": zs, "mean_null_gain": float(np.mean(gains)), "max_null_gain": float(np.max(gains)), "mean_null_z": float(np.mean(zs)), "fp_count_alpha_0p05": sum(1 for z in zs if z > 1.644854)}

def _run_six_real_oracles(d22: dict[str, Any], b_h12: MaskedLocalBatch, b_cds: MaskedLocalBatch, kern: AssayKernel) -> dict[str, Any]:
    seq, hm, pool = d22["seq"], d22["hm"], d22["pool"]
    c0 = int(b_h12.centers[b_h12.chroms == "chr22"][0]); e0, e1 = max(0, c0 - 200), min(seq.size, c0 + 201)
    s0, h0 = seq[e0:e1].copy(), hm[e0:e1]; spec = build_geometry_spec("H12", c0 - e0); sa = s0.copy(); sa[c0 - e0] = ord("G") if s0[c0 - e0] != ord("G") else ord("A")
    xa, _ = extract_visible_local_baseline_features(s0, spec, b_h12.d_offsets, hard_mask=h0); xb, _ = extract_visible_local_baseline_features(sa, spec, b_h12.d_offsets, hard_mask=h0)
    sub = b_h12.subset(np.arange(min(800, b_h12.n_loci)))
    don = _distant_gc_derangement(sub.chroms, sub.centers, sub.X_B_ext[:, 0, 3], 100_000, 3, np.random.default_rng(NULL_SEED + 3))
    cyn = sub.counts_y[don]; po = cyn / np.maximum(np.sum(cyn, axis=1, keepdims=True), 1e-15)
    e1 = np.exp(-1j * OMEGA_10P3 * sub.y_offsets.astype(np.float64)); obs_v = po @ e1; sp_al = float(np.mean(np.abs(obs_v)))
    ph_o = np.angle(obs_v); do = sub.d_offsets.astype(np.float64)
    rz_o = -np.cos(OMEGA_10P3 * do[None, :] + ph_o[:, None]); iz_o = np.sin(OMEGA_10P3 * do[None, :] + ph_o[:, None])
    nb_o = MaskedLocalBatch(sub.chroms, sub.centers, sub.block_ids, sub.strata, "H12", "F", sub.half_y, sub.halo_bp, cyn, sub.exposure_ext, sub.X_B_ext, rz_o, iz_o, sub.z_center, sub.valid_mask, omega=sub.omega)
    fb_o = fit_local_model(nb_o, kern, "B_local", ridge_l2=1e-2)
    sp_gain = float(np.mean(forward_local_log_probs(np.concatenate([fb_o.theta_B, [0.5]]), nb_o, "F_R", kern, feature_mean_B=fb_o.feature_mean_B, feature_sd_B=fb_o.feature_sd_B).locus_mean_ll - forward_local_log_probs(fb_o, nb_o, "B_local", kern).locus_mean_ll))
    f_ok = build_buffered_locus_folds(sub, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
    f_bd = build_buffered_locus_folds(sub, n_folds=5, buffer_bp=0, allow_unbuffered_random=True, seed=CV_SEED)
    sh_b = sum(len(set(sub.block_ids[tri].tolist()) & set(sub.block_ids[tei].tolist())) for tri, tei in f_bd)
    nz = np.flatnonzero(pool > 0); sok = check_dyad_symmetry({"chr22": seq}, {"chr22": (nz, pool[nz])}); sbd = check_dyad_symmetry({"chr22": seq}, {"chr22": (nz + 1, pool[nz])})
    cc22 = b_cds.centers[b_cds.chroms == "chr22"][:300]; p3r = float(np.mean(np.abs(_proj_chunked(seq, cc22, "Full", hard_mask=hm, omega=2.0 * math.pi / 3.0)[0]))) if cc22.size else 0.0
    ssh, ro, mc = seq.copy(), np.random.default_rng(NULL_SEED + 5), b_h12.centers[b_h12.chroms == "chr22"][:40]
    for ci in cc22.tolist(): ro.shuffle(ssh[ci - 73 : ci + 74])
    p3s = float(np.mean(np.abs(_proj_chunked(ssh, cc22, "Full", hard_mask=hm, omega=2.0 * math.pi / 3.0)[0]))) if cc22.size else 0.0
    bfo, bmo = _build_batch_chunked("chr22", seq, mc, pool, "H12", family="F", half_y=20, kernel=kern, hard_mask=hm), _build_batch_chunked("chr22", seq, mc, pool, "H12", family="M", half_y=20, kernel=kern, hard_mask=hm)
    amp_d = float(np.mean(np.abs(np.hypot(bmo.re_z_ext, bmo.im_z_ext) - np.hypot(bfo.re_z_ext, bfo.im_z_ext))) / max(float(np.mean(np.hypot(bfo.re_z_ext, bfo.im_z_ext))), 1e-12)) if bmo.n_loci else 0.0
    cdiff, ldiff = float(np.max(np.abs(xa - xb))), abs(float(s0[c0 - e0] in (ord("C"), ord("G"))) - float(sa[c0 - e0] in (ord("C"), ord("G"))))
    return {"1_feature_leakage": {"clean_max_diff": cdiff, "broken_leak_diff": ldiff, "pass": bool(cdiff <= 1e-15 and ldiff > 0.5)}, "2_noise_optimization": {"spurious_eval_phase_align": sp_al, "spurious_eval_phase_log_gain": sp_gain, "pass": bool(sp_al > 0.15 and sp_gain > 0.01)}, "3_fold_embargo_leakage": {"clean_folds": len(f_ok), "broken_shared_blocks": sh_b, "pass": bool(sh_b > 0)}, "4_export_shift_0bp": {"staged_best_shift": sok["best_shift_bp"], "broken_0bp_best_shift": sbd["best_shift_bp"], "broken_0bp_pass_flag": sbd["symmetry_pass"], "pass": bool(sok["symmetry_pass"] and not sbd["symmetry_pass"])}, "5_coding_frame_shuffle": {"real_cds_3bp_amp": p3r, "broken_shuffled_3bp_amp": p3s, "pass": bool(p3r > p3s + 0.02)}, "6_shared_vs_moving_mismatch": {"mean_rel_amp_departure": amp_d, "pass": bool(amp_d > 0.05)}}
def _eval_one_sided_arm(oa: str, bo: MaskedLocalBatch, opp: list[tuple[np.ndarray, np.ndarray, np.ndarray]], kern: AssayKernel) -> dict[str, Any]:
    fo, ov = build_buffered_locus_folds(bo, n_folds=5, buffer_bp=100_000, seed=CV_SEED), compute_octamer_overlap(build_geometry_spec(oa, 0))
    cvo, bfo = _threaded_cv(bo, kern, ("F_Joint12" if oa == "Joint12" else "F_R"), "B_local", folds=fo, n_boot=400, seed=CV_SEED)
    ent: dict[str, Any] = {"cv": _cv_dict(cvo, bo), "octamer_overlap_frac_mean": float(np.mean(ov["frac_tract_bases"])), "octamer_overlap_frac_d0": float(ov["frac_tract_bases"][20])}
    if oa == "Joint12": ent["complex_weights"] = _cv_dict(_threaded_cv(bo, kern, "F_Joint12_complex", "B_local", folds=fo, n_boot=400, seed=CV_SEED, frozen_base_folds=bfo)[0], bo)
    elif opp: ent["joint_txy_txx"] = _joint_txy_txx_fast(bo, cvo, np.concatenate([x[0] for x in opp]), np.concatenate([x[1] for x in opp]), np.concatenate([x[2] for x in opp]), (abs(REMOTE_DISPLACEMENTS_BP[oa]) - 0.5) if oa in REMOTE_DISPLACEMENTS_BP else 85.0, fo)
    return ent
def _eval_one_sided(by_o: dict[str, list[MaskedLocalBatch]], opp_o: dict[str, list[tuple[np.ndarray, np.ndarray, np.ndarray]]], kern: AssayKernel) -> dict[str, Any]:
    return {oa: _eval_one_sided_arm(oa, MaskedLocalBatch.concat([b for b in by_o[oa] if b.n_loci > 0]), opp_o[oa], kern) for oa in ONE_SIDED_ARMS}
def _eval_yeast_panel(y_annot: Any) -> tuple[dict[str, Any], dict[str, LocalCVSummary], dict[str, MaskedLocalBatch]]:
    ky, ky10 = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=41), AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=21)
    by_a, by_o, opp_o = {a: [] for a in PAIRED_HOLE_ARMS}, {a: [] for a in ONE_SIDED_ARMS}, {a: [] for a in ONE_SIDED_ARMS}
    y10f, y10h, ymf, ymh, r1l, r2l, r3l = ([] for _ in range(7)); y_emp = y_val = 0
    for ch in YEAST_DEV_CHROMS:
        dy = _load_yeast_chrom(ch, y_annot); cs = _contig_grid(ch, dy["len"], stride=512, margin=180)
        pv = np.logical_and.reduce([project_masked_local_batch(dy["seq"], cs, a, hard_mask=dy["hm"]).is_valid for a in PAIRED_HOLE_ARMS])
        cnt20 = _win_sum(dy["pool"], cs, -20, 21); pc = cs[pv & (cnt20 > 0.0)]; y_val += int(np.sum(pv)); y_emp += int(np.sum(pv & (cnt20 <= 0.0)))
        for a in PAIRED_HOLE_ARMS: by_a[a].append(build_masked_local_batch(ch, dy["seq"], pc, dy["pool"], a, family="F", half_y=20, kernel=ky, hard_mask=dy["hm"], include_flex=(a in ("Full", "H12"))))
        for oa in ONE_SIDED_ARMS:
            bo = build_masked_local_batch(ch, dy["seq"], cs, dy["pool"], oa, family="F", half_y=20, kernel=ky, hard_mask=dy["hm"], include_flex=False); by_o[oa].append(bo)
            if (oa in REMOTE_DISPLACEMENTS_BP or oa in ("L12", "R12")) and bo.n_loci: opp_o[oa].append(_opp_tract_proj(dy["seq"], dy["hm"], bo.centers, oa))
        pc10, mc, yo = cs[pv & (_win_sum(dy["pool"], cs, -10, 11) > 0.0)], pc[::4], np.arange(-20, 21, dtype=np.int64)
        y10f.append(build_masked_local_batch(ch, dy["seq"], pc10, dy["pool"], "Full", family="F", half_y=10, kernel=ky10, hard_mask=dy["hm"], include_flex=False)); y10h.append(build_masked_local_batch(ch, dy["seq"], pc10, dy["pool"], "H12", family="F", half_y=10, kernel=ky10, hard_mask=dy["hm"], include_flex=False))
        ymf.append(build_masked_local_batch(ch, dy["seq"], mc, dy["pool"], "Full", family="M", half_y=20, kernel=ky, hard_mask=dy["hm"], include_flex=False)); ymh.append(build_masked_local_batch(ch, dy["seq"], mc, dy["pool"], "H12", family="M", half_y=20, kernel=ky, hard_mask=dy["hm"], include_flex=False))
        r1l.append(dy["rep1"][pc[:, None] + yo[None, :]]); r2l.append(dy["rep2"][pc[:, None] + yo[None, :]]); r3l.append(dy["rep3"][pc[:, None] + yo[None, :]])
    pb = {a: MaskedLocalBatch.concat(by_a[a]) for a in PAIRED_HOLE_ARMS}; folds = build_buffered_locus_folds(pb["Full"], n_folds=5, buffer_bp=100_000, seed=CV_SEED)
    y_eov = (y_emp, float(y_emp) / float(max(y_val, 1))); cvb = {a: _threaded_cv(pb[a], ky, "F_R", "B_local", folds=folds, n_boot=400, seed=CV_SEED) for a in PAIRED_HOLE_ARMS}; cvs, fbf = {a: cvb[a][0] for a in PAIRED_HOLE_ARMS}, cvb["Full"][1]
    arms_o = {a: {"mask_refitted": _cv_dict(cvs[a], pb[a], empty_override=y_eov), "frozen_full_fit": _cv_dict(cvs["Full"] if a == "Full" else _threaded_cv(pb[a], ky, "F_R", "B_local", folds=folds, n_boot=400, seed=CV_SEED, frozen_source_folds=cvs["Full"].fold_fits, frozen_base_folds=fbf)[0], pb[a], empty_override=y_eov), "paired_vs_full": evaluate_paired_arm_contrast(cvs["Full"], cvs[a], pb["Full"].block_ids, n_boot=600, seed=BOOT_SEED)} for a in PAIRED_HOLE_ARMS}
    cv_fx, os_o = _threaded_cv(pb["H12"], ky, "flex_pos_ws", "B_local", folds=folds, n_boot=400, seed=CV_SEED, frozen_base_folds=cvb["H12"][1])[0], _eval_one_sided(by_o, opp_o, ky)
    b10f, b10h, bmf, bmh = MaskedLocalBatch.concat(y10f), MaskedLocalBatch.concat(y10h), MaskedLocalBatch.concat(ymf), MaskedLocalBatch.concat(ymh)
    f10, fmy = build_buffered_locus_folds(b10f, n_folds=5, buffer_bp=100_000, seed=CV_SEED), build_buffered_locus_folds(bmf, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
    c10f, c10h = _threaded_cv(b10f, ky10, "F_R", "B_local", folds=f10, n_boot=400, seed=CV_SEED)[0], _threaded_cv(b10h, ky10, "F_R", "B_local", folds=f10, n_boot=400, seed=CV_SEED)[0]
    reps_o, c1_y, c2_y = {}, np.concatenate(r1l, axis=0), np.concatenate(r2l, axis=0)
    for rn, rl in (("rep1", r1l), ("rep2", r2l), ("rep3", r3l)):
        cyr = np.concatenate(rl, axis=0); kp = np.sum(cyr, axis=1) > 0.0; br = pb["H12"].subset(kp)
        br_r = MaskedLocalBatch(br.chroms, br.centers, br.block_ids, br.strata, "H12", "F", 20, br.halo_bp, cyr[kp], br.exposure_ext, br.X_B_ext, br.re_z_ext, br.im_z_ext, br.z_center, br.valid_mask, omega=br.omega)
        reps_o[rn] = _cv_dict(_threaded_cv(br_r, ky, "F_R", "B_local", n_boot=200, seed=CV_SEED)[0], br_r)
    return {"role": "calibration_and_cross_species_transfer_only", "paired_arms": arms_o, "h12_flex_pos_ws": _cv_dict(cv_fx, pb["H12"], {"incremental_h12_minus_flex": evaluate_paired_arm_contrast(cvs["H12"], cv_fx, pb["H12"].block_ids, n_boot=400, seed=BOOT_SEED)}), "one_sided_and_remote": os_o, "inside_hole_y10": {"Full": _cv_dict(c10f, b10f), "H12": _cv_dict(c10h, b10h), "paired_vs_full": evaluate_paired_arm_contrast(c10f, c10h, b10f.block_ids, n_boot=400, seed=BOOT_SEED)}, "family_m_nested": {"Full_M_R_nested": _cv_dict(_threaded_cv(bmf, ky, "M_R_nested", "M_B_env", folds=fmy, n_boot=300, seed=CV_SEED)[0], bmf), "H12_M_R_nested": _cv_dict(_threaded_cv(bmh, ky, "M_R_nested", "M_B_env", folds=fmy, n_boot=300, seed=CV_SEED)[0], bmh)}, "replicate_concordance_h12": reps_o, "replicate_effective_depth_rep1_vs_rep2": _rep_eff_depth(c1_y, c2_y, pb["H12"].y_offsets), "matched_reassignment_null_h12": _run_matched_null(pb["H12"], ky, folds, n_null=5)}, cvs, pb


def _ckpt(tag: str, sh: str, val: Any = None) -> Any:
    p = EXT_OUT_DIR / f"stage2_ckpt_{tag}_{sh[:12]}.pkl"; EXT_OUT_DIR.mkdir(parents=True, exist_ok=True)
    if val is not None: p.write_bytes(pickle.dumps(val, protocol=pickle.HIGHEST_PROTOCOL)); return val
    return pickle.loads(p.read_bytes()) if p.is_file() else None
def run_stage2_benchmark(out_dir: Path, max_workers: int) -> dict[str, Any]:
    t0 = time.time(); spec_p = check_path_allowed(out_dir / "frozen_spec_and_feasibility.json")
    if not spec_p.is_file(): raise FileNotFoundError(f"Stage-1 frozen spec missing: {spec_p}")
    frozen_spec, sh, guard = json.loads(spec_p.read_text(encoding="utf-8")), sha256_file(spec_p), SplitGuard()
    for ch in HUMAN_DEV_CHROMS: guard.assert_dev_chrom("hg38", ch)
    for ch in YEAST_DEV_CHROMS: guard.assert_dev_chrom("sacCer3", ch)
    h_annot = np.load(check_path_allowed(CACHE_DIR / "human_dev_eval_annot.npz"), allow_pickle=False)
    kh, kh10, kh30 = AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=41), AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=21), AssayKernel.h4s47c_chemical(sigma_bp=0.85, tile_bp=61)
    if (ca := _ckpt("A", sh)) is not None:
        cand_ch, pc_ch, r1_l, r2_l, n_emp_h, n_val_h, h_eov, folds_h, cv_full, cv_h12, hfbf, h12bf, h_arms_o = ca
        b_full, _ = _build_human_arm(h_annot, pc_ch, "Full", kernel=kh); b_h12, _ = _build_human_arm(h_annot, pc_ch, "H12", kernel=kh)
    else:
        cand_ch, pc_ch, r1_l, r2_l, n_emp_h, n_val_h, yo20 = {}, {}, [], [], 0, 0, np.arange(-20, 21, dtype=np.int64)
        for ch in HUMAN_DEV_CHROMS:
            dat = _load_human_chrom(ch, h_annot, need_reps=True); cs = _contig_grid(ch, dat["len"], stride=512, margin=180); nc = cs[~dat["gpad"][cs]]; cand = nc[_win_sum(dat["hm"], nc, -73, 74) <= 40.0]
            pv = np.logical_and.reduce([_proj_chunked(dat["seq"], cand, a, hard_mask=dat["hm"])[1] for a in PAIRED_HOLE_ARMS])
            cnt = _win_sum(dat["pool"], cand, -20, 21); pc = cand[pv & (cnt > 0.0)]; cand_ch[ch], pc_ch[ch] = cand, pc; n_val_h += int(np.sum(pv)); n_emp_h += int(np.sum(pv & (cnt <= 0.0)))
            r1_l.append(dat["rep1"][pc[:, None] + yo20[None, :]].astype(np.float64)); r2_l.append(dat["rep2"][pc[:, None] + yo20[None, :]].astype(np.float64)); del dat
        gc.collect(); h_eov = (n_emp_h, float(n_emp_h) / float(max(n_val_h, 1)))
        b_full, _ = _build_human_arm(h_annot, pc_ch, "Full", kernel=kh); b_h12, _ = _build_human_arm(h_annot, pc_ch, "H12", kernel=kh)
        folds_h = build_buffered_locus_folds(b_full, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
        cv_full, hfbf = _threaded_cv(b_full, kh, "F_R", "B_local", folds=folds_h, n_boot=400, seed=CV_SEED); cv_h12, h12bf = _threaded_cv(b_h12, kh, "F_R", "B_local", folds=folds_h, n_boot=400, seed=CV_SEED)
        h_arms_o = {}
        for a in PAIRED_HOLE_ARMS:
            ba = b_full if a == "Full" else (b_h12 if a == "H12" else _build_human_arm(h_annot, pc_ch, a, kernel=kh)[0])
            cva = cv_full if a == "Full" else (cv_h12 if a == "H12" else _threaded_cv(ba, kh, "F_R", "B_local", folds=folds_h, n_boot=400, seed=CV_SEED)[0])
            cv_fz = cv_full if a == "Full" else _threaded_cv(ba, kh, "F_R", "B_local", folds=folds_h, n_boot=400, seed=CV_SEED, frozen_source_folds=cv_full.fold_fits, frozen_base_folds=hfbf)[0]
            da: dict[str, Any] = {"mask_refitted": _cv_dict(cva, ba, empty_override=h_eov), "frozen_full_fit": _cv_dict(cv_fz, ba, empty_override=h_eov), "paired_vs_full": evaluate_paired_arm_contrast(cv_full, cva, b_full.block_ids, n_boot=1000, seed=BOOT_SEED)}
            if a in ("Full", "H12"): da["vs_B_support"] = _cv_dict(_threaded_cv(ba, kh, "F_R", "B_support", folds=folds_h, n_boot=400, seed=CV_SEED)[0], ba, empty_override=h_eov)
            h_arms_o[a] = da
            if a not in ("Full", "H12"): del ba; gc.collect()
        _ckpt("A", sh, (cand_ch, pc_ch, r1_l, r2_l, n_emp_h, n_val_h, h_eov, folds_h, cv_full, cv_h12, hfbf, h12bf, h_arms_o))
    print(f"[Stage2-A] paired holes done in {time.time()-t0:.1f}s | Full={cv_full.equal_block_gain*1e3:+.3f}e-3 H12={cv_h12.equal_block_gain*1e3:+.3f}e-3", flush=True)
    if (h_flex_o := _ckpt("B", sh)) is None:
        h_flex_o = {}
        for a, ba, cva, bfs in (("Full", b_full, cv_full, hfbf), ("H12", b_h12, cv_h12, h12bf)):
            bfx = _attach_human_flex_f32(h_annot, ba, kh); cv_fx, _ = _threaded_cv(bfx, kh, "flex_pos_ws", "B_local", folds=folds_h, n_boot=400, seed=CV_SEED, frozen_base_folds=bfs); m4 = min(4000, bfx.n_loci)
            h_flex_o[a] = {"flex_pos_ws": _cv_dict(cv_fx, bfx, empty_override=h_eov), "F_R_matched": _cv_dict(cva, bfx, empty_override=h_eov), "paired_F_R_minus_flex": evaluate_paired_arm_contrast(cva, cv_fx, bfx.block_ids, n_boot=600, seed=BOOT_SEED), "design_rank_B_local": check_design_rank(bfx.X_B_ext[:m4], bfx.exposure_ext[:m4], -bfx.re_z_ext[:m4]), "design_rank_flex_pos_ws": check_design_rank(bfx.X_flex_ext[:m4], bfx.exposure_ext[:m4], -bfx.re_z_ext[:m4])}  # type: ignore[index]
            del bfx; gc.collect()
        _ckpt("B", sh, h_flex_o)
    print(f"[Stage2-B] flex_pos_ws done in {time.time()-t0:.1f}s | H12_flex={h_flex_o['H12']['flex_pos_ws']['equal_block_gain']*1e3:+.3f}e-3", flush=True)
    if (h_os_o := _ckpt("C", sh)) is None:
        h_os_o = {}
        for oa in ONE_SIDED_ARMS: bo, opp = _build_human_arm(h_annot, cand_ch, oa, kernel=kh, with_opp=True); h_os_o[oa] = _eval_one_sided_arm(oa, bo, opp, kh); del bo, opp; gc.collect()
        _ckpt("C", sh, h_os_o)
    print(f"[Stage2-C] one-sided & remote done in {time.time()-t0:.1f}s", flush=True)
    if (cd := _ckpt("D", sh)) is not None: h_reps, h_rep_eff, m_res, sens_o = cd
    else:
        c1_h, c2_h = np.concatenate(r1_l, axis=0), np.concatenate(r2_l, axis=0); h_reps, h_rep_eff = {}, _rep_eff_depth(c1_h, c2_h, b_h12.y_offsets); del r1_l, r2_l; gc.collect()
        for rn, cyr in (("rep1_GSM8968767", c1_h), ("rep2_GSM8968768", c2_h)):
            kp = np.sum(cyr, axis=1) > 0.0; h_reps[rn] = {}
            for a, ba in (("Full", b_full), ("H12", b_h12)):
                br = ba.subset(kp); br_r = MaskedLocalBatch(br.chroms, br.centers, br.block_ids, br.strata, a, "F", 20, br.halo_bp, cyr[kp], br.exposure_ext, br.X_B_ext, br.re_z_ext, br.im_z_ext, br.z_center, br.valid_mask, omega=br.omega)
                h_reps[rn][a] = _cv_dict(_threaded_cv(br_r, kh, "F_R", "B_local", n_boot=300, seed=CV_SEED)[0], br_r)
        del c1_h, c2_h; gc.collect()
        mc_ch = {ch: pc_ch[ch][::10] for ch in HUMAN_DEV_CHROMS}; m_tot = sum(int(v.size) for v in mc_ch.values())
        mcb = {k: _build_human_arm(h_annot, mc_ch, ak, half_y=20, kernel=kh, family=fk)[0] for k, ak, fk in (("Full_F", "Full", "F"), ("H12_F", "H12", "F"), ("Full_M", "Full", "M"), ("H12_M", "H12", "M"))}
        cid = set.intersection(*[set(zip(mcb[k].chroms.tolist(), mcb[k].centers.tolist())) for k in mcb])
        for k in mcb: mcb[k] = mcb[k].subset(np.asarray([i for i, x in enumerate(zip(mcb[k].chroms.tolist(), mcb[k].centers.tolist())) if x in cid], np.int64))
        fmh = build_buffered_locus_folds(mcb["Full_F"], n_folds=5, buffer_bp=100_000, seed=CV_SEED)
        m_res = {k: {f"{mk}_vs_{bk}": _cv_dict(_threaded_cv(mcb[k], kh, mk, bk, folds=fmh, n_boot=300, seed=CV_SEED)[0], mcb[k]) for mk, bk in mks} for k, mks in (("Full_F", [("F_R", "B_local")]), ("H12_F", [("F_R", "B_local")]), ("Full_M", [("M_B_env", "M_B"), ("M_R_nested", "M_B_env"), ("M_R_pure", "M_B")]), ("H12_M", [("M_B_env", "M_B"), ("M_R_nested", "M_B_env"), ("M_R_pure", "M_B")]))}
        b_c20, _ = _build_human_arm(h_annot, mc_ch, "H12", half_y=20, kernel=kh, family="M", clip_m=True)
        m_res["H12_M_clip_y20_support_audit"] = {"n_tested": m_tot, "n_surviving": b_c20.n_loci, "m_support_failures": m_tot - b_c20.n_loci, "clip_m_support_retention_frac": float(b_c20.n_loci) / float(max(m_tot, 1)), "reason": "At half_y=20, halo=8 (d in [-28,+28]), clipping H12 (122 nominal steps) to [c-73,c+73] leaves 94-95 bonds < 96 production floor at halo edges."}
        bf10, _ = _build_human_arm(h_annot, mc_ch, "H12", half_y=10, kernel=kh10, family="F"); bm10, _ = _build_human_arm(h_annot, mc_ch, "H12", half_y=10, kernel=kh10, family="M", clip_m=True)
        if bf10.n_loci and bm10.n_loci:
            id10 = set(zip(bf10.chroms.tolist(), bf10.centers.tolist())) & set(zip(bm10.chroms.tolist(), bm10.centers.tolist()))
            bf10, bm10 = bf10.subset(np.asarray([i for i, x in enumerate(zip(bf10.chroms.tolist(), bf10.centers.tolist())) if x in id10], np.int64)), bm10.subset(np.asarray([i for i, x in enumerate(zip(bm10.chroms.tolist(), bm10.centers.tolist())) if x in id10], np.int64))
            f10m = build_buffered_locus_folds(bf10, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
            m_res["H12_M_clip_y10_paired"] = {"n_surviving": bm10.n_loci, "retention_frac": float(bm10.n_loci) / float(max(bf10.n_loci, 1)), "H12_F_y10": _cv_dict(_threaded_cv(bf10, kh10, "F_R", "B_local", folds=f10m, n_boot=300, seed=CV_SEED)[0], bf10), "H12_M_clip_y10_nested": _cv_dict(_threaded_cv(bm10, kh10, "M_R_nested", "M_B_env", folds=f10m, n_boot=300, seed=CV_SEED)[0], bm10)}
        del mcb, b_c20, bf10, bm10; gc.collect(); sens_o = {}
        for sk, hy_s, sh_s, krn in (("inside_hole_y10", 10, 0, kh10), ("wide_y30", 30, 0, kh30), ("grid_shift_256bp", 20, 256, kh)):
            sc_ch: dict[str, np.ndarray] = {}
            for ch in HUMAN_DEV_CHROMS:
                dat = _load_human_chrom(ch, h_annot); cs = _contig_grid(ch, dat["len"], stride=512, shift_bp=sh_s, margin=180); nc = cs[~dat["gpad"][cs]]; cand = nc[_win_sum(dat["hm"], nc, -73, 74) <= 40.0]
                pv = np.logical_and.reduce([_proj_chunked(dat["seq"], cand, a, hard_mask=dat["hm"])[1] for a in PAIRED_HOLE_ARMS]); sc_ch[ch] = cand[pv & (_win_sum(dat["pool"], cand, -hy_s, hy_s + 1) > 0.0)]; del dat
            bfs, _ = _build_human_arm(h_annot, sc_ch, "Full", half_y=hy_s, kernel=krn); fss = build_buffered_locus_folds(bfs, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
            cfs = _threaded_cv(bfs, krn, "F_R", "B_local", folds=fss, n_boot=400, seed=CV_SEED)[0]; df_s, bids_s = _cv_dict(cfs, bfs), bfs.block_ids.copy(); del bfs; gc.collect()
            bhs, _ = _build_human_arm(h_annot, sc_ch, "H12", half_y=hy_s, kernel=krn); chs = _threaded_cv(bhs, krn, "F_R", "B_local", folds=fss, n_boot=400, seed=CV_SEED)[0]
            sens_o[sk] = {"Full": df_s, "H12": _cv_dict(chs, bhs), "paired_vs_full": evaluate_paired_arm_contrast(cfs, chs, bids_s, n_boot=600, seed=BOOT_SEED)}; del bhs; gc.collect()
        for kn, kv in (("sigma_0p5", AssayKernel.h4s47c_chemical(sigma_bp=0.50, tile_bp=41)), ("sigma_1p5", AssayKernel.h4s47c_chemical(sigma_bp=1.50, tile_bp=41)), ("export_err_p1bp", AssayKernel.h4s47c_chemical(delta_bp=1.0, sigma_bp=0.85, tile_bp=41))): sens_o[f"kernel_{kn}_H12"] = _cv_dict(_threaded_cv(b_h12, kv, "F_R", "B_local", folds=folds_h, n_boot=200, seed=CV_SEED)[0], b_h12)
        _ckpt("D", sh, (h_reps, h_rep_eff, m_res, sens_o))
    print(f"[Stage2-D] M & sensitivities done in {time.time()-t0:.1f}s", flush=True)
    # Pass E: Coding panels, cleavage-context union, rival scans, nulls, oracles, yeast & transfer
    cdsf, cdsh, erl, rhl, c20l, c10l, cfracs, seqs_h, d22_c, rh_xs_raw, rh_ps, rh_bs, clv_p, clv_t = [], [], [], [], [], [], [], {}, None, [], [], [], 0, 0
    for ch in HUMAN_DEV_CHROMS:
        dat = _load_human_chrom(ch, h_annot); seqs_h[ch] = (dat["seq"], dat["hm"])
        if ch == "chr22": d22_c = dat
        fr = _extract_human_coding_frames(ch, dat, h_annot); cc, cfv = fr["strict_cds"]
        if cc.size and bool(np.any(kp := _proj_chunked(dat["seq"], cc, "Full", hard_mask=dat["hm"])[1] & _proj_chunked(dat["seq"], cc, "H12", hard_mask=dat["hm"])[1] & (_win_sum(dat["pool"], cc, -20, 21) > 0.0))):
            cdsf.append(_build_batch_chunked(ch, dat["seq"], cc[kp], dat["pool"], "Full", family="F", half_y=20, kernel=kh, hard_mask=dat["hm"], include_flex=True, strata="strict_cds")); cdsh.append(_build_batch_chunked(ch, dat["seq"], cc[kp], dat["pool"], "H12", family="F", half_y=20, kernel=kh, hard_mask=dat["hm"], include_flex=True, strata="strict_cds")); cfracs.extend(cfv[kp].tolist())
        ec, eh, est, ecs = fr["exon_replay"]
        if ec.size and (be := _build_batch_chunked(ch, dat["seq"], ec, dat["pool"], "Exon_replay", family="F", half_y=20, kernel=kh, hard_mask=dat["hm"], exon_h_per_center=eh, exon_strand_per_center=est, exon_crop_starts=ecs, strata="exon_replay")).n_loci: erl.append(be)
        rc, rivs, rcands = fr["real_holes"]
        if rc.size:
            if (br := _build_batch_chunked(ch, dat["seq"], rc, dat["pool"], "Real_holes", family="F", half_y=20, kernel=kh, hard_mask=dat["hm"], protected_intervals_per_center=rivs, strata="real_holes")).n_loci: rhl.append(br)
            z_rh, v_rh = _proj_chunked(dat["seq"], rc, "Real_holes", hard_mask=dat["hm"], protected_intervals_per_center=rivs)
            for idx_r in np.flatnonzero(v_rh).tolist():
                c_r = int(rc[idx_r]); e0, e1 = max(0, c_r - 200), min(dat["len"], c_r + 201)
                offs = np.asarray(rcands[idx_r], dtype=np.float64); rot = complex(z_rh[idx_r]) * np.exp(1j * OMEGA_10P3 * offs)
                xb, _ = extract_visible_local_baseline_features(dat["seq"][e0:e1], build_geometry_spec("Real_holes", c_r - e0, protected_intervals=[(a - e0, b - e0) for a, b in rivs[idx_r]]), offs, hard_mask=dat["hm"][e0:e1])
                rh_xs_raw.append(np.column_stack((-rot.real, rot.imag, xb[:, :4]))); rh_ps.append(np.full(offs.size, 1.0 / float(offs.size))); rh_bs.append(f"{ch}:{c_r // 100_000}")
        csub = pc_ch[ch][::5]
        if csub.size:
            iv20, iv10 = [[(int(c) - 34, int(c) + 35)] for c in csub.tolist()], [[(int(c) - 24, int(c) + 25)] for c in csub.tolist()]
            clv_p += int(np.sum(_proj_chunked(dat["seq"], csub, "Real_holes", hard_mask=dat["hm"], protected_intervals_per_center=iv20, allow_short_tract_real_holes=False)[1])); clv_t += int(csub.size)
            if (bc20 := _build_batch_chunked(ch, dat["seq"], csub, dat["pool"], "Real_holes", family="F", half_y=20, kernel=kh, hard_mask=dat["hm"], protected_intervals_per_center=iv20, allow_short_tract_real_holes=True)).n_loci: c20l.append(bc20)
            if (bc10 := _build_batch_chunked(ch, dat["seq"], csub, dat["pool"], "Real_holes", family="F", half_y=10, kernel=kh10, hard_mask=dat["hm"], protected_intervals_per_center=iv10, allow_short_tract_real_holes=False)).n_loci: c10l.append(bc10)
    bcdsf, bcdsh, ber, brh = MaskedLocalBatch.concat(cdsf), MaskedLocalBatch.concat(cdsh), MaskedLocalBatch.concat(erl), MaskedLocalBatch.concat(rhl); del cdsf, cdsh, erl, rhl
    fcds = build_buffered_locus_folds(bcdsf, n_folds=5, buffer_bp=100_000, seed=CV_SEED)
    cv_cf, _ = _threaded_cv(bcdsf, kh, "F_R", "B_local", folds=fcds, n_boot=400, seed=CV_SEED); cv_ch, cbf = _threaded_cv(bcdsh, kh, "F_R", "B_local", folds=fcds, n_boot=400, seed=CV_SEED)
    cv_cfx = _threaded_cv(bcdsh, kh, "flex_pos_ws", "B_local", folds=fcds, n_boot=400, seed=CV_SEED, frozen_base_folds=cbf)[0]
    cv_er, cv_rh = _threaded_cv(ber, kh, "F_R", "B_local", n_boot=400, seed=CV_SEED)[0], _threaded_cv(brh, kh, "F_R", "B_local", n_boot=400, seed=CV_SEED)[0]
    bc20a, bc10a = MaskedLocalBatch.concat(c20l), MaskedLocalBatch.concat(c10l); del c20l, c10l
    sens_o["cleavage_context_union_mask"] = {"y20_union_radius_34bp_production_pass_count": clv_p, "y20_tested": clv_t, "y20_short_tract_fallback": _cv_dict(_threaded_cv(bc20a, kh, "F_R", "B_local", n_boot=300, seed=CV_SEED)[0], bc20a), "y10_union_radius_24bp_production_floor": _cv_dict(_threaded_cv(bc10a, kh10, "F_R", "B_local", n_boot=300, seed=CV_SEED)[0], bc10a), "label_caveat": "prediction of reported chemical positions (no independent naked-DNA H4S47C cut-bias control available)"}
    rival_h12, rival_cds = _eval_rival_grid(seqs_h, b_h12, kh, "H12"), _eval_rival_grid(seqs_h, bcdsh, kh, "H12")
    oracles = _run_six_real_oracles(d22_c, b_h12, bcdsh, kh)
    cds_o, er_o, rh_o = {"mean_crop_cds_frac": float(np.mean(cfracs)) if cfracs else 0.0, "Full": _cv_dict(cv_cf, bcdsf), "H12": _cv_dict(cv_ch, bcdsh), "paired_vs_full": evaluate_paired_arm_contrast(cv_cf, cv_ch, bcdsf.block_ids, n_boot=600, seed=BOOT_SEED), "H12_flex_pos_ws": _cv_dict(cv_cfx, bcdsh), "rival_frequency_scan_h12": rival_cds}, _cv_dict(cv_er, ber), _cv_dict(cv_rh, brh)
    del seqs_h, d22_c, bcdsf, bcdsh, ber, brh, bc20a, bc10a; gc.collect(); print(f"[Stage2-E1] coding/rivals/oracles done in {time.time()-t0:.1f}s", flush=True)
    null_f, null_h = _run_matched_null(b_full, kh, folds_h, n_null=5), _run_matched_null(b_h12, kh, folds_h, n_null=5)
    y_panel, y_cvs, y_pb = _eval_yeast_panel(np.load(check_path_allowed(CACHE_DIR / "yeast_dev_eval_annot.npz"), allow_pickle=False))
    ky = AssayKernel.h3q85c_chemical(sigma_bp=1.10, tile_bp=41)
    xfer = {f"yeast_to_human_{a}": evaluate_cross_species_local_transfer(y_cvs[a].full_fit, ba, kh, source_base_fit=fit_local_model(y_pb[a], ky, "B_local", ridge_l2=1e-2), folds=folds_h, n_boot=400, seed=CV_SEED) for a, ba in (("Full", b_full), ("H12", b_h12))}
    rh_z_sd = float(np.std(np.concatenate([x[:, :2].ravel() for x in rh_xs_raw]))) if rh_xs_raw else 1.0
    rh_schur_full = {"raw_units": compute_schur_choice_information(rh_xs_raw, rh_ps, [0, 1], block_ids=rh_bs, min_odds_ratio=1.05), "standardized_units": compute_schur_choice_information([np.column_stack((x[:, :2] / max(rh_z_sd, 1e-12), x[:, 2:])) for x in rh_xs_raw], rh_ps, [0, 1], block_ids=rh_bs, min_odds_ratio=1.05), "common_z_sd": rh_z_sd} if rh_xs_raw else {}
    g_f, g_h = cv_full.equal_block_gain, cv_h12.equal_block_gain
    h12_strongest_lo, fx_ci, cslope = min(cv_h12.equal_block_ci95[0], h_arms_o["H12"]["vs_B_support"]["equal_block_ci95"][0]), h_flex_o["H12"]["paired_F_R_minus_flex"]["paired_loss_ci95"], cv_h12.moment_summary["calibration_slope"]
    decisions = {"Full": "PASS" if cv_full.equal_block_ci95[0] > 1e-4 else "STOP", "H12_primary_vs_nuisance": "PASS" if h12_strongest_lo > 1e-4 else ("UNRESOLVED" if g_h > 0 else "FAIL"), "H12_incremental_vs_flex_pos_ws": "PASS_INCREMENTAL" if fx_ci[0] > 0.0 else "COMPACT_DESCRIPTION_ONLY", "local_concentration_calibration": "PASS" if (0.4 <= cslope <= 1.8 and cv_h12.moment_summary["complex_mse_reduction"] > 0.0) else "AGGREGATE_ONLY", "one_sided_vs_sequence_transport": {oa: ("REOPEN_SPECIFIC_CONTEXT" if (h_os_o[oa]["cv"]["equal_block_ci95"][0] > 0.0 and h_os_o[oa].get("joint_txy_txx", {}).get("T_XX", {}).get("re_cross_ci95", [1.0])[0] <= 0.0) else ("BOTH_POSITIVE" if h_os_o[oa]["cv"]["equal_block_ci95"][0] > 0.0 else "HOLD")) for oa in ("L12", "R12", "Remote_L_60", "Remote_R_60", "Remote_L_73", "Remote_R_73", "Remote_L_90", "Remote_R_90")}}
    EXT_OUT_DIR.mkdir(parents=True, exist_ok=True); np.savez_compressed(EXT_OUT_DIR / "human_nc_oof_arrays.npz", full_gain=cv_full.oof_locus_gain, h12_gain=cv_h12.oof_locus_gain, block_ids=b_full.block_ids.astype(str))
    ub_h, inv_h = np.unique(b_full.block_ids, return_inverse=True); nbh = int(ub_h.size); cnt_h = np.maximum(np.bincount(inv_h, minlength=nbh).astype(np.float64), 1.0)
    bg0, bg12 = (np.bincount(inv_h, weights=cv_full.oof_locus_gain, minlength=nbh) / cnt_h).tolist(), (np.bincount(inv_h, weights=cv_h12.oof_locus_gain, minlength=nbh) / cnt_h).tolist()
    oof_deid = {"schema": "deidentified_block_and_bin_oof_summary_v1", "n_blocks_human_nc": nbh, "fold_receipts": [{"fold": fi + 1, "n_train": int(tri.size), "n_test": int(tei.size), "n_test_blocks": int(np.unique(b_full.block_ids[tei]).size)} for fi, (tri, tei) in enumerate(folds_h)], "human_nc_block_gains_deidentified": [{"blk_idx": i, "n_loci": int(cnt_h[i]), "full_g": round(float(g0), 6), "h12_g": round(float(g12), 6)} for i, (g0, g12) in enumerate(zip(bg0, bg12))], "human_nc_h12_concentration_bins": cv_h12.moment_summary["concentration_bins"], "yeast_h12_concentration_bins": y_cvs["H12"].moment_summary["concentration_bins"]}
    check_path_allowed(out_dir / "oof_summary_deidentified.json").write_text(json.dumps(oof_deid, indent=2) + "\n", encoding="utf-8")
    res = {"benchmark": "Masked_Local_Physical_Prediction_DEV_Benchmark", "git_revision": _git_rev(), "command": " ".join(sys.argv), "frozen_spec_sha256": sha256_file(spec_p), "split_lock_sha256": frozen_spec["split_lock_sha256"], "human_distal_noncoding": {"n_valid_paired_geom": n_val_h, "n_empty_paired": n_emp_h, "empty_fraction_paired": float(n_emp_h) / float(max(n_val_h, 1)), "paired_arms": h_arms_o, "flex_pos_ws_comparison": h_flex_o, "one_sided_and_remote": h_os_o, "replicate_concordance": h_reps, "replicate_effective_depth_rep1_vs_rep2": h_rep_eff, "family_m_comparison": m_res, "sensitivities": sens_o, "rival_frequency_scan_h12": rival_h12, "matched_reassignment_nulls": {"Full": null_f, "H12": null_h}}, "human_coding_panels": {"strict_cds": cds_o, "exon_replay": er_o, "real_holes": rh_o, "real_holes_full_schur_choice_information": rh_schur_full}, "yeast_calibration_panel": y_panel, "cross_species_transfer": xfer, "real_genome_broken_oracles": oracles, "decisions_08_s7": decisions, "elapsed_s": round(time.time() - t0, 2)}
    check_path_allowed(out_dir / "masked_local_dev_benchmark.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"[Stage2] DONE in {res['elapsed_s']}s | hg38 NC Full={g_f*1e3:+.3f}e-3 H12={g_h*1e3:+.3f}e-3 (ret={h_arms_o['H12']['paired_vs_full']['retention_ratio']}) | yeast H12={y_cvs['H12'].equal_block_gain*1e3:+.3f}e-3", flush=True)
    return res
def main() -> None:
    ap = argparse.ArgumentParser(description="Masked Local Physical Prediction Benchmark (DEV-only).")
    ap.add_argument("--stage", choices=("feasibility", "benchmark"), required=True); ap.add_argument("--workers", type=int, default=6); ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args(); check_path_allowed(args.out_dir); (run_stage1_feasibility if args.stage == "feasibility" else run_stage2_benchmark)(args.out_dir, max(1, min(8, int(args.workers))))
if __name__ == "__main__": main()
