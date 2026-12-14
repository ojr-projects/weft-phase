#!/usr/bin/env python3
"""Frozen Pre-Registered Runner for Corduroy Endpoints 1-4 + Exploratory E (Steer 70a,b).

STRICT SPLIT GUARD:
- Very first statement in `main()` enforces `splits/CORDUROY_DEV_LOCK.json` via
  `enforce_corduroy_split_lock(args.split, caller_path=Path(__file__))`.
- All `.npz` / `.tsv.gz` split loads route through `guarded_np_load` / `guarded_gzip_open`
  or split-guarded `data_loaders`.
- Every chromosome/GTF/BED parser loop checks `is_vault_final("human", c) or c not in target_set`
  as its VERY FIRST statement.
- NEVER accesses `VAULT_FINAL`.
"""
from __future__ import annotations

import argparse
import gc
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2, rankdata, spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import DEV_CHROMS, VAL_DEV_CHROMS, is_vault_final
from data_loaders import (
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)
from investigations.corduroy_guard import (
    enforce_corduroy_split_lock,
    guarded_gzip_open,
    guarded_np_load,
)

DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
STAGE2B_CACHE = Path("/home/oliver/data/weft_phase_ext/stage2b_dev_cache")
RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"


def _read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def _split_chroms_tuple(split: str) -> tuple[str, ...]:
    if split == "DEV":
        return tuple(sorted(DEV_CHROMS["human"]))
    if split == "VAL_DEV":
        return tuple(sorted(VAL_DEV_CHROMS["human"]))
    raise PermissionError(f"REFUSED: split={split!r} is disallowed in corduroy_valdev_runner.py")


def _load_staged_tsv_split(
    path: Path,
    split: str,
    target_chroms: tuple[str, ...],
    caller: Path,
) -> dict[str, np.ndarray]:
    target_set = set(target_chroms)
    by_c: dict[str, list[int]] = {c: [] for c in target_chroms}
    with guarded_gzip_open(path, split, mode="rt", caller_path=caller, encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if is_vault_final("human", c) or c not in target_set:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in target_chroms}


def _load_encode_summits_split(path: Path, target_chroms: tuple[str, ...]) -> dict[str, np.ndarray]:
    target_set = set(target_chroms)
    by_c: dict[str, list[int]] = {c: [] for c in target_chroms}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if is_vault_final("human", c) or c not in target_set:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[1]) + int(p[9]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in target_chroms}


def _load_gencode_features_and_genebody(
    target_chroms: tuple[str, ...],
    win501: dict[str, np.ndarray],
) -> tuple[dict[str, set[int]], dict[str, set[int]], dict[int, dict[str, np.ndarray]]]:
    """Load 10-kb TSS/exon bins and strand-specific elongating gene-body win501 masks for `target_chroms`."""
    target_set = set(target_chroms)
    tss_bins: dict[str, set[int]] = {c: set() for c in target_chroms}
    exon_bins: dict[str, set[int]] = {c: set() for c in target_chroms}
    gb_masks = {
        1: {c: np.zeros(win501[c].size, dtype=bool) for c in target_chroms},
        -1: {c: np.zeros(win501[c].size, dtype=bool) for c in target_chroms},
    }
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0]
            if is_vault_final("human", c) or c not in target_set:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0, e0 = int(p[3]) - 1, int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            if feat == "transcript":
                pos = s0 if st > 0 else e0
                blk = pos // 10_000
                tss_bins[c].add(blk)
                tss_bins[c].add(max(0, blk - 1))
                tss_bins[c].add(blk + 1)
                lo = max(s0 + 500, pos + 1000) if st > 0 else (s0 + 500)
                hi = (e0 - 500) if st > 0 else min(e0 - 500, pos - 1000)
                if hi >= lo:
                    lo_c = max(252, lo)
                    hi_c = min(len(gb_masks[st][c]) - 253, hi)
                    if hi_c >= lo_c:
                        gb_masks[st][c][lo_c : hi_c + 1] = True
            else:
                for b in range(s0 // 10_000, e0 // 10_000 + 1):
                    exon_bins[c].add(b)
    for st in (1, -1):
        for c in target_chroms:
            gb_masks[st][c] &= win501[c]
    return tss_bins, exon_bins, gb_masks


def _proj_and_se_on_ref_angle(dec: dict, ref_phi_deg: float) -> tuple[float | None, float | None, int]:
    mbs = dec.get("macro_blocks", [])
    n_m = int(dec.get("n_matched_pairs", 0))
    if len(mbs) < 2 or n_m < 10:
        return None, None, n_m
    th = np.deg2rad(ref_phi_deg)
    ux, uy = np.cos(th), np.sin(th)
    w = np.asarray([m["n_eff"] for m in mbs], dtype=np.float64)
    vals = np.asarray([ux * m["z_rot_re"] + uy * m["z_rot_im"] for m in mbs], dtype=np.float64)
    w_tot = float(w.sum())
    if w_tot <= 0.0:
        return None, None, 0
    mu = float(np.sum(w * vals) / w_tot)
    se = float(np.sqrt(np.sum((w * (vals - mu)) ** 2) / (w_tot * w_tot)))
    return mu, max(se, 1e-12), n_m


def _dersimonian_laird(ests: np.ndarray, ses: np.ndarray) -> tuple[float, float, float]:
    k = int(ests.size)
    if k < 2:
        return 0.0, 0.0, 1.0
    vi = np.maximum(ses ** 2, 1e-18)
    wi = 1.0 / vi
    w_s = float(wi.sum())
    mu = float(np.sum(wi * ests) / w_s)
    q = float(np.sum(wi * (ests - mu) ** 2))
    df = k - 1.0
    c_den = max(w_s - float(np.sum(wi ** 2)) / w_s, 1e-18)
    tau2 = max(0.0, (q - df) / c_den)
    i2 = max(0.0, 100.0 * (q - df) / max(q, 1e-18)) if q > df else 0.0
    p_q = float(chi2.sf(q, df))
    return tau2, i2, p_q


def compute_global_donor_tau2_dl(
    idx: corduroy.TranslationalIndex,
    s17_p: dict[str, np.ndarray],
    s17_g: dict[str, np.ndarray],
    ref_phi_deg: float,
    chroms: tuple[str, ...],
    n_boot: int = 1000,
    seed: int = 20262003,
) -> dict:
    """Global DerSimonian-Laird tau^2 + donor bootstrap 95% CI on pooled SBS17b coherence axis (Steer 69c)."""
    donor_ids = sorted({int(d) for c in chroms for d in np.unique(s17_g[c]).tolist() if d >= 0})
    ests, ses, kept_ids = [], [], []
    for dv_id in donor_ids:
        dp = {c: s17_p[c][s17_g[c] == dv_id] for c in chroms}
        dd = idx.decompose(
            dp,
            mask_radius=6,
            thin_bp=200,
            k_twins=8,
            n_perm=49,
            n_perm_spatial=49,
            include_macro_blocks=True,
            seed=42,
        )
        mu_i, se_i, _n_i = _proj_and_se_on_ref_angle(dd, ref_phi_deg)
        if mu_i is not None and se_i is not None:
            ests.append(mu_i)
            ses.append(se_i)
            kept_ids.append(dv_id)
    ea = np.asarray(ests, dtype=np.float64)
    sa = np.asarray(ses, dtype=np.float64)
    tau2_obs, i2_dl, p_dl = _dersimonian_laird(ea, sa)
    rng = np.random.default_rng(seed)
    boots = []
    if ea.size >= 3:
        for _ in range(n_boot):
            pk = rng.integers(0, ea.size, size=ea.size)
            t2_b, _, _ = _dersimonian_laird(ea[pk], sa[pk])
            boots.append(t2_b)
    ci95 = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))] if boots else [0.0, 0.0]
    return {
        "estimator": "1D DerSimonian-Laird tau^2 on per-donor macro-block C_rot projected onto global coh_phi_deg",
        "inclusion_rule": "donor id >= 0 with n_matched_pairs >= 10 AND len(macro_blocks) >= 2",
        "ref_phi_deg": float(ref_phi_deg),
        "n_donors_total": len(donor_ids),
        "n_donors_valid_dl": int(ea.size),
        "n_boot": int(n_boot),
        "boot_seed": int(seed),
        "tau2_dl": float(tau2_obs),
        "tau2_dl_ci95": ci95,
        "i2_dl_pct": float(i2_dl),
        "p_dl_chi2": float(p_dl),
    }


def circular_shift_compartments(
    dec_chem: dict,
    dec_mnase: dict,
    seq_lens: dict[str, int],
    gc_by_blk: dict[tuple[str, int], float],
    tss_bins: dict[str, set[int]],
    exon_bins: dict[str, set[int]],
    ctcf_bins: dict[str, set[int]],
    chroms: tuple[str, ...],
    n_shifts: int = 999,
    n_boot_5mb: int = 500,
    seed: int = 20262004,
) -> dict:
    """Circular >=5Mb chromosome-shift & 5-Mb block-bootstrap test for rho_chem - rho_mnase (Endpoint 4)."""
    rng = np.random.default_rng(seed)
    nb_by_c = {c: seq_lens[c] // 10_000 for c in chroms}
    offsets: dict[str, int] = {}
    tot_bins = 0
    for c in chroms:
        offsets[c] = tot_bins
        tot_bins += nb_by_c[c]

    def build_vec(blocks: list[dict]) -> tuple[np.ndarray, np.ndarray]:
        vals = np.zeros(tot_bins, dtype=np.float64)
        mask = np.zeros(tot_bins, dtype=bool)
        for b in blocks:
            c = b["chrom"]
            if c not in offsets:
                continue
            bi = b["block_start_bp"] // 10_000
            if 0 <= bi < nb_by_c[c]:
                vals[offsets[c] + bi] = b["c_rot"]
                mask[offsets[c] + bi] = True
        return vals, mask

    yc, mc = build_vec(dec_chem["macro_blocks"])
    ym, mm = build_vec(dec_mnase["macro_blocks"])
    shared = mc & mm
    idx_s = np.flatnonzero(shared)

    f_tss = np.zeros(tot_bins, dtype=np.float64)
    f_exon = np.zeros(tot_bins, dtype=np.float64)
    f_ctcf = np.zeros(tot_bins, dtype=np.float64)
    f_gc = np.zeros(tot_bins, dtype=np.float64)
    mb5_id = np.zeros(tot_bins, dtype=np.int64)
    for ci, c in enumerate(chroms):
        o = offsets[c]
        nb = nb_by_c[c]
        for bi in range(nb):
            g = o + bi
            mb5_id[g] = ci * 1000 + (bi // 500)
            f_gc[g] = gc_by_blk.get((c, bi * 10_000), 0.41)
            if bi in tss_bins[c]:
                f_tss[g] = 1.0
            if bi in exon_bins[c]:
                f_exon[g] = 1.0
            if bi in ctcf_bins[c]:
                f_ctcf[g] = 1.0
    feats = {"block_gc": f_gc, "near_tss": f_tss, "exonic": f_exon, "ctcf_bound": f_ctcf}

    def fast_spearman_preranked(x_vals: np.ndarray, ry_centered: np.ndarray, ry_norm: float, is_binary: bool) -> float:
        rx = x_vals if is_binary else rankdata(x_vals, method="average")
        rx_c = rx - rx.mean()
        den = float(np.sqrt(np.sum(rx_c * rx_c)) * ry_norm)
        return float(np.sum(rx_c * ry_centered) / den) if den > 1e-12 else 0.0

    u_mb5 = np.unique(mb5_id[idx_s])
    chunk_bins = [idx_s[mb5_id[idx_s] == u] for u in u_mb5]
    n_c5 = len(chunk_bins)

    yc_s, ym_s = yc[idx_s], ym[idx_s]
    ry_c = rankdata(yc_s, method="average")
    ry_c -= ry_c.mean()
    ry_c_norm = float(np.sqrt(np.sum(ry_c * ry_c)))
    ry_m = rankdata(ym_s, method="average")
    ry_m -= ry_m.mean()
    ry_m_norm = float(np.sqrt(np.sum(ry_m * ry_m)))

    c_slices = []
    for c in chroms:
        o = offsets[c]
        nb = nb_by_c[c]
        loc_pos = np.flatnonzero(shared[o : o + nb])
        if nb > 1000 and loc_pos.size > 0:
            c_slices.append((o, nb, loc_pos))

    res = {}
    for fname, f_full in feats.items():
        x_s = f_full[idx_s]
        is_bin = fname != "block_gc"
        rc = float(spearmanr(x_s, yc_s)[0])
        rm = float(spearmanr(x_s, ym_s)[0])
        obs_diff = rc - rm

        ge_c, ge_m, ge_d = 0, 0, 0
        for _ in range(n_shifts):
            x_sh_parts = []
            for o, nb, loc_pos in c_slices:
                sh = int(rng.integers(500, nb - 500))
                shifted_idx = o + ((loc_pos + sh) % nb)
                x_sh_parts.append(f_full[shifted_idx])
            x_sh = np.concatenate(x_sh_parts)
            rc_s = fast_spearman_preranked(x_sh, ry_c, ry_c_norm, is_bin)
            rm_s = fast_spearman_preranked(x_sh, ry_m, ry_m_norm, is_bin)
            if abs(rc_s) >= abs(rc) - 1e-12:
                ge_c += 1
            if abs(rm_s) >= abs(rm) - 1e-12:
                ge_m += 1
            if abs(rc_s - rm_s) >= abs(obs_diff) - 1e-12:
                ge_d += 1

        b_rc = np.empty(n_boot_5mb, dtype=np.float64)
        b_rm = np.empty(n_boot_5mb, dtype=np.float64)
        b_diff = np.empty(n_boot_5mb, dtype=np.float64)
        for bi in range(n_boot_5mb):
            picks = rng.integers(0, n_c5, size=n_c5)
            ix_b = np.concatenate([chunk_bins[p] for p in picks])
            xb, ycb, ymb = f_full[ix_b], yc[ix_b], ym[ix_b]
            r1 = float(spearmanr(xb, ycb)[0])
            r2 = float(spearmanr(xb, ymb)[0])
            b_rc[bi] = 0.0 if np.isnan(r1) else r1
            b_rm[bi] = 0.0 if np.isnan(r2) else r2
            b_diff[bi] = b_rc[bi] - b_rm[bi]

        res[fname] = {
            "n_shared_10kb_blocks": int(idx_s.size),
            "n_5mb_clusters": int(n_c5),
            "rho_chem": rc,
            "rho_chem_ci95": [float(np.percentile(b_rc, 2.5)), float(np.percentile(b_rc, 97.5))],
            "rho_mnase": rm,
            "rho_mnase_ci95": [float(np.percentile(b_rm, 2.5)), float(np.percentile(b_rm, 97.5))],
            "rho_diff_chem_minus_mnase": obs_diff,
            "rho_diff_ci95_5mb_boot": [float(np.percentile(b_diff, 2.5)), float(np.percentile(b_diff, 97.5))],
            "p_circ_shift_chem": float((1 + ge_c) / (n_shifts + 1)),
            "p_circ_shift_mnase": float((1 + ge_m) / (n_shifts + 1)),
            "p_circ_shift_diff": float((1 + ge_d) / (n_shifts + 1)),
        }
    return res


def _sample_tx_ctrl(
    pro_p: dict[str, np.ndarray],
    pro_s: dict[str, np.ndarray],
    gb_masks: dict[int, dict[str, np.ndarray]],
    chroms: tuple[str, ...],
    rng: np.random.Generator,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    out_p, out_s = {}, {}
    for c in chroms:
        sa = pro_s[c]
        ps_parts, ss_parts = [], []
        for st in (1, -1):
            k = int(np.count_nonzero(sa == st))
            if k <= 0:
                continue
            cand = np.flatnonzero(gb_masks[st][c])
            pk = cand if cand.size <= k else rng.choice(cand, size=k, replace=False)
            ps_parts.append(pk.astype(np.int64))
            ss_parts.append(np.full(pk.size, st, dtype=np.int8))
        if not ps_parts:
            out_p[c] = np.empty(0, dtype=np.int64)
            out_s[c] = np.empty(0, dtype=np.int8)
        else:
            p_cat = np.concatenate(ps_parts)
            s_cat = np.concatenate(ss_parts)
            ord_i = np.argsort(p_cat)
            out_p[c], out_s[c] = p_cat[ord_i], s_cat[ord_i]
    return out_p, out_s


def _outer_phi_15_65(sc: dict) -> float:
    x = np.arange(-200, 201, 5)
    amp = np.asarray(sc["coh_amp"], dtype=np.float64)
    phi = np.asarray(sc["coh_phi_deg"], dtype=np.float64)
    m = (np.abs(x) >= 15) & (np.abs(x) <= 65)
    z = np.mean(amp[m] * np.exp(1j * np.deg2rad(phi[m])))
    return float(np.rad2deg(np.angle(z)))


def main() -> None:
    parser = argparse.ArgumentParser(description="Frozen pre-registered runner for Corduroy Endpoints 1-4 + E.")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV"])
    args = parser.parse_args()

    caller = Path(__file__)
    # VERY FIRST STATEMENT: enforce hard split lock & caller provenance (Steers 66a, 68a-c, 70a)
    lock_info = enforce_corduroy_split_lock(args.split, caller_path=caller)
    t0 = time.time()
    chroms = _split_chroms_tuple(args.split)
    chrom_set = set(chroms)

    print(f"[corduroy_valdev_runner] split={args.split} ({len(chroms)} chroms)", flush=True)
    if "_provenance" in lock_info:
        print(f"  Provenance: {json.dumps(lock_info['_provenance'])}", flush=True)

    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks(args.split)
    del _base_ok
    seq_lens = {c: len(hg38_seqs[c]) for c in chroms}
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}

    gc_by_blk: dict[tuple[str, int], float] = {}
    for c in chroms:
        sb = hg38_seqs[c].encode("ascii")
        nb = len(sb) // 10_000
        for bi in range(nb):
            b0 = bi * 10_000
            sl = sb[b0 : b0 + 10_000]
            gc_by_blk[(c, b0)] = float(sl.count(b"G") + sl.count(b"C")) / 10_000.0
        del sb

    t1_all = load_track1_somatic(args.split, hg38_seqs, win147_ok)
    s17_p, s17_g = t1_all["SBS17b"]
    del t1_all
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", args.split, hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", args.split, hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", args.split, hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", args.split, hg38_seqs, win147_ok)
    del win147_ok
    gc.collect()

    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    dy_tag = "dev" if args.split == "DEV" else "valdev"
    gse29 = _load_staged_tsv_split(
        STAGED_DIR / f"human_gse296340_interphase_{dy_tag}_dyads_shiftm1.tsv.gz",
        args.split, chroms, caller,
    )
    gse36 = _load_staged_tsv_split(
        STAGED_DIR / f"human_gse36979_mnase_{dy_tag}_dyads.tsv.gz",
        args.split, chroms, caller,
    )
    tss_bins, exon_bins, gb_masks = _load_gencode_features_and_genebody(chroms, win501)
    ctcf_peaks = _load_encode_summits_split(CHIP_DIR / "CTCF_ENCFF769AUF.bed.gz", chroms)
    ctcf_bins = {c: {int(p) // 10_000 for p in ctcf_peaks[c]} for c in chroms}

    z_pro = guarded_np_load(STAGE2B_CACHE / f"proseq_gse89230_{args.split.lower()}.npz", args.split, caller_path=caller)
    pro_arms = {}
    for arm in ("PROseq_HS30_Elongating", "PROseq_NHS_Elongating"):
        pd_a, sd_a = {}, {}
        for c in chroms:
            if is_vault_final("human", c) or c not in chrom_set:  # VERY FIRST GUARD
                continue
            pd_a[c] = z_pro[f"{arm}__{c}__p"]
            sd_a[c] = z_pro[f"{arm}__{c}__s"]
        pro_arms[arm] = (pd_a, sd_a)

    # Endpoint 1: PFV_WT - PFV_Naked (mr=6)
    print("\n=== Endpoint 1: PFV_WT - PFV_Naked (mr=6) ===", flush=True)
    ep1_raw = idx.compare_pair(
        pfv_wt, pfv_nak, template=tmpl,
        mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
    )
    ep1_d = ep1_raw["p_coh_cmf_diff"]
    ep1_pass = bool(ep1_d["estimate"] > 0.0 and ep1_d["ci95"][0] > 0.0 and ep1_d["p_two_sided"] <= 0.01)
    print(f"  EP1 diff={ep1_d['estimate']:+.5f} CI95={ep1_d['ci95']} P={ep1_d['p_two_sided']:.4f} PASS={ep1_pass}", flush=True)

    # Endpoint 2: UV_CPD_Cell - UV_CPD_Naked (mr=1)
    print("\n=== Endpoint 2: UV_CPD_Cell - UV_CPD_Naked (mr=1) ===", flush=True)
    ep2_raw = idx.compare_pair(
        uv_cell, uv_nak, template=tmpl,
        mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42,
    )
    ep2_d = ep2_raw["p_coh_cmf_diff"]
    ep2_pass = bool(ep2_d["estimate"] > 0.0 and ep2_d["ci95"][0] > 0.0 and ep2_d["p_two_sided"] <= 0.01)
    print(f"  EP2 diff={ep2_d['estimate']:+.5f} CI95={ep2_d['ci95']} P={ep2_d['p_two_sided']:.4f} PASS={ep2_pass}", flush=True)

    # Endpoint 3: SBS17b Between-Donor Heterogeneity (mr=6)
    print("\n=== Endpoint 3: SBS17b Between-Donor Heterogeneity (mr=6) ===", flush=True)
    ep3_dec = idx.decompose(
        s17_p, groups_by_c=s17_g,
        mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, donor_n_perm=999,
        include_macro_blocks=False, seed=42,
    )
    ds = ep3_dec["donor_summary"]
    ref_phi = float(ep3_dec["rot_cancellation"]["coh_phi_deg"])
    ep3_dl = compute_global_donor_tau2_dl(idx, s17_p, s17_g, ref_phi, chroms, n_boot=1000, seed=20262003)
    ep3_pass = bool(ds["p_donor_het"] <= 0.01 and ep3_dl["tau2_dl_ci95"][0] > 0.0)
    print(
        f"  EP3 n_donors={ds['n_donors']} I2={ds['i2_pct']:.1f}% p_donor_het={ds['p_donor_het']:.4f} | "
        f"global tau2_dl={ep3_dl['tau2_dl']:.5f} CI95={ep3_dl['tau2_dl_ci95']} (k={ep3_dl['n_donors_valid_dl']}) PASS={ep3_pass}",
        flush=True,
    )

    # Endpoint 4: GSE296340 Chem - GSE36979 MNase Compartment GC Contrast (mr=1)
    print("\n=== Endpoint 4: GSE296340 Chem - GSE36979 MNase Compartment Contrast (mr=1) ===", flush=True)
    dec_chem = idx.decompose(gse29, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    dec_mnase = idx.decompose(gse36, mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, include_macro_blocks=True, seed=42)
    ep4_comp = circular_shift_compartments(
        dec_chem, dec_mnase, seq_lens, gc_by_blk, tss_bins, exon_bins, ctcf_bins,
        chroms, n_shifts=999, n_boot_5mb=500, seed=20262004,
    )
    bgc = ep4_comp["block_gc"]
    ep4_pass = bool(bgc["rho_diff_ci95_5mb_boot"][0] > 0.0 and bgc["p_circ_shift_diff"] <= 0.01)
    print(
        f"  EP4 block_gc: rho_chem={bgc['rho_chem']:+.4f} rho_mnase={bgc['rho_mnase']:+.4f} "
        f"diff={bgc['rho_diff_chem_minus_mnase']:+.4f} CI95={bgc['rho_diff_ci95_5mb_boot']} P_shift={bgc['p_circ_shift_diff']:.4f} PASS={ep4_pass}",
        flush=True,
    )

    # Endpoint E (Exploratory): PROseq HS30 & NHS Elongating (mr=20) vs TxCtrl + Strand-Flip Check
    print("\n=== Endpoint E (Exploratory): PRO-seq Elongating (mr=20) + TxCtrl Contrast ===", flush=True)
    rng_tx = np.random.default_rng(20262071)
    ep_e_arms = {}
    for arm in ("PROseq_HS30_Elongating", "PROseq_NHS_Elongating"):
        pd_a, sd_a = pro_arms[arm]
        tx_p, tx_s = _sample_tx_ctrl(pd_a, sd_a, gb_masks, chroms, rng_tx)
        sc_real = idx.scan(pd_a, strands_by_c=sd_a, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        sc_flip = idx.scan(pd_a, strands_by_c={c: (-sd_a[c]).astype(np.int8) for c in chroms}, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        sc_ctrl = idx.scan(tx_p, strands_by_c=tx_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        cmp_tx = idx.compare_pair(pd_a, tx_p, strands_a=sd_a, strands_b=tx_s, template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
        phi_orig = _outer_phi_15_65(sc_real)
        phi_flip = _outer_phi_15_65(sc_flip)
        q1_r = sc_real["q1"]
        d_tx = cmp_tx["p_coh_cmf_diff"]
        arm_pass = bool(
            q1_r["p_coh_core_minus_flank"]["estimate"] > 0.0
            and q1_r["p_coh_core_minus_flank"]["p_two_sided"] <= 0.01
            and q1_r["coh_on_minus_sb_core"]["estimate"] > 0.0
            and q1_r["coh_on_minus_sb_core"]["p_two_sided"] <= 0.01
            and (-90.0 <= phi_orig <= -35.0)
            and (35.0 <= phi_flip <= 90.0)
            and d_tx["estimate"] > 0.0
            and d_tx["ci95"][0] > 0.0
            and d_tx["p_two_sided"] <= 0.01
        )
        ep_e_arms[arm] = {
            "n_matched_real": int(sc_real["n_matched_pairs"]),
            "n_matched_tx_ctrl": int(sc_ctrl["n_matched_pairs"]),
            "q1_p_coh_cmf": q1_r["p_coh_core_minus_flank"],
            "q1_coh_on_minus_sb": q1_r["coh_on_minus_sb_core"],
            "phi_outer_15_65_deg": phi_orig,
            "phi_outer_15_65_flipped_deg": phi_flip,
            "tx_ctrl_p_coh_cmf": sc_ctrl["q1"]["p_coh_core_minus_flank"],
            "real_minus_tx_ctrl_compare_pair": cmp_tx["p_coh_cmf_diff"],
            "exploratory_pass": arm_pass,
        }
        print(
            f"  EP-E {arm}: pCoh={q1_r['p_coh_core_minus_flank']['estimate']:+.5f} on_sb={q1_r['coh_on_minus_sb_core']['estimate']:+.5f} "
            f"phi={phi_orig:+.1f}->{phi_flip:+.1f} | diff_vs_TxCtrl={d_tx['estimate']:+.5f} CI95={d_tx['ci95']} P={d_tx['p_two_sided']:.4f} PASS={arm_pass}",
            flush=True,
        )
    ep_e_pass = all(v["exploratory_pass"] for v in ep_e_arms.values())

    out_name = "corduroy_endpoints_dev_benchmark.json" if args.split == "DEV" else "corduroy_endpoints_val_dev.json"
    out_path = RES_DIR / out_name
    out = {
        "meta": {
            "split": args.split,
            "chroms": list(chroms),
            "provenance": lock_info.get("_provenance", {"mode": lock_info.get("mode", "DEV_ONLY")}),
            "elapsed_sec": time.time() - t0,
            "peak_vmhwm_gb": _read_vmhwm_gb(),
        },
        "endpoint_1_pfv_wt_minus_naked": {
            "pass": ep1_pass,
            "n_matched_wt": ep1_raw["n_matched_a"],
            "n_matched_naked": ep1_raw["n_matched_b"],
            "p_coh_cmf_diff": ep1_d,
        },
        "endpoint_2_uv_cpd_cell_minus_naked": {
            "pass": ep2_pass,
            "n_matched_cell": ep2_raw["n_matched_a"],
            "n_matched_naked": ep2_raw["n_matched_b"],
            "p_coh_cmf_diff": ep2_d,
        },
        "endpoint_3_sbs17b_donor_het": {
            "pass": ep3_pass,
            "n_matched": ep3_dec["n_matched_pairs"],
            "donor_summary": ds,
            "global_tau2_dl": ep3_dl,
        },
        "endpoint_4_chem_minus_mnase_gc": {
            "pass": ep4_pass,
            "n_matched_chem": dec_chem["n_matched_pairs"],
            "n_matched_mnase": dec_mnase["n_matched_pairs"],
            "compartments": ep4_comp,
        },
        "endpoint_E_proseq_elongating": {
            "pass": ep_e_pass,
            "arms": ep_e_arms,
        },
    }
    RES_DIR.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[COMPLETE] Wrote {out_path} in {out['meta']['elapsed_sec']:.1f}s (VmHWM={out['meta']['peak_vmhwm_gb']:.2f} GB)", flush=True)


if __name__ == "__main__":
    main()
