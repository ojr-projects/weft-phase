"""Thin organism adapter & Stipulation-S1 plotter for S. pombe Hermes (`ASM294v2`).

Provides reference loading, exact collision-free canonical 31-mer mappability (incl. MT),
PomBase FYPOviability + RefSeq GFF3 annotation masks, shared MseI (TTAA) fragment distances,
8-bp `nTnnnnAn` TSD coordinate verification, protected-span invariance audit, within-tile
nuisance matrix construction, and O.J.R. Stipulation-S1 4-panel plotting.

Zero AST `assert` statements (`python3 -O` enforced).
"""
from __future__ import annotations

import gzip
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from investigations.tree_of_life.choice_lab import likelihood as lik
from investigations.tree_of_life.choice_lab import projector as proj

NUC_CHROMS: tuple[str, ...] = ("NC_003424.3", "NC_003423.3", "NC_003421.2")
ALL_CHROMS: tuple[str, ...] = ("NC_003424.3", "NC_003423.3", "NC_003421.2", "NC_001326.1")
CHROM_NAMES: dict[int, str] = {0: "I", 1: "II", 2: "III"}

DATA_DIR = Path("/home/oliver/data/weft_phase_ext/tol_stage0/pombe_hermes")
REF_DIR = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/spombe_h4s47c_gse46975")
ASM_FASTA = REF_DIR / "spombe_ASM294v2.genomic.fna.gz"
GFF_PATH = DATA_DIR / "GCF_000002945.1_ASM294v2_genomic.gff.gz"
FYPO_PATH = DATA_DIR / "FYPOviability.tsv"
WIN_BASES: int = 148
SEED: int = 20261229


def load_asm294v2() -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    with gzip.open(ASM_FASTA, "rt", encoding="ascii") as fh:
        for ln in fh:
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(ln.strip().upper())
    return {k: "".join(v) for k, v in seqs.items() if k in ALL_CHROMS}


def compute_exact_31mer_uniqueness(seqs: dict[str, str]) -> dict[str, np.ndarray]:
    """Exact collision-free canonical 31-mer uniqueness packed into uint64 (incl. MT)."""
    k = 31
    mask62 = np.uint64((1 << (2 * k)) - 1)
    lut = np.full(256, 4, dtype=np.uint8)
    for ch, val in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
        lut[ord(ch)] = val

    chrom_order = [c for c in ALL_CHROMS if c in seqs]
    per_c: list[tuple[str, int]] = []
    canon_list: list[np.ndarray] = []
    valid_list: list[np.ndarray] = []

    for c in chrom_order:
        arr = lut[np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8)]
        n = arr.size
        nk = n - k + 1
        per_c.append((c, nk))
        bad = (arr >= 4).astype(np.int32)
        cs = np.concatenate(([0], np.cumsum(bad)))
        vk = (cs[k:] - cs[:-k]) == 0
        ac = np.where(arr < 4, arr, 0).astype(np.uint64)
        wf = np.zeros(nk, dtype=np.uint64)
        for off in range(k):
            wf = ((wf << np.uint64(2)) | ac[off : off + nk]) & mask62
        arc = np.where(arr < 4, 3 - arr, 0)[::-1].astype(np.uint64)
        wr = np.zeros(nk, dtype=np.uint64)
        for off in range(k):
            wr = ((wr << np.uint64(2)) | arc[off : off + nk]) & mask62
        wr = wr[::-1]
        canon_list.append(np.minimum(wf, wr))
        valid_list.append(vk)

    all_valid = np.concatenate(valid_list)
    all_c = np.concatenate(canon_list)
    v_idx = np.flatnonzero(all_valid)
    keys = all_c[v_idx]
    order = np.argsort(keys, kind="mergesort")
    sk = keys[order]
    uniq_s = np.ones(sk.size, dtype=bool)
    if sk.size > 1:
        same = sk[1:] == sk[:-1]
        uniq_s[1:] &= ~same
        uniq_s[:-1] &= ~same
    all_u = np.zeros(all_valid.size, dtype=bool)
    all_u[v_idx[order]] = uniq_s

    out: dict[str, np.ndarray] = {}
    pos = 0
    for c, nk in per_c:
        out[c] = all_u[pos : pos + nk].copy()
        pos += nk
    return out


def parse_annotations(seqs: dict[str, str]) -> dict[str, dict[str, np.ndarray]]:
    viab: dict[str, str] = {}
    for ln in FYPO_PATH.read_text(encoding="utf-8").splitlines():
        if "\t" in ln:
            g, st = ln.split("\t", 1)
            viab[g.strip()] = st.strip()
    masks: dict[str, dict[str, np.ndarray]] = {}
    for c in NUC_CHROMS:
        L = len(seqs[c])
        masks[c] = {
            "protein_coding": np.zeros(L, dtype=bool),
            "essential": np.zeros(L, dtype=bool),
            "cond_dep": np.zeros(L, dtype=bool),
            "viable": np.zeros(L, dtype=bool),
            "repeat": np.zeros(L, dtype=bool),
            "cds_frame": np.full(L, -1, dtype=np.int8),
        }
    with gzip.open(GFF_PATH, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[0] not in masks:
                continue
            ch, _, ft, st_s, en_s, _, strand, phase_s, attrs = ps
            st, en = max(int(st_s) - 1, 0), min(int(en_s), len(seqs[ch]))
            if en <= st:
                continue
            if ft == "gene":
                ad = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
                bt = ad.get("gene_biotype", "")
                if bt == "protein_coding":
                    masks[ch]["protein_coding"][st:en] = True
                    sid = ad.get("old_locus_tag", "")
                    if not sid:
                        lt = ad.get("locus_tag", "")
                        sid = lt[5:] if lt.startswith("SPOM_") else lt
                    vs = viab.get(sid, "unknown")
                    if vs == "inviable":
                        masks[ch]["essential"][st:en] = True
                    elif vs == "condition-dependent":
                        masks[ch]["cond_dep"][st:en] = True
                    elif vs == "viable":
                        masks[ch]["viable"][st:en] = True
                elif bt in ("rRNA", "tRNA", "pseudogene"):
                    masks[ch]["repeat"][st:en] = True
            elif ft == "CDS":
                ph = int(phase_s) if phase_s in ("0", "1", "2") else 0
                idx_a = np.arange(en - st, dtype=np.int32)
                if strand == "+":
                    masks[ch]["cds_frame"][st:en] = ((idx_a - ph) % 3).astype(np.int8)
                else:
                    masks[ch]["cds_frame"][st:en] = (((en - 1 - st) - idx_a - ph) % 3).astype(np.int8)
            elif ft in ("LONG_TERMINAL_REPEAT", "rRNA", "tRNA", "pseudogene"):
                masks[ch]["repeat"][st:en] = True
    return masks


def msei_nearest_distances(seq: str) -> tuple[np.ndarray, np.ndarray]:
    """Reverse-complement-symmetric distance from TSD midpoint (tsd_start+3.5) to nearest MseI TTAA midpoint (ttaa_start+1.5)."""
    L = len(seq)
    b = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    is_ttaa = (b[:-3] == ord("T")) & (b[1:-2] == ord("T")) & (b[2:-1] == ord("A")) & (b[3:] == ord("A"))
    pos = np.flatnonzero(is_ttaa).astype(np.float64)
    if pos.size == 0:
        return np.full(L, 1000.0, dtype=np.float32), np.full(L, 1000.0, dtype=np.float32)
    ttaa_mid = pos + 1.5
    tsd_mid = np.arange(L, dtype=np.float64) + 3.5
    idx_dn = np.searchsorted(ttaa_mid, tsd_mid, side="left")
    idx_up = np.searchsorted(ttaa_mid, tsd_mid, side="right") - 1
    d_up = np.where(idx_up >= 0, tsd_mid - ttaa_mid[np.clip(idx_up, 0, pos.size - 1)], 1000.0)
    d_dn = np.where(idx_dn < pos.size, ttaa_mid[np.clip(idx_dn, 0, pos.size - 1)] - tsd_mid, 1000.0)
    return d_up.astype(np.float32), d_dn.astype(np.float32)


def audit_tsd_alignment(
    seqs: dict[str, str], ch_arr: np.ndarray, st_arr: np.ndarray, p0_arr: np.ndarray,
) -> dict[str, Any]:
    """Verify 8-bp nTnnnnAn TSD centering separately on '+' and '-' strands across offsets -3..+3."""
    out: dict[str, Any] = {}
    for s_bit, s_lbl in ((0, "plus"), (1, "minus")):
        m = st_arr == s_bit
        sub_c, sub_p = ch_arr[m], p0_arr[m]
        rates: dict[str, float] = {}
        for off in range(-3, 4):
            hits, tot = 0, 0
            for ci, p0 in zip(sub_c.tolist(), sub_p.tolist()):
                s = seqs[NUC_CHROMS[ci]]
                a = (p0 + off) if s_bit == 0 else (p0 - 7 - off)
                if 0 <= a and a + 8 <= len(s):
                    tot += 1
                    if s[a + 1] == "T" and s[a + 6] == "A":
                        hits += 1
            rates[str(off)] = round(hits / max(1, tot), 5)
        out[s_lbl] = {"n_sites": int(sub_p.size), "nTnnnnAn_rate_by_offset": rates}
    return out


def verify_protected_span_invariance(windows_enc: np.ndarray, span: tuple[float, float]) -> dict[str, Any]:
    """Mutate all bases inside `span` and verify masked 10.3 bp projection changes by 0.0."""
    n_test = min(500, windows_enc.shape[0])
    rng = np.random.default_rng(SEED)
    orig = windows_enc[:n_test].copy()
    mut = orig.copy()
    pmask = proj.build_protected_base_mask(is_half=True, win_bases=WIN_BASES, protected_base_span=span)
    p_cols = np.flatnonzero(pmask)
    mut[:, p_cols] = rng.integers(0, 4, size=(n_test, p_cols.size), dtype=np.uint8)
    bp = proj.BatchProjector(
        [proj.F0_TARGET], channel="WW-SS", is_half=True, win_bases=WIN_BASES,
        protected_base_span=span, taper="dpss", nw=1.0,
    )
    r0 = bp.project_windows(orig)
    r1 = bp.project_windows(mut)
    max_diff_cos = float(np.max(np.abs(r0.beta_cos - r1.beta_cos)))
    max_diff_z = float(np.max(np.abs(r0.z - r1.z)))
    if not (math.isfinite(max_diff_z) and max_diff_z < 1e-14):
        raise RuntimeError(f"Protected-span invariance FAILED: max |Delta z| = {max_diff_z}")
    return {
        "protected_span": list(span),
        "n_protected_bases": int(p_cols.size),
        "n_windows_tested": n_test,
        "max_abs_diff_beta_cos": max_diff_cos,
        "max_abs_diff_complex_z": max_diff_z,
        "passed": True,
    }


def extract_windows_batch(contig_enc: np.ndarray, tsd_starts: np.ndarray) -> np.ndarray:
    """Gather (N, 148) uint8 windows centered at half-base TSD midpoint `tsd_start + 3.5`."""
    starts = tsd_starts - 70
    offsets = np.arange(WIN_BASES, dtype=np.int64)[None, :]
    return contig_enc[starts[:, None] + offsets]


def distinct_3mer_count(win_enc: np.ndarray) -> np.ndarray:
    """Vectorized distinct 3-mer complexity per 148-bp window (Standing Rule #7)."""
    n = win_enc.shape[0]
    codes = (
        (win_enc[:, :-2].astype(np.int32) << 4)
        | (win_enc[:, 1:-1].astype(np.int32) << 2)
        | win_enc[:, 2:].astype(np.int32)
    )
    seen = np.zeros((n, 64), dtype=bool)
    rows = np.arange(n, dtype=np.int64)[:, None]
    seen[rows, codes] = True
    return seen.sum(axis=1).astype(np.float64) / 64.0


def build_cross_chrom_pwm_score(
    win_enc: np.ndarray, ch_arr: np.ndarray, y_naked: np.ndarray,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Leak-free cross-chromosome 16-bp Hermes motif PWM ([-7.5,+7.5]) from naked DNA.

    chrI scored with chrII naked PWM; chrII scored with chrI naked PWM;
    held-out chrIII scored with DEV (chrI+II) naked PWM. Zero same-chrom leakage.
    """
    pwm_cols = np.arange(66, 82, dtype=np.int64)  # 16 bases: [-7.5, +7.5]
    scores = np.zeros(win_enc.shape[0], dtype=np.float64)

    def _fit_ll(mask: np.ndarray) -> np.ndarray:
        w = win_enc[mask][:, pwm_cols]
        h = y_naked[mask] > 0
        bg = np.zeros((pwm_cols.size, 4), dtype=np.float64)
        fg = np.zeros((pwm_cols.size, 4), dtype=np.float64)
        for b in range(4):
            bg[:, b] = np.sum(w == b, axis=0) + 1.0
            fg[:, b] = np.sum(w[h] == b, axis=0) + 1.0
        return np.log((fg / fg.sum(axis=1, keepdims=True)) / (bg / bg.sum(axis=1, keepdims=True)))

    ll_from_2 = _fit_ll(ch_arr == 1)
    ll_from_1 = _fit_ll(ch_arr == 0)
    ll_from_dev = _fit_ll((ch_arr == 0) | (ch_arr == 1))
    for target_ci, ll_mat in ((0, ll_from_2), (1, ll_from_1), (2, ll_from_dev)):
        m = ch_arr == target_ci
        w_t = win_enc[m][:, pwm_cols]
        sc = np.zeros(int(np.sum(m)), dtype=np.float64)
        for j in range(pwm_cols.size):
            sc += ll_mat[j, w_t[:, j]]
        scores[m] = sc

    # Full [-15.5, +15.5] IC profile (32 bases: indices 58..89) on DEV naked insertions
    ic_cols = np.arange(58, 90, dtype=np.int64)
    dev_h = ((ch_arr == 0) | (ch_arr == 1)) & (y_naked > 0)
    w_ic = win_enc[dev_h][:, ic_cols]
    ic_bits = []
    for j in range(ic_cols.size):
        p = np.array([np.sum(w_ic[:, j] == b) + 0.5 for b in range(4)], dtype=np.float64)
        p /= p.sum()
        ic_bits.append(round(float(2.0 + np.sum(p * np.log2(p))), 4))

    return scores, {
        "pwm_span_bp": [-7.5, 7.5],
        "ic_bits_minus15p5_to_plus15p5": ic_bits,
        "dev_ll_max_abs": round(float(np.max(np.abs(ll_from_dev))), 4),
    }


def build_nuisance_matrix(
    win_enc: np.ndarray,
    d_up: np.ndarray,
    d_dn: np.ndarray,
    motif_pwm_16bp: np.ndarray,
    cds_frame: np.ndarray | None = None,
) -> np.ndarray:
    """Compact 13-col full-rank within-tile nuisance baseline (16-bp PWM + GC cubic + 3-mer + MseI)."""
    n = win_enc.shape[0]
    is_gc = (win_enc == 1) | (win_enc == 2)
    tsd_var = win_enc[:, [70, 72, 73, 74, 75, 77]]
    tsd_gc = ((tsd_var == 1) | (tsd_var == 2)).mean(axis=1)
    tsd_at_skew = ((tsd_var == 0).sum(axis=1) - (tsd_var == 3).sum(axis=1)) / 6.0
    flank_gc = is_gc[:, [66, 67, 68, 69, 78, 79, 80, 81]].mean(axis=1)
    gc_all = is_gc.mean(axis=1)
    gc_c = gc_all - gc_all.mean()
    cols: list[np.ndarray] = [
        motif_pwm_16bp,
        tsd_gc,
        tsd_at_skew,
        flank_gc,
        gc_c,
        gc_c * gc_c,
        gc_c * gc_c * gc_c,
        distinct_3mer_count(win_enc),
        is_gc[:, np.r_[58:66, 82:90]].mean(axis=1),
        is_gc[:, np.r_[43:58, 90:105]].mean(axis=1),
        np.log1p(d_up.astype(np.float64)),
        np.log1p(d_dn.astype(np.float64)),
        np.log1p(np.minimum(d_up, d_dn).astype(np.float64)),
    ]
    if cds_frame is not None:
        cols.extend([(cds_frame == 1).astype(np.float64), (cds_frame == 2).astype(np.float64)])
    X = np.column_stack(cols)
    if X.shape[0] != n or not np.all(np.isfinite(X)):
        raise RuntimeError("Non-finite nuisance design matrix")
    return X


def build_free_pos_wwss_flank(win_enc: np.ndarray, span: tuple[float, float], bin_bp: int = 4) -> np.ndarray:
    """Reflection-even binned unmasked WW-SS positional basis for choice_lab Model 3 (16 radial bins)."""
    pmask = proj.build_protected_base_mask(is_half=True, win_bases=WIN_BASES, protected_base_span=span)
    sig, vmask = proj.build_channel_signal_and_mask(win_enc, channel="WW-SS", protected_base_mask=pmask)
    keep = np.flatnonzero(vmask[0])
    t_coords = proj.step_coordinates(is_half=True, win_bases=WIN_BASES)
    abs_t = np.abs(t_coords)
    min_r = int(math.ceil(float(np.min(abs_t[keep]))))
    max_r = int(math.floor(float(np.max(abs_t[keep]))))
    cols = []
    for r0 in range(min_r, max_r + 1, bin_bp):
        sel = keep[(abs_t[keep] >= r0) & (abs_t[keep] < r0 + bin_bp)]
        if sel.size > 0:
            cols.append(sig[:, sel].mean(axis=1))
    return np.column_stack(cols)


def compute_wwss_profile(
    contig_encs: list[np.ndarray], ch_arr: np.ndarray, centers: np.ndarray, max_n: int = 80_000,
) -> np.ndarray:
    """Average WW-SS step profile (-73..+73) around centers for Stipulation-S1 phasing overlay."""
    n = centers.size
    if n > max_n:
        rng = np.random.default_rng(SEED)
        idx = rng.choice(n, size=max_n, replace=False)
        ch_arr, centers = ch_arr[idx], centers[idx]
    acc = np.zeros(WIN_BASES - 1, dtype=np.float64)
    cnt = 0
    for ci in range(3):
        m = ch_arr == ci
        if not np.any(m):
            continue
        ce = contig_encs[ci]
        cs = centers[m]
        cs = cs[(cs >= 73) & (cs + 75 <= ce.size)]
        if cs.size == 0:
            continue
        starts = cs - 73
        wins = ce[starts[:, None] + np.arange(WIN_BASES, dtype=np.int64)[None, :]]
        sig, _ = proj.build_channel_signal_and_mask(wins, channel="WW-SS", protected_base_mask=None)
        acc += sig.sum(axis=0)
        cnt += wins.shape[0]
    return acc / float(max(1, cnt))


def render_stipulation_s1_plot(
    out_fig: Path,
    res_cell: dict[str, Any],
    res_naked: dict[str, Any],
    res_inter: dict[str, Any],
    res_unm_cell: dict[str, Any],
    res_unm_naked: dict[str, Any],
    res_m10_cell: dict[str, Any],
    res_m10_naked: dict[str, Any],
    forest_items: list[tuple[str, float, list[float], str]],
    prof_cell: np.ndarray,
    prof_naked: np.ndarray,
    prof_dyad: np.ndarray,
) -> None:
    """Render mandatory O.J.R. Stipulation-S1 6-panel phasing, 77-rival specificity & calibration plot."""
    plt.rcParams.update({"font.size": 9.0, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 3, figsize=(17.0, 9.8), dpi=220)
    c_cell, c_nak, c_int, c_dyad = "#0072B2", "#D55E00", "#009E73", "#6A3D9A"

    # Panel A: Masked +-7.5 bp spectral scan + Cell - Naked interaction
    ax = axes[0, 0]
    p_a = [r["period_bp"] for r in res_cell["scan_6_to_16bp"]]
    z_c = [r["signed_z"] for r in res_cell["scan_6_to_16bp"]]
    z_n = [r["signed_z"] for r in res_naked["scan_6_to_16bp"]]
    p_i = [r["period_bp"] for r in res_inter["interaction_scan_per_freq_main_refit"]]
    z_i = [r["signed_z"] for r in res_inter["interaction_scan_per_freq_main_refit"]]
    ax.axvspan(10.0, 10.6, color="#E69F00", alpha=0.18, label="10.0-10.6 bp band")
    ax.axhline(0.0, color="#555555", lw=0.8, ls="--")
    ax.plot(p_a, z_c, "-o", ms=3.2, lw=1.7, color=c_cell, label="Cellular (in vivo, ±7.5)")
    ax.plot(p_a, z_n, "-s", ms=3.2, lw=1.7, color=c_nak, label="Naked DNA (in vitro, ±7.5)")
    ax.plot(p_i, z_i, "-^", ms=4.0, lw=1.7, color=c_int, label="Cell - Naked interaction")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Signed conditional score Z")
    ax.set_title("A. Masked Spectral Scan (±7.5 bp, DEV chrI+II)")
    ax.legend(frameon=False, fontsize=7.5, loc="best")

    # Helper to plot full 77-rival build_competitor_grid() OOF Delta_LL/ev specificity spectrum
    def _plot_oof_spec(ax_s: Any, arm_c: dict[str, Any], arm_n: dict[str, Any], title: str) -> None:
        cv_c = arm_c["buffered_cv"]
        cv_n = arm_n["buffered_cv"]
        sp_c = cv_c["simultaneous_specificity_panel_restricted"]
        sp_n = cv_n["simultaneous_specificity_panel_restricted"]
        spec_c = cv_c["oof_rival_spectrum_77"]
        spec_n = cv_n["oof_rival_spectrum_77"]
        pc = [r["period_bp"] for r in spec_c if 6.0 <= r["period_bp"] <= 16.0]
        gc_v = [r["oof_delta_ll_per_event"] * 1e3 for r in spec_c if 6.0 <= r["period_bp"] <= 16.0]
        pn = [r["period_bp"] for r in spec_n if 6.0 <= r["period_bp"] <= 16.0]
        gn_v = [r["oof_delta_ll_per_event"] * 1e3 for r in spec_n if 6.0 <= r["period_bp"] <= 16.0]
        ax_s.axvspan(10.0, 10.6, color="#E69F00", alpha=0.18, label="10.0-10.6 bp band")
        ax_s.axhline(0.0, color="#555555", lw=0.8, ls="--")
        ax_s.plot(pc, gc_v, "-o", ms=2.4, lw=1.6, color=c_cell, label="Cellular (77 rivals + 10.3)")
        ax_s.plot(pn, gn_v, "-s", ms=2.4, lw=1.5, color=c_nak, label="Naked DNA (77 rivals + 10.3)")
        ax_s.scatter([10.3], [sp_c["target_gain_obs"] * 1e3], s=42, color=c_cell, zorder=5, edgecolor="black", lw=0.6)
        ax_s.scatter([sp_c["strongest_rival_bp"]], [sp_c["strongest_rival_gain_obs"] * 1e3], s=46, marker="D", color="#CC0000", zorder=6, label=f"Cell max ({sp_c['strongest_rival_bp']:.2f} bp)")
        if 6.0 <= sp_n["strongest_rival_bp"] <= 16.0:
            ax_s.scatter([sp_n["strongest_rival_bp"]], [sp_n["strongest_rival_gain_obs"] * 1e3], s=42, marker="X", color="#994F00", zorder=6, label=f"Naked max ({sp_n['strongest_rival_bp']:.2f} bp)")
        else:
            best_n_in = max((r for r in spec_n if (not r["is_target"]) and 6.0 <= r["period_bp"] <= 16.0), key=lambda r: r["oof_delta_ll_per_event"])
            ax_s.scatter([best_n_in["period_bp"]], [best_n_in["oof_delta_ll_per_event"] * 1e3], s=42, marker="X", color="#994F00", zorder=6, label=f"Naked {best_n_in['period_bp']:.2f} bp (max {sp_n['strongest_rival_bp']:.1f})")
        y_hi = max(max(gc_v), max(gn_v))
        y_lo = min(min(gc_v), min(gn_v), 0.0)
        ax_s.set_xlim(6.0, 16.0)
        ax_s.set_ylim(y_lo - 0.10 * (y_hi - y_lo), y_hi * 1.32)
        ax_s.set_xlabel("Period (bp; full 77-rival grid spans 2-30 bp)")
        ax_s.set_ylabel("Buffered OOF ΔLL / event (×10⁻³)")
        ax_s.set_title(title)
        note = (
            f"Cell: {sp_c['verdict']} (stud LB={sp_c['lower_bound_studentized_block']:+.6f})\n"
            f"Naked: {sp_n['verdict']} (stud LB={sp_n['lower_bound_studentized_block']:+.6f})"
        )
        ax_s.text(0.02, 0.98, note, transform=ax_s.transAxes, va="top", fontsize=6.8,
                  bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#CCCCCC", alpha=0.94))
        ax_s.legend(frameon=True, facecolor="white", edgecolor="#DDDDDD", framealpha=0.92, fontsize=6.6, loc="upper right", bbox_to_anchor=(0.99, 0.78))

    # Panel B: Full 77-rival OOF specificity spectrum at primary +-7.5 bp mask
    _plot_oof_spec(axes[0, 1], res_cell, res_naked, "B. Full 77-Rival OOF Specificity (±7.5 bp Primary)")

    # Panel C: Full 77-rival OOF specificity spectrum at post-hoc +-10.5 bp mask
    _plot_oof_spec(axes[0, 2], res_m10_cell, res_m10_naked, "C. Full 77-Rival OOF Specificity (±10.5 bp Post-Hoc)")

    # Panel D: Broken-Oracle Audit: Unmasked Motif Leakage vs Masked Control
    ax = axes[1, 0]
    z_un = [r["signed_z"] for r in res_unm_naked["scan_6_to_16bp"]]
    z_uc = [r["signed_z"] for r in res_unm_cell["scan_6_to_16bp"]]
    ax.axvspan(10.0, 10.6, color="#E69F00", alpha=0.18)
    ax.axhline(0.0, color="#555555", lw=0.8, ls="--")
    ax.plot(p_a, z_un, "--s", ms=3.0, lw=1.5, color="#CC79A7", label="Unmasked Naked (broken oracle)")
    ax.plot(p_a, z_n, "-s", ms=3.0, lw=1.7, color=c_nak, label="Masked ±7.5 bp Naked")
    ax.plot(p_a, z_uc, "--o", ms=2.8, lw=1.4, color="#56B4E9", label="Unmasked Cellular")
    ax.plot(p_a, z_c, "-o", ms=3.0, lw=1.7, color=c_cell, label="Masked ±7.5 bp Cellular")
    ax.set_xlabel("Period (bp)")
    ax.set_ylabel("Signed conditional score Z")
    ax.set_title("D. Broken-Oracle Audit: Unmasked Motif Leakage vs Masked")
    ax.legend(frameon=False, fontsize=7.4, loc="best")

    # Panel E: Within-Tile 10.3 bp Choice Effects Forest Plot
    ax = axes[1, 1]
    ys = np.arange(len(forest_items))[::-1]
    ax.axvline(1.0, color="#555555", lw=0.9, ls="--")
    for y_pos, (lbl, or_v, ci, note) in zip(ys, forest_items):
        col = "#CC79A7" if "Oracle" in lbl else (c_int if "Interaction" in lbl else (c_nak if "Naked" in lbl else c_cell))
        ax.errorbar(or_v, y_pos, xerr=[[or_v - ci[0]], [ci[1] - or_v]], fmt="o", ms=4.5, color=col, capsize=3.0, lw=1.5)
        ax.text(max(ci[1], or_v) + 0.003, y_pos, f"{or_v:.4f} {note}", va="center", fontsize=6.9)
    ax.set_yticks(ys)
    ax.set_yticklabels([x[0] for x in forest_items], fontsize=7.4)
    ax.set_xlabel("Conditional OR per within-set SD (95% CI)")
    ax.set_title("E. Within-Tile 10.3 bp Effects (n=1 vs n=1, df_lib=0)")
    xmin, xmax = ax.get_xlim()
    ax.set_xlim(xmin - 0.008, xmax + 0.105)

    # Panel F: Stipulation-S1 Physical WW-SS Profile Around TSD (with honest non-rotational GSE46975 label)
    ax = axes[1, 2]
    t_steps = proj.step_coordinates(is_half=True, win_bases=WIN_BASES)
    outer = np.abs(t_steps) > 10.5
    pc_p = prof_cell - prof_cell[outer].mean()
    pn_p = prof_naked - prof_naked[outer].mean()
    pd_p = prof_dyad - prof_dyad[outer].mean()
    ax.axvspan(-10.5, 10.5, color="#E0E0E0", alpha=0.40, label="Post-hoc mask (±10.5 bp)")
    ax.axvspan(-7.5, 7.5, color="#BDBDBD", alpha=0.45, label="Primary mask (±7.5 bp)")
    ax.plot(t_steps, pd_p, lw=1.4, color=c_dyad, alpha=0.85, label="GSE46975 125-175 bp midpoints (broad occupancy, non-rotational)")
    ax.plot(t_steps, pc_p, lw=1.5, color=c_cell, label="Cellular Hermes WW-SS")
    ax.plot(t_steps, pn_p, lw=1.3, color=c_nak, ls="--", label="Naked Hermes WW-SS (±9 bp flank spike)")
    ax.set_xlim(-65, 65)
    ax.set_ylim(-0.08, 0.135)
    ax.set_xlabel("Dinucleotide step offset from TSD / fragment midpoint (bp)")
    ax.set_ylabel("Mean centered WW-SS step value")
    ax.set_title("F. Stipulation-S1 WW-SS Profile (Non-Rotational Ref)")
    ax.legend(frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.94, fontsize=6.6, loc="upper right")

    fig.suptitle(
        "S. pombe Hermes (Guo 2013, ASM294v2) — choice_lab Calibration Benchmark (Full 77-Rival Specificity; CALIBRATION_BENCHMARK_ONLY)",
        fontsize=10.5, fontweight="bold", y=0.992,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.965])
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=220)
    plt.close(fig)


def shifted_tsd_oracle(
    contig_encs: list[np.ndarray],
    sites_npz: dict[str, np.ndarray],
    bp_masked: proj.BatchProjector,
    f0_idx: int,
    dev_chrom_idxs: frozenset[int],
) -> dict[str, Any]:
    """Verify destructive cancellation when pooling raw '+'/'-' p0 without +-3.5 bp TSD centering."""
    bp_int = proj.BatchProjector(
        [proj.F0_TARGET], channel="WW-SS", is_half=False, win_bases=147, protected_base_span=(-7.0, 7.0),
    )
    dev_m = np.isin(sites_npz["cell_chrom"], list(dev_chrom_idxs))
    c_ch, c_st, c_p0 = sites_npz["cell_chrom"][dev_m], sites_npz["cell_strand"][dev_m], sites_npz["cell_p0"][dev_m]
    c_tsd = np.where(c_st == 0, c_p0, c_p0 - 7)
    sub = np.random.default_rng(SEED).choice(c_p0.size, size=min(40_000, c_p0.size), replace=False)
    zc_l, zu_l = [], []
    for ci in sorted(dev_chrom_idxs):
        ce = contig_encs[ci]
        m = c_ch[sub] == ci
        p0s, tsds = c_p0[sub][m], c_tsd[sub][m]
        ok = (p0s >= 80) & (p0s + 80 < ce.size) & (tsds >= 80) & (tsds + 80 < ce.size)
        if not np.any(ok):
            continue
        rc = bp_masked.project_contig_centers(ce, tsds[ok] + 3).even_1df()[:, f0_idx]
        ru = bp_int.project_contig_centers(ce, p0s[ok]).even_1df()[:, 0]
        zc_l.append(rc[np.isfinite(rc)])
        zu_l.append(ru[np.isfinite(ru)])
    zc, zu = np.concatenate(zc_l), np.concatenate(zu_l)
    m_c, m_u = float(np.mean(zc)), float(np.mean(zu))
    return {
        "n_cellular_sites_sampled": int(zc.size),
        "centered_halfbase_mean_beta_cos": round(m_c, 6),
        "centered_halfbase_se": round(float(np.std(zc) / math.sqrt(zc.size)), 6),
        "uncentered_raw_p0_mean_beta_cos": round(m_u, 6),
        "uncentered_raw_p0_se": round(float(np.std(zu) / math.sqrt(zu.size)), 6),
        "empirical_ratio_uncentered_over_centered": round(m_u / (m_c if abs(m_c) > 1e-9 else 1e-9), 4),
        "theoretical_cos_2pi_3p5_over_10p3": round(math.cos(2.0 * math.pi * 3.5 / 10.3), 4),
    }


def _block_index(block_ids: list[str]) -> tuple[np.ndarray, int]:
    uniq, inv = np.unique(np.asarray(block_ids, dtype=object), return_inverse=True)
    return inv.astype(np.int32), int(uniq.size)


def compute_block_clustered_score_z(
    per_set_scores: np.ndarray, i_res: np.ndarray, block_ids: list[str], n_tiles: int, seed: int = SEED,
) -> dict[str, Any]:
    """Compute paired-tile and 50-kb block-clustered interaction Z + DEFF (Steer 207)."""
    u_tile = per_set_scores[:n_tiles, 0] + per_set_scores[n_tiles:, 0]
    u_tot, ir = float(np.sum(u_tile)), max(1e-18, float(i_res[0, 0]))
    v_tile = (n_tiles / max(1, n_tiles - 1)) * float(np.sum((u_tile - float(np.mean(u_tile))) ** 2))
    b_idx, n_blk = _block_index(block_ids)
    u_blk = np.bincount(b_idx, weights=u_tile, minlength=n_blk)
    v_blk = (n_blk / max(1, n_blk - 1)) * float(np.sum((u_blk - float(np.mean(u_blk))) ** 2))
    bf = ccv.independent_cluster_sign_flip_test(u_tile, block_ids, axis_name="block", n_flips=2000, seed=seed)
    return {
        "z_model_unclustered": round(u_tot / math.sqrt(ir), 4),
        "z_tile_paired": round(u_tot / math.sqrt(max(1e-18, v_tile)), 4), "deff_tile": round(v_tile / ir, 4),
        "z_blk50k": round(u_tot / math.sqrt(max(1e-18, v_blk)), 4), "deff_blk50k": round(v_blk / ir, 4),
        "n_blocks_50kb": int(n_blk), "p_blk50k_sign_flip": round(float(bf.p_value), 6),
        "n_libraries_cellular": 1, "n_libraries_naked": 1, "df_library": 0,
    }


def paired_event_weighted_oof_diff(
    d_cell: np.ndarray, k_cell: np.ndarray, d_naked: np.ndarray, k_naked: np.ndarray,
    block_ids: list[str], seed: int = SEED, n_boot: int = 2000,
) -> dict[str, Any]:
    """Primary event-weighted paired OOF dLL/ev diff + secondary equal-tile mean (Steer 207)."""
    b_idx, nb = _block_index(block_ids)
    dc, kc = np.bincount(b_idx, weights=d_cell, minlength=nb), np.bincount(b_idx, weights=k_cell, minlength=nb)
    dn, kn = np.bincount(b_idx, weights=d_naked, minlength=nb), np.bincount(b_idx, weights=k_naked, minlength=nb)
    kc_tot, kn_tot = max(1.0, float(kc.sum())), max(1.0, float(kn.sum()))
    est_ew = float(dc.sum() / kc_tot - dn.sum() / kn_tot)
    draw = np.random.default_rng(seed).integers(0, nb, size=(n_boot, nb))
    boots = dc[draw].sum(axis=1) / np.maximum(1.0, kc[draw].sum(axis=1)) - dn[draw].sum(axis=1) / np.maximum(1.0, kn[draw].sum(axis=1))
    ef = ccv.independent_cluster_sign_flip_test(dc / kc_tot - dn / kn_tot, [f"b{i}" for i in range(nb)], axis_name="block", n_flips=n_boot, seed=seed)
    pdll_eq = (d_cell / np.maximum(1.0, k_cell)) - (d_naked / np.maximum(1.0, k_naked))
    eq_b = ccv.independent_block_bootstrap(pdll_eq, np.ones_like(pdll_eq), block_ids, alpha=0.05, n_boot=n_boot, seed=seed + 7)
    eq_f = ccv.independent_cluster_sign_flip_test(pdll_eq, block_ids, axis_name="block", n_flips=n_boot, seed=seed + 7)
    return {
        "primary_event_weighted_diff_cell_minus_naked": round(est_ew, 6),
        "primary_event_weighted_block_boot_se": round(float(np.std(boots, ddof=1)), 6),
        "primary_event_weighted_block_boot_ci95": [round(float(np.quantile(boots, 0.025)), 6), round(float(np.quantile(boots, 0.975)), 6)],
        "primary_event_weighted_block_sign_flip_p": round(float(ef.p_value), 6),
        "equal_tile_unweighted_mean_diff_secondary": round(eq_b.estimate, 6),
        "equal_tile_unweighted_block_boot_ci95": [round(eq_b.ci_two_sided[0], 6), round(eq_b.ci_two_sided[1], 6)],
        "equal_tile_unweighted_block_sign_flip_p": round(float(eq_f.p_value), 6),
        "n_blocks_50kb": int(nb), "df_library": 0,
    }


def eval_fold_77_rivals(
    tr_ds: lik.ChoiceDataset, va_ds: lik.ChoiceDataset,
    Xn_tr: np.ndarray, Xn_va: np.ndarray,
    fit1: lik.ConditionalChoiceFit, scanner: lik.FitNullOnceScanner, u_x: np.ndarray,
    ll1: np.ndarray, va_states: tuple[lik.ConditionalSetState, ...],
    bcos_full: np.ndarray, tr_rows: np.ndarray, va_rows: np.ndarray,
    f0_idx: int, off_idx: np.ndarray, need_exp: bool = False,
) -> tuple[np.ndarray, np.ndarray | None, float, np.ndarray, int]:
    """Batch 1-step Schur on all 77 rivals + vectorized 2nd-order val LL + exact LL on target & top-5 train rivals."""
    all_idx = np.concatenate([[f0_idx], off_idx])
    Zt_raw = bcos_full[tr_rows][:, all_idx]
    sz = ccv.InFoldStandardizer().fit(tr_ds, Zt_raw, family="bernoulli")
    Zt = sz.transform(Zt_raw)
    del Zt_raw
    p_n, nf = Xn_tr.shape[1], int(all_idx.size)
    U_z, I_xz, I_zz = np.zeros(nf), np.zeros((p_n, nf)), np.zeros(nf)
    for s, st in enumerate(fit1.set_states):
        if not st.informative:
            continue
        sl = tr_ds.set_slice(s)
        ws, zs = float(tr_ds.weights[s]), Zt[sl]
        U_z += ws * (st.residual @ zs)
        I_xz += ws * (scanner._wx0_by_set[s].T @ zs)
        I_zz += ws * np.sum(zs * st.w_matvec(zs), axis=0)
    proj_c = scanner.info_xx_pinv @ I_xz
    u_perp = U_z - proj_c.T @ u_x
    i_res_d = np.maximum(1e-12, I_zz - np.sum(I_xz * proj_c, axis=0))
    beta_1s = u_perp / i_res_d
    # Top-5 strongest training-fold rivals (zero validation peeking) get exact val Bernoulli LL; #1 gets exact Newton
    top5_r = np.argsort((u_perp[1:] ** 2) / i_res_d[1:])[-5:].tolist()
    best_r = int(top5_r[-1])
    jb = best_r + 1

    pen2 = np.concatenate([np.full(p_n, 1.0), np.array([0.0])])
    init0 = np.concatenate([fit1.coef - proj_c[:, 0] * beta_1s[0], [beta_1s[0]]])
    fit2 = lik.fit_conditional_choice(tr_ds, np.hstack([Xn_tr, Zt[:, :1]]), family="bernoulli", l2_penalty=pen2, init_coef=init0, tol=1e-6)
    init_r = np.concatenate([fit1.coef - proj_c[:, jb] * beta_1s[jb], [beta_1s[jb]]])
    fit_rb = lik.fit_conditional_choice(tr_ds, np.hstack([Xn_tr, Zt[:, jb : jb + 1]]), family="bernoulli", l2_penalty=pen2, init_coef=init_r, tol=1e-6)
    del Zt

    Zv = sz.transform(bcos_full[va_rows][:, all_idx])
    eta2 = va_ds.offsets + np.hstack([Xn_va, Zv[:, :1]]) @ fit2.coef
    _, ll2, _, _ = lik.evaluate_dataset_likelihood(va_ds, eta2, family="bernoulli")
    exp2 = ccv.compute_multisite_hit_counts(va_ds, eta2, family="bernoulli")[0] if need_exp else None
    fold_or = math.exp(float(fit2.coef[-1]))

    n_riv = int(off_idx.size)
    ll_riv = np.repeat(ll1[:, None], n_riv, axis=1)
    pc_riv, b_riv = proj_c[:, 1:], beta_1s[1:]
    for s, st in enumerate(va_states):
        if not st.informative:
            continue
        sl = va_ds.set_slice(s)
        d_eta = (Zv[sl, 1:] - Xn_va[sl] @ pc_riv) * b_riv[None, :]
        ll_riv[s] += (st.residual @ d_eta) - 0.5 * np.sum(d_eta * st.w_matvec(d_eta), axis=0)

    for r in top5_r:
        j = r + 1
        if r == best_r:
            eta_r = va_ds.offsets + np.hstack([Xn_va, Zv[:, jb : jb + 1]]) @ fit_rb.coef
        else:
            bz = float(beta_1s[j])
            eta_r = va_ds.offsets + Xn_va @ (fit1.coef - proj_c[:, j] * bz) + Zv[:, j] * bz
        _, ll_riv[:, r], _, _ = lik.evaluate_dataset_likelihood(va_ds, eta_r, family="bernoulli")
    del Zv
    return ll2, exp2, fold_or, ll_riv, best_r
