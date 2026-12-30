#!/usr/bin/env python3
"""Track 5 Single-Shot Cross-Phylum Map-Free Validation (Drosophila GSE267055 & C. elegans GSE280347).

Strictly governed by docs/PREREGISTRATION_CROSS_PHYLUM_AND_HEALTHY_CFDNA.md
(commit 9ed0811, public GitHub tag: prereg-v2-crossphylum-healthy-cfdna).

Zero parameters are trained or tuned on Drosophila or C. elegans. Uses the frozen mouse ESC
Kirchhoff rank-12 template at M = 6 bp (weft_phase/data/mouse_esc_templates_v1.json).

Sequence-only coordinate centering verified in results/track5_stage_and_sequence_qc.json:
  - Drosophila GSE267055 WIG (dm6): pos0 = int(float(coord) - 0.5) - 1 -> 100.00% dipyrimidine at d=0
  - C. elegans GSE280347 BED (ce11): pos0 = int(start) + 4 -> 100.00% dipyrimidine at d=0
  - Withheld Drosophila S2 dyads (S2_nucleosome_map.bed): shift = 0 locked sequence-only (pal_r=0.97744)

Writes:
  - results/track5_cross_phylum_uv.json
"""
from __future__ import annotations

import gzip
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "pilot"))

from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    DPSS0_COS_NORM_146,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_146,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    dinuc16_gls_batch,
    encode_seqs,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    phase_sign,
    s1_coeffs,
    wrap_deg,
)

EXT_DIR = Path("/home/oliver/data/weft_phase_ext")
OUT_JSON = REPO_ROOT / "results" / "track5_cross_phylum_uv.json"

DM6_CHROMS = ["chr2L", "chr2R", "chr3L", "chr3R", "chrX"]
CE11_CHROMS = ["chrI", "chrII", "chrIII", "chrIV", "chrV", "chrX"]


def load_fasta(path: Path, keep_chroms: list[str]) -> dict[str, str]:
    keep = set(keep_chroms)
    seqs: dict[str, list[str]] = {}
    cur = None
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                c = line[1:].strip().split()[0]
                cur = c if c in keep else None
                if cur is not None:
                    seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip().upper())
    return {c: "".join(seqs[c]) for c in keep_chroms if c in seqs}


def load_npz_dict(path: Path, chroms: list[str]) -> dict[str, np.ndarray]:
    z = np.load(path)
    return {c: z[c] for c in chroms}


def to_half_int_148_mask(win147: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Convert integer-centered whole-147-bp mask ([p-73, p+73]) to half-integer whole-148-bp mask
    ([p-73, p+74]) matching weft_phase/analysis.py (w[p] & w[p+1]) for dimer centers at p + 0.5.
    """
    out: dict[str, np.ndarray] = {}
    for c, w in win147.items():
        w148 = np.zeros_like(w, dtype=np.bool_)
        w148[:-1] = w[:-1] & w[1:]
        out[c] = w148
    return out


def parse_dm6_wigs(wig_paths: list[Path], keep_chroms: list[str]) -> dict[str, np.ndarray]:
    """Parse one or more GSE267055 variableStep wig.gz files (1-based .5 coords -> 0-based left base)."""
    keep = set(keep_chroms)
    out: dict[str, list[int]] = {c: [] for c in keep_chroms}
    for wp in wig_paths:
        cur_c = None
        with gzip.open(wp, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                if line.startswith("variableStep"):
                    m = re.search(r"chrom=(\S+)", line)
                    c = m.group(1) if m else None
                    if c and not c.startswith("chr"):
                        c = "chr" + c
                    cur_c = c if c in keep else None
                elif line.startswith(("track", "#", "fixedStep")):
                    continue
                elif cur_c is not None:
                    parts = line.split()
                    if len(parts) >= 2 and float(parts[1]) > 0.0:
                        out[cur_c].append(int(round(float(parts[0]) - 0.5)) - 1)
    return {c: np.unique(np.asarray(v, dtype=np.int64)) for c, v in out.items()}


def parse_ce11_beds(bed_paths: list[Path], keep_chroms: list[str]) -> dict[str, np.ndarray]:
    """Parse one or more GSE280347 *_dip.bed.gz files -> 0-based dimer left base pos0 = start + 4."""
    keep = set(keep_chroms)
    out: dict[str, list[int]] = {c: [] for c in keep_chroms}
    for bp in bed_paths:
        with gzip.open(bp, "rt", encoding="ascii", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 6:
                    continue
                c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
                if c not in keep:
                    continue
                out[c].append(int(p[1]) + 4)
    return {c: np.unique(np.asarray(v, dtype=np.int64)) for c, v in out.items()}


def filter_and_thin(
    raw_by_c: dict[str, np.ndarray],
    valid_mask: dict[str, np.ndarray],
    min_dist: int = 200,
    seed: int = 42,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    out: dict[str, np.ndarray] = {}
    n_raw = n_valid = n_thin = 0
    for ci, (c, arr) in enumerate(raw_by_c.items()):
        n_raw += int(arr.size)
        vm = valid_mask[c]
        ok = (arr >= 75) & (arr < vm.size - 76)
        arr2 = arr[ok]
        arr2 = arr2[vm[arr2]]
        n_valid += int(arr2.size)
        th = greedy_thin_positions(arr2, min_dist=min_dist, seed=seed + ci * 13)
        out[c] = th
        n_thin += int(th.size)
    return out, {"n_raw_unique_sites": n_raw, "n_valid_mask": n_valid, "n_thinned_200bp": n_thin}


def _kmer_codes_for_dimer(seq: str, k_mode: str) -> np.ndarray:
    """Compute integer k-mer code at every base p for a dimer at [p, p+1]:
      - '3mer': [p-1, p, p+1] (3 bases, 64 codes)
      - '4mer': [p-1, p, p+1, p+2] (symmetric 4 bases around dimer, 256 codes)
      - '6mer': [p-2, p-1, p, p+1, p+2, p+3] (symmetric 6 bases around dimer, 4096 codes; strictly stronger than 5-mer!)
    Invalid bases -> -1.
    """
    b = BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = b.size
    codes = np.full(n, -1, dtype=np.int32)
    if k_mode == "3mer":
        lo, hi = -1, 2
    elif k_mode == "4mer":
        lo, hi = -1, 3
    elif k_mode == "6mer":
        lo, hi = -2, 4
    else:
        raise ValueError(k_mode)
    # Slice range p in [-lo, n - hi]
    p_st = -lo
    p_en = n - hi + 1
    m = p_en - p_st
    acc = np.zeros(m, dtype=np.int32)
    bad = np.zeros(m, dtype=np.bool_)
    for off in range(lo, hi):
        seg = b[p_st + off : p_en + off]
        bad |= (seg >= 4)
        acc = (acc << 2) | np.where(seg < 4, seg.astype(np.int32), 0)
    acc[bad] = -1
    codes[p_st:p_en] = acc
    return codes


class _KmerLocalMatcher:
    """Exact O(log N) vectorized local k-mer control matcher over [p - max_d, p - min_d] U [p + min_d, p + max_d].

    Uses a collision-free composite key `code * stride_key + (pos + pad)` sorted ascending so
    both flanking windows are exact contiguous slices found via four vectorized np.searchsorted calls.
    """

    def __init__(self, seq: str, vm: np.ndarray, k_mode: str, min_d: int = 200, max_d: int = 500) -> None:
        self.n = int(vm.size)
        self.min_d = int(min_d)
        self.max_d = int(max_d)
        self.pad = int(max_d) + 100
        self.stride_key = np.int64(self.n + 2 * self.pad + 100)
        self.codes = _kmer_codes_for_dimer(seq, k_mode)
        valid_ctrl = np.flatnonzero(vm & (self.codes >= 0))
        valid_ctrl = valid_ctrl[(valid_ctrl >= 75) & (valid_ctrl < self.n - 76)]
        if valid_ctrl.size:
            keys = self.codes[valid_ctrl].astype(np.int64) * self.stride_key + (valid_ctrl + self.pad)
            order = np.argsort(keys, kind="mergesort")
            self.keys_s = keys[order]
            self.pos_s = valid_ctrl[order]
        else:
            self.keys_s = np.empty(0, dtype=np.int64)
            self.pos_s = np.empty(0, dtype=np.int64)

    def _window_slices(self, ps: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        kv = self.codes[ps].astype(np.int64)
        base = kv * self.stride_key + (ps + self.pad)
        lo_l = np.searchsorted(self.keys_s, base - self.max_d, side="left")
        hi_l = np.searchsorted(self.keys_s, base - self.min_d, side="right")
        lo_r = np.searchsorted(self.keys_s, base + self.min_d, side="left")
        hi_r = np.searchsorted(self.keys_s, base + self.max_d, side="right")
        return lo_l, hi_l, lo_r, hi_r

    def has_match_mask(self, ps: np.ndarray) -> np.ndarray:
        out = np.zeros(ps.size, dtype=np.bool_)
        if ps.size == 0 or self.keys_s.size == 0:
            return out
        ok_code = self.codes[ps] >= 0
        if not np.any(ok_code):
            return out
        lo_l, hi_l, lo_r, hi_r = self._window_slices(ps[ok_code])
        out[ok_code] = ((hi_l - lo_l) + (hi_r - lo_r)) > 0
        return out

    def sample_controls(self, ps: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        out = np.full(ps.size, -1, dtype=np.int64)
        if ps.size == 0 or self.keys_s.size == 0:
            return out
        ok_code = self.codes[ps] >= 0
        idx_ok = np.flatnonzero(ok_code)
        if idx_ok.size == 0:
            return out
        lo_l, hi_l, lo_r, hi_r = self._window_slices(ps[idx_ok])
        n_l = hi_l - lo_l
        n_r = hi_r - lo_r
        n_tot = n_l + n_r
        has = np.flatnonzero(n_tot > 0)
        if has.size == 0:
            return out
        r = rng.integers(0, n_tot[has])
        chosen_idx = np.where(r < n_l[has], lo_l[has] + r, lo_r[has] + (r - n_l[has]))
        out[idx_ok[has]] = self.pos_s[chosen_idx]
        return out


def match_local_kmer_controls(
    pos_by_c: dict[str, np.ndarray],
    seqs: dict[str, str],
    valid_mask: dict[str, np.ndarray],
    k_mode: str = "6mer",
    min_d: int = 200,
    max_d: int = 500,
    seed: int = 101,
) -> dict[str, np.ndarray]:
    """For each event p, pick a uniform random whole-148-bp-valid local control within [min_d, max_d] bp
    (both sides) with the EXACT SAME local k-mer context (k_mode in {'3mer', '4mer', '6mer'}).
    Unmatched events get control = -1.
    """
    rng = np.random.default_rng(seed)
    ctrl_by_c: dict[str, np.ndarray] = {}
    for c, ps in pos_by_c.items():
        if ps.size == 0:
            ctrl_by_c[c] = np.empty(0, dtype=np.int64)
            continue
        matcher = _KmerLocalMatcher(seqs[c], valid_mask[c], k_mode=k_mode, min_d=min_d, max_d=max_d)
        ctrl_by_c[c] = matcher.sample_controls(ps, rng)
    return ctrl_by_c


def compute_a1_macroblocks(
    pos_by_c: dict[str, np.ndarray],
    ctrl_by_c: dict[str, np.ndarray],
    seqs: dict[str, str],
    P_m: np.ndarray,
    tmpl: dict,
    chroms: list[str],
) -> tuple[dict[str, dict[int, np.ndarray]], dict[int, int]]:
    """Compute per-10-kb-macroblock summed complex spectra for rank12 and WW-SS (half-int M=6 bp)."""
    c_to_i = {c: i for i, c in enumerate(chroms)}
    F = P_m.shape[1]
    w12_c = tmpl["w12"].conj()
    www_c = tmpl["w_ww"].conj()
    mb_z: dict[str, dict[int, np.ndarray]] = {"rank12": {}, "WW-SS": {}}
    mb_n: dict[int, int] = {}

    for c in chroms:
        ps = pos_by_c[c]
        cp = ctrl_by_c[c]
        if ps.size == 0:
            continue
        ok = cp >= 75
        ps, cp = ps[ok], cp[ok]
        if ps.size == 0:
            continue
        s = seqs[c]
        ci = c_to_i[c]
        for st in range(0, ps.size, 12000):
            en = min(st + 12000, ps.size)
            pb, cpb = ps[st:en], cp[st:en]
            mbs = ci * 1_000_000 + (pb // 10_000)
            um, im = np.unique(mbs, return_inverse=True)
            cnts = np.bincount(im, minlength=um.size)
            Z16_d = (
                dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + 75] for p in pb]), P_m)
                - dinuc16_gls_batch(encode_seqs([s[int(p) - 73 : int(p) + 75] for p in cpb]), P_m)
            )
            for m_name, wc in (("rank12", w12_c), ("WW-SS", www_c)):
                zp = np.tensordot(Z16_d, wc, axes=([1], [0]))  # (B, F)
                gr = np.zeros((um.size, F), dtype=np.float64)
                gi = np.zeros((um.size, F), dtype=np.float64)
                np.add.at(gr, im, zp.real)
                np.add.at(gi, im, zp.imag)
                d_m = mb_z[m_name]
                for ui, mb_id in enumerate(um):
                    mid = int(mb_id)
                    if mid not in d_m:
                        d_m[mid] = gr[ui] + 1j * gi[ui]
                    else:
                        d_m[mid] += gr[ui] + 1j * gi[ui]
            for ui, mb_id in enumerate(um):
                mid = int(mb_id)
                mb_n[mid] = mb_n.get(mid, 0) + int(cnts[ui])
    return mb_z, mb_n


def summarize_a1_arm(
    mb_z: dict[str, dict[int, np.ndarray]],
    mb_n: dict[int, int],
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 202,
) -> dict:
    """Summarize single A1 arm including unbiased signed 0-deg projection, bootstrap R CI, phase CI."""
    rng = np.random.default_rng(seed)
    mids = sorted(mb_n.keys())
    B = len(mids)
    n_arr = np.array([mb_n[m] for m in mids], dtype=np.float64)
    n_tot = int(n_arr.sum())
    out: dict = {"n_pairs": n_tot, "n_macroblocks_10kb": B}
    if B < 10 or n_tot < 50:
        out["insufficient_n"] = True
        return out

    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, B))
    boot_ix = rng.integers(0, B, size=(n_boot, B))
    W_boot = np.zeros((n_boot, B), dtype=np.float64)
    for bi in range(n_boot):
        W_boot[bi] = np.bincount(boot_ix[bi], minlength=B)
    n_boot_tot = np.maximum(W_boot @ n_arr, 1.0)  # (n_boot,)

    for m_name in ("rank12", "WW-SS"):
        Z = np.vstack([mb_z[m_name][m] for m in mids])  # (B, F)
        z_bar = Z.sum(axis=0) / n_tot
        s1 = np.abs(z_bar) ** 2
        r_nb, d_nb = narrowband_metrics(s1[:N_ON], s1[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1[:N_ON]))])
        phi = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))
        signed_0 = float(z_bar[F0_IDX].real)

        # Sign-flip permutations (note: tests E[DeltaZ] = 0; broadband can trigger this!)
        z_perm = (signs @ Z) / n_tot
        p_s1 = np.abs(z_perm) ** 2
        p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / (n_perm + 1.0))
        p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1[F0_IDX]))) / (n_perm + 1.0))
        p_signed_0_one = float((1 + np.sum(z_perm[:, F0_IDX].real >= signed_0)) / (n_perm + 1.0))
        var_mb = float(np.sum(np.abs(Z[:, F0_IDX]) ** 2)) / (n_tot ** 2)
        snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_mb, 1e-18)))
        se_re = float(np.sqrt(np.sum(Z[:, F0_IDX].real ** 2)) / n_tot)
        z_signed_0 = float(signed_0 / max(se_re, 1e-18))

        # Vectorized 1,000-draw macro-block bootstrap for signed_0, phase, AND R_nb!
        z_boot_all = (W_boot @ Z) / n_boot_tot[:, None]
        s1_b = np.abs(z_boot_all) ** 2
        max_on_b = np.max(s1_b[:, :N_ON], axis=1)
        max_sb_b = np.maximum(np.max(s1_b[:, N_ON:], axis=1), 1e-30)
        r_b = max_on_b / max_sb_b
        s0_b = z_boot_all[:, F0_IDX].real
        phi_b = np.degrees(np.angle(z_boot_all[:, F0_IDX]))
        phi_ci, phi_se, phi_w = circular_phase_ci_deg(phi, phi_b)

        out[m_name] = {
            "signed_0deg": round(signed_0, 6),
            "signed_0deg_boot95_ci": [round(float(np.percentile(s0_b, 2.5)), 6), round(float(np.percentile(s0_b, 97.5)), 6)],
            "z_signed_0deg": round(z_signed_0, 3),
            "p_signed_0deg_one_sided_flip": round(p_signed_0_one, 5),
            "snr_z_f0": round(snr_z, 3),
            "phi_deg": round(phi, 2),
            "phi_boot95_ci_deg": phi_ci,
            "phi_ci95_width_deg": phi_w,
            "sign_pred": phase_sign(phi),
            "R_nb": round(r_nb, 3),
            "R_nb_boot95_ci": [round(float(np.percentile(r_b, 2.5)), 3), round(float(np.percentile(r_b, 97.5)), 3)],
            "P_star_bp": round(p_star, 3),
            "p_FWER_10kb_flip": round(p_fwer, 5),
            "p_f0_10kb_flip": round(p_f0, 5),
        }
    return out


def compute_a1_cells_minus_naked(
    mb_z_c: dict[str, dict[int, np.ndarray]],
    mb_n_c: dict[int, int],
    mb_z_n: dict[str, dict[int, np.ndarray]],
    mb_n_n: dict[int, int],
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 303,
) -> dict:
    """Primary Track 5 paired contrast: signed cells-minus-naked projected onto 0 deg (minor-groove-out),
    with 1,000 macro-block bootstraps (for signed contrast, phase, and R_nb) and 1,000 variance-stabilized
    10-kb macro-block label-swap permutations!
    """
    rng = np.random.default_rng(seed)
    all_mids = sorted(set(mb_n_c.keys()) | set(mb_n_n.keys()))
    B = len(all_mids)
    nc = np.array([mb_n_c.get(m, 0) for m in all_mids], dtype=np.float64)
    nn = np.array([mb_n_n.get(m, 0) for m in all_mids], dtype=np.float64)
    Nc = float(nc.sum())
    Nn = float(nn.sum())
    if B < 10 or Nc < 50 or Nn < 50:
        return {"insufficient_n": True, "n_cells": int(Nc), "n_naked": int(Nn), "n_macroblocks": B}

    out: dict = {"n_cells": int(Nc), "n_naked": int(Nn), "n_macroblocks_10kb": B}
    boot_ix = rng.integers(0, B, size=(n_boot, B))
    W_boot = np.zeros((n_boot, B), dtype=np.float64)
    for bi in range(n_boot):
        W_boot[bi] = np.bincount(boot_ix[bi], minlength=B)
    nc_b_all = np.maximum(W_boot @ nc, 1.0)
    nn_b_all = np.maximum(W_boot @ nn, 1.0)
    swaps = rng.integers(0, 2, size=(n_perm, B)).astype(np.bool_)
    var_obs = 1.0 / Nc + 1.0 / Nn
    F = ALL_FREQS.size

    for m_name in ("rank12", "WW-SS"):
        Zc = np.vstack([mb_z_c[m_name].get(m, np.zeros(F, dtype=np.complex128)) for m in all_mids])
        Zn = np.vstack([mb_z_n[m_name].get(m, np.zeros(F, dtype=np.complex128)) for m in all_mids])

        z_diff = Zc.sum(axis=0) / Nc - Zn.sum(axis=0) / Nn
        signed_0 = float(z_diff[F0_IDX].real)
        phi_diff = wrap_deg(float(np.degrees(np.angle(z_diff[F0_IDX]))))
        s1_d = np.abs(z_diff) ** 2
        r_d, _ = narrowband_metrics(s1_d[:N_ON], s1_d[N_ON:])

        # Macro-block bootstrap (resampling matched 10-kb blocks jointly across cells & naked!)
        zd_b = (W_boot @ Zc) / nc_b_all[:, None] - (W_boot @ Zn) / nn_b_all[:, None]
        s0_b = zd_b[:, F0_IDX].real
        phi_b = np.degrees(np.angle(zd_b[:, F0_IDX]))
        phi_ci, _, phi_w = circular_phase_ci_deg(phi_diff, phi_b)
        s1_b = np.abs(zd_b) ** 2
        r_b = np.max(s1_b[:, :N_ON], axis=1) / np.maximum(np.max(s1_b[:, N_ON:], axis=1), 1e-30)

        # Variance-stabilized 10-kb macro-block label-swap permutations!
        # Under block-swap vector sw: group A gets Zc where ~sw and Zn where sw; group B gets opposite.
        zc0, zn0 = Zc[:, F0_IDX], Zn[:, F0_IDX]
        s0_perm = np.empty(n_perm, dtype=np.float64)
        for pi in range(n_perm):
            sw = swaps[pi]
            nc_p = float(np.where(sw, nn, nc).sum())
            nn_p = float(np.where(sw, nc, nn).sum())
            if nc_p < 1.0 or nn_p < 1.0:
                s0_perm[pi] = 0.0
                continue
            za = np.where(sw, zn0, zc0).sum() / nc_p
            zb = np.where(sw, zc0, zn0).sum() / nn_p
            scale = np.sqrt(var_obs / (1.0 / nc_p + 1.0 / nn_p))
            s0_perm[pi] = float((za - zb).real * scale)

        p_one = float((1 + np.sum(s0_perm >= signed_0)) / (n_perm + 1.0))
        p_two = float((1 + np.sum(np.abs(s0_perm) >= abs(signed_0))) / (n_perm + 1.0))
        lo95 = float(np.percentile(s0_b, 2.5))
        hi95 = float(np.percentile(s0_b, 97.5))

        out[m_name] = {
            "signed_diff_0deg": round(signed_0, 6),
            "signed_diff_0deg_boot95_ci": [round(lo95, 6), round(hi95, 6)],
            "lower95_gt_0": bool(lo95 > 0.0),
            "p_swap_one_sided_gt0": round(p_one, 5),
            "p_swap_two_sided": round(p_two, 5),
            "phi_diff_deg": round(phi_diff, 2),
            "phi_diff_boot95_ci_deg": phi_ci,
            "phi_diff_ci95_width_deg": phi_w,
            "phi_within_30deg_of_0": bool(abs(phi_diff) <= 30.0),
            "R_nb_diff": round(r_d, 3),
            "R_nb_diff_boot95_ci": [round(float(np.percentile(r_b, 2.5)), 3), round(float(np.percentile(r_b, 97.5)), 3)],
        }
    return out


def _genome_rank12_f0_real(seq: str, P_f0: np.ndarray, w12_conj: np.ndarray) -> np.ndarray:
    """Compute exact real part of rank-12 masked-GLS projection at F0 for every base p in [73, n-75]
    via 1D FFT convolution (bit-for-bit parity to <1e-12 with dinuc16_gls_batch on [p-73 : p+75]).
    """
    b = BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = b.size
    b0, b1 = b[:-1], b[1:]
    valid = (b0 < 4) & (b1 < 4)
    dinuc = np.where(valid, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    w_re = np.zeros(17, dtype=np.float64)
    w_im = np.zeros(17, dtype=np.float64)
    w_re[:16] = w12_conj.real
    w_im[:16] = w12_conj.imag
    xr = w_re[dinuc]
    xi = w_im[dinuc]
    kr = np.ascontiguousarray(P_f0.real[::-1])
    ki = np.ascontiguousarray(P_f0.imag[::-1])
    # Re(sum_j x[p-73+j] * ker[j]) = sum_j (xr * kr_fwd - xi * ki_fwd)
    conv_re = fftconvolve(xr, kr, mode="valid") - fftconvolve(xi, ki, mode="valid")
    out = np.zeros(n, dtype=np.float64)
    out[73 : n - 74] = conv_re
    return out


def run_matched_n_genome_null(
    seqs: dict[str, str],
    valid_mask: dict[str, np.ndarray],
    P_m: np.ndarray,
    tmpl: dict,
    chroms: list[str],
    target_n: int,
    target_n_naked: int | None = None,
    k_mode: str = "6mer",
    n_reps: int = 200,
    seed: int = 707,
) -> dict:
    """Matched-real-N real-genome pseudo-event null (200 independent replicates at ACTUAL post-thinning N!).

    Precomputes exact per-base rank-12 F0 projection across the ENTIRE genome via FFT convolution
    and samples fresh random valid dipyrimidines + fresh local k-mer controls directly from ALL
    matchable valid dipyrimidines genome-wide (~9M-40M sites -> <1% overlap across replicates,
    zero finite-pool variance shrinkage!). Evaluates BOTH:
      1. Single-arm signed_0deg calibration (N = target_n)
      2. Paired two-arm cells-minus-naked Delta_signed(0deg) calibration (N1 = target_n, N2 = target_n_naked)
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    w12_c = tmpl["w12"].conj()
    P_f0 = P_m[:, F0_IDX]
    target_n = int(target_n)
    target_n2 = int(target_n_naked) if (target_n_naked is not None and target_n_naked > 0) else target_n

    # Quick pass: count valid dipyrimidines per chromosome to allocate draws proportionally
    dip_counts = np.zeros(len(chroms), dtype=np.int64)
    for ci, c in enumerate(chroms):
        b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8)]
        vm = valid_mask[c]
        b0, b1 = b[:-1], b[1:]
        is_dip = (((b0 == 1) | (b0 == 3)) & ((b1 == 1) | (b1 == 3))) | (((b0 == 0) | (b0 == 2)) & ((b1 == 0) | (b1 == 2)))
        valid_dip = is_dip & vm[:-1]
        valid_dip[:75] = False
        valid_dip[vm.size - 76 :] = False
        dip_counts[ci] = int(valid_dip.sum())

    probs = dip_counts / max(float(dip_counts.sum()), 1.0)
    n1_by_rep_c = rng.multinomial(target_n, probs, size=n_reps)   # (n_reps, C)
    n2_by_rep_c = rng.multinomial(target_n2, probs, size=n_reps)  # (n_reps, C)

    # Stream chromosome-by-chromosome (peak RAM < 400 MB) and accumulate disjoint 10-kb macro-block sums
    arm1_sum = np.zeros(n_reps, dtype=np.float64)
    arm1_sq = np.zeros(n_reps, dtype=np.float64)
    arm1_n = np.zeros(n_reps, dtype=np.int64)
    arm2_sum = np.zeros(n_reps, dtype=np.float64)
    arm2_sq = np.zeros(n_reps, dtype=np.float64)
    arm2_n = np.zeros(n_reps, dtype=np.int64)
    cross_sq = np.zeros(n_reps, dtype=np.float64)
    n_matchable_total = 0

    for ci, c in enumerate(chroms):
        s = seqs[c]
        vm = valid_mask[c]
        b = BASE_LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        b0, b1 = b[:-1], b[1:]
        is_dip = (((b0 == 1) | (b0 == 3)) & ((b1 == 1) | (b1 == 3))) | (((b0 == 0) | (b0 == 2)) & ((b1 == 0) | (b1 == 2)))
        cand = np.flatnonzero(is_dip & vm[:-1])
        cand = cand[(cand >= 75) & (cand < vm.size - 76)]
        matcher = _KmerLocalMatcher(s, vm, k_mode=k_mode, min_d=200, max_d=500)
        has_m = matcher.has_match_mask(cand)
        matchable = cand[has_m]
        n_m = int(matchable.size)
        n_matchable_total += n_m
        if n_m == 0:
            continue

        z_re = _genome_rank12_f0_real(s, P_f0, w12_c)
        n_mb = (vm.size // 10_000) + 1
        for ri in range(n_reps):
            k1 = min(int(n1_by_rep_c[ri, ci]), n_m)
            k2 = min(int(n2_by_rep_c[ri, ci]), n_m)
            # Arm 1
            if k1 > 0:
                p1 = matchable[rng.choice(n_m, size=k1, replace=False)]
                c1 = matcher.sample_controls(p1, rng)
                ok1 = c1 >= 75
                p1, c1 = p1[ok1], c1[ok1]
                d1 = z_re[p1] - z_re[c1]
                mb1 = p1 // 10_000
                s1_mb = np.bincount(mb1, weights=d1, minlength=n_mb)
                arm1_sum[ri] += float(d1.sum())
                arm1_sq[ri] += float(np.sum(s1_mb * s1_mb))
                arm1_n[ri] += int(p1.size)
            else:
                s1_mb = np.zeros(n_mb, dtype=np.float64)
            # Arm 2 (independent draw for paired cells-minus-naked null)
            if k2 > 0:
                p2 = matchable[rng.choice(n_m, size=k2, replace=False)]
                c2 = matcher.sample_controls(p2, rng)
                ok2 = c2 >= 75
                p2, c2 = p2[ok2], c2[ok2]
                d2 = z_re[p2] - z_re[c2]
                mb2 = p2 // 10_000
                s2_mb = np.bincount(mb2, weights=d2, minlength=n_mb)
                arm2_sum[ri] += float(d2.sum())
                arm2_sq[ri] += float(np.sum(s2_mb * s2_mb))
                arm2_n[ri] += int(p2.size)
            else:
                s2_mb = np.zeros(n_mb, dtype=np.float64)
            cross_sq[ri] += float(np.sum(s1_mb * s2_mb))

    eff_n = int(np.round(np.mean(arm1_n)))
    n1_f = np.maximum(arm1_n.astype(np.float64), 1.0)
    n2_f = np.maximum(arm2_n.astype(np.float64), 1.0)
    s0_vals = arm1_sum / n1_f
    se_vals = np.sqrt(arm1_sq) / n1_f
    z_vals = s0_vals / np.maximum(se_vals, 1e-18)

    rej_one = float(np.mean(z_vals >= 1.64485))        # one-sided alpha=0.05 (signed > 0)
    rej_two = float(np.mean(np.abs(z_vals) >= 1.95996))  # two-sided alpha=0.05

    # Paired two-arm (cells - naked) null calibration using exact final denominators
    s0_diff = arm1_sum / n1_f - arm2_sum / n2_f
    var_diff = np.maximum(arm1_sq / (n1_f * n1_f) + arm2_sq / (n2_f * n2_f) - 2.0 * cross_sq / (n1_f * n2_f), 0.0)
    se_diff = np.sqrt(var_diff)
    z_diff = s0_diff / np.maximum(se_diff, 1e-18)
    rej_diff_one = float(np.mean(z_diff >= 1.64485))
    rej_diff_two = float(np.mean(np.abs(z_diff) >= 1.95996))

    overlap_frac = float(eff_n / max(n_matchable_total, 1))
    print(
        f"  [Matched-N null k={k_mode}] matchable_pool={n_matchable_total:,d} (overlap={100*overlap_frac:.2f}%), "
        f"N_rep={eff_n:,d} (target {target_n:,d}), "
        f"1arm: mean={s0_vals.mean():+.6f} rej1={100*rej_one:.1f}% rej2={100*rej_two:.1f}% | "
        f"2arm-diff: mean={s0_diff.mean():+.6f} rej1={100*rej_diff_one:.1f}% rej2={100*rej_diff_two:.1f}% ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return {
        "k_mode": k_mode,
        "n_matchable_genome_pool": int(n_matchable_total),
        "sampling_fraction": round(overlap_frac, 5),
        "target_n": int(target_n),
        "target_n_naked": int(target_n2),
        "n_per_rep": int(eff_n),
        "n_reps": int(n_reps),
        "mean_signed_0deg": round(float(s0_vals.mean()), 6),
        "sd_signed_0deg": round(float(s0_vals.std(ddof=1)), 6),
        "reject_one_sided_p005": round(rej_one, 4),
        "reject_two_sided_p005": round(rej_two, 4),
        "calibrated_two_sided_in_2_to_8p5pct": bool(0.02 <= rej_two <= 0.085),
        "paired_two_arm_diff": {
            "mean_signed_diff_0deg": round(float(s0_diff.mean()), 6),
            "sd_signed_diff_0deg": round(float(s0_diff.std(ddof=1)), 6),
            "reject_one_sided_p005": round(rej_diff_one, 4),
            "reject_two_sided_p005": round(rej_diff_two, 4),
            "calibrated_two_sided_in_2_to_8p5pct": bool(0.02 <= rej_diff_two <= 0.085),
        },
    }


def run_fly_s2_bridge_overlay(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dyad_bed: Path,
    arms_pos: dict[str, dict[str, np.ndarray]],
    chroms: list[str],
    n_boot: int = 1000,
    n_perm: int = 1000,
    seed: int = 909,
) -> dict:
    """Single unblinding of withheld Drosophila S2 nucleosome dyads (locked shift=0 from sequence-only QC).
    Computes exact 4-mer context-normalized physical overlay r(d) = O(d)/E(d) on half-int offsets
    d in {-72.5, ..., +72.5} (L=146) for UV0hr Rep1, Rep2, Pooled, and Naked DNA, plus direct
    10-kb macro-block cells-minus-naked swap & bootstrap CI!
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    c_to_i = {c: i for i, c in enumerate(chroms)}
    # Load whole-147-bp-valid unique S2 dyads (shift = 0 locked!)
    dy_raw: dict[str, list[int]] = {c: [] for c in chroms}
    with open(dyad_bed, "r", encoding="ascii") as fh:
        for line in fh:
            if not line or line.startswith(("#", "track")):
                continue
            p = line.split("\t")
            c = p[0]
            if c not in dy_raw:
                continue
            pos = (int(p[1]) + int(p[2])) // 2
            if 75 <= pos < len(seqs[c]) - 76 and win_ok[c][pos]:
                dy_raw[c].append(pos)
    dyads = {c: np.unique(np.asarray(v, dtype=np.int64)) for c, v in dy_raw.items()}
    n_dy = sum(a.size for a in dyads.values())

    # Precompute 4-mer dyad background matrix M4[k, d_idx] for half-int offsets d = -72.5..+72.5 (146 slots)
    # A dimer at [p, p+1] relative to dyad y has offset d = (p + 0.5) - y = (p - y) + 0.5 -> slot = p - y + 73 in [0..145]!
    M4 = np.zeros((256, 146), dtype=np.float64)
    k4_by_c = {}
    for c in chroms:
        k4 = _kmer_codes_for_dimer(seqs[c], "4mer")
        k4_by_c[c] = k4
        dy = dyads[c]
        if dy.size == 0:
            continue
        offs = np.arange(-73, 73, dtype=np.int64)  # p = y + off -> d = off + 0.5 in [-72.5..+72.5]
        for st in range(0, dy.size, 25000):
            sub = dy[st : min(st + 25000, dy.size)]
            mat = k4[sub[:, None] + offs[None, :]]  # (B, 146)
            for di in range(146):
                col = mat[:, di]
                col = col[col >= 0]
                M4[:, di] += np.bincount(col, minlength=256)
    P_d_given_k = M4 / np.maximum(M4.sum(axis=1, keepdims=True), 1.0)

    def _overlay_one(pos_by_c: dict[str, np.ndarray]):
        O = np.zeros(146, dtype=np.float64)
        C = np.zeros(256, dtype=np.float64)
        mb_O: dict[int, np.ndarray] = {}
        mb_C: dict[int, np.ndarray] = {}
        n_in = 0
        for c in chroms:
            ps = pos_by_c[c]
            dy = dyads[c]
            k4 = k4_by_c[c]
            ci = c_to_i[c]
            if ps.size == 0 or dy.size == 0:
                continue
            # Find nearest dyad within [-73, +72] for each event p
            idx = np.searchsorted(dy, ps)
            # Check idx-1 and idx (dyads are ~160-190 bp apart, rarely two within 73 bp; iterate both)
            for cand_idx in (idx - 1, idx):
                valid = (cand_idx >= 0) & (cand_idx < dy.size)
                if not np.any(valid):
                    continue
                pv = ps[valid]
                dv = dy[cand_idx[valid]]
                slot = pv - dv + 73
                inw = (slot >= 0) & (slot < 146)
                if not np.any(inw):
                    continue
                pv, slot = pv[inw], slot[inw]
                kc = k4[pv]
                ok = kc >= 0
                pv, slot, kc = pv[ok], slot[ok], kc[ok]
                n_in += int(pv.size)
                O += np.bincount(slot, minlength=146)
                C += np.bincount(kc, minlength=256)
                mbs = ci * 1_000_000 + (pv // 10_000)
                for p_mb in np.unique(mbs):
                    sel = (mbs == p_mb)
                    mid = int(p_mb)
                    if mid not in mb_O:
                        mb_O[mid] = np.bincount(slot[sel], minlength=146).astype(np.float64)
                        mb_C[mid] = np.bincount(kc[sel], minlength=256).astype(np.float64)
                    else:
                        mb_O[mid] += np.bincount(slot[sel], minlength=146)
                        mb_C[mid] += np.bincount(kc[sel], minlength=256)
        E = C @ P_d_given_k
        r = O / np.maximum(E, 1e-6)
        z = s1_coeffs((r - 1.0)[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
        s1 = np.abs(z) ** 2
        r_nb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
        phi = wrap_deg(float(-np.degrees(np.angle(z[F0_IDX]))))
        amp_f0 = float(abs(z[F0_IDX]) / DPSS0_COS_NORM_146)
        # Signed 0-deg physical amplitude: Re(z_f0) / DPSS0_COS_NORM_146 (since phi = -arg(z), Re(z) = |z|cos(phi))
        signed_0 = float(z[F0_IDX].real / DPSS0_COS_NORM_146)
        # 1,000 macro-block bootstraps
        mids = sorted(mb_O.keys())
        B = len(mids)
        O_m = np.vstack([mb_O[m] for m in mids])
        C_m = np.vstack([mb_C[m] for m in mids])
        E_m = C_m @ P_d_given_k
        s0_b = np.empty(n_boot)
        phi_b = np.empty(n_boot)
        r_b = np.empty(n_boot)
        for bi in range(n_boot):
            ix = rng.integers(0, B, size=B)
            rb = O_m[ix].sum(axis=0) / np.maximum(E_m[ix].sum(axis=0), 1e-6)
            zb = s1_coeffs((rb - 1.0)[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
            s1b = np.abs(zb) ** 2
            r_b[bi], _ = narrowband_metrics(s1b[:N_ON], s1b[N_ON:])
            s0_b[bi] = float(zb[F0_IDX].real / DPSS0_COS_NORM_146)
            phi_b[bi] = float(-np.degrees(np.angle(zb[F0_IDX])))
        phi_ci, _, phi_w = circular_phase_ci_deg(phi, phi_b)
        return {
            "n_in_window": n_in,
            "n_macroblocks": B,
            "phi_deg": round(phi, 2),
            "phi_boot95_ci_deg": phi_ci,
            "phi_ci95_width_deg": phi_w,
            "amp_f0": round(amp_f0, 4),
            "signed_0deg_amp": round(signed_0, 4),
            "signed_0deg_boot95_ci": [round(float(np.percentile(s0_b, 2.5)), 4), round(float(np.percentile(s0_b, 97.5)), 4)],
            "R_nb": round(r_nb, 3),
            "R_nb_boot95_ci": [round(float(np.percentile(r_b, 2.5)), 3), round(float(np.percentile(r_b, 97.5)), 3)],
            "r_curve": [round(float(x), 5) for x in r],
        }, mb_O, mb_C

    out_arms = {}
    store = {}
    for name, pos_c in arms_pos.items():
        res, mO, mC = _overlay_one(pos_c)
        out_arms[name] = res
        store[name] = (mO, mC)

    # Paired cells-minus-naked physical contrasts for Rep1, Rep2, Pooled vs Naked
    contrasts = {}
    mO_n, mC_n = store["Naked_DNA"]
    for cname in ("UV0hr_Rep1", "UV0hr_Rep2", "UV0hr_Pooled"):
        mO_c, mC_c = store[cname]
        mids = sorted(set(mO_c.keys()) | set(mO_n.keys()))
        B = len(mids)
        Oc = np.vstack([mO_c.get(m, np.zeros(146)) for m in mids])
        Cc = np.vstack([mC_c.get(m, np.zeros(256)) for m in mids])
        On = np.vstack([mO_n.get(m, np.zeros(146)) for m in mids])
        Cn = np.vstack([mC_n.get(m, np.zeros(256)) for m in mids])
        Ec = Cc @ P_d_given_k
        En = Cn @ P_d_given_k
        rc = Oc.sum(axis=0) / np.maximum(Ec.sum(axis=0), 1e-6)
        rn = On.sum(axis=0) / np.maximum(En.sum(axis=0), 1e-6)
        zd = s1_coeffs((rc - rn)[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
        s0 = float(zd[F0_IDX].real / DPSS0_COS_NORM_146)
        phi_d = wrap_deg(float(-np.degrees(np.angle(zd[F0_IDX]))))
        s0_b = np.empty(n_boot)
        phi_b = np.empty(n_boot)
        for bi in range(n_boot):
            ix = rng.integers(0, B, size=B)
            rbc = Oc[ix].sum(axis=0) / np.maximum(Ec[ix].sum(axis=0), 1e-6)
            rbn = On[ix].sum(axis=0) / np.maximum(En[ix].sum(axis=0), 1e-6)
            zb = s1_coeffs((rbc - rbn)[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
            s0_b[bi] = float(zb[F0_IDX].real / DPSS0_COS_NORM_146)
            phi_b[bi] = float(-np.degrees(np.angle(zb[F0_IDX])))
        phi_ci, _, phi_w = circular_phase_ci_deg(phi_d, phi_b)
        # Variance-stabilized swap
        Nc_t = float(Oc.sum())
        Nn_t = float(On.sum())
        var_obs = 1.0 / Nc_t + 1.0 / Nn_t
        s0_p = np.empty(n_perm)
        for pi in range(n_perm):
            sw = rng.integers(0, 2, size=B).astype(np.bool_)
            Oa = np.where(sw[:, None], On, Oc).sum(axis=0)
            Ea = np.where(sw[:, None], En, Ec).sum(axis=0)
            Ob = np.where(sw[:, None], Oc, On).sum(axis=0)
            Eb = np.where(sw[:, None], Ec, En).sum(axis=0)
            na, nb = max(float(Oa.sum()), 1.0), max(float(Ob.sum()), 1.0)
            zp = s1_coeffs((Oa / np.maximum(Ea, 1e-6) - Ob / np.maximum(Eb, 1e-6))[None, :], T_STEP_146, np.array([F0]), detrend=True)[0, 0]
            s0_p[pi] = float(zp.real / DPSS0_COS_NORM_146) * np.sqrt(var_obs / (1.0 / na + 1.0 / nb))
        p_one = float((1 + np.sum(s0_p >= s0)) / (n_perm + 1.0))
        contrasts[f"{cname}_minus_Naked"] = {
            "signed_diff_0deg_amp": round(s0, 4),
            "signed_diff_0deg_boot95_ci": [round(float(np.percentile(s0_b, 2.5)), 4), round(float(np.percentile(s0_b, 97.5)), 4)],
            "p_swap_one_sided_gt0": round(p_one, 5),
            "phi_diff_deg": round(phi_d, 2),
            "phi_diff_boot95_ci_deg": phi_ci,
            "phi_diff_ci95_width_deg": phi_w,
        }
    print(f"  [Fly S2 Bridge Overlay] n_dyads={n_dy:,d} completed in {time.time()-t0:.1f}s", flush=True)
    return {"n_valid_s2_dyads": n_dy, "locked_shift_bp": 0, "arms": out_arms, "paired_contrasts": contrasts}


def main() -> None:
    t0 = time.time()
    print("=== Track 5 Single-Shot Cross-Phylum Execution (Prereg 9ed0811) ===", flush=True)
    tmpls = load_mouse_templates()
    tmpl6 = tmpls[6]
    P_m6 = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss", nw=1.0)

    # =========================================================================
    # PART 1: DROSOPHILA MELANOGASTER (dm6, GSE267055) + WITHHELD S2 BRIDGE
    # =========================================================================
    print("\n[1/2] Drosophila melanogaster (dm6, GSE267055)...", flush=True)
    dm6_seqs = load_fasta(EXT_DIR / "dm6/dm6.fa.gz", DM6_CHROMS)
    dm6_win = load_npz_dict(EXT_DIR / "dm6/dm6_whole147_mask.npz", DM6_CHROMS)
    dm6_win148 = to_half_int_148_mask(dm6_win)
    dm_dir = EXT_DIR / "dm6/gse267055"

    dm_raw = {
        "UV0hr_Rep1": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259006_*.wig.gz")), DM6_CHROMS),
        "UV0hr_Rep2": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259007_*.wig.gz")), DM6_CHROMS),
        "Naked_DNA": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259008_*.wig.gz")), DM6_CHROMS),
    }
    dm_raw["UV0hr_Pooled"] = {c: np.unique(np.concatenate([dm_raw["UV0hr_Rep1"][c], dm_raw["UV0hr_Rep2"][c]])) for c in DM6_CHROMS}

    dm_thin, dm_counts = {}, {}
    for i, (nm, raw) in enumerate(dm_raw.items()):
        dm_thin[nm], dm_counts[nm] = filter_and_thin(raw, dm6_win148, min_dist=200, seed=1001 + i * 31)
        print(f"  dm6 {nm:14s}: {dm_counts[nm]}", flush=True)

    dm_a1_by_k = {}
    for k_mode in ("6mer", "4mer", "3mer"):
        mb_store = {}
        arm_res = {}
        for i, nm in enumerate(("UV0hr_Rep1", "UV0hr_Rep2", "UV0hr_Pooled", "Naked_DNA")):
            ctrl = match_local_kmer_controls(dm_thin[nm], dm6_seqs, dm6_win148, k_mode=k_mode, seed=1200 + i * 17)
            mz, mn = compute_a1_macroblocks(dm_thin[nm], ctrl, dm6_seqs, P_m6, tmpl6, DM6_CHROMS)
            mb_store[nm] = (mz, mn)
            arm_res[nm] = summarize_a1_arm(mz, mn, seed=1300 + i * 19)
            arm_res[nm]["match_rate"] = round(arm_res[nm]["n_pairs"] / max(dm_counts[nm]["n_thinned_200bp"], 1), 4)
        contrasts = {}
        for i, cname in enumerate(("UV0hr_Rep1", "UV0hr_Rep2", "UV0hr_Pooled")):
            contrasts[f"{cname}_minus_Naked"] = compute_a1_cells_minus_naked(
                mb_store[cname][0], mb_store[cname][1], mb_store["Naked_DNA"][0], mb_store["Naked_DNA"][1], seed=1400 + i * 23
            )
        dm_a1_by_k[k_mode] = {"arms": arm_res, "paired_contrasts": contrasts}
        c1 = contrasts["UV0hr_Rep1_minus_Naked"]["rank12"]
        c2 = contrasts["UV0hr_Rep2_minus_Naked"]["rank12"]
        print(
            f"  [dm6 A1 k={k_mode}] Rep1-Naked: s0={c1['signed_diff_0deg']:+.5f} CI={c1['signed_diff_0deg_boot95_ci']} phi={c1['phi_diff_deg']:+.1f}° p={c1['p_swap_one_sided_gt0']} | "
            f"Rep2-Naked: s0={c2['signed_diff_0deg']:+.5f} CI={c2['signed_diff_0deg_boot95_ci']} phi={c2['phi_diff_deg']:+.1f}° p={c2['p_swap_one_sided_gt0']}",
            flush=True,
        )

    dm_target_n = dm_a1_by_k["6mer"]["arms"]["UV0hr_Rep1"]["n_pairs"]
    dm_target_n_nak = dm_a1_by_k["6mer"]["arms"]["Naked_DNA"]["n_pairs"]
    dm_null = run_matched_n_genome_null(
        dm6_seqs, dm6_win148, P_m6, tmpl6, DM6_CHROMS,
        target_n=dm_target_n, target_n_naked=dm_target_n_nak, k_mode="6mer", n_reps=200, seed=1501,
    )

    print("\n  Unblinding withheld Drosophila S2 dyad bridge (locked shift=0)...", flush=True)
    dm_bridge = run_fly_s2_bridge_overlay(dm6_seqs, dm6_win, EXT_DIR / "dm6/S2_nucleosome_map.bed", dm_thin, DM6_CHROMS, seed=1601)
    for k, v in dm_bridge["paired_contrasts"].items():
        print(f"    [S2 Bridge {k}] signed_amp={v['signed_diff_0deg_amp']:+.4f} CI={v['signed_diff_0deg_boot95_ci']} phi={v['phi_diff_deg']:+.1f}° p={v['p_swap_one_sided_gt0']}", flush=True)

    # =========================================================================
    # PART 2: CAENORHABDITIS ELEGANS (ce11, GSE280347) — PATC STRATIFIED
    # =========================================================================
    print("\n[2/2] Caenorhabditis elegans (ce11, GSE280347)...", flush=True)
    ce11_seqs = load_fasta(EXT_DIR / "ce11/ce11.fa.gz", CE11_CHROMS)
    ce11_win = load_npz_dict(EXT_DIR / "ce11/ce11_whole147_mask.npz", CE11_CHROMS)
    ce11_win148 = to_half_int_148_mask(ce11_win)
    ce11_patc = load_npz_dict(EXT_DIR / "ce11/ce11_patc_scores.npz", CE11_CHROMS)

    # Build strict whole-148-bp PATC strata masks (combining whole-148-bp mask with PATC window flags):
    # bit 0 (1) = PATC >= 100, bit 1 (2) = PATC >= 275; checks EVERY base in half-int window [p-73, p+74]
    ce_strata = {
        "whole_genome": ce11_win148,
        "outside_PATC_strict_100": {},
        "outside_PATC_275": {},
        "inside_PATC_100": {},
        "inside_PATC_275": {},
    }
    for c in CE11_CHROMS:
        pm = ce11_patc[c]
        p100 = (pm & 1) > 0
        p275 = (pm & 2) > 0
        n = pm.size
        cs100 = np.concatenate(([0], np.cumsum(p100, dtype=np.int32)))
        cs275 = np.concatenate(([0], np.cumsum(p275, dtype=np.int32)))
        win_has_p100 = np.zeros(n, dtype=np.bool_)
        win_has_p275 = np.zeros(n, dtype=np.bool_)
        # Half-integer dimer window [p-73, p+74] = 148 bases -> cs[p+75] - cs[p-73]
        win_has_p100[73 : n - 74] = (cs100[148 : n + 1] - cs100[0 : n - 147]) > 0
        win_has_p275[73 : n - 74] = (cs275[148 : n + 1] - cs275[0 : n - 147]) > 0
        ce_strata["outside_PATC_strict_100"][c] = ce11_win148[c] & (~win_has_p100)
        ce_strata["outside_PATC_275"][c] = ce11_win148[c] & (~win_has_p275)
        ce_strata["inside_PATC_100"][c] = ce11_win148[c] & win_has_p100
        ce_strata["inside_PATC_275"][c] = ce11_win148[c] & win_has_p275

    ce_dir = EXT_DIR / "ce11/gse280347"
    ce_specs = {
        # PRIMARY 0h CPD + paired naked + No-UV (each replicate separately + pooled)
        "CPD_0h_Rep1": [ce_dir / "GSM8595188_R1WTL1CPD0h_dip.bed.gz"],
        "CPD_0h_Rep2": [ce_dir / "GSM8595189_R2WTL1CPD0h_dip.bed.gz"],
        "CPD_nak_Rep1": [ce_dir / "GSM9094672_R1WTL1CPDnak_dip.bed.gz"],
        "CPD_nak_Rep2": [ce_dir / "GSM9094676_R2WTL1CPDnak_dip.bed.gz"],
        "CPD_noUV_Rep1": [ce_dir / "GSM9097180_R1WTL1CPDnoUV_dip.bed.gz"],
        "CPD_noUV_Rep2": [ce_dir / "GSM9094677_R2WTL1CPDnoUV_dip.bed.gz"],
        # DESCRIPTIVE repair time course (8h, 24h, 48h CPD)
        "CPD_8h_Rep1": [ce_dir / "GSM8595190_R1WTL1CPD8h_dip.bed.gz"],
        "CPD_8h_Rep2": [ce_dir / "GSM8595191_R2WTL1CPD8h_dip.bed.gz"],
        "CPD_24h_Rep1": [ce_dir / "GSM8595192_R1WTL1CPD24h_dip.bed.gz"],
        "CPD_24h_Rep2": [ce_dir / "GSM8595193_R2WTL1CPD24h_dip.bed.gz"],
        "CPD_48h_Rep1": [ce_dir / "GSM8595194_R1WTL1CPD48h_dip.bed.gz"],
        "CPD_48h_Rep2": [ce_dir / "GSM8595195_R2WTL1CPD48h_dip.bed.gz"],
        # EXPLORATORY (6-4)PP (0h, naked, noUV)
        "64PP_0h_Rep1": [ce_dir / "GSM8595180_R1WTL1640h_dip.bed.gz"],
        "64PP_0h_Rep2": [ce_dir / "GSM8595181_R2WTL1640h_dip.bed.gz"],
        "64PP_nak_Rep1": [ce_dir / "GSM9094670_R1WTL164nak_dip.bed.gz"],
        "64PP_nak_Rep2": [ce_dir / "GSM9094674_R2WTL164nak_dip.bed.gz"],
        "64PP_noUV_Rep1": [ce_dir / "GSM9097179_R1WTL164noUV_dip.bed.gz"],
        "64PP_noUV_Rep2": [ce_dir / "GSM9094675_R2WTL164noUV_dip.bed.gz"],
    }

    ce_raw = {nm: parse_ce11_beds(paths, CE11_CHROMS) for nm, paths in ce_specs.items()}
    ce_raw["CPD_0h_Pooled"] = {c: np.unique(np.concatenate([ce_raw["CPD_0h_Rep1"][c], ce_raw["CPD_0h_Rep2"][c]])) for c in CE11_CHROMS}
    ce_raw["CPD_nak_Pooled"] = {c: np.unique(np.concatenate([ce_raw["CPD_nak_Rep1"][c], ce_raw["CPD_nak_Rep2"][c]])) for c in CE11_CHROMS}

    # Primary stratified analysis on 0h CPD, naked, noUV across all 5 PATC strata & k_modes (6mer primary + 4mer + 3mer)
    ce_arm_names = ("CPD_0h_Rep1", "CPD_0h_Rep2", "CPD_0h_Pooled", "CPD_nak_Rep1", "CPD_nak_Rep2", "CPD_nak_Pooled", "CPD_noUV_Rep1", "CPD_noUV_Rep2")
    ce_primary = {}
    nak_mb_np = {}
    for st_name in ("outside_PATC_strict_100", "outside_PATC_275", "inside_PATC_100", "inside_PATC_275", "whole_genome"):
        vm = ce_strata[st_name]
        k_list = ("6mer", "4mer", "3mer") if st_name in ("outside_PATC_strict_100", "outside_PATC_275", "whole_genome") else ("6mer", "4mer")
        ce_primary[st_name] = {}
        st_thin, st_counts = {}, {}
        for i, nm in enumerate(ce_arm_names):
            st_thin[nm], st_counts[nm] = filter_and_thin(ce_raw[nm], vm, min_dist=200, seed=2000 + i * 17)
        for k_mode in k_list:
            mb_s = {}
            arm_r = {}
            for i, nm in enumerate(ce_arm_names):
                ctrl = match_local_kmer_controls(st_thin[nm], ce11_seqs, vm, k_mode=k_mode, seed=2200 + i * 23)
                mz, mn = compute_a1_macroblocks(st_thin[nm], ctrl, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
                mb_s[nm] = (mz, mn)
                arm_r[nm] = summarize_a1_arm(mz, mn, seed=2300 + i * 29)
                arm_r[nm]["counts"] = st_counts[nm]
                arm_r[nm]["match_rate"] = round(arm_r[nm]["n_pairs"] / max(st_counts[nm]["n_thinned_200bp"], 1), 4)
            if st_name == "outside_PATC_strict_100" and k_mode == "6mer":
                nak_mb_np["CPD_nak_Rep1"] = mb_s["CPD_nak_Rep1"]
                nak_mb_np["CPD_nak_Rep2"] = mb_s["CPD_nak_Rep2"]
            # Paired replicate-matched contrasts + pooled-naked cross-checks
            contrasts = {
                "CPD_0h_Rep1_minus_nak_Rep1": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep1"][0], mb_s["CPD_0h_Rep1"][1], mb_s["CPD_nak_Rep1"][0], mb_s["CPD_nak_Rep1"][1], seed=2401),
                "CPD_0h_Rep2_minus_nak_Rep2": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep2"][0], mb_s["CPD_0h_Rep2"][1], mb_s["CPD_nak_Rep2"][0], mb_s["CPD_nak_Rep2"][1], seed=2402),
                "CPD_0h_Rep1_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep1"][0], mb_s["CPD_0h_Rep1"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2405),
                "CPD_0h_Rep2_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep2"][0], mb_s["CPD_0h_Rep2"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2406),
                "CPD_0h_Pooled_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Pooled"][0], mb_s["CPD_0h_Pooled"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2407),
                "CPD_noUV_Rep1_minus_nak_Rep1": compute_a1_cells_minus_naked(mb_s["CPD_noUV_Rep1"][0], mb_s["CPD_noUV_Rep1"][1], mb_s["CPD_nak_Rep1"][0], mb_s["CPD_nak_Rep1"][1], seed=2403),
                "CPD_noUV_Rep2_minus_nak_Rep2": compute_a1_cells_minus_naked(mb_s["CPD_noUV_Rep2"][0], mb_s["CPD_noUV_Rep2"][1], mb_s["CPD_nak_Rep2"][0], mb_s["CPD_nak_Rep2"][1], seed=2404),
            }
            ce_primary[st_name][k_mode] = {"arms": arm_r, "paired_contrasts": contrasts}
            r1 = contrasts["CPD_0h_Rep1_minus_nak_Rep1"].get("rank12")
            r2 = contrasts["CPD_0h_Rep2_minus_nak_Rep2"].get("rank12")
            n1 = arm_r["CPD_nak_Rep1"].get("rank12")
            u1 = arm_r["CPD_noUV_Rep1"].get("rank12")
            if r1 and r2 and n1 and u1:
                print(
                    f"  [ce11 {st_name:23s} k={k_mode}] "
                    f"R1-nak: s0={r1['signed_diff_0deg']:+.5f} CI={r1['signed_diff_0deg_boot95_ci']} phi={r1['phi_diff_deg']:+.1f}° p={r1['p_swap_one_sided_gt0']} | "
                    f"R2-nak: s0={r2['signed_diff_0deg']:+.5f} CI={r2['signed_diff_0deg_boot95_ci']} phi={r2['phi_diff_deg']:+.1f}° p={r2['p_swap_one_sided_gt0']} | "
                    f"nak_alone s0={n1['signed_0deg']:+.5f} | noUV_alone s0={u1['signed_0deg']:+.5f}",
                    flush=True,
                )
            else:
                print(f"  [ce11 {st_name:23s} k={k_mode}] insufficient_n in one or more arms", flush=True)

    # Matched-N real-genome null on ce11 (outside_PATC_strict_100, outside_PATC_275, AND whole_genome)
    ce_null_nonpatc = run_matched_n_genome_null(
        ce11_seqs, ce_strata["outside_PATC_strict_100"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", n_reps=200, seed=2501,
    )
    ce_null_nonpatc275 = run_matched_n_genome_null(
        ce11_seqs, ce_strata["outside_PATC_275"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", n_reps=200, seed=2503,
    )
    ce_null_wg = run_matched_n_genome_null(
        ce11_seqs, ce_strata["whole_genome"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["whole_genome"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["whole_genome"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", n_reps=200, seed=2502,
    )

    # DESCRIPTIVE 8h / 24h / 48h CPD repair time series (outside_PATC_strict_100, 6mer)
    print("\n  Running DESCRIPTIVE C. elegans CPD 8h/24h/48h repair time course (outside PATC, 6-mer)...", flush=True)
    vm_np = ce_strata["outside_PATC_strict_100"]

    ce_descriptive_repair = {}
    for i, (tp, rep, nak_key) in enumerate([
        ("8h", "Rep1", "CPD_nak_Rep1"), ("8h", "Rep2", "CPD_nak_Rep2"),
        ("24h", "Rep1", "CPD_nak_Rep1"), ("24h", "Rep2", "CPD_nak_Rep2"),
        ("48h", "Rep1", "CPD_nak_Rep1"), ("48h", "Rep2", "CPD_nak_Rep2"),
    ]):
        nm = f"CPD_{tp}_{rep}"
        th, cnt = filter_and_thin(ce_raw[nm], vm_np, min_dist=200, seed=2600 + i * 17)
        ctrl = match_local_kmer_controls(th, ce11_seqs, vm_np, k_mode="6mer", seed=2650 + i * 19)
        mz, mn = compute_a1_macroblocks(th, ctrl, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
        arm = summarize_a1_arm(mz, mn, seed=2700 + i * 23)
        arm["counts"] = cnt
        con = compute_a1_cells_minus_naked(mz, mn, nak_mb_np[nak_key][0], nak_mb_np[nak_key][1], seed=2750 + i * 29)
        ce_descriptive_repair[nm] = {"arm": arm, "minus_naked": con}
        c_r = con["rank12"]
        print(f"    [DESCRIPTIVE {nm:12s}] s0={c_r['signed_diff_0deg']:+.5f} CI={c_r['signed_diff_0deg_boot95_ci']} phi={c_r['phi_diff_deg']:+.1f}°", flush=True)

    # EXPLORATORY (6-4)PP (0h vs naked + noUV, outside_PATC_strict_100, 6mer)
    print("\n  Running EXPLORATORY C. elegans (6-4)PP 0h/naked/noUV (outside PATC, 6-mer)...", flush=True)
    ce_exploratory_64 = {"arms": {}, "paired_contrasts": {}}
    mb_64 = {}
    for i, nm in enumerate(("64PP_0h_Rep1", "64PP_0h_Rep2", "64PP_nak_Rep1", "64PP_nak_Rep2", "64PP_noUV_Rep1", "64PP_noUV_Rep2")):
        th, cnt = filter_and_thin(ce_raw[nm], vm_np, min_dist=200, seed=2800 + i * 17)
        ctrl = match_local_kmer_controls(th, ce11_seqs, vm_np, k_mode="6mer", seed=2850 + i * 19)
        mz, mn = compute_a1_macroblocks(th, ctrl, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
        mb_64[nm] = (mz, mn)
        arm = summarize_a1_arm(mz, mn, seed=2900 + i * 23)
        arm["counts"] = cnt
        ce_exploratory_64["arms"][nm] = arm
    ce_exploratory_64["paired_contrasts"]["64PP_0h_Rep1_minus_nak_Rep1"] = compute_a1_cells_minus_naked(
        mb_64["64PP_0h_Rep1"][0], mb_64["64PP_0h_Rep1"][1], mb_64["64PP_nak_Rep1"][0], mb_64["64PP_nak_Rep1"][1], seed=2951
    )
    ce_exploratory_64["paired_contrasts"]["64PP_0h_Rep2_minus_nak_Rep2"] = compute_a1_cells_minus_naked(
        mb_64["64PP_0h_Rep2"][0], mb_64["64PP_0h_Rep2"][1], mb_64["64PP_nak_Rep2"][0], mb_64["64PP_nak_Rep2"][1], seed=2952
    )
    for k, v in ce_exploratory_64["paired_contrasts"].items():
        r = v["rank12"]
        print(f"    [EXPLORATORY {k}] s0={r['signed_diff_0deg']:+.5f} CI={r['signed_diff_0deg_boot95_ci']} phi={r['phi_diff_deg']:+.1f}°", flush=True)

    # Evaluate pre-registered pass criteria automatically
    dm_r1 = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Rep1_minus_Naked"]["rank12"]
    dm_r2 = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Rep2_minus_Naked"]["rank12"]
    dm_br = dm_bridge["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]
    dm_mf_pool = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]["rank12"]
    bridge_dphi = abs(wrap_deg(dm_br["phi_diff_deg"] - dm_mf_pool["phi_diff_deg"]))
    bridge_dphi_r1 = abs(wrap_deg(dm_bridge["paired_contrasts"]["UV0hr_Rep1_minus_Naked"]["phi_diff_deg"] - dm_r1["phi_diff_deg"]))
    bridge_dphi_r2 = abs(wrap_deg(dm_bridge["paired_contrasts"]["UV0hr_Rep2_minus_Naked"]["phi_diff_deg"] - dm_r2["phi_diff_deg"]))

    ce_r1 = ce_primary["outside_PATC_strict_100"]["6mer"]["paired_contrasts"]["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"]
    ce_r2 = ce_primary["outside_PATC_strict_100"]["6mer"]["paired_contrasts"]["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"]
    ce_u1 = ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_noUV_Rep1"]["rank12"]
    ce_u2 = ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_noUV_Rep2"]["rank12"]

    ce275_r1 = ce_primary["outside_PATC_275"]["6mer"]["paired_contrasts"]["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"]
    ce275_r2 = ce_primary["outside_PATC_275"]["6mer"]["paired_contrasts"]["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"]
    ce275_u1 = ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_noUV_Rep1"]["rank12"]
    ce275_u2 = ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_noUV_Rep2"]["rank12"]

    verdicts = {
        "drosophila_primary_6mer": {
            "rep1_lower95_gt_0": dm_r1["lower95_gt_0"],
            "rep2_lower95_gt_0": dm_r2["lower95_gt_0"],
            "rep1_phi_within_30_of_0": dm_r1["phi_within_30deg_of_0"],
            "rep2_phi_within_30_of_0": dm_r2["phi_within_30deg_of_0"],
            "noUV_note": "GSM8259005 deposited summary dinucleotide counts only (no genomic coordinates); paired naked DNA serves as sequence control.",
            "matched_N_null_calibrated": dm_null["calibrated_two_sided_in_2_to_8p5pct"],
            "matched_N_paired_diff_null_calibrated": dm_null["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
            "fly_bridge_dphi_deg": round(bridge_dphi, 2),
            "fly_bridge_dphi_rep1_deg": round(bridge_dphi_r1, 2),
            "fly_bridge_dphi_rep2_deg": round(bridge_dphi_r2, 2),
            "fly_bridge_within_30deg": bool(bridge_dphi <= 30.0 and dm_br["signed_diff_0deg_boot95_ci"][0] > 0.0),
        },
        "celegans_primary_outside_PATC_275_6mer": {
            "rep1_lower95_gt_0": ce275_r1["lower95_gt_0"],
            "rep2_lower95_gt_0": ce275_r2["lower95_gt_0"],
            "rep1_phi_within_30_of_0": ce275_r1["phi_within_30deg_of_0"],
            "rep2_phi_within_30_of_0": ce275_r2["phi_within_30deg_of_0"],
            "noUV_rep1_null": bool(ce275_u1["signed_0deg_boot95_ci"][0] <= 0.0 or ce275_u1["p_signed_0deg_one_sided_flip"] > 0.05),
            "noUV_rep2_null": bool(ce275_u2["signed_0deg_boot95_ci"][0] <= 0.0 or ce275_u2["p_signed_0deg_one_sided_flip"] > 0.05),
            "matched_N_null_calibrated": ce_null_nonpatc275["calibrated_two_sided_in_2_to_8p5pct"],
            "matched_N_paired_diff_null_calibrated": ce_null_nonpatc275["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
        },
        "celegans_primary_outside_PATC_strict_100_6mer": {
            "rep1_lower95_gt_0": ce_r1["lower95_gt_0"],
            "rep2_lower95_gt_0": ce_r2["lower95_gt_0"],
            "rep1_phi_within_30_of_0": ce_r1["phi_within_30deg_of_0"],
            "rep2_phi_within_30_of_0": ce_r2["phi_within_30deg_of_0"],
            "noUV_rep1_null": bool(ce_u1["signed_0deg_boot95_ci"][0] <= 0.0 or ce_u1["p_signed_0deg_one_sided_flip"] > 0.05),
            "noUV_rep2_null": bool(ce_u2["signed_0deg_boot95_ci"][0] <= 0.0 or ce_u2["p_signed_0deg_one_sided_flip"] > 0.05),
            "matched_N_null_calibrated": ce_null_nonpatc["calibrated_two_sided_in_2_to_8p5pct"],
            "matched_N_paired_diff_null_calibrated": ce_null_nonpatc["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
        },
    }

    out = {
        "experiment": "Track5_CrossPhylum_ZeroMap_UV_Drosophila_Celegans",
        "prereg_tag": "prereg-v2-crossphylum-healthy-cfdna",
        "prereg_commit": "9ed0811",
        "frozen_template": "weft_phase/data/mouse_esc_templates_v1.json (M=6 bp, mouse ESC GSE82127 only)",
        "runtime_sec": round(time.time() - t0, 1),
        "verdicts": verdicts,
        "drosophila_GSE267055": {
            "counts": dm_counts,
            "A1_mapfree_by_kmer": dm_a1_by_k,
            "matched_N_pseudo_event_null": dm_null,
            "withheld_S2_dyad_bridge": dm_bridge,
        },
        "celegans_GSE280347": {
            "chemical_map_status": "No base-pair-resolution chemical nucleosome map (MNase maps exist)",
            "primary_0h_CPD_by_PATC_stratum": ce_primary,
            "matched_N_pseudo_event_null_outside_PATC_strict_100": ce_null_nonpatc,
            "matched_N_pseudo_event_null_outside_PATC_275": ce_null_nonpatc275,
            "matched_N_pseudo_event_null_whole_genome": ce_null_wg,
            "descriptive_CPD_repair_timecourse_outside_PATC": ce_descriptive_repair,
            "exploratory_64PP_outside_PATC": ce_exploratory_64,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n=== TRACK 5 VERDICTS ===\n{json.dumps(verdicts, indent=2)}")
    print(f"\nDONE in {time.time() - t0:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
