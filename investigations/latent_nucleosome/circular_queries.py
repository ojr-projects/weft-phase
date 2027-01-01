"""Increment-3 posterior circular moments, common-hole queries, and disjoint-tract transport.

Implements ``01_METHOD.md`` §1, §3 & §4.C and ``REVIEW_01_METHOD_AND_TOOL_ARCH.md`` §3:
support-subtracted ``delta_R1 = R_1 - R_{1,B}``, posterior vs moment link integration,
common-hole motif exclusion, ``MCMC-S3`` synonymous-codon residual ``WW-SS``, ``100-kb``
block-clustered disjoint-tract phase transport across ``g in (12, 25, 42, 60, 100)`` bp
(plus overlapping broken oracle & unrelated-right-half null), and ``pos_lab`` bridges.
Zero bare ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass
import math
from typing import Any
import numpy as np
from scipy.special import expit
from scipy.stats import chi2, f as f_dist, norm
from investigations.latent_nucleosome.coordinates import CANONICAL_PHI0, OMEGA_10P3, canonical_register, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import (
    ChromFieldTrack, PrefixSum3x3TrigGLS, extract_12term_baseline_features, project_sequence_field,
)
from investigations.tree_of_life.pos_lab.inference_bounds import (
    FiellerPhaseCIResult, TOSTEquivalenceResult, disk_tost_equivalence, fieller_phase_ci,
)
from investigations.tree_of_life.pos_lab.masking_gls import WW_SS_LUT

_CODON_TO_AA: np.ndarray = np.array([
    11, 14, 11, 14, 16, 16, 16, 16, 15, 17, 15, 17, 10, 10, 12, 10, 6, 8, 6, 8, 13, 13, 13, 13, 15, 15, 15, 15, 9, 9, 9, 9,
    3, 2, 3, 2, 0, 0, 0, 0, 7, 7, 7, 7, 18, 18, 18, 18, 20, 19, 20, 19, 17, 17, 17, 17, 20, 1, 5, 1, 9, 4, 9, 4,
], dtype=np.int8)
_CODON_BASES: np.ndarray = np.array([[(c >> 4) & 3, (c >> 2) & 3, c & 3] for c in range(64)], dtype=np.uint8)
_SHIFTS_MCMC_S3: tuple[tuple[int, int, int], ...] = ((0, 0, 0), (1, 1, 1), (0, 1, 1), (2, 0, 1))

@dataclass(frozen=True)
class CircularMomentsResult:
    R1: np.ndarray | complex; R2: np.ndarray | complex; R1_baseline: np.ndarray | complex; R2_baseline: np.ndarray | complex
    delta_R1: np.ndarray | complex; concentration: np.ndarray | float; delta_concentration: np.ndarray | float
    mean_phase: np.ndarray | float; delta_mean_phase: np.ndarray | float
    def to_dict(self) -> dict[str, Any]: return asdict(self)
    def __getitem__(self, key: str) -> Any: return getattr(self, key)

@dataclass(frozen=True)
class PosteriorLinkComparisonResult:
    posterior_expectation: np.ndarray | float; moment_plugin_r1: np.ndarray | float; moment_second_order_r1_r2: np.ndarray | float
    jensen_gap: np.ndarray | float; cos_variance: np.ndarray | float; R1: np.ndarray | complex; R2: np.ndarray | complex
    def to_dict(self) -> dict[str, Any]: return asdict(self)
    def __getitem__(self, key: str) -> Any: return getattr(self, key)

@dataclass(frozen=True)
class CommonHoleFieldResult:
    field: ChromFieldTrack; common_hard_mask: np.ndarray; candidate_centers: np.ndarray | None
    re_z: np.ndarray; im_z: np.ndarray; canonical_reg: np.ndarray; X_B: np.ndarray | None; valid: np.ndarray
    def __getitem__(self, key: str) -> Any: return getattr(self, key)

def _normalize_prob_rows(probs_in: np.ndarray | Sequence[float]) -> tuple[np.ndarray, bool]:
    arr = np.asarray(probs_in, dtype=np.float64)
    if arr.ndim not in (1, 2): raise ValueError(f"probs must be 1D or 2D, got shape {arr.shape}")
    p2, is_1d = (arr[None, :], True) if arr.ndim == 1 else (arr, False)
    if p2.shape[1] == 0 or not np.all(np.isfinite(p2)) or np.any(p2 < -1e-15):
        raise ValueError("probs must be non-empty, finite, and non-negative")
    p2 = np.maximum(p2, 0.0)
    sums = np.sum(p2, axis=1, keepdims=True)
    if np.any(sums <= 0.0): raise ValueError("Every probability row must have positive total mass")
    return p2 / sums, is_1d


def _parse_strand_sign(strand: int | str | Sequence[Any] | np.ndarray, n_rows: int) -> np.ndarray:
    if isinstance(strand, str):
        if strand not in ("+", "-"): raise ValueError(f"strand must be '+' or '-', got {strand!r}")
        return np.full((n_rows, 1), 1.0 if strand == "+" else -1.0, dtype=np.float64)
    s_arr = np.asarray(strand)
    if s_arr.ndim == 0:
        if int(s_arr) not in (1, -1): raise ValueError(f"strand must be +1 or -1, got {strand!r}")
        return np.full((n_rows, 1), float(int(s_arr)), dtype=np.float64)
    if s_arr.shape != (n_rows,): raise ValueError(f"strand shape {s_arr.shape} != ({n_rows},)")
    mp = {1: 1.0, -1: -1.0, "+": 1.0, "-": -1.0}
    try:
        return np.array([[mp[x]] for x in s_arr.tolist()], dtype=np.float64)
    except KeyError as exc:
        raise ValueError(f"Invalid strand entry {exc.args[0]!r}") from exc


def _prepare_phase_deltas(
    n_rows: int, n_cols: int, center_coords: np.ndarray | Sequence[float],
    ref_coords: float | np.ndarray | Sequence[float], strand: Any, omega: float,
) -> np.ndarray:
    w = float(omega)
    if not math.isfinite(w) or w <= 0.0: raise ValueError(f"omega must be finite > 0, got {omega!r}")
    c_arr = np.asarray(center_coords, dtype=np.float64)
    if c_arr.ndim == 1 and c_arr.shape[0] == n_cols: c2 = np.broadcast_to(c_arr[None, :], (n_rows, n_cols))
    elif c_arr.ndim == 2 and c_arr.shape == (n_rows, n_cols): c2 = c_arr
    else: raise ValueError(f"center_coords shape {c_arr.shape} incompatible with ({n_rows}, {n_cols})")
    r_arr = np.asarray(ref_coords, dtype=np.float64)
    if r_arr.ndim == 0: r2 = np.full((n_rows, 1), float(r_arr), dtype=np.float64)
    elif r_arr.ndim == 1 and r_arr.shape[0] == n_rows: r2 = r_arr[:, None]
    else: raise ValueError(f"ref_coords shape {r_arr.shape} incompatible with n_rows={n_rows}")
    if not (np.all(np.isfinite(c2)) and np.all(np.isfinite(r2))): raise ValueError("Coordinates must be finite")
    return w * _parse_strand_sign(strand, n_rows) * (r2 - c2)


def posterior_circular_moments(
    probs_2d_or_1d: np.ndarray | Sequence[float], center_coords: np.ndarray | Sequence[float],
    ref_coords: float | np.ndarray | Sequence[float], omega: float = OMEGA_10P3, *,
    baseline_probs: np.ndarray | Sequence[float] | None = None,
    valid_mask: np.ndarray | Sequence[bool] | None = None,
    strand: int | str | Sequence[Any] | np.ndarray = 1,
) -> CircularMomentsResult:
    """Compute ``R_1(j)``, ``R_2(j)``, and support-bias-subtracted ``delta_R1 = R_1 - R_{1,B}``."""
    p2, is_1d = _normalize_prob_rows(probs_2d_or_1d)
    n_rows, n_cols = p2.shape
    theta = _prepare_phase_deltas(n_rows, n_cols, center_coords, ref_coords, strand, omega)
    if baseline_probs is not None:
        b_raw = np.asarray(baseline_probs, dtype=np.float64)
        b_raw = np.broadcast_to(b_raw[None, :], (n_rows, n_cols)) if (b_raw.ndim == 1 and b_raw.shape[0] == n_cols) else b_raw
        b2, _ = _normalize_prob_rows(b_raw)
        if b2.shape != (n_rows, n_cols): raise ValueError(f"baseline_probs shape {b2.shape} != ({n_rows}, {n_cols})")
    else:
        if valid_mask is not None:
            vm = np.asarray(valid_mask, dtype=bool)
            vm = np.broadcast_to(vm[None, :], (n_rows, n_cols)) if (vm.ndim == 1 and vm.shape[0] == n_cols) else vm
            if vm.shape != (n_rows, n_cols): raise ValueError(f"valid_mask shape {vm.shape} != ({n_rows}, {n_cols})")
            sup = vm.astype(np.float64)
        else:
            sup = (p2 > 0.0).astype(np.float64)
        sup_sum = np.sum(sup, axis=1, keepdims=True)
        if np.any(sup_sum <= 0.0): raise ValueError("Valid baseline support is empty")
        b2 = sup / sup_sum

    e1, e2 = np.cos(theta) + 1j * np.sin(theta), np.cos(2.0 * theta) + 1j * np.sin(2.0 * theta)
    r1, r2, r1_b, r2_b = np.sum(p2 * e1, axis=1), np.sum(p2 * e2, axis=1), np.sum(b2 * e1, axis=1), np.sum(b2 * e2, axis=1)
    d_r1 = r1 - r1_b
    conc, d_conc, ph, d_ph = np.abs(r1), np.abs(d_r1), np.angle(r1), np.angle(d_r1)
    if is_1d:
        return CircularMomentsResult(complex(r1[0]), complex(r2[0]), complex(r1_b[0]), complex(r2_b[0]), complex(d_r1[0]), float(conc[0]), float(d_conc[0]), float(ph[0]), float(d_ph[0]))
    return CircularMomentsResult(r1, r2, r1_b, r2_b, d_r1, conc, d_conc, ph, d_ph)


def evaluate_posterior_vs_moment_link(
    probs_2d_or_1d: np.ndarray | Sequence[float], center_coords: np.ndarray | Sequence[float],
    ref_coords: float | np.ndarray | Sequence[float], link_fn: str | Callable[[np.ndarray], np.ndarray] = "logistic", *,
    omega: float = OMEGA_10P3, strand: int | str | Sequence[Any] | np.ndarray = 1, beta: float = 1.0,
) -> PosteriorLinkComparisonResult:
    """Compare ``sum_d p(d) g(cos(omega*s*(j-d)))`` against ``g(Re R_1)`` and 2nd-order ``(R_1, R_2)``."""
    p2, is_1d = _normalize_prob_rows(probs_2d_or_1d)
    theta = _prepare_phase_deltas(p2.shape[0], p2.shape[1], center_coords, ref_coords, strand, omega)
    cos1 = np.cos(theta)
    r1, r2 = np.sum(p2 * (cos1 + 1j * np.sin(theta)), axis=1), np.sum(p2 * (np.cos(2.0 * theta) + 1j * np.sin(2.0 * theta)), axis=1)
    bv = float(beta)
    if isinstance(link_fn, str):
        k = link_fn.lower()
        if k == "logistic":
            g, g2_fn = (lambda x: expit(bv * x)), (lambda m: (bv * bv) * expit(bv * m) * (1.0 - expit(bv * m)) * (1.0 - 2.0 * expit(bv * m)))
        elif k == "exp": g, g2_fn = (lambda x: np.exp(bv * x)), (lambda m: (bv * bv) * np.exp(bv * m))
        elif k == "quadratic": g, g2_fn = (lambda x: bv * (x * x)), (lambda m: np.full_like(m, 2.0 * bv, dtype=np.float64))
        else: raise ValueError(f"Unknown link_fn {link_fn!r}")
    elif callable(link_fn):
        g, h = link_fn, 1e-5
        g2_fn = lambda m: (np.asarray(g(m + h)) - 2.0 * np.asarray(g(m)) + np.asarray(g(m - h))) / (h * h)
    else: raise TypeError("link_fn must be str or callable")
    post_exp, mu_c = np.sum(p2 * np.asarray(g(cos1), dtype=np.float64), axis=1), r1.real
    var_c, plug = np.maximum(0.0, 0.5 * (1.0 + r2.real) - mu_c * mu_c), np.asarray(g(mu_c), dtype=np.float64)
    sec, gap = plug + 0.5 * np.asarray(g2_fn(mu_c), dtype=np.float64) * var_c, post_exp - plug
    if is_1d:
        return PosteriorLinkComparisonResult(float(post_exp[0]), float(plug[0]), float(sec[0]), float(gap[0]), float(var_c[0]), complex(r1[0]), complex(r2[0]))
    return PosteriorLinkComparisonResult(post_exp, plug, sec, gap, var_c, r1, r2)

def recompute_common_hole_field(
    seq: str | bytes | np.ndarray, protected_intervals: Sequence[tuple[int, int]], *,
    candidate_centers: Sequence[int] | np.ndarray | None = None, hard_mask: np.ndarray | Sequence[bool] | None = None,
    omega: float = OMEGA_10P3, min_unmasked_bonds: int = 96, detrend_degree: int = 0,
) -> CommonHoleFieldResult:
    """Recompute field & ``Model B`` features excluding the union of all protected motif spans."""
    enc = encode_dna_sequence(seq)
    n, cm = int(enc.size), np.zeros(int(enc.size), dtype=bool)
    if hard_mask is not None:
        hm = np.asarray(hard_mask, dtype=bool)
        if hm.shape != (n,): raise ValueError(f"hard_mask must have base length ({n},), got {hm.shape}")
        cm |= hm
    for iv in protected_intervals:
        if len(iv) != 2 or int(iv[0]) < 0 or int(iv[1]) > n or int(iv[1]) < int(iv[0]):
            raise ValueError(f"Invalid protected interval {iv!r} for sequence length {n}")
        if int(iv[1]) > int(iv[0]): cm[int(iv[0]) : int(iv[1])] = True
    field = project_sequence_field(enc, hard_mask=cm, omega=omega, min_unmasked_bonds=min_unmasked_bonds, detrend_degree=detrend_degree)
    if candidate_centers is None:
        re_s, im_s, c_arr, xb, val_s = field.re_z, field.im_z, None, None, field.valid_center
    else:
        c_arr = np.asarray(candidate_centers, dtype=np.int64)
        re_s, im_s, xb, val_s = field.re_z[c_arr], field.im_z[c_arr], extract_12term_baseline_features(field, c_arr), field.valid_center[c_arr]
    return CommonHoleFieldResult(field, cm, c_arr, re_s, im_s, canonical_register(re_s, im_s, phi0=CANONICAL_PHI0), xb, val_s)


def synonymous_residual_ww_ss(
    cds_seq: str | bytes | np.ndarray, frame_offset: int = 0, n_swaps: int = 120,
    rng: np.random.Generator | int | None = None,
) -> np.ndarray:
    """Reversible Shifted-Partition within-AA codon swap residual ``y_obs - E_{syn}[y]`` (``MCMC-S3``)."""
    fo, nsw = int(frame_offset), int(n_swaps)
    if fo not in (0, 1, 2) or nsw < 1: raise ValueError(f"Invalid frame_offset={frame_offset!r} or n_swaps={n_swaps!r}")
    gen = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
    enc0 = encode_dna_sequence(cds_seq).copy()
    n = int(enc0.size)
    if n < 2: return np.zeros(0, dtype=np.float64)
    valid_step = (enc0[:-1] < 4) & (enc0[1:] < 4)
    y_obs = WW_SS_LUT[np.where(valid_step, enc0[:-1].astype(np.int16) * 4 + enc0[1:].astype(np.int16), 16)]
    n_cod = (n - fo) // 3
    if n_cod < 6: return np.zeros(n - 1, dtype=np.float64)
    edge = 2 if n_cod >= 8 else 1
    c_sl = enc0[fo : fo + 3 * n_cod].reshape(n_cod, 3)
    cod_idx0 = np.where(np.all(c_sl < 4, axis=1), c_sl[:, 0].astype(np.int16) * 16 + c_sl[:, 1].astype(np.int16) * 4 + c_sl[:, 2].astype(np.int16), -1)
    by_aa: dict[int, list[int]] = {}
    for slot in range(edge, n_cod - edge):
        cv = int(cod_idx0[slot])
        if cv >= 0 and int(_CODON_TO_AA[cv]) < 20: by_aa.setdefault(int(_CODON_TO_AA[cv]), []).append(slot)
    pairs_p, pairs_q, has_var = [], [], False
    for slots in by_aa.values():
        if len(slots) >= 2:
            if len({int(cod_idx0[s]) for s in slots}) >= 2: has_var = True
            for i in range(len(slots)):
                for j in range(i + 1, len(slots)): pairs_p.append(slots[i]); pairs_q.append(slots[j])
    if not has_var or not pairs_p: return np.zeros(n - 1, dtype=np.float64)

    arr_p, arr_q = np.asarray(pairs_p, dtype=np.int32), np.asarray(pairs_q, dtype=np.int32)
    half_split = fo + 3 * (n_cod // 2)
    codon_gc = np.sum((_CODON_BASES == 1) | (_CODON_BASES == 2), axis=1).astype(np.int32)

    def _span_counts(buf: np.ndarray, lo: int, hi: int) -> tuple[int, int]:
        sub = buf[lo:hi]
        cpg = int(np.sum((sub[:-1] == 1) & (sub[1:] == 2))) if sub.size >= 2 else 0
        pur6 = sum(1 for h in range(max(0, sub.size - 5)) if np.all(sub[h : h + 6] < 4) and int(np.sum((sub[h : h + 6] == 0) | (sub[h : h + 6] == 2))) >= 5)
        return cpg, pur6

    gc_h0 = int(np.sum(((enc0[fo:half_split] == 1) | (enc0[fo:half_split] == 2)) & (enc0[fo:half_split] < 4)))
    cpg0, pur6_0 = _span_counts(enc0, 0, n)
    steps_per_shift, tot_samples, y_acc = max(4, nsw // len(_SHIFTS_MCMC_S3)), 0, np.zeros(n - 1, dtype=np.float64)
    for s_gc, s_cpg, s_pur in _SHIFTS_MCMC_S3:
        t_bin = ((gc_h0 + s_gc) // 3, (cpg0 + s_cpg) // 2, (pur6_0 + s_pur) // 2)
        buf, cods, y_cur = enc0.copy(), cod_idx0.copy(), y_obs.copy()
        c_gc, c_cpg, c_pur, run_age = gc_h0, cpg0, pur6_0, 0
        for pair_i in gen.integers(0, int(arr_p.size), size=steps_per_shift).tolist():
            ps, qs = int(arr_p[pair_i]), int(arr_q[pair_i])
            cp, cq = int(cods[ps]), int(cods[qs])
            if cp == cq: run_age += 1; continue
            bp, bq = fo + 3 * ps, fo + 3 * qs
            d_gc = 0 if ((bp < half_split) == (bq < half_split)) else int((codon_gc[cq] - codon_gc[cp]) if bp < half_split else (codon_gc[cp] - codon_gc[cq]))
            spans = ((max(0, bp - 5), min(n, bp + 8)), (max(0, bq - 5), min(n, bq + 8))) if (bq - bp >= 9) else ((max(0, bp - 5), min(n, bq + 8)),)
            old_cp = [ _span_counts(buf, lo_s, hi_s) for lo_s, hi_s in spans ]
            buf[bp : bp + 3], buf[bq : bq + 3] = _CODON_BASES[cq], _CODON_BASES[cp]
            new_cp = [ _span_counts(buf, lo_s, hi_s) for lo_s, hi_s in spans ]
            n_cpg = c_cpg + sum(nc - oc for (oc, _), (nc, _) in zip(old_cp, new_cp))
            n_pur = c_pur + sum(np_ - op for (_, op), (_, np_) in zip(old_cp, new_cp))
            n_gc = c_gc + d_gc
            if ((n_gc + s_gc) // 3, (n_cpg + s_cpg) // 2, (n_pur + s_pur) // 2) == t_bin:
                if run_age > 0: y_acc += float(run_age) * y_cur; tot_samples += run_age
                cods[ps], cods[qs], c_gc, c_cpg, c_pur = cq, cp, n_gc, n_cpg, n_pur
                for b_loc in (bp, bq):
                    for st in range(max(0, b_loc - 1), min(n - 1, b_loc + 3)):
                        if valid_step[st]: y_cur[st] = WW_SS_LUT[int(buf[st]) * 4 + int(buf[st + 1])]
                run_age = 1
            else:
                buf[bp : bp + 3], buf[bq : bq + 3] = _CODON_BASES[cp], _CODON_BASES[cq]; run_age += 1
        if run_age > 0: y_acc += float(run_age) * y_cur; tot_samples += run_age
    return np.where(valid_step, y_obs - (y_acc / float(max(tot_samples, 1))), 0.0)


def _encode_transport_item(item: str | bytes | np.ndarray, hm_item: np.ndarray | None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if isinstance(item, np.ndarray) and np.issubdtype(item.dtype, np.floating):
        sig = np.asarray(item, dtype=np.float64)
        if sig.ndim != 1: raise ValueError(f"Numeric step signal must be 1D, got shape {sig.shape}")
        vm = np.isfinite(sig)
        if hm_item is not None:
            hm = np.asarray(hm_item, dtype=bool)
            vm &= ~(hm[:-1] | hm[1:]) if hm.size == sig.size + 1 else ~hm
        return np.where(vm, sig, 0.0), vm, np.full(sig.size, 0.5, dtype=np.float64)
    enc = encode_dna_sequence(item)
    n = int(enc.size)
    if n < 2: return np.zeros(0), np.zeros(0, dtype=bool), np.zeros(0)
    b_inv = enc >= 4
    is_gc = ((enc == 1) | (enc == 2)).astype(np.float64)
    if hm_item is not None:
        hm = np.asarray(hm_item, dtype=bool)
        if hm.size == n: b_inv |= hm
        elif hm.size == n - 1:
            vm = (~(b_inv[:-1] | b_inv[1:])) & (~hm)
            return WW_SS_LUT[np.where(vm, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)], vm, 0.5 * (is_gc[:-1] + is_gc[1:])
        else: raise ValueError(f"hard_mask length {hm.size} incompatible with sequence length {n}")
    vm = ~(b_inv[:-1] | b_inv[1:])
    return WW_SS_LUT[np.where(vm, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)], vm, 0.5 * (is_gc[:-1] + is_gc[1:])


def _block_se_1d(vals: np.ndarray, inv_b: np.ndarray, n_blk: int) -> float:
    n = int(vals.size)
    if n_blk >= 2:
        cnt_b = np.bincount(inv_b, minlength=n_blk).astype(np.float64) / float(n)
        dev_b = (np.bincount(inv_b, weights=vals, minlength=n_blk) / float(n)) - cnt_b * float(np.mean(vals))
        return math.sqrt(max(0.0, (n_blk / (n_blk - 1.0)) * float(dev_b @ dev_b)))
    return float(np.std(vals, ddof=1) / math.sqrt(max(n, 1))) if n >= 2 else 0.0


def _crossfit_shrunk_transport(
    z_l: np.ndarray, z_r: np.ndarray, gc_l: np.ndarray, gc_r: np.ndarray,
    blk_codes: np.ndarray, l_cc_bp: float, omega: float, n_folds: int,
) -> dict[str, Any]:
    n = int(z_l.size)
    uniq_b, inv_b = np.unique(blk_codes, return_inverse=True)
    n_blk = int(uniq_b.size)
    k_folds = min(max(2, int(n_folds)), max(2, n_blk))
    fold_obs = (np.arange(n_blk, dtype=np.int64) % k_folds)[inv_b]
    rot_pos = complex(math.cos(omega * l_cc_bp), math.sin(omega * l_cc_bp))
    rot_neg = rot_pos.conjugate()
    dmse_obs, bmse_obs, cre_obs, nl2_obs, nr2_obs = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    ccplx_obs, alphas = np.zeros(n, dtype=np.complex128), []
    xl_m, xr_m = np.column_stack((np.ones(n), gc_l, gc_l * gc_l)), np.column_stack((np.ones(n), gc_r, gc_r * gc_r))
    for f_id in range(k_folds):
        te = fold_obs == f_id
        tr = (~te) if (bool(np.any(te)) and int(np.sum(~te)) >= 4) else np.ones(n, dtype=bool)
        bl = np.linalg.lstsq(xl_m[tr], np.column_stack((z_l[tr].real, z_l[tr].imag)), rcond=None)[0]
        br = np.linalg.lstsq(xr_m[tr], np.column_stack((z_r[tr].real, z_r[tr].imag)), rcond=None)[0]
        zl_c, zr_c = z_l - ((xl_m @ bl[:, 0]) + 1j * (xl_m @ bl[:, 1])), z_r - ((xr_m @ br[:, 0]) + 1j * (xr_m @ br[:, 1]))
        zl_to_r, zr_to_l = zl_c * rot_pos, zr_c * rot_neg
        a_lr = float(np.sum((zl_to_r[tr] * np.conj(zr_c[tr])).real)) / max(float(np.sum(np.abs(zl_to_r[tr]) ** 2)), 1e-15)
        a_rl = float(np.sum((zr_to_l[tr] * np.conj(zl_c[tr])).real)) / max(float(np.sum(np.abs(zr_to_l[tr]) ** 2)), 1e-15)
        alphas.append(0.5 * (a_lr + a_rl))
        e0_r, e1_r = np.abs(zr_c[te]) ** 2, np.abs(zr_c[te] - a_lr * zl_to_r[te]) ** 2
        e0_l, e1_l = np.abs(zl_c[te]) ** 2, np.abs(zl_c[te] - a_rl * zr_to_l[te]) ** 2
        bmse_obs[te], dmse_obs[te], nl2_obs[te], nr2_obs[te] = 0.5 * (e0_r + e0_l), 0.5 * ((e0_r - e1_r) + (e0_l - e1_l)), e0_l, e0_r
        prod_te = zl_to_r[te] * np.conj(zr_c[te])
        cre_obs[te], ccplx_obs[te] = prod_te.real, prod_te

    mean_dmse, mean_bmse = float(np.mean(dmse_obs)), max(float(np.mean(bmse_obs)), 1e-15)
    se_dmse, mean_cre, se_cre = _block_se_1d(dmse_obs, inv_b, n_blk), float(np.mean(cre_obs)), _block_se_1d(cre_obs, inv_b, n_blk)
    z_dmse = mean_dmse / se_dmse if se_dmse > 1e-18 else 0.0
    z_cross = mean_cre / se_cre if se_cre > 1e-18 else 0.0
    norm_den = math.sqrt(max(float(np.sum(nl2_obs) * np.sum(nr2_obs)), 1e-30))
    return {
        "n_windows": n, "n_blocks": n_blk, "l_cc_bp": float(l_cc_bp),
        "mean_shrinkage_alpha": float(np.mean(alphas)) if alphas else 0.0,
        "delta_mse": mean_dmse, "baseline_mse": mean_bmse, "delta_mse_block_se": se_dmse,
        "delta_mse_ci95": [mean_dmse - 1.959964 * se_dmse, mean_dmse + 1.959964 * se_dmse],
        "z_score": z_cross, "z_delta_mse": z_dmse, "p_value_one_sided": float(norm.sf(z_cross)),
        "r2_gain": mean_dmse / mean_bmse, "phase_aligned_cos_corr": float(np.sum(cre_obs)) / norm_den,
        "mean_re_cross": mean_cre, "re_cross_block_se": se_cre, "phase_error_rad": float(np.angle(complex(np.mean(ccplx_obs)))),
    }


def measure_disjoint_tract_transport(
    sequences_or_signals: Sequence[str | bytes | np.ndarray] | np.ndarray, *,
    block_ids: Sequence[Any] | np.ndarray | None = None, gc_bins_or_values: Sequence[float] | np.ndarray | None = None,
    w_tract_bp: int = 48, gaps_bp: Sequence[int] = (12, 25, 42, 60, 100), omega: float = OMEGA_10P3,
    n_folds: int = 5, include_overlap_oracle: bool = True, overlap_gap_bp: int = -24,
    include_unrelated_null: bool = True, hard_masks: Sequence[np.ndarray | None] | np.ndarray | None = None,
    min_valid_steps: int = 32, seed: int = 20270101,
) -> dict[str, Any]:
    """Measure ``100-kb`` block-clustered cross-fitted shrunk quadrature transport across ``gaps_bp``."""
    wt, w_steps = int(w_tract_bp), int(w_tract_bp) - 1
    if w_steps < 12: raise ValueError(f"w_tract_bp must be >= 13, got {w_tract_bp!r}")
    items = [sequences_or_signals[i] for i in range(sequences_or_signals.shape[0])] if (isinstance(sequences_or_signals, np.ndarray) and sequences_or_signals.ndim == 2) else list(sequences_or_signals)
    n_total = len(items)
    if n_total < 4: raise ValueError(f"Need >= 4 windows for transport evaluation, got {n_total}")
    if block_ids is None: blk_raw = np.arange(n_total, dtype=np.int64)
    else:
        b_in = np.asarray(block_ids)
        if b_in.shape != (n_total,): raise ValueError(f"block_ids shape {b_in.shape} != ({n_total},)")
        _, blk_raw = np.unique(b_in, return_inverse=True)
    gc_ext = None if gc_bins_or_values is None else np.asarray(gc_bins_or_values, dtype=np.float64)
    if gc_ext is not None and gc_ext.shape != (n_total,): raise ValueError(f"gc_bins_or_values shape {gc_ext.shape} != ({n_total},)")
    encoded = [_encode_transport_item(it, None if hard_masks is None else hard_masks[i]) for i, it in enumerate(items)]
    u_tract = np.arange(-0.5 * (w_steps - 1), 0.5 * (w_steps - 1) + 1.0, 1.0, dtype=np.float64)
    gls_t = PrefixSum3x3TrigGLS(u_tract, omega=float(omega), nw=1.0)
    p0_t, min_vs, rng = gls_t.p0_unmasked, min(int(min_valid_steps), w_steps), np.random.default_rng(int(seed))

    def _eval_gap(gap_val: int, compute_null: bool) -> dict[str, Any]:
        g = int(gap_val)
        r_off = wt + g
        if r_off < 0: raise ValueError(f"gap_val={g} gives negative center distance {r_off}")
        l_cc, req_steps = float(r_off), max(w_steps, w_steps + r_off)
        zl_l, zr_l, gcl_l, gcr_l, blk_l = [], [], [], [], []
        for idx, (sig, vm, s_gc) in enumerate(encoded):
            if sig.size < req_steps: continue
            o = (sig.size - req_steps) // 2
            sl_l, sl_r = slice(o, o + w_steps), slice(o + r_off, o + r_off + w_steps)
            vm_l, vm_r = vm[sl_l], vm[sl_r]
            nl, nr = int(np.sum(vm_l)), int(np.sum(vm_r))
            if nl < min_vs or nr < min_vs: continue
            zl, ok_l = (complex(float(sig[sl_l] @ p0_t.real), float(sig[sl_l] @ p0_t.imag)), True) if nl == w_steps else (gls_t.solve_window(sig[sl_l], vm_l, min_unmasked_bonds=min_vs)[0::2])
            zr, ok_r = (complex(float(sig[sl_r] @ p0_t.real), float(sig[sl_r] @ p0_t.imag)), True) if nr == w_steps else (gls_t.solve_window(sig[sl_r], vm_r, min_unmasked_bonds=min_vs)[0::2])
            if ok_l and ok_r:
                zl_l.append(zl); zr_l.append(zr); blk_l.append(int(blk_raw[idx]))
                gcl_l.append(float(gc_ext[idx]) if gc_ext is not None else float(np.mean(s_gc[sl_l][vm_l])))
                gcr_l.append(float(gc_ext[idx]) if gc_ext is not None else float(np.mean(s_gc[sl_r][vm_r])))
        if len(zl_l) < 4:
            return {"gap_bp": g, "l_cc_bp": l_cc, "n_windows": len(zl_l), "status": "INSUFFICIENT_WINDOWS"}
        zl_a, zr_a = np.asarray(zl_l, dtype=np.complex128), np.asarray(zr_l, dtype=np.complex128)
        gcl_a, gcr_a, blk_a = np.asarray(gcl_l), np.asarray(gcr_l), np.asarray(blk_l, dtype=np.int64)
        res = _crossfit_shrunk_transport(zl_a, zr_a, gcl_a, gcr_a, blk_a, l_cc, float(omega), n_folds)
        res["gap_bp"], res["status"] = g, "OK"
        if compute_null:
            n_w = zl_a.size
            n_bins = min(10, max(1, n_w // 20))
            bins = (np.argsort(np.argsort(0.5 * (gcl_a + gcr_a))) * n_bins) // n_w
            perm = np.arange(n_w, dtype=np.int64)
            for b_id in range(n_bins):
                m_idx = np.flatnonzero(bins == b_id)
                if m_idx.size >= 2:
                    order = m_idx[np.argsort(blk_a[m_idx], kind="mergesort")]
                    rolled = np.roll(order, max(1, m_idx.size // 2))
                    if np.any(blk_a[order] == blk_a[rolled]) and len(np.unique(blk_a[m_idx])) >= 2:
                        for _ in range(8):
                            cand = rng.permutation(order)
                            if not np.any(blk_a[order] == blk_a[cand]): rolled = cand; break
                    perm[order] = rolled
            res["unrelated_right_half_null"] = _crossfit_shrunk_transport(zl_a, zr_a[perm], gcl_a, gcr_a[perm], blk_a, l_cc, float(omega), n_folds)
        return res

    by_gap = {int(gv): _eval_gap(int(gv), bool(include_unrelated_null)) for gv in gaps_bp}
    ov_out = None
    if include_overlap_oracle:
        ov_g = int(overlap_gap_bp) if int(overlap_gap_bp) < 0 else -(wt // 2)
        ov_out = _eval_gap(ov_g, False)
        ov_out["oracle_tag"], ov_out["shared_bases_bp"] = "BROKEN_OVERLAPPING_FOOTPRINT_LEAK", int(-ov_g)
    return {
        "w_tract_bp": wt, "omega": float(omega), "gaps_bp": [int(g) for g in gaps_bp],
        "l_cc_schedule_bp": [int(wt + int(g)) for g in gaps_bp],
        "schedule": [by_gap[int(g)] for g in gaps_bp], "by_gap": by_gap, "overlap_oracle": ov_out,
    }


def compute_block_mean_and_cov_2d(
    vectors_2d_or_complex: np.ndarray | Sequence[complex], block_ids: Sequence[Any] | np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Compute 2D mean ``[re, im]`` and ``100-kb`` block-clustered ``2x2`` sandwich covariance."""
    raw = np.asarray(vectors_2d_or_complex)
    if np.iscomplexobj(raw):
        if raw.ndim != 1: raise ValueError(f"Complex vector input must be 1D, got shape {raw.shape}")
        mat = np.column_stack((raw.real, raw.imag)).astype(np.float64)
    else:
        mat = np.asarray(raw, dtype=np.float64)
        if mat.ndim != 2 or mat.shape[1] != 2: raise ValueError(f"Expected 2D array of shape (N, 2), got {mat.shape}")
    n = int(mat.shape[0])
    if n < 3 or not np.all(np.isfinite(mat)): raise ValueError("Need >= 3 finite 2D observations")
    mean = np.mean(mat, axis=0)
    if block_ids is None: return mean, np.cov(mat, rowvar=False, ddof=1) / float(n), n
    b_arr = np.asarray(block_ids)
    if b_arr.shape != (n,): raise ValueError(f"block_ids shape {b_arr.shape} != ({n},)")
    uniq_b, inv_b = np.unique(b_arr, return_inverse=True)
    n_blk = int(uniq_b.size)
    if n_blk < 3: raise ValueError(f"Need >= 3 distinct blocks, got {n_blk}")
    w_b = np.bincount(inv_b, minlength=n_blk).astype(np.float64) / float(n)
    dev = np.column_stack((
        np.bincount(inv_b, weights=mat[:, 0], minlength=n_blk) / float(n) - w_b * mean[0],
        np.bincount(inv_b, weights=mat[:, 1], minlength=n_blk) / float(n) - w_b * mean[1],
    ))
    return mean, (n_blk / (n_blk - 1.0)) * (dev.T @ dev), n_blk

def block_hotelling_t2_test(
    vectors_2d_or_complex: np.ndarray | Sequence[complex], block_ids: Sequence[Any] | np.ndarray | None = None, *, alpha: float = 0.05,
) -> dict[str, Any]:
    """2-df block-clustered Hotelling ``T^2`` test & Fieller circular phase CI bridge."""
    mean, cov, n_blk = compute_block_mean_and_cov_2d(vectors_2d_or_complex, block_ids=block_ids)
    fieller: FiellerPhaseCIResult = fieller_phase_ci(mean, cov, df=float(n_blk - 1), alpha=alpha, method="hotelling")
    t2 = float(fieller.t2_stat)
    f_stat = ((n_blk - 2.0) / (2.0 * (n_blk - 1.0))) * t2 if n_blk > 2 else 0.5 * t2
    p_val = float(f_dist.sf(f_stat, 2.0, float(n_blk - 2))) if n_blk > 2 else float(chi2.sf(t2, 2))
    return {"mean_re_im": mean, "mean_complex": complex(float(mean[0]), float(mean[1])), "block_cov_2x2": cov,
            "n_blocks": n_blk, "t2_stat": t2, "f_stat": f_stat, "p_value": p_val, "phase_identifiable": fieller.phase_identifiable, "fieller_ci": fieller}

def berger_iut_disk_tost(
    estimate_or_vectors: complex | Sequence[float] | np.ndarray, cov_or_block_ids: Sequence[Any] | np.ndarray | None = None, *,
    delta_eq: float, df: float | None = None, alpha: float = 0.05, power: float = 0.80,
) -> TOSTEquivalenceResult:
    """Thin read-only bridge to ``pos_lab.inference_bounds.disk_tost_equivalence``."""
    arr = np.asarray(estimate_or_vectors)
    if (np.iscomplexobj(arr) and arr.ndim == 1 and arr.size >= 3) or (
        not np.iscomplexobj(arr) and arr.ndim == 2 and arr.shape[1] == 2 and arr.shape[0] >= 3
        and (cov_or_block_ids is None or np.asarray(cov_or_block_ids).ndim == 1)
    ):
        mean, cov, n_blk = compute_block_mean_and_cov_2d(arr, block_ids=cov_or_block_ids)
        return disk_tost_equivalence(mean, cov, delta_eq=delta_eq, df=(float(n_blk - 1) if df is None else df), alpha=alpha, power=power)
    if cov_or_block_ids is None: raise ValueError("cov_or_block_ids (2x2 covariance) required when passing summary estimate")
    return disk_tost_equivalence(estimate_or_vectors, cov_or_block_ids, delta_eq=delta_eq, df=df, alpha=alpha, power=power)  # type: ignore[arg-type]
