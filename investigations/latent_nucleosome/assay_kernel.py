"""Forward assay observation kernel, dyad symmetry check, cut-mask & feasibility gate.

Implements Increment 2 assay-observation primitives from ``01_METHOD.md`` (§2, §4.B, §6)
and ``reviews/REVIEW_01_METHOD_AND_TOOL_ARCH.md`` (§1.3, §2.1–2.4).
Zero ``assert`` statements so ``python3 -O`` enforces every runtime invariant.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import math
from typing import Any

import numpy as np
from scipy.optimize import brentq
from scipy.stats import f as f_dist, ncf

try:
    from investigations.latent_nucleosome.coordinates import OMEGA_10P3
except ImportError:
    OMEGA_10P3 = 2.0 * math.pi / 10.3

_ASCII_TO_BASE: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _code in ((ord("A"), 0), (ord("a"), 0), (ord("C"), 1), (ord("c"), 1), (ord("G"), 2), (ord("g"), 2), (ord("T"), 3), (ord("t"), 3)):
    _ASCII_TO_BASE[_ch] = _code
_RC_BASE_PERM: np.ndarray = np.array([3, 2, 1, 0], dtype=np.int64)
_RC_DINUC_PERM: np.ndarray = np.array([(3 - (d % 4)) * 4 + (3 - (d // 4)) for d in range(16)], dtype=np.int64)
_WW_SS_16: np.ndarray = np.zeros(16, dtype=np.float64)
_WW_SS_16[[0, 3, 12, 15]], _WW_SS_16[[5, 6, 9, 10]] = 1.0, -1.0


class ShiftScoreMap(dict):
    """JSON-serializable dict allowing lookup by either ``int`` or ``str`` shift key."""
    def __getitem__(self, key: Any) -> Any:
        if super().__contains__(key):
            return super().__getitem__(key)
        cands: list[Any] = [str(key)]
        try:
            fv = float(key)
            cands.extend([int(fv), str(int(fv))] if fv.is_integer() else [fv, str(fv)])
        except (TypeError, ValueError):
            pass
        for alt in cands:
            if super().__contains__(alt):
                return super().__getitem__(alt)
        raise KeyError(key)

    def get(self, key: Any, default: Any = None) -> Any:
        try:
            return self[key]
        except KeyError:
            return default


@dataclass(frozen=True)
class PSFComponent:
    """Single Gaussian component ``(weight, delta_bp, sigma_bp)`` of an assay PSF."""
    weight: float; delta_bp: float; sigma_bp: float


def default_psf_halo_bp(sigma_max: float, max_abs_shift: float = 0.0) -> int:
    """Compute halo ``H_psf >= max(8, ceil(4*sigma_max))`` with tail error ``< 1e-6``."""
    if not (math.isfinite(sigma_max) and sigma_max >= 0.0 and math.isfinite(max_abs_shift)):
        raise ValueError(f"Invalid sigma_max={sigma_max!r} or max_abs_shift={max_abs_shift!r}")
    return max(8, int(math.ceil(5.2 * float(sigma_max) + abs(float(max_abs_shift)))))


class AssayKernel:
    """Column-stochastic extended-domain forward assay kernel ``K_a(y | d)``."""

    def __init__(
        self, sigma_bp: float = 1.0, *, delta_bp: float = 0.0,
        components: Sequence[tuple[float, float, float] | PSFComponent] | None = None,
        tile_bp: int = 512, grid_step: float = 1.0, obs_offset: float = 0.0, halo_bp: int | None = None,
    ) -> None:
        t_bp, gs, off, d_shift = int(tile_bp), float(grid_step), float(obs_offset), float(delta_bp)
        if t_bp < 8 or (abs(gs - 1.0) > 1e-12 and abs(gs - 0.5) > 1e-12):
            raise ValueError(f"Invalid tile_bp={tile_bp!r} or grid_step={grid_step!r}")
        gs = 1.0 if abs(gs - 1.0) <= 1e-12 else 0.5
        if not math.isfinite(off) or abs(off * 2.0 - round(off * 2.0)) > 1e-12 or not (0.0 <= off < 1.0) or (gs == 0.5 and off != 0.0):
            raise ValueError(f"Invalid obs_offset={obs_offset!r} for grid_step={gs}")
        if not math.isfinite(d_shift):
            raise ValueError(f"delta_bp must be finite, got {delta_bp!r}")
        if components is None:
            sig = float(sigma_bp)
            if not math.isfinite(sig) or sig < 0.0:
                raise ValueError(f"sigma_bp must be finite >= 0, got {sigma_bp!r}")
            parsed = [PSFComponent(1.0, 0.0, sig)]
        else:
            if len(components) == 0:
                raise ValueError("components must be non-empty when provided")
            raw_w = [(c.weight, c.delta_bp, c.sigma_bp) if isinstance(c, PSFComponent) else (float(c[0]), float(c[1]), float(c[2])) for c in components]
            if any((not (math.isfinite(w) and math.isfinite(d) and math.isfinite(s)) or w < 0.0 or s < 0.0) for w, d, s in raw_w):
                raise ValueError(f"Invalid PSF component in {raw_w!r}")
            w_tot = sum(x[0] for x in raw_w)
            if w_tot <= 0.0:
                raise ValueError("Sum of PSF component weights must be > 0")
            parsed = [PSFComponent(w / w_tot, d, s) for w, d, s in raw_w if w > 0.0]

        sigma_max, max_shift = max(c.sigma_bp for c in parsed), max(abs(d_shift + c.delta_bp) for c in parsed)
        min_halo = max(8, int(math.ceil(4.0 * sigma_max + max_shift)))
        h_bp = default_psf_halo_bp(sigma_max, max_shift) if halo_bp is None else int(halo_bp)
        if h_bp < max(8, int(math.ceil(4.0 * sigma_max))):
            raise ValueError(f"halo_bp={h_bp} below minimum required halo {max(8, int(math.ceil(4.0 * sigma_max)))}")
        self.tile_bp, self.grid_step, self.obs_offset, self.delta_bp = t_bp, gs, off, d_shift
        self.components: tuple[PSFComponent, ...] = tuple(parsed)
        self.sigma_max_bp, self.min_halo_bp, self.halo_bp = float(sigma_max), min_halo, h_bp
        mean_disp = sum(c.weight * (d_shift + c.delta_bp) for c in self.components)
        sec_mom = sum(c.weight * (c.sigma_bp ** 2 + (d_shift + c.delta_bp - mean_disp) ** 2) for c in self.components)
        self.effective_sigma_bp = float(math.sqrt(max(0.0, sec_mom)))

        span = max(1024, int(math.ceil((t_bp + 2 * max(h_bp, 64) + max_shift + 14.0 * sigma_max) / gs)) + 64)
        u_grid = off + gs * np.arange(-span, span + 1, dtype=np.float64)
        kappa = np.zeros_like(u_grid)
        for comp in self.components:
            mu = d_shift + comp.delta_bp
            if comp.sigma_bp <= 1e-12:
                dist = np.abs(u_grid - mu)
                d_min, p_m = float(np.min(dist)), np.zeros_like(u_grid)
                if d_min <= 1e-11 or abs(d_min - 0.5 * gs) <= 1e-11:
                    tie = dist <= (d_min + 1e-11)
                    p_m[tie] = 1.0 / float(np.sum(tie))
                else:
                    lo = max(0, min(u_grid.size - 2, int(np.searchsorted(u_grid, mu, side="right")) - 1))
                    frac = (mu - float(u_grid[lo])) / gs
                    p_m[lo], p_m[lo + 1] = 1.0 - frac, frac
            else:
                log_p = -0.5 * ((u_grid - mu) / comp.sigma_bp) ** 2
                p_m = np.exp(log_p - float(np.max(log_p)))
                p_m /= float(np.sum(p_m))
            kappa += comp.weight * p_m
        k_sum = float(np.sum(kappa))
        if not math.isfinite(k_sum) or k_sum <= 0.0:
            raise RuntimeError("Invalid unbounded PSF normalization sum")
        self._u_grid, self._u0, self._kappa = u_grid, float(u_grid[0]), kappa / k_sum
        self._matrix_cache: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}

    @classmethod
    def gaussian(cls, sigma_bp: float, delta_bp: float = 0.0, *, tile_bp: int = 512, grid_step: float = 1.0, halo_bp: int | None = None) -> AssayKernel:
        return cls(sigma_bp=sigma_bp, delta_bp=delta_bp, tile_bp=tile_bp, grid_step=grid_step, halo_bp=halo_bp)

    @classmethod
    def mixture(cls, components: Sequence[tuple[float, float, float] | PSFComponent], delta_bp: float = 0.0, *, tile_bp: int = 512, grid_step: float = 1.0, halo_bp: int | None = None) -> AssayKernel:
        return cls(delta_bp=delta_bp, components=components, tile_bp=tile_bp, grid_step=grid_step, halo_bp=halo_bp)

    @classmethod
    def h4s47c_chemical(cls, delta_bp: float = 0.0, sigma_bp: float = 0.80, split_half_bp: float = 0.5, *, tile_bp: int = 512, grid_step: float = 1.0, halo_bp: int | None = None) -> AssayKernel:
        sh = abs(float(split_half_bp))
        comps = ((0.5, -sh, float(sigma_bp)), (0.5, +sh, float(sigma_bp))) if sh > 0.0 else ((1.0, 0.0, float(sigma_bp)),)
        return cls(delta_bp=delta_bp, components=comps, tile_bp=tile_bp, grid_step=grid_step, halo_bp=halo_bp)

    @classmethod
    def h3q85c_chemical(cls, delta_bp: float = 0.0, sigma_bp: float = 1.25, *, tile_bp: int = 512, grid_step: float = 1.0, halo_bp: int | None = None) -> AssayKernel:
        return cls(sigma_bp=sigma_bp, delta_bp=delta_bp, tile_bp=tile_bp, grid_step=grid_step, halo_bp=halo_bp)

    @property
    def n_obs(self) -> int: return int(round(self.tile_bp / self.grid_step))
    @property
    def n_ext(self) -> int: return self.tile_bp + 2 * self.halo_bp
    @property
    def matrix(self) -> np.ndarray: return self.matrix_for_tile(self.tile_bp, self.halo_bp)[0]
    @property
    def in_tile_retention(self) -> np.ndarray: return self.matrix_for_tile(self.tile_bp, self.halo_bp)[1]

    def matrix_for_tile(self, tile_bp: int | None = None, halo_bp: int | None = None) -> tuple[np.ndarray, np.ndarray]:
        t_bp, h_bp = (self.tile_bp if tile_bp is None else int(tile_bp)), (self.halo_bp if halo_bp is None else int(halo_bp))
        min_req = max(8, int(math.ceil(4.0 * self.sigma_max_bp)))
        if t_bp < 8 or h_bp < min_req:
            raise ValueError(f"Invalid tile_bp={t_bp} or halo_bp={h_bp} (min_req={min_req})")
        if (t_bp, h_bp) in self._matrix_cache:
            return self._matrix_cache[(t_bp, h_bp)]
        y_rel = self.obs_offset + self.grid_step * np.arange(int(round(t_bp / self.grid_step)), dtype=np.float64)
        d_rel = np.arange(-h_bp, t_bp + h_bp, dtype=np.float64)
        idx = np.rint((y_rel[:, None] - d_rel[None, :] - self._u0) / self.grid_step).astype(np.int64)
        k_mat = np.ascontiguousarray(np.where((idx >= 0) & (idx < self._kappa.size), self._kappa[np.clip(idx, 0, self._kappa.size - 1)], 0.0), dtype=np.float64)
        res = (k_mat, np.ascontiguousarray(np.sum(k_mat, axis=0), dtype=np.float64))
        self._matrix_cache[(t_bp, h_bp)] = res
        return res

    def fourier_attenuation(self, omega: float = OMEGA_10P3) -> complex:
        val = np.sum(self._kappa * np.exp(-1j * float(omega) * self._u_grid))
        return complex(float(np.real(val)), float(np.imag(val)))

    def truncation_diagnostics(self, tile_bp: int | None = None, halo_bp: int | None = None) -> dict[str, float]:
        t_bp, h_bp = (self.tile_bp if tile_bp is None else int(tile_bp)), (self.halo_bp if halo_bp is None else int(halo_bp))
        _, k_bar = self.matrix_for_tile(t_bp, h_bp)
        y_rel = self.obs_offset + self.grid_step * np.arange(int(round(t_bp / self.grid_step)), dtype=np.float64)
        omitted = np.array([float(np.sum(self._kappa[self._u_grid > (yv + h_bp)]) + np.sum(self._kappa[self._u_grid < (yv - (t_bp - 1 + h_bp))])) for yv in y_rel], dtype=np.float64)
        return {"unbounded_col_sum_error": abs(float(np.sum(self._kappa)) - 1.0), "interior_col_truncation_error": abs(1.0 - float(k_bar[h_bp + (t_bp // 2)])), "max_boundary_omitted_mass": float(np.max(omitted)), "mean_tile_omitted_mass": float(np.mean(omitted))}

    def to_dict(self) -> dict[str, Any]:
        return {"tile_bp": self.tile_bp, "grid_step": self.grid_step, "obs_offset": self.obs_offset, "delta_bp": self.delta_bp, "halo_bp": self.halo_bp, "components": [[c.weight, c.delta_bp, c.sigma_bp] for c in self.components]}

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> AssayKernel:
        comps = [PSFComponent(float(c[0]), float(c[1]), float(c[2])) for c in payload["components"]]
        return cls(delta_bp=float(payload.get("delta_bp", 0.0)), components=comps, tile_bp=int(payload.get("tile_bp", 512)), grid_step=float(payload.get("grid_step", 1.0)), obs_offset=float(payload.get("obs_offset", 0.0)), halo_bp=int(payload["halo_bp"]) if payload.get("halo_bp") is not None else None)


def _encode_base_array(seq: str | bytes | np.ndarray) -> np.ndarray:
    if isinstance(seq, np.ndarray):
        if seq.ndim != 1:
            raise ValueError(f"Expected 1D sequence array, got shape={seq.shape}")
        if seq.dtype == np.uint8 and seq.size > 0 and int(np.max(seq[: min(256, seq.size)])) <= 4:
            return seq
        if np.issubdtype(seq.dtype, np.integer):
            return _ASCII_TO_BASE[np.clip(seq, 0, 255).astype(np.uint8)]
        raise ValueError(f"Unsupported sequence ndarray dtype={seq.dtype}")
    return _ASCII_TO_BASE[np.frombuffer(seq.encode("ascii", errors="replace") if isinstance(seq, str) else seq, dtype=np.uint8)]


def _unpack_pos_wt(item: Any) -> tuple[np.ndarray, np.ndarray]:
    if isinstance(item, Mapping):
        pos, wt = np.asarray(item["positions"], dtype=np.float64), np.asarray(item.get("weights", np.ones(len(item["positions"]))), dtype=np.float64)
    elif isinstance(item, tuple) and len(item) == 2:
        a0, a1 = np.asarray(item[0], dtype=np.float64), np.asarray(item[1], dtype=np.float64)
        pos, wt = (a0, a1) if (a0.ndim == 1 and a1.ndim == 1 and a0.shape == a1.shape) else (np.asarray(item, dtype=np.float64)[:, 0], np.asarray(item, dtype=np.float64)[:, 1])
    else:
        arr = np.asarray(item, dtype=np.float64)
        if arr.ndim == 2 and arr.shape[1] >= 2:
            pos, wt = arr[:, 0], arr[:, 1]
        elif arr.ndim == 1:
            pos, wt = arr, np.ones_like(arr, dtype=np.float64)
        else:
            raise ValueError(f"Unsupported dyad_positions_and_weights shape={arr.shape}")
    if pos.shape != wt.shape or np.any(wt < 0.0):
        raise ValueError("Dyad positions/weights shape mismatch or negative weights")
    return pos, wt


def _normalize_chrom_dyads(seq_or_chrom_seqs: Any, dyad_positions_and_weights: Any) -> tuple[dict[str, np.ndarray], dict[str, tuple[np.ndarray, np.ndarray]]]:
    if isinstance(seq_or_chrom_seqs, Mapping):
        seqs = {str(k): _encode_base_array(v) for k, v in seq_or_chrom_seqs.items()}
        if isinstance(dyad_positions_and_weights, Mapping):
            return seqs, {str(k): _unpack_pos_wt(v) for k, v in dyad_positions_and_weights.items() if str(k) in seqs}
        gp, gw = {k: [] for k in seqs}, {k: [] for k in seqs}
        for row in dyad_positions_and_weights:
            if str(row[0]) in gp:
                gp[str(row[0])].append(float(row[1]))
                gw[str(row[0])].append(float(row[2]) if len(row) >= 3 else 1.0)
        return seqs, {k: (np.asarray(gp[k], dtype=np.float64), np.asarray(gw[k], dtype=np.float64)) for k in seqs}
    return {"contig0": _encode_base_array(seq_or_chrom_seqs)}, {"contig0": _unpack_pos_wt(dyad_positions_and_weights)}


def check_dyad_symmetry(
    seq_or_chrom_seqs: Any, dyad_positions_and_weights: Any,
    shifts: Sequence[int | float] = (-2, -1, 0, 1, 2), half_win: int = 20,
    *, min_pass_corr: float = 0.50, max_sites_per_chrom: int = 100_000,
) -> dict[str, Any]:
    """Evaluate reverse-complement palindromic base/dinucleotide correlation across shifts."""
    hw = int(half_win)
    if hw < 4 or len(shifts) == 0:
        raise ValueError(f"Invalid half_win={half_win!r} or empty shifts")
    seqs, dyads = _normalize_chrom_dyads(seq_or_chrom_seqs, dyad_positions_and_weights)
    rc_corr, ww_even_corr, dyad_phase_rad = ShiftScoreMap(), ShiftScoreMap(), ShiftScoreMap()
    u_steps = np.arange(-hw, hw, dtype=np.float64) + 0.5
    cos_u, sin_u, base_offs = np.cos(OMEGA_10P3 * u_steps), np.sin(OMEGA_10P3 * u_steps), np.arange(-hw, hw + 1, dtype=np.int64)
    total_sites_used = 0

    for idx_sh, raw_sh in enumerate(shifts):
        fv = float(raw_sh)
        sh_key: int | float = int(fv) if fv.is_integer() else fv
        dinuc_mat, base_mat, w_used = np.zeros((2 * hw, 16), dtype=np.float64), np.zeros((2 * hw + 1, 4), dtype=np.float64), 0.0
        for chrom, enc in seqs.items():
            pos_wt = dyads.get(chrom)
            if pos_wt is None or pos_wt[0].size == 0 or enc.size < 2 * hw + 3:
                continue
            pos0, wt0 = pos_wt[0][pos_wt[1] > 0.0], pos_wt[1][pos_wt[1] > 0.0]
            if pos0.size == 0:
                continue
            if pos0.size > max_sites_per_chrom:
                ti = np.argpartition(wt0, -max_sites_per_chrom)[-max_sites_per_chrom:]
                pos0, wt0 = pos0[ti], wt0[ti]
            centers = np.rint(pos0 + fv).astype(np.int64)
            ok = (centers >= hw) & (centers + hw < enc.size)
            centers, wt = centers[ok], wt0[ok]
            if idx_sh == 0:
                total_sites_used += int(centers.size)
            for s0 in range(0, centers.size, 25_000):
                c_b, w_b = centers[s0 : s0 + 25_000], wt[s0 : s0 + 25_000]
                win = enc[c_b[:, None] + base_offs[None, :]]
                valid_b = win < 4
                for b_code in range(4):
                    base_mat[:, b_code] += np.sum(w_b[:, None] * (win == b_code), axis=0)
                valid_s = valid_b[:, :-1] & valid_b[:, 1:]
                d_code = win[:, :-1].astype(np.int64) * 4 + win[:, 1:].astype(np.int64)
                for a_code in range(16):
                    dinuc_mat[:, a_code] += np.sum(w_b[:, None] * (valid_s & (d_code == a_code)), axis=0)
                w_used += float(np.sum(w_b))
        if w_used <= 0.0:
            rc_corr[sh_key] = ww_even_corr[sh_key] = dyad_phase_rad[sh_key] = 0.0
            continue
        d_prob = dinuc_mat / np.maximum(np.sum(dinuc_mat, axis=1, keepdims=True), 1e-15)
        b_prob = base_mat / np.maximum(np.sum(base_mat, axis=1, keepdims=True), 1e-15)
        d_cent, b_cent = d_prob - np.mean(d_prob, axis=0, keepdims=True), b_prob - np.mean(b_prob, axis=0, keepdims=True)
        vec_f = np.concatenate([d_cent.ravel(), b_cent.ravel()])
        vec_r = np.concatenate([d_cent[::-1, :][:, _RC_DINUC_PERM].ravel(), b_cent[::-1, :][:, _RC_BASE_PERM].ravel()])
        denom = float(np.linalg.norm(vec_f) * np.linalg.norm(vec_r))
        rc_corr[sh_key] = round(float(np.dot(vec_f, vec_r) / denom) if denom > 1e-15 else 0.0, 6)
        ww_c = (d_prob @ _WW_SS_16) - float(np.mean(d_prob @ _WW_SS_16))
        ww_den = float(np.linalg.norm(ww_c) ** 2)
        ww_even_corr[sh_key] = round(float(np.dot(ww_c, ww_c[::-1]) / ww_den) if ww_den > 1e-15 else 0.0, 6)
        dyad_phase_rad[sh_key] = round(float(math.atan2(-float(np.dot(ww_c, sin_u)), float(np.dot(ww_c, cos_u)))), 6)

    best_key = max(rc_corr.keys(), key=lambda k: float(rc_corr[k]))
    best_corr, zero_corr = float(rc_corr[best_key]), float(rc_corr.get(0, float("-inf")))
    return {
        "best_shift_bp": best_key, "best_shift_corr": best_corr,
        "zero_shift_corr": zero_corr if math.isfinite(zero_corr) else None,
        "rc_symmetry_corr": rc_corr, "ww_ss_even_corr": ww_even_corr,
        "ww_ss_dyad_phase_rad": dyad_phase_rad, "n_sites_evaluated": total_sites_used,
        "symmetry_pass": bool(float(best_key) == 0.0 and best_corr >= float(min_pass_corr) and total_sites_used > 0),
    }


def build_core_edge_cut_mask(
    length: int, dyad_centers: Sequence[int] | np.ndarray, cut_offset: int = 73, mask_radius: int = 7,
    *, weights: Sequence[float] | np.ndarray | None = None, min_center_spacing_bp: int = 147,
) -> np.ndarray:
    """Build boolean hard mask of length ``length`` covering ``[d +- (cut_offset +- mask_radius)]``."""
    n_len, c_off, rad, sp = int(length), int(cut_offset), int(mask_radius), int(min_center_spacing_bp)
    if n_len <= 0 or c_off < 0 or rad < 0:
        raise ValueError(f"Invalid cut-mask parameters: length={length!r}, cut_offset={cut_offset!r}, mask_radius={mask_radius!r}")
    centers = np.rint(np.asarray(dyad_centers, dtype=np.float64)).astype(np.int64).ravel()
    if centers.size == 0:
        return np.zeros(n_len, dtype=bool)
    if sp > 0 and centers.size > 1:
        if weights is not None:
            wt = np.asarray(weights, dtype=np.float64).ravel()
            if wt.size != centers.size:
                raise ValueError("weights and dyad_centers length mismatch")
            in_b = (centers >= 0) & (centers < n_len) & (wt > 0.0)
            bc = np.bincount(centers[in_b], weights=wt[in_b], minlength=n_len)
            uniq_c = np.flatnonzero(bc > 0.0)
            c_wt = bc[uniq_c]
        else:
            uniq_c, c_wt = np.unique(centers[(centers >= 0) & (centers < n_len)], return_counts=True)
        occ, kept = np.zeros(n_len, dtype=bool), []
        for idx in np.argsort(-c_wt, kind="mergesort"):
            c = int(uniq_c[idx])
            if not occ[c]:
                kept.append(c)
                occ[max(0, c - sp + 1) : min(n_len, c + sp)] = True
        centers = np.asarray(kept, dtype=np.int64)
    diff = np.zeros(n_len + 1, dtype=np.int32)
    for s_rel, e_rel in ((-c_off - rad, -c_off + rad + 1), (c_off - rad, c_off + rad + 1)):
        starts, ends = np.clip(centers + s_rel, 0, n_len), np.clip(centers + e_rel, 0, n_len)
        ok = ends > starts
        if np.any(ok):
            np.add.at(diff, starts[ok], 1)
            np.add.at(diff, ends[ok], -1)
    return np.cumsum(diff[:-1]) > 0


def fit_cut_end_log_bias(
    seq: str | bytes | np.ndarray, cut_positions: Sequence[int] | np.ndarray,
    cut_weights: Sequence[float] | np.ndarray | None = None, *, pseudocount: float = 1.0,
) -> np.ndarray:
    """Estimate 16-dinucleotide naked-DNA cleavage log-enrichment ``log(p_cut / p_bg)``."""
    enc = _encode_base_array(seq)
    if enc.size < 2:
        raise ValueError("Sequence must have length >= 2")
    valid_step = (enc[:-1] < 4) & (enc[1:] < 4)
    dinuc = enc[:-1].astype(np.int64) * 4 + enc[1:].astype(np.int64)
    bg_counts = np.bincount(dinuc[valid_step], minlength=16).astype(np.float64) + float(pseudocount)
    pos = np.rint(np.asarray(cut_positions, dtype=np.float64)).astype(np.int64).ravel()
    wt = np.ones(pos.size, dtype=np.float64) if cut_weights is None else np.asarray(cut_weights, dtype=np.float64).ravel()
    if pos.size != wt.size:
        raise ValueError("cut_positions and cut_weights length mismatch")
    ok = (pos >= 0) & (pos < enc.size - 1) & (wt > 0.0)
    pos, wt = pos[ok], wt[ok]
    cut_counts = np.bincount(dinuc[pos[valid_step[pos]]], weights=wt[valid_step[pos]], minlength=16).astype(np.float64) + float(pseudocount)
    return np.log((cut_counts / float(np.sum(cut_counts))) / (bg_counts / float(np.sum(bg_counts))))


def _solve_1df_ncp(df_blocks: int, alpha: float = 0.05, power: float = 0.80) -> float:
    nu = max(2.0, float(df_blocks))
    crit = float(f_dist.isf(alpha, 1.0, nu))
    fn = lambda nc: float(ncf.sf(crit, 1.0, nu, nc)) - power
    hi = 4.0
    while fn(hi) < 0.0 and hi < 1e7:
        hi *= 2.0
    return float(brentq(fn, 0.0, hi, xtol=1e-11, rtol=1e-11))


def evaluate_assay_feasibility_gate(
    sigma_bp: float, total_dyads: int, n_blocks: int, alpha_rot: float = 0.20,
    tile_bp: int = 512, *, max_rotational_sigma_bp: float = 2.0,
) -> dict[str, Any]:
    """Compute pre-fit blurred rotational ``D_KL`` ceiling, ``MDE_80%``, and routing verdict."""
    sig, n_tot, n_blk, a_rot, t_bp = float(sigma_bp), int(total_dyads), int(n_blocks), float(alpha_rot), int(tile_bp)
    if not (math.isfinite(sig) and sig >= 0.0) or n_tot <= 0 or n_blk < 2 or not (math.isfinite(a_rot) and a_rot > 0.0) or t_bp < 32:
        raise ValueError("Invalid evaluate_assay_feasibility_gate arguments")
    kern = AssayKernel.gaussian(sigma_bp=sig, tile_bp=t_bp)
    k_mat, _ = kern.matrix_for_tile(t_bp, kern.halo_bp)
    d_rel = np.arange(-kern.halo_bp, t_bp + kern.halo_bp, dtype=np.float64)
    q0 = k_mat @ np.ones(d_rel.size, dtype=np.float64)
    q0 /= float(np.sum(q0))
    kl_phases: list[float] = []
    for psi in (0.0, 0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi):
        s_lat = (math.sqrt(2.0) * a_rot) * np.cos(OMEGA_10P3 * d_rel + psi)
        q1 = k_mat @ np.exp(s_lat - float(np.max(s_lat)))
        q1 /= float(np.sum(q1))
        kl_phases.append(float(np.sum(q1 * np.log(np.maximum(q1, 1e-300) / np.maximum(q0, 1e-300)))))
    d_kl_rot = float(np.mean(kl_phases))
    dw_power = float(math.exp(-(OMEGA_10P3 ** 2) * (sig ** 2)))
    n_eff = float(n_tot) / (1.0 + float(n_tot) / (600.0 * float(n_blk)))
    mde_80 = float(_solve_1df_ncp(df_blocks=n_blk - 1) / (2.0 * n_eff))
    return {
        "sigma_bp": sig, "alpha_rot": a_rot, "tile_bp": t_bp, "total_dyads": n_tot, "n_blocks": n_blk,
        "effective_independent_dyads": n_eff, "debye_waller_power_attenuation": dw_power,
        "d_kl_rot_nats_per_dyad": d_kl_rot, "d_kl_rot_bits_per_dyad": d_kl_rot / math.log(2.0),
        "mde_80_nats_per_dyad": mde_80, "recommended_floor_nats": 0.35 * d_kl_rot,
        "max_rotational_sigma_bp": float(max_rotational_sigma_bp),
        "verdict": "PASS_ROTATIONAL" if (sig <= float(max_rotational_sigma_bp) and mde_80 <= d_kl_rot) else "STOP_AT_CEILING",
    }
