"""Single-path probability-convolved conditional multinomial fitter & buffered block CV.

Implements Increment 2 nested conditional location models from ``01_METHOD.md`` (§2, §4.B)
and ``reviews/REVIEW_01_METHOD_AND_TOOL_ARCH.md`` (§2.1–2.3).
Zero ``assert`` statements so ``python3 -O`` enforces every runtime invariant.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json, math
from typing import Any
import numpy as np
from scipy.optimize import minimize
from scipy.special import i0e, i1e, logsumexp

from investigations.latent_nucleosome.assay_kernel import AssayKernel, OMEGA_10P3, _encode_base_array

MODEL_KINDS: tuple[str, ...] = ("B", "B_env", "R_pure", "R_raw", "R_2df", "flex_ridge")


def log_i0(x: np.ndarray | float) -> np.ndarray:
    """Overflow-safe ``log I_0(x) = |x| + log(i0e(|x|))`` across all real ``x``."""
    ax = np.abs(np.asarray(x, dtype=np.float64))
    return ax + np.log(i0e(ax))


class _DictAttrMixin:
    def __getitem__(self, key: str) -> Any:
        if hasattr(self, key):
            return getattr(self, key)
        raise KeyError(key)

    def get(self, key: str, default: Any = None) -> Any:
        return getattr(self, key, default)


@dataclass(frozen=True)
class TileRecord(_DictAttrMixin):
    """Single non-overlapping interior tile ``[start_bp, end_bp)`` with ``halo_bp`` context."""
    chrom: str; start_bp: int; end_bp: int; halo_bp: int; counts_y: np.ndarray; X_B_ext: np.ndarray
    re_z_ext: np.ndarray; im_z_ext: np.ndarray; exposure_ext: np.ndarray; block_id: str
    stratum: str = "genome_wide"; X_flex_ext: np.ndarray | None = None


class TileBatch(_DictAttrMixin):
    """Contiguous vectorized batch of evaluation tiles with ``H_psf`` extended domain."""
    def __init__(self, *, chroms: Sequence[str] | np.ndarray, starts_bp: Sequence[int] | np.ndarray, ends_bp: Sequence[int] | np.ndarray, tile_bp: int, halo_bp: int, counts_y: np.ndarray, X_B_ext: np.ndarray, re_z_ext: np.ndarray, im_z_ext: np.ndarray, exposure_ext: np.ndarray, block_ids: Sequence[str] | np.ndarray, strata: Sequence[str] | np.ndarray | None = None, X_flex_ext: np.ndarray | None = None) -> None:
        cy, xb = np.ascontiguousarray(counts_y, dtype=np.float64), np.ascontiguousarray(X_B_ext, dtype=np.float64)
        rz, iz, ex = np.ascontiguousarray(re_z_ext, dtype=np.float64), np.ascontiguousarray(im_z_ext, dtype=np.float64), np.ascontiguousarray(exposure_ext, dtype=np.float64)
        t_bp, h_bp = int(tile_bp), int(halo_bp)
        l_ext = t_bp + 2 * h_bp
        if cy.ndim != 2 or cy.shape[0] == 0 or xb.ndim != 3 or xb.shape[:2] != (cy.shape[0], l_ext) or rz.shape != (cy.shape[0], l_ext) or iz.shape != (cy.shape[0], l_ext) or ex.shape != (cy.shape[0], l_ext):
            raise ValueError(f"Incompatible TileBatch shapes: counts_y={cy.shape}, X_B_ext={xb.shape}, L_ext={l_ext}")
        if np.any(cy < 0.0) or np.any(ex < 0.0) or not (np.all(np.isfinite(cy)) and np.all(np.isfinite(xb))):
            raise ValueError("Negative or non-finite counts_y / exposure_ext / X_B_ext")
        totals = np.sum(cy, axis=1)
        if np.any(totals <= 0.0) or np.any(np.sum(ex > 0.0, axis=1) == 0):
            raise ValueError("Every tile in TileBatch must have sum(counts_y) > 0 and >=1 valid exposure center")
        n_t = cy.shape[0]
        self.chroms, self.starts_bp, self.ends_bp = np.asarray(chroms, dtype=object), np.asarray(starts_bp, dtype=np.int64), np.asarray(ends_bp, dtype=np.int64)
        self.tile_bp, self.halo_bp, self.counts_y, self.tile_totals, self.X_B_ext = t_bp, h_bp, cy, totals, xb
        self.total_dyads = float(np.sum(totals))
        self.re_z_ext, self.im_z_ext, self.exposure_ext = rz, iz, ex
        self.abs_z_ext, self.env_z2_ext = np.hypot(rz, iz), (rz * rz + iz * iz)
        self.block_ids = np.asarray([str(b) for b in block_ids], dtype=object)
        self.strata = np.full(n_t, "genome_wide", dtype=object) if strata is None else np.asarray([str(s) for s in strata], dtype=object)
        if self.chroms.shape != (n_t,) or self.starts_bp.shape != (n_t,) or self.ends_bp.shape != (n_t,) or self.block_ids.shape != (n_t,) or np.any((self.ends_bp - self.starts_bp) != t_bp):
            raise ValueError("Metadata array length or tile width mismatch in TileBatch")
        self.X_flex_ext: np.ndarray | None = None
        if X_flex_ext is not None:
            xf = np.ascontiguousarray(X_flex_ext, dtype=np.float64)
            if xf.ndim != 3 or xf.shape[:2] != (n_t, l_ext) or not np.all(np.isfinite(xf)):
                raise ValueError(f"Invalid X_flex_ext shape={xf.shape}")
            self.X_flex_ext = xf
        self.n_tiles, self.n_obs, self.l_ext, self.p_B = n_t, int(cy.shape[1]), l_ext, int(xb.shape[2])

    def __len__(self) -> int: return self.n_tiles

    def get_flex_features(self) -> np.ndarray:
        if self.X_flex_ext is not None:
            return self.X_flex_ext
        xb = self.X_B_ext
        sh_l, sh_r = np.roll(xb, 18, axis=1), np.roll(xb, -18, axis=1)
        sh_l[:, :18, :], sh_r[:, -18:, :] = xb[:, :1, :], xb[:, -1:, :]
        return np.ascontiguousarray(np.concatenate([0.5 * (sh_l[:, :, :6] + sh_r[:, :, :6]) - xb[:, :, :6], np.abs(sh_r[:, :, :4] - sh_l[:, :, :4]), xb[:, :, :4] * xb[:, :, 3:7]], axis=2), dtype=np.float64)

    def subset(self, idx_or_mask: np.ndarray | Sequence[int]) -> TileBatch:
        s = np.asarray(idx_or_mask)
        return TileBatch(chroms=self.chroms[s], starts_bp=self.starts_bp[s], ends_bp=self.ends_bp[s], tile_bp=self.tile_bp, halo_bp=self.halo_bp, counts_y=self.counts_y[s], X_B_ext=self.X_B_ext[s], re_z_ext=self.re_z_ext[s], im_z_ext=self.im_z_ext[s], exposure_ext=self.exposure_ext[s], block_ids=self.block_ids[s], strata=self.strata[s], X_flex_ext=None if self.X_flex_ext is None else self.X_flex_ext[s])

    @classmethod
    def from_records(cls, records: Sequence[TileRecord]) -> TileBatch:
        if len(records) == 0:
            raise ValueError("Cannot build TileBatch from empty TileRecord sequence")
        r0, has_f = records[0], all(r.X_flex_ext is not None for r in records)
        return cls(chroms=[r.chrom for r in records], starts_bp=[r.start_bp for r in records], ends_bp=[r.end_bp for r in records], tile_bp=int(r0.end_bp - r0.start_bp), halo_bp=int(r0.halo_bp), counts_y=np.stack([r.counts_y for r in records]), X_B_ext=np.stack([r.X_B_ext for r in records]), re_z_ext=np.stack([r.re_z_ext for r in records]), im_z_ext=np.stack([r.im_z_ext for r in records]), exposure_ext=np.stack([r.exposure_ext for r in records]), block_ids=[r.block_id for r in records], strata=[r.stratum for r in records], X_flex_ext=np.stack([r.X_flex_ext for r in records]) if has_f else None)  # type: ignore[arg-type]

    @classmethod
    def concat(cls, batches: Sequence[TileBatch]) -> TileBatch:
        if len(batches) == 0:
            raise ValueError("Cannot concatenate empty sequence of TileBatch")
        b0, has_f = batches[0], all(b.X_flex_ext is not None for b in batches)
        return cls(chroms=np.concatenate([b.chroms for b in batches]), starts_bp=np.concatenate([b.starts_bp for b in batches]), ends_bp=np.concatenate([b.ends_bp for b in batches]), tile_bp=b0.tile_bp, halo_bp=b0.halo_bp, counts_y=np.concatenate([b.counts_y for b in batches]), X_B_ext=np.concatenate([b.X_B_ext for b in batches]), re_z_ext=np.concatenate([b.re_z_ext for b in batches]), im_z_ext=np.concatenate([b.im_z_ext for b in batches]), exposure_ext=np.concatenate([b.exposure_ext for b in batches]), block_ids=np.concatenate([b.block_ids for b in batches]), strata=np.concatenate([b.strata for b in batches]), X_flex_ext=np.concatenate([b.X_flex_ext for b in batches]) if has_f else None)  # type: ignore[arg-type]


def ensure_tile_batch(tiles: TileBatch | Sequence[TileRecord]) -> TileBatch:
    return tiles if isinstance(tiles, TileBatch) else TileBatch.from_records(tiles)


def extract_flex_dinuc_features(seq: str | bytes | np.ndarray, indices: np.ndarray) -> np.ndarray:
    enc, idx = _encode_base_array(seq), np.asarray(indices, dtype=np.int64)
    n_len, valid_s = enc.size, ((enc[:-1] < 4) & (enc[1:] < 4))
    d_code, out = enc[:-1].astype(np.int64) * 4 + enc[1:].astype(np.int64), np.zeros((idx.size, 32), dtype=np.float64)
    lo_o, hi_o, lo_i, hi_i = np.clip(idx - 73, 0, n_len - 1), np.clip(idx + 73, 0, n_len - 1), np.clip(idx - 30, 0, n_len - 1), np.clip(idx + 30, 0, n_len - 1)
    cs_v = np.concatenate(([0], np.cumsum(valid_s, dtype=np.int32)))
    den_o, den_i = np.maximum(cs_v[hi_o] - cs_v[lo_o], 1).astype(np.float64), np.maximum(cs_v[hi_i] - cs_v[lo_i], 1).astype(np.float64)
    for a_code in range(16):
        cs = np.concatenate(([0], np.cumsum(valid_s & (d_code == a_code), dtype=np.int32)))
        out[:, a_code], out[:, 16 + a_code] = (cs[hi_o] - cs[lo_o]) / den_o, (cs[hi_i] - cs[lo_i]) / den_i
    return out


def build_tiles_from_chrom_field(chrom: str, field: Any, dyad_positions: np.ndarray, dyad_counts: np.ndarray, *, tile_bp: int = 512, halo_bp: int = 26, grid_origin_offset: int = 0, min_tile_dyads: float = 1.0, min_callable_centers: int = 32, block_bp: int = 100_000, tile_starts_override: np.ndarray | None = None, stratum: str | Sequence[str] = "genome_wide", seq_for_flex: str | bytes | np.ndarray | None = None, kernel: AssayKernel | None = None) -> TileBatch | None:
    from investigations.latent_nucleosome.field_projector import extract_12term_baseline_features
    n_len, t_bp, h_bp = int(field.re_z.size), int(tile_bp), int(halo_bp)
    min_a, max_a = max(h_bp, 74) + int(grid_origin_offset), n_len - 74 - h_bp - t_bp
    if max_a < min_a:
        return None
    cand = np.arange(min_a, max_a + 1, t_bp, dtype=np.int64) if tile_starts_override is None else np.asarray(tile_starts_override, dtype=np.int64)
    starts = cand[(cand >= min_a) & (cand <= max_a)]
    if starts.size == 0:
        return None
    dense_counts = np.zeros(n_len, dtype=np.float64)
    pos, cnt = np.rint(np.asarray(dyad_positions, dtype=np.float64)).astype(np.int64).ravel(), np.asarray(dyad_counts, dtype=np.float64).ravel()
    ok = (pos >= 0) & (pos < n_len) & (cnt > 0.0)
    if np.any(ok):
        np.add.at(dense_counts, pos[ok], cnt[ok])
    kern = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=t_bp, halo_bp=h_bp) if kernel is None else kernel
    k_mat, _ = kern.matrix_for_tile(t_bp, h_bp)
    ext_idx = starts[:, None] + np.arange(-h_bp, t_bp + h_bp, dtype=np.int64)[None, :]
    exp_ext = field.valid_center[ext_idx].astype(np.float64)
    cy = np.where((exp_ext @ k_mat.T) > 0.0, dense_counts[starts[:, None] + np.arange(t_bp, dtype=np.int64)[None, :]], 0.0)
    keep = (np.sum(cy, axis=1) >= float(min_tile_dyads)) & (np.sum(exp_ext[:, h_bp : h_bp + t_bp] > 0.0, axis=1) >= int(min_callable_centers))
    if not np.any(keep):
        return None
    starts_k, ext_k = starts[keep], ext_idx[keep]
    flat_u, inv = np.unique(ext_k.ravel(), return_inverse=True)
    xb_u = extract_12term_baseline_features(field, flat_u)
    xb_ext = xb_u[inv].reshape(starts_k.size, t_bp + 2 * h_bp, xb_u.shape[1])
    xf_ext = None if seq_for_flex is None else extract_flex_dinuc_features(seq_for_flex, flat_u)[inv].reshape(starts_k.size, t_bp + 2 * h_bp, 32)
    strata_arr = np.full(starts_k.size, stratum, dtype=object) if isinstance(stratum, str) else np.asarray(stratum, dtype=object)[keep]
    return TileBatch(chroms=np.full(starts_k.size, str(chrom), dtype=object), starts_bp=starts_k, ends_bp=starts_k + t_bp, tile_bp=t_bp, halo_bp=h_bp, counts_y=cy[keep], X_B_ext=xb_ext, re_z_ext=field.re_z[ext_k], im_z_ext=field.im_z[ext_k], exposure_ext=exp_ext[keep], block_ids=[f"{chrom}:{int(a) // int(block_bp)}" for a in starts_k], strata=strata_arr, X_flex_ext=xf_ext)


@dataclass(frozen=True)
class ForwardScoreResult(_DictAttrMixin):
    log_probs_y: np.ndarray; probs_y: np.ndarray; tile_ll_nats: np.ndarray
    total_ll_nats: float; total_dyads: float; mean_ll_nats_per_dyad: float


@dataclass(frozen=True)
class FittedConditionalModel(_DictAttrMixin):
    model_kind: str; theta: np.ndarray; feature_mean_B: np.ndarray; feature_sd_B: np.ndarray
    kernel_spec: dict[str, Any]; p_B: int; feature_mean_flex: np.ndarray | None = None
    feature_sd_flex: np.ndarray | None = None; fixed_phase_unit: tuple[float, float] | None = None
    ridge_l2: float = 0.0; converged: bool = True; train_ll_nats: float = 0.0
    n_train_tiles: int = 0; n_train_dyads: float = 0.0

    @property
    def theta_B(self) -> np.ndarray: return self.theta[: self.p_B]
    @property
    def beta_R(self) -> float: return float(self.theta[self.p_B]) if self.model_kind in ("R_pure", "R_raw") else (float(math.hypot(float(self.theta[self.p_B]), float(self.theta[self.p_B + 1]))) if self.model_kind == "R_2df" else 0.0)
    @property
    def gamma_env(self) -> float: return float(self.theta[self.p_B]) if self.model_kind == "B_env" else 0.0
    @property
    def beta_c(self) -> float: return float(self.theta[self.p_B]) if self.model_kind == "R_2df" else self.beta_R
    @property
    def beta_s(self) -> float: return float(self.theta[self.p_B + 1]) if self.model_kind == "R_2df" else 0.0
    @property
    def phase_delta_from_pi_rad(self) -> float: return float(math.atan2(self.beta_s, self.beta_c)) if self.model_kind == "R_2df" else (float(math.atan2(self.fixed_phase_unit[1], self.fixed_phase_unit[0])) if self.fixed_phase_unit is not None else (0.0 if self.beta_R >= 0.0 else math.pi))

    def to_dict(self) -> dict[str, Any]:
        return {"model_kind": self.model_kind, "theta": [float(v) for v in self.theta], "feature_mean_B": [float(v) for v in self.feature_mean_B], "feature_sd_B": [float(v) for v in self.feature_sd_B], "kernel_spec": self.kernel_spec, "p_B": int(self.p_B), "feature_mean_flex": None if self.feature_mean_flex is None else [float(v) for v in self.feature_mean_flex], "feature_sd_flex": None if self.feature_sd_flex is None else [float(v) for v in self.feature_sd_flex], "fixed_phase_unit": None if self.fixed_phase_unit is None else [float(self.fixed_phase_unit[0]), float(self.fixed_phase_unit[1])], "ridge_l2": float(self.ridge_l2), "converged": bool(self.converged), "train_ll_nats": float(self.train_ll_nats), "n_train_tiles": int(self.n_train_tiles), "n_train_dyads": float(self.n_train_dyads)}

    def to_json(self) -> str: return json.dumps(self.to_dict(), sort_keys=True)

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> FittedConditionalModel:
        fpu = d.get("fixed_phase_unit")
        return cls(model_kind=str(d["model_kind"]), theta=np.asarray(d["theta"], dtype=np.float64), feature_mean_B=np.asarray(d["feature_mean_B"], dtype=np.float64), feature_sd_B=np.asarray(d["feature_sd_B"], dtype=np.float64), kernel_spec=dict(d["kernel_spec"]), p_B=int(d["p_B"]), feature_mean_flex=None if d.get("feature_mean_flex") is None else np.asarray(d["feature_mean_flex"], dtype=np.float64), feature_sd_flex=None if d.get("feature_sd_flex") is None else np.asarray(d["feature_sd_flex"], dtype=np.float64), fixed_phase_unit=None if fpu is None else (float(fpu[0]), float(fpu[1])), ridge_l2=float(d.get("ridge_l2", 0.0)), converged=bool(d.get("converged", True)), train_ll_nats=float(d.get("train_ll_nats", 0.0)), n_train_tiles=int(d.get("n_train_tiles", 0)), n_train_dyads=float(d.get("n_train_dyads", 0.0)))

    @classmethod
    def from_json(cls, raw: str) -> FittedConditionalModel: return cls.from_dict(json.loads(raw))


def _compute_standardizer(feat_ext: np.ndarray, exp_ext: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    valid_rows = feat_ext[exp_ext > 0.0]
    if valid_rows.shape[0] == 0:
        raise ValueError("Cannot standardize features with zero valid exposure support")
    mean, sd = np.mean(valid_rows, axis=0), np.std(valid_rows, axis=0)
    return mean, np.where(sd > 1e-8, sd, 1.0)


def _score_and_jacobian_chunk(theta: np.ndarray, model_kind: str, xb_std: np.ndarray, rz: np.ndarray, iz: np.ndarray, az: np.ndarray, env2: np.ndarray, xf_std: np.ndarray | None, fixed_phase_unit: tuple[float, float] | None, need_jac: bool) -> tuple[np.ndarray, np.ndarray | None]:
    p_b = xb_std.shape[2]
    s = np.einsum("blp,p->bl", xb_std, theta[:p_b])
    if model_kind == "B": return s, (xb_std if need_jac else None)
    if model_kind == "B_env": return s + float(theta[p_b]) * env2, (np.concatenate([xb_std, env2[:, :, None]], axis=2) if need_jac else None)
    if model_kind == "R_raw":
        reg = -rz if fixed_phase_unit is None else (fixed_phase_unit[0] * (-rz) + fixed_phase_unit[1] * iz)
        return s + float(theta[p_b]) * reg, (np.concatenate([xb_std, reg[:, :, None]], axis=2) if need_jac else None)
    if model_kind == "R_pure":
        beta, reg = float(theta[p_b]), (-rz if fixed_phase_unit is None else (fixed_phase_unit[0] * (-rz) + fixed_phase_unit[1] * iz))
        b_az = beta * az
        return s + beta * reg - log_i0(b_az), (np.concatenate([xb_std, (reg - az * (i1e(b_az) / i0e(b_az)))[:, :, None]], axis=2) if need_jac else None)
    if model_kind == "R_2df":
        bc, bs = float(theta[p_b]), float(theta[p_b + 1])
        rho = math.hypot(bc, bs)
        r_az = rho * az
        s = s + bc * (-rz) + bs * iz - log_i0(r_az)
        if not need_jac: return s, None
        ratio = ((i1e(r_az) / i0e(r_az)) / rho) * az if rho > 1e-8 else 0.5 * env2
        return s, np.concatenate([xb_std, ((-rz) - bc * ratio)[:, :, None], (iz - bs * ratio)[:, :, None]], axis=2)
    if model_kind == "flex_ridge":
        if xf_std is None: raise ValueError("flex_ridge requires standardized X_flex features")
        return s + np.einsum("blp,p->bl", xf_std, theta[p_b:]), (np.concatenate([xb_std, xf_std], axis=2) if need_jac else None)
    raise ValueError(f"Unknown model_kind={model_kind!r}; expected one of {MODEL_KINDS}")


def _chunk_latent_weights(theta: np.ndarray, mk: str, batch: TileBatch, s0: int, s1: int, mean_b: np.ndarray, sd_b: np.ndarray, mean_f: np.ndarray | None, sd_f: np.ndarray | None, xf_all: np.ndarray | None, fpu: tuple[float, float] | None, need_jac: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    ex, xb_s = batch.exposure_ext[s0:s1], (batch.X_B_ext[s0:s1] - mean_b) / sd_b
    xf_s = None if xf_all is None else (xf_all[s0:s1] - mean_f) / sd_f  # type: ignore[operator]
    s_lat, jac = _score_and_jacobian_chunk(theta, mk, xb_s, batch.re_z_ext[s0:s1], batch.im_z_ext[s0:s1], batch.abs_z_ext[s0:s1], batch.env_z2_ext[s0:s1], xf_s, fpu, need_jac)
    with np.errstate(divide="ignore"):
        log_w = np.where(ex > 0.0, s_lat + np.log(np.maximum(ex, 1e-300)), -np.inf)
    return log_w, np.where(ex > 0.0, np.exp(log_w - np.max(log_w, axis=1, keepdims=True)), 0.0), jac


def forward_tile_log_probs(params: np.ndarray | Sequence[float] | FittedConditionalModel | Mapping[str, Any], tiles: TileBatch | Sequence[TileRecord], model_kind: str | None = None, kernel: AssayKernel | None = None, *, feature_mean_B: np.ndarray | None = None, feature_sd_B: np.ndarray | None = None, feature_mean_flex: np.ndarray | None = None, feature_sd_flex: np.ndarray | None = None, fixed_phase_unit: tuple[float, float] | None = None) -> ForwardScoreResult:
    """Single shared probability-convolved forward path for training, OOF & transfer."""
    batch = ensure_tile_batch(tiles)
    if isinstance(params, (FittedConditionalModel, Mapping)):
        fo = params if isinstance(params, FittedConditionalModel) else FittedConditionalModel.from_dict(params)
        theta, mk = fo.theta, (fo.model_kind if model_kind is None else str(model_kind))
        kern = AssayKernel.from_dict(fo.kernel_spec) if kernel is None else kernel
        mean_b, sd_b, mean_f, sd_f, fpu = fo.feature_mean_B, fo.feature_sd_B, fo.feature_mean_flex, fo.feature_sd_flex, (fo.fixed_phase_unit if fixed_phase_unit is None else fixed_phase_unit)
    else:
        if model_kind is None or kernel is None: raise ValueError("Raw parameter vector requires explicit model_kind and kernel")
        theta, mk, kern, fpu = np.asarray(params, dtype=np.float64), str(model_kind), kernel, fixed_phase_unit
        mean_b = np.zeros(batch.p_B, dtype=np.float64) if feature_mean_B is None else np.asarray(feature_mean_B, dtype=np.float64)
        sd_b = np.ones(batch.p_B, dtype=np.float64) if feature_sd_B is None else np.asarray(feature_sd_B, dtype=np.float64)
        mean_f = None if feature_mean_flex is None else np.asarray(feature_mean_flex, dtype=np.float64)
        sd_f = None if feature_sd_flex is None else np.asarray(feature_sd_flex, dtype=np.float64)
    if mk not in MODEL_KINDS or not np.all(np.isfinite(theta)): raise ValueError(f"Invalid model_kind={mk!r} or non-finite parameters")
    k_mat, _ = kern.matrix_for_tile(batch.tile_bp, batch.halo_bp)
    if k_mat.shape[0] != batch.n_obs: raise ValueError(f"Kernel n_obs={k_mat.shape[0]} != TileBatch n_obs={batch.n_obs}")

    n_t = batch.n_tiles
    log_probs, probs, tile_ll = np.empty((n_t, batch.n_obs), dtype=np.float64), np.empty((n_t, batch.n_obs), dtype=np.float64), np.empty(n_t, dtype=np.float64)
    xf_all = batch.get_flex_features() if mk == "flex_ridge" else None
    if mk == "flex_ridge" and xf_all is not None and (mean_f is None or sd_f is None):
        mean_f, sd_f = np.zeros(xf_all.shape[2], dtype=np.float64), np.ones(xf_all.shape[2], dtype=np.float64)
    with np.errstate(divide="ignore"):
        log_k = np.where(k_mat > 0.0, np.log(np.maximum(k_mat, 1e-300)), -np.inf)

    for s0 in range(0, n_t, 2048):
        s1 = min(n_t, s0 + 2048)
        cy = batch.counts_y[s0:s1]
        if np.any((cy > 0.0) & (~((batch.exposure_ext[s0:s1] @ k_mat.T) > 0.0))):
            raise ValueError("Observed counts_y > 0 at coordinate unreachable from positive exposure_ext")
        log_w, w_hat, _ = _chunk_latent_weights(theta, mk, batch, s0, s1, mean_b, sd_b, mean_f, sd_f, xf_all, fpu, False)
        q_tilde = w_hat @ k_mat.T
        z_norm = np.sum(q_tilde, axis=1, keepdims=True)
        under = np.any((cy > 0.0) & (q_tilde <= 1e-260), axis=1) | (z_norm[:, 0] <= 1e-260)
        p_b = np.divide(q_tilde, np.maximum(z_norm, 1e-300))
        with np.errstate(divide="ignore"):
            lp_b = np.where(q_tilde > 0.0, np.log(np.maximum(q_tilde, 1e-300)) - np.log(np.maximum(z_norm, 1e-300)), -np.inf)
        if np.any(under):
            for u_idx in np.flatnonzero(under):
                lse_y = logsumexp(log_w[u_idx][None, :] + log_k, axis=1)
                lp_b[u_idx] = lse_y - float(logsumexp(lse_y))
                p_b[u_idx] = np.exp(lp_b[u_idx])
        probs[s0:s1], log_probs[s0:s1] = p_b, lp_b
        tile_ll[s0:s1] = np.sum(cy * np.where(cy > 0.0, lp_b, 0.0), axis=1)
    tot_ll = float(np.sum(tile_ll))
    return ForwardScoreResult(log_probs, probs, tile_ll, tot_ll, batch.total_dyads, tot_ll / batch.total_dyads)


def _nll_grad_and_fisher(theta: np.ndarray, batch: TileBatch, model_kind: str, kernel: AssayKernel, mean_b: np.ndarray, sd_b: np.ndarray, mean_f: np.ndarray | None, sd_f: np.ndarray | None, fixed_phase_unit: tuple[float, float] | None, ridge_l2: float, need_fisher: bool) -> tuple[float, np.ndarray, np.ndarray | None]:
    fwd = forward_tile_log_probs(theta, batch, model_kind, kernel, feature_mean_B=mean_b, feature_sd_B=sd_b, feature_mean_flex=mean_f, feature_sd_flex=sd_f, fixed_phase_unit=fixed_phase_unit)
    k_mat, k_bar = kernel.matrix_for_tile(batch.tile_bp, batch.halo_bp)
    p_dim, p_b = theta.size, batch.p_B
    grad, fisher = np.zeros(p_dim, dtype=np.float64), (np.zeros((p_dim, p_dim), dtype=np.float64) if need_fisher else None)
    xf_all = batch.get_flex_features() if model_kind == "flex_ridge" else None
    for s0 in range(0, batch.n_tiles, 1024):
        s1 = min(batch.n_tiles, s0 + 1024)
        cy, nt = batch.counts_y[s0:s1], batch.tile_totals[s0:s1]
        _, w_hat, j_chunk = _chunk_latent_weights(theta, model_kind, batch, s0, s1, mean_b, sd_b, mean_f, sd_f, xf_all, fixed_phase_unit, True)
        if j_chunk is None: raise RuntimeError("Missing Jacobian chunk")
        q_tilde = w_hat @ k_mat.T
        z_norm, r_y = np.maximum(np.sum(q_tilde, axis=1), 1e-300), np.where(cy > 0.0, cy / np.maximum(q_tilde, 1e-300), 0.0)
        grad += np.einsum("bl,blp->p", w_hat * ((nt / z_norm)[:, None] * k_bar[None, :] - (r_y @ k_mat)), j_chunk)
        if fisher is not None:
            b_sz, l_ext, _ = j_chunk.shape
            kj = (k_mat @ (w_hat[:, :, None] * j_chunk).swapaxes(0, 1).reshape(l_ext, b_sz * p_dim)).reshape(batch.n_obs, b_sz, p_dim).swapaxes(0, 1)
            j_bar = np.where(q_tilde[:, :, None] > 0.0, kj / np.maximum(q_tilde[:, :, None], 1e-300), 0.0)
            q_a = fwd.probs_y[s0:s1]
            flat_d = (j_bar - np.sum(q_a[:, :, None] * j_bar, axis=1, keepdims=True)).reshape(-1, p_dim)
            fisher += (flat_d * (nt[:, None] * q_a).reshape(-1, 1)).T @ flat_d
    nll = -fwd.total_ll_nats
    if ridge_l2 > 0.0:
        reg_sl = slice(p_b, p_dim) if model_kind == "flex_ridge" else slice(0, p_dim)
        nll += 0.5 * ridge_l2 * float(np.sum(theta[reg_sl] ** 2))
        grad[reg_sl] += ridge_l2 * theta[reg_sl]
        if fisher is not None:
            idx_r = np.arange(reg_sl.start, reg_sl.stop)
            fisher[idx_r, idx_r] += ridge_l2
    return nll, grad, fisher


def fit_conditional_model(tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel, model_kind: str = "R_pure", *, warm_start_B: FittedConditionalModel | None = None, freeze_theta_B: bool = False, fixed_phase_unit: tuple[float, float] | None = None, ridge_l2: float = 0.0, n_fisher_steps: int = 3, max_lbfgs_iter: int = 35) -> FittedConditionalModel:
    """Fit conditional multinomial model via damped PSD Fisher scoring + L-BFGS-B."""
    batch, mk = ensure_tile_batch(tiles), str(model_kind)
    if mk not in MODEL_KINDS: raise ValueError(f"Unknown model_kind={mk!r}")
    p_b = batch.p_B
    mean_b, sd_b = (warm_start_B.feature_mean_B, warm_start_B.feature_sd_B) if warm_start_B is not None else _compute_standardizer(batch.X_B_ext, batch.exposure_ext)
    mean_f, sd_f, extra_dim, eff_l2 = None, None, 0, float(ridge_l2)
    if mk in ("B_env", "R_pure", "R_raw"): extra_dim = 1
    elif mk == "R_2df": extra_dim = 2
    elif mk == "flex_ridge":
        xf = batch.get_flex_features()
        mean_f, sd_f = _compute_standardizer(xf, batch.exposure_ext)
        extra_dim, eff_l2 = int(xf.shape[2]), (10.0 if eff_l2 <= 0.0 else eff_l2)
    if mk != "B" and warm_start_B is None:
        warm_start_B = fit_conditional_model(batch, kernel, "B", ridge_l2=1e-4, n_fisher_steps=3, max_lbfgs_iter=30)
        mean_b, sd_b = warm_start_B.feature_mean_B, warm_start_B.feature_sd_B

    theta = np.zeros(p_b + extra_dim, dtype=np.float64)
    if warm_start_B is not None: theta[:p_b] = warm_start_B.theta_B
    if mk in ("R_pure", "R_raw"):
        best_ll, best_b = -math.inf, 0.0
        for b_try in (-0.20, 0.0, 0.20):
            th_try = theta.copy(); th_try[p_b] = b_try
            if (ll_try := forward_tile_log_probs(th_try, batch, mk, kernel, feature_mean_B=mean_b, feature_sd_B=sd_b, fixed_phase_unit=fixed_phase_unit).total_ll_nats) > best_ll:
                best_ll, best_b = ll_try, b_try
        theta[p_b] = best_b

    active, damp = (np.arange(p_b, theta.size) if (freeze_theta_B and extra_dim > 0) else np.arange(theta.size)), 1.0
    for _ in range(max(0, int(n_fisher_steps))):
        nll0, grad_full, fish_full = _nll_grad_and_fisher(theta, batch, mk, kernel, mean_b, sd_b, mean_f, sd_f, fixed_phase_unit, eff_l2, True)
        if fish_full is None or float(np.max(np.abs(grad_full[active]))) < 1e-6: break
        f_act = 0.5 * (fish_full[np.ix_(active, active)] + fish_full[np.ix_(active, active)].T)
        d_sc = max(1e-3, 1e-4 * float(np.mean(np.diag(f_act))) if f_act.size else 1.0)
        step_act = np.linalg.solve(f_act + (damp * d_sc) * np.eye(active.size), -grad_full[active])
        if (sn := float(np.linalg.norm(step_act))) > 3.0: step_act *= 3.0 / sn
        accepted = False
        for alpha in (1.0, 0.5, 0.25, 0.1):
            cand = theta.copy(); cand[active] += alpha * step_act
            cf = forward_tile_log_probs(cand, batch, mk, kernel, feature_mean_B=mean_b, feature_sd_B=sd_b, feature_mean_flex=mean_f, feature_sd_flex=sd_f, fixed_phase_unit=fixed_phase_unit)
            r_pen = 0.5 * eff_l2 * float(np.sum(cand[slice(p_b, cand.size) if mk == "flex_ridge" else slice(0, cand.size)] ** 2)) if eff_l2 > 0.0 else 0.0
            if (-cf.total_ll_nats + r_pen) <= nll0 - 1e-12:
                theta, damp, accepted = cand, max(0.25, 0.5 * damp), True; break
        if not accepted: damp *= 4.0

    def _obj(x_act: np.ndarray) -> tuple[float, np.ndarray]:
        th = theta.copy(); th[active] = x_act
        val, gr, _ = _nll_grad_and_fisher(th, batch, mk, kernel, mean_b, sd_b, mean_f, sd_f, fixed_phase_unit, eff_l2, False)
        return val, gr[active]

    res = minimize(_obj, theta[active].copy(), method="L-BFGS-B", jac=True, options={"maxiter": int(max_lbfgs_iter), "ftol": 1e-10, "gtol": 1e-5})
    theta_opt = theta.copy(); theta_opt[active] = res.x
    final_fwd = forward_tile_log_probs(theta_opt, batch, mk, kernel, feature_mean_B=mean_b, feature_sd_B=sd_b, feature_mean_flex=mean_f, feature_sd_flex=sd_f, fixed_phase_unit=fixed_phase_unit)
    return FittedConditionalModel(mk, theta_opt, mean_b, sd_b, kernel.to_dict(), p_b, mean_f, sd_f, fixed_phase_unit, eff_l2, bool(res.success or res.status in (0, 1)), final_fwd.total_ll_nats, batch.n_tiles, final_fwd.total_dyads)


def build_buffered_block_folds(tiles: TileBatch | Sequence[TileRecord], n_folds: int = 5, buffer_bp: int = 100_000, *, allow_unbuffered_random: bool = False, seed: int = 20270101) -> list[tuple[np.ndarray, np.ndarray]]:
    batch, k_folds, buf = ensure_tile_batch(tiles), int(n_folds), int(buffer_bp)
    if k_folds < 2: raise ValueError(f"n_folds must be >= 2, got {n_folds}")
    if allow_unbuffered_random:
        perm, all_idx = np.random.default_rng(seed).permutation(batch.n_tiles), np.arange(batch.n_tiles, dtype=np.int64)
        return [(np.setdiff1d(all_idx, te, assume_unique=False), np.sort(te)) for te in np.array_split(perm, min(k_folds, batch.n_tiles)) if te.size > 0]
    block_meta: dict[str, tuple[str, int]] = {}
    for i in range(batch.n_tiles):
        bid, ch, st = str(batch.block_ids[i]), str(batch.chroms[i]), int(batch.starts_bp[i])
        if bid not in block_meta or st < block_meta[bid][1]: block_meta[bid] = (ch, st)
    sorted_blocks = [b for b, _ in sorted(block_meta.items(), key=lambda kv: (kv[1][0], kv[1][1]))]
    if len(sorted_blocks) < 2: raise ValueError(f"Blocked CV requires >= 2 distinct blocks, got {len(sorted_blocks)}")
    eff_k = min(k_folds, len(sorted_blocks))
    fold_block_sets: list[set[str]] = [set() for _ in range(eff_k)]
    for c_idx, chunk in enumerate(np.array_split(np.arange(len(sorted_blocks)), min(len(sorted_blocks), 2 * eff_k))):
        for b_i in chunk: fold_block_sets[c_idx % eff_k].add(sorted_blocks[int(b_i)])
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    for f_set in fold_block_sets:
        if not f_set: continue
        is_test = np.array([str(b) in f_set for b in batch.block_ids], dtype=bool)
        te_idx, keep_tr = np.flatnonzero(is_test), ~is_test
        if buf > 0:
            for ch in np.unique(batch.chroms[te_idx]):
                ch_te, ch_cand = te_idx[batch.chroms[te_idx] == ch], np.flatnonzero(keep_tr & (batch.chroms == ch))
                if ch_cand.size:
                    too_close = np.any((batch.starts_bp[ch_cand][:, None] < (batch.ends_bp[ch_te][None, :] + buf)) & (batch.ends_bp[ch_cand][:, None] > (batch.starts_bp[ch_te][None, :] - buf)), axis=1)
                    keep_tr[ch_cand[too_close]] = False
        tr_idx = np.flatnonzero(keep_tr)
        if tr_idx.size == 0: raise ValueError(f"Empty training fold after {buf} bp spatial buffer embargo")
        folds.append((tr_idx, te_idx))
    return folds


def _summarize_block_oof(batch: TileBatch, oof_ll_model: np.ndarray, oof_ll_base: np.ndarray, oof_probs_model: np.ndarray, oof_probs_base: np.ndarray, kernel: AssayKernel, n_conc_bins: int = 5) -> dict[str, Any]:
    delta_tile = oof_ll_model - oof_ll_base
    uniq_b, inv_b = np.unique(batch.block_ids, return_inverse=True)
    n_blk = uniq_b.size
    blk_delta, blk_dyads = np.bincount(inv_b, weights=delta_tile, minlength=n_blk), np.bincount(inv_b, weights=batch.tile_totals, minlength=n_blk)
    blk_means, tot_dy = blk_delta / np.maximum(blk_dyads, 1e-15), float(np.sum(blk_dyads))
    per_dyad = float(np.sum(blk_delta) / tot_dy)
    if n_blk >= 2:
        resid = blk_delta - per_dyad * blk_dyads
        se_dyad, eq_blk, se_blk = float(math.sqrt((n_blk / (n_blk - 1.0)) * float(np.sum(resid * resid)) / (tot_dy * tot_dy))), float(np.mean(blk_means)), float(np.std(blk_means, ddof=1) / math.sqrt(n_blk))
    else: se_dyad, eq_blk, se_blk = 0.0, per_dyad, 0.0
    phasor_y = np.exp(1j * OMEGA_10P3 * (kernel.obs_offset + kernel.grid_step * np.arange(batch.n_obs, dtype=np.float64)))
    r1_base = oof_probs_base @ phasor_y
    dr1_pred, dr1_obs = (oof_probs_model @ phasor_y) - r1_base, ((batch.counts_y @ phasor_y) / batch.tile_totals) - r1_base
    conc_pred = np.abs(dr1_pred)
    unit_pred = np.where(conc_pred > 1e-15, dr1_pred / np.maximum(conc_pred, 1e-15), 1.0 + 0.0j)
    obs_proj, obs_orth, h_bp = np.real(dr1_obs * np.conj(unit_pred)), np.imag(dr1_obs * np.conj(unit_pred)), batch.halo_bp
    in_v = batch.exposure_ext[:, h_bp : h_bp + batch.tile_bp] > 0.0
    tile_abs_z = np.sum(batch.abs_z_ext[:, h_bp : h_bp + batch.tile_bp] * in_v, axis=1) / np.maximum(np.sum(in_v, axis=1), 1)
    bins_out: list[dict[str, Any]] = []
    for b_idx, idx_bin in enumerate(np.array_split(np.argsort(conc_pred, kind="mergesort"), max(1, min(int(n_conc_bins), batch.n_tiles))), start=1):
        w_t = batch.tile_totals[idx_bin]; w_s = float(np.sum(w_t))
        bins_out.append({"bin_index": b_idx, "n_tiles": int(idx_bin.size), "n_dyads": w_s, "mean_abs_z": float(np.sum(w_t * tile_abs_z[idx_bin]) / w_s), "mean_pred_r1_conc": float(np.sum(w_t * conc_pred[idx_bin]) / w_s), "mean_obs_proj_on_pred": float(np.sum(w_t * obs_proj[idx_bin]) / w_s), "mean_obs_orth_proj": float(np.sum(w_t * obs_orth[idx_bin]) / w_s), "bin_delta_ll_nats_per_dyad": float(np.sum(delta_tile[idx_bin]) / w_s)})
    return {"n_blocks": int(n_blk), "per_dyad_delta_ll_nats": per_dyad, "per_dyad_block_se": se_dyad, "per_dyad_z": float(per_dyad / se_dyad) if se_dyad > 1e-15 else 0.0, "per_dyad_ci95_low": per_dyad - 1.959964 * se_dyad, "per_dyad_ci95_high": per_dyad + 1.959964 * se_dyad, "equal_block_delta_ll_nats": eq_blk, "equal_block_se": se_blk, "equal_block_z": float(eq_blk / se_blk) if se_blk > 1e-15 else 0.0, "equal_block_ci95_low": eq_blk - 1.959964 * se_blk, "equal_block_ci95_high": eq_blk + 1.959964 * se_blk, "concentration_calibration_bins": bins_out}


@dataclass(frozen=True)
class BlockedCVResult(_DictAttrMixin):
    model_kind: str; baseline_kind: str; n_tiles: int; total_dyads: float; n_blocks: int; n_folds: int; buffer_bp: int
    per_dyad_delta_ll_nats: float; per_dyad_block_se: float; per_dyad_z: float; per_dyad_ci95_low: float; per_dyad_ci95_high: float
    equal_block_delta_ll_nats: float; equal_block_se: float; equal_block_z: float; equal_block_ci95_low: float; equal_block_ci95_high: float
    oof_tile_ll_model: np.ndarray; oof_tile_ll_baseline: np.ndarray; concentration_calibration_bins: list[dict[str, Any]]
    full_fit: FittedConditionalModel; fold_fits: tuple[FittedConditionalModel, ...]; roundtrip_reload_max_err: float

    def to_summary_dict(self) -> dict[str, Any]:
        return {"model_kind": self.model_kind, "baseline_kind": self.baseline_kind, "n_tiles": self.n_tiles, "total_dyads": self.total_dyads, "n_blocks": self.n_blocks, "n_folds": self.n_folds, "buffer_bp": self.buffer_bp, "per_dyad_delta_ll_nats": self.per_dyad_delta_ll_nats, "per_dyad_block_se": self.per_dyad_block_se, "per_dyad_z": self.per_dyad_z, "per_dyad_ci95": [self.per_dyad_ci95_low, self.per_dyad_ci95_high], "equal_block_delta_ll_nats": self.equal_block_delta_ll_nats, "equal_block_se": self.equal_block_se, "equal_block_z": self.equal_block_z, "equal_block_ci95": [self.equal_block_ci95_low, self.equal_block_ci95_high], "fitted_beta_R": self.full_fit.beta_R, "fitted_gamma_env": self.full_fit.gamma_env, "fitted_phase_delta_from_pi_rad": self.full_fit.phase_delta_from_pi_rad, "roundtrip_reload_max_err": self.roundtrip_reload_max_err, "concentration_calibration_bins": self.concentration_calibration_bins}


def _pack_cv_result(mk: str, bk: str, batch: TileBatch, n_folds: int, buffer_bp: int, oof_m: np.ndarray, oof_0: np.ndarray, pr_m: np.ndarray, pr_0: np.ndarray, full_m: FittedConditionalModel, f_fits: Sequence[FittedConditionalModel], kernel: AssayKernel, n_conc_bins: int = 5) -> BlockedCVResult:
    sub = batch.subset(np.arange(min(32, batch.n_tiles)))
    f0, f1 = forward_tile_log_probs(full_m, sub, full_m.model_kind, kernel), forward_tile_log_probs(FittedConditionalModel.from_json(full_m.to_json()), sub)
    with np.errstate(invalid="ignore"):
        diff_lp = np.where(f0.log_probs_y == f1.log_probs_y, 0.0, np.abs(f0.log_probs_y - f1.log_probs_y))
    rt_err = float(np.max(diff_lp))
    if rt_err >= 1e-13: raise RuntimeError(f"Saved-model reload parity error {rt_err:.3e} >= 1e-13")
    st = _summarize_block_oof(batch, oof_m, oof_0, pr_m, pr_0, kernel, n_conc_bins=n_conc_bins)
    return BlockedCVResult(mk, bk, batch.n_tiles, batch.total_dyads, st["n_blocks"], n_folds, int(buffer_bp), st["per_dyad_delta_ll_nats"], st["per_dyad_block_se"], st["per_dyad_z"], st["per_dyad_ci95_low"], st["per_dyad_ci95_high"], st["equal_block_delta_ll_nats"], st["equal_block_se"], st["equal_block_z"], st["equal_block_ci95_low"], st["equal_block_ci95_high"], oof_m, oof_0, st["concentration_calibration_bins"], full_m, tuple(f_fits), rt_err)


def _eval_models_on_folds(batch: TileBatch, kernel: AssayKernel, folds: list[tuple[np.ndarray, np.ndarray]], model_kinds: Sequence[str], ridge_l2: float, fit_full_model: bool) -> dict[str, tuple[np.ndarray, np.ndarray, FittedConditionalModel, list[FittedConditionalModel]]]:
    b_fits, z_unif = [], np.zeros(batch.p_B, dtype=np.float64)
    oof_u, pr_u, oof_b, pr_b = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs)), np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs))
    for tr_idx, te_idx in folds:
        tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
        fb = fit_conditional_model(tr_b, kernel, "B", ridge_l2=1e-4); b_fits.append(fb)
        su, sb = forward_tile_log_probs(z_unif, te_b, "B", kernel), forward_tile_log_probs(fb, te_b, "B", kernel)
        oof_u[te_idx], pr_u[te_idx], oof_b[te_idx], pr_b[te_idx] = su.tile_ll_nats, su.probs_y, sb.tile_ll_nats, sb.probs_y
    full_b = fit_conditional_model(batch, kernel, "B", ridge_l2=1e-4) if fit_full_model else b_fits[0]
    res: dict[str, tuple[np.ndarray, np.ndarray, FittedConditionalModel, list[FittedConditionalModel]]] = {"uniform": (oof_u, pr_u, full_b, b_fits), "B": (oof_b, pr_b, full_b, b_fits)}
    for mk in model_kinds:
        if mk in res: continue
        oof_m, pr_m, f_fits = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs)), []
        for (tr_idx, te_idx), fb in zip(folds, b_fits):
            fm = fit_conditional_model(batch.subset(tr_idx), kernel, mk, warm_start_B=fb, ridge_l2=(ridge_l2 if mk == "flex_ridge" else 1e-4))
            sm = forward_tile_log_probs(fm, batch.subset(te_idx), mk, kernel)
            oof_m[te_idx], pr_m[te_idx] = sm.tile_ll_nats, sm.probs_y; f_fits.append(fm)
        full_m = fit_conditional_model(batch, kernel, mk, warm_start_B=full_b, ridge_l2=(ridge_l2 if mk == "flex_ridge" else 1e-4)) if fit_full_model else f_fits[0]
        res[mk] = (oof_m, pr_m, full_m, f_fits)
    return res


def run_buffered_block_cv(tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel, model_kind: str = "R_pure", baseline_kind: str = "B", *, n_folds: int = 5, buffer_bp: int = 100_000, ridge_l2: float = 10.0, n_conc_bins: int = 5, allow_unbuffered_random: bool = False, seed: int = 20270101, fit_full_model: bool = True) -> BlockedCVResult:
    batch = ensure_tile_batch(tiles)
    mk, bk = str(model_kind), ("uniform" if (model_kind == "B" and baseline_kind == "B") else str(baseline_kind))
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp, allow_unbuffered_random=allow_unbuffered_random, seed=seed)
    ev = _eval_models_on_folds(batch, kernel, folds, (bk, mk), ridge_l2, fit_full_model)
    oof_m, pr_m, full_m, f_fits = ev[mk]
    oof_0, pr_0, _, _ = ev[bk]
    return _pack_cv_result(mk, bk, batch, len(folds), buffer_bp, oof_m, oof_0, pr_m, pr_0, full_m, f_fits, kernel, n_conc_bins)


def fit_model_ladder_cv(tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel, model_kinds: Sequence[str] = MODEL_KINDS, *, n_folds: int = 5, buffer_bp: int = 100_000, ridge_l2: float = 10.0) -> dict[str, BlockedCVResult]:
    batch = ensure_tile_batch(tiles)
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    ev = _eval_models_on_folds(batch, kernel, folds, model_kinds, ridge_l2, True)
    out: dict[str, BlockedCVResult] = {}
    for mk in model_kinds:
        bk = "uniform" if mk == "B" else "B"
        oof_m, pr_m, full_m, f_fits = ev[mk]
        oof_0, pr_0, _, _ = ev[bk]
        out[mk] = _pack_cv_result(mk, bk, batch, len(folds), buffer_bp, oof_m, oof_0, pr_m, pr_0, full_m, f_fits, kernel)
    return out


def evaluate_cross_species_transfer(source_fit: FittedConditionalModel, target_tiles: TileBatch | Sequence[TileRecord], kernel: AssayKernel, *, n_folds: int = 5, buffer_bp: int = 100_000) -> dict[str, Any]:
    batch = ensure_tile_batch(target_tiles)
    folds = build_buffered_block_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp)
    src_amp, src_phi = abs(source_fit.beta_R), source_fit.phase_delta_from_pi_rad
    u_src = (math.cos(src_phi), math.sin(src_phi))
    oof_b, pr_b = np.zeros(batch.n_tiles), np.zeros((batch.n_tiles, batch.n_obs))
    oof_1, pr_1, oof_2, pr_2, oof_3, pr_3 = np.zeros_like(oof_b), np.zeros_like(pr_b), np.zeros_like(oof_b), np.zeros_like(pr_b), np.zeros_like(oof_b), np.zeros_like(pr_b)
    t2_betas, t3_phases = [], []
    for tr_idx, te_idx in folds:
        tr_b, te_b = batch.subset(tr_idx), batch.subset(te_idx)
        fb = fit_conditional_model(tr_b, kernel, "B", ridge_l2=1e-4)
        sb = forward_tile_log_probs(fb, te_b, "B", kernel)
        oof_b[te_idx], pr_b[te_idx] = sb.tile_ll_nats, sb.probs_y
        s1 = forward_tile_log_probs(np.concatenate([fb.theta_B, [src_amp]]), te_b, "R_pure", kernel, feature_mean_B=fb.feature_mean_B, feature_sd_B=fb.feature_sd_B, fixed_phase_unit=u_src)
        oof_1[te_idx], pr_1[te_idx] = s1.tile_ll_nats, s1.probs_y
        ft2 = fit_conditional_model(tr_b, kernel, "R_pure", warm_start_B=fb, freeze_theta_B=True, fixed_phase_unit=u_src, ridge_l2=1e-4)
        s2 = forward_tile_log_probs(ft2, te_b, "R_pure", kernel)
        oof_2[te_idx], pr_2[te_idx] = s2.tile_ll_nats, s2.probs_y; t2_betas.append(ft2.beta_R)
        ft3 = fit_conditional_model(tr_b, kernel, "R_2df", warm_start_B=fb, ridge_l2=1e-4)
        s3 = forward_tile_log_probs(ft3, te_b, "R_2df", kernel)
        oof_3[te_idx], pr_3[te_idx] = s3.tile_ll_nats, s3.probs_y; t3_phases.append(ft3.phase_delta_from_pi_rad)
    return {"source_model_kind": source_fit.model_kind, "source_beta_R": src_amp, "source_phase_delta_from_pi_rad": src_phi, "target_n_tiles": batch.n_tiles, "target_total_dyads": batch.total_dyads, "transfer_1_frozen_rotational": _summarize_block_oof(batch, oof_1, oof_b, pr_1, pr_b, kernel), "transfer_2_recalibrated_amplitude": {**_summarize_block_oof(batch, oof_2, oof_b, pr_2, pr_b, kernel), "mean_recalibrated_beta_R": float(np.mean(t2_betas))}, "transfer_3_target_free_phase_2df": {**_summarize_block_oof(batch, oof_3, oof_b, pr_3, pr_b, kernel), "mean_target_phase_delta_from_pi_rad": float(np.mean(t3_phases))}}
