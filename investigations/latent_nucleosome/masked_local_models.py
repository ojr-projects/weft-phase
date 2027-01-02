"""Masked local physical prediction models (Families F & M), moments, T_XY/T_XX, & Schur info.

Implements ``08_REVIEW_AND_MASKED_LOCAL_PHYSICAL_BENCHMARK.md`` §§3, 4.3–4.4, 5.1–5.2:
Families ``F`` (primary) & ``M`` (nested envelope + clipped sensitivity), exact non-erasure of
dyads inside sequence holes, paired gain/loss/retention/abs-LL deltas, local circular moments,
joint outer-fold ``T_XY`` vs ``T_XX``, & Schur-complement choice Fisher information.
Zero bare ``assert`` statements so ``python3 -O`` enforces every runtime contract.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json, math
from typing import Any
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import i0e, i1e, logsumexp
from scipy.stats import chi2, ncx2

from investigations.latent_nucleosome.assay_kernel import AssayKernel
from investigations.latent_nucleosome.conditional_fit import log_i0
from investigations.latent_nucleosome.coordinates import CORE_HALF_SPAN_BP, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import extract_12term_baseline_features, project_sequence_field
from investigations.latent_nucleosome.masked_local_projector import B_LOCAL_FEATURE_NAMES, HOLE_RADII_ARMS, PRODUCTION_MIN_BONDS, REMOTE_DISPLACEMENTS_BP, MaskedGeometrySpec, build_geometry_spec, check_design_rank, evaluate_register_score, extract_visible_flex_pos_ws_features, extract_visible_local_baseline_features, project_masked_local_batch
LOCAL_MODEL_KINDS: tuple[str, ...] = ("B_support", "B_local", "F_R", "F_R_2df", "F_Joint12", "F_Joint12_complex", "flex_pos_ws", "M_B", "M_B_env", "M_R_nested", "M_R_pure")


@dataclass(frozen=True)
class MaskedLocalBatch:
    """Contiguous vectorized batch of masked local prediction loci on ``Y_i`` and ``D_i``."""

    chroms: np.ndarray; centers: np.ndarray; block_ids: np.ndarray; strata: np.ndarray
    arm: str; family: str; half_y: int; halo_bp: int
    counts_y: np.ndarray; exposure_ext: np.ndarray; X_B_ext: np.ndarray
    re_z_ext: np.ndarray; im_z_ext: np.ndarray; z_center: np.ndarray; valid_mask: np.ndarray
    X_flex_ext: np.ndarray | None = None; z_left: np.ndarray | None = None; z_right: np.ndarray | None = None
    omega: float = OMEGA_10P3; n_empty_excluded: int = 0; empty_fraction: float = 0.0
    receipt_summary: dict[str, Any] | None = None

    n_loci = property(lambda self: int(self.counts_y.shape[0]))
    n_obs = property(lambda self: int(self.counts_y.shape[1]))
    n_ext = property(lambda self: int(self.exposure_ext.shape[1]))
    p_B = property(lambda self: int(self.X_B_ext.shape[2]))
    locus_totals = property(lambda self: np.sum(self.counts_y, axis=1))
    y_offsets = property(lambda self: np.arange(-self.half_y, self.half_y + 1, dtype=np.int64))
    d_offsets = property(lambda self: np.arange(-(self.half_y + self.halo_bp), self.half_y + self.halo_bp + 1, dtype=np.int64))
    def __len__(self) -> int: return self.n_loci

    def subset(self, idx_or_mask: np.ndarray | Sequence[int]) -> MaskedLocalBatch:
        s = np.asarray(idx_or_mask); c = np.ascontiguousarray
        return MaskedLocalBatch(self.chroms[s], self.centers[s], self.block_ids[s], self.strata[s], self.arm, self.family, self.half_y, self.halo_bp, c(self.counts_y[s]), c(self.exposure_ext[s]), c(self.X_B_ext[s]), c(self.re_z_ext[s]), c(self.im_z_ext[s]), c(self.z_center[s]), c(self.valid_mask[s]), None if self.X_flex_ext is None else c(self.X_flex_ext[s]), None if self.z_left is None else c(self.z_left[s]), None if self.z_right is None else c(self.z_right[s]), self.omega, self.n_empty_excluded, self.empty_fraction, self.receipt_summary)

    @classmethod
    def concat(cls, batches: Sequence[MaskedLocalBatch]) -> MaskedLocalBatch:
        if not batches: raise ValueError("Cannot concatenate empty MaskedLocalBatch sequence")
        b0, hf, hlr = batches[0], all(b.X_flex_ext is not None for b in batches), all(b.z_left is not None and b.z_right is not None for b in batches)
        te, tl, cat = sum(int(b.n_empty_excluded) for b in batches), sum(b.n_loci for b in batches), np.concatenate
        return cls(cat([b.chroms for b in batches]), cat([b.centers for b in batches]), cat([b.block_ids for b in batches]), cat([b.strata for b in batches]), b0.arm, b0.family, b0.half_y, b0.halo_bp, cat([b.counts_y for b in batches]), cat([b.exposure_ext for b in batches]), cat([b.X_B_ext for b in batches]), cat([b.re_z_ext for b in batches]), cat([b.im_z_ext for b in batches]), cat([b.z_center for b in batches]), cat([b.valid_mask for b in batches]), cat([b.X_flex_ext for b in batches]) if hf else None, cat([b.z_left for b in batches]) if hlr else None, cat([b.z_right for b in batches]) if hlr else None, b0.omega, te, float(te) / float(max(tl + te, 1)), {"concatenated_batches": len(batches)})  # type: ignore[arg-type]


def build_masked_local_batch(chrom: str, seq: str | bytes | np.ndarray, centers: Sequence[int] | np.ndarray, dense_counts: np.ndarray, arm: str = "H12", *, family: str = "F", half_y: int = 20, kernel: AssayKernel | None = None, hard_mask: np.ndarray | Sequence[bool] | None = None, callable_base_mask: np.ndarray | Sequence[bool] | None = None, block_bp: int = 100_000, strata: str | Sequence[str] = "distal_noncoding", omega: float = OMEGA_10P3, detrend_degree: int = 0, protected_intervals_per_center: Sequence[Sequence[tuple[int, int]]] | None = None, exon_h_per_center: Sequence[int] | np.ndarray | None = None, exon_strand_per_center: Sequence[int] | np.ndarray | None = None, exon_crop_starts: Sequence[int] | np.ndarray | None = None, include_flex: bool = True, clip_m_to_f_domain: bool = False, allow_short_tract_real_holes: bool = False, keep_empty_loci: bool = False) -> MaskedLocalBatch:
    """Build hidden-base-isolated ``MaskedLocalBatch`` without ever erasing dyads inside holes."""
    if family not in ("F", "M") or int(half_y) < 4: raise ValueError(f"Invalid family={family!r} or half_y={half_y!r}")
    hy, enc = int(half_y), encode_dna_sequence(seq)
    n_seq, dc = int(enc.size), np.asarray(dense_counts, dtype=np.float64)
    hm_arr = None if hard_mask is None else np.asarray(hard_mask, dtype=bool)
    call_arr = np.ones(n_seq, dtype=bool) if callable_base_mask is None else np.asarray(callable_base_mask, dtype=bool)
    if dc.shape != (n_seq,) or np.any(dc < 0.0) or (hm_arr is not None and hm_arr.shape != (n_seq,)) or call_arr.shape != (n_seq,):
        raise ValueError("Invalid dense_counts or mask shape")
    n_obs = 2 * hy + 1; kern = AssayKernel.gaussian(sigma_bp=1.0, tile_bp=n_obs) if kernel is None else kernel
    h_psf = int(kern.halo_bp); k_mat, _ = kern.matrix_for_tile(n_obs, h_psf)
    y_offs, d_offs = np.arange(-hy, hy + 1, dtype=np.int64), np.arange(-(hy + h_psf), hy + h_psf + 1, dtype=np.int64)
    c_all = np.asarray(centers, dtype=np.int64).ravel(); n_raw, n_ext = int(c_all.size), int(d_offs.size)
    strata_all = np.full(n_raw, strata, dtype=object) if isinstance(strata, str) else np.asarray(strata, dtype=object)
    in_dom = (c_all - (hy + h_psf) >= 0) & (c_all + (hy + h_psf) < n_seq)
    counts_all, exp_all = np.zeros((n_raw, n_obs)), np.zeros((n_raw, n_ext))
    if bool(np.any(in_dom)):
        id_i = np.flatnonzero(in_dom)
        counts_all[id_i] = dc[c_all[id_i][:, None] + y_offs[None, :]]
        exp_all[id_i] = call_arr[c_all[id_i][:, None] + d_offs[None, :]].astype(np.float64)
        counts_all[id_i] = np.where((exp_all[id_i] @ k_mat.T) > 0.0, counts_all[id_i], 0.0)
    proj = project_masked_local_batch(enc, c_all, arm, hard_mask=hm_arr, omega=omega, detrend_degree=detrend_degree, protected_intervals_per_center=protected_intervals_per_center, exon_h_per_center=exon_h_per_center, exon_strand_per_center=exon_strand_per_center, exon_crop_starts=exon_crop_starts, allow_short_tract_real_holes=allow_short_tract_real_holes)
    xb_all, rz_ext, iz_ext = np.zeros((n_raw, n_ext, len(B_LOCAL_FEATURE_NAMES) if family == "F" else 12)), np.zeros((n_raw, n_ext)), np.zeros((n_raw, n_ext))
    flex_hs = 152 if (arm in REMOTE_DISPLACEMENTS_BP or arm == "Exon_replay") else CORE_HALF_SPAN_BP
    xf_all = np.zeros((n_raw, n_ext, flex_hs + 1)) if (family == "F" and include_flex) else None
    valid_all = in_dom & (np.sum(exp_all > 0.0, axis=1) > 0) & proj.is_valid
    m_fail, m_fracs, ca_d, sa_d = 0, [], np.cos(float(omega) * d_offs), np.sin(float(omega) * d_offs)
    for i in range(n_raw):
        if not bool(in_dom[i]): continue
        spec = build_geometry_spec(arm, int(c_all[i]), protected_intervals=None if protected_intervals_per_center is None else protected_intervals_per_center[i], exon_h=0 if exon_h_per_center is None else int(exon_h_per_center[i]), exon_strand=1 if exon_strand_per_center is None else int(exon_strand_per_center[i]), exon_crop_start=None if exon_crop_starts is None else int(exon_crop_starts[i]), allow_short_tract_real_holes=allow_short_tract_real_holes)
        if spec.crop_start < 0 or spec.crop_end > n_seq: valid_all[i] = False; continue
        if family == "F":
            xb_all[i], _ = extract_visible_local_baseline_features(enc, spec, d_offs, hard_mask=hm_arr)
            if xf_all is not None: xf_all[i] = extract_visible_flex_pos_ws_features(enc, spec, d_offs, hard_mask=hm_arr, max_half_span=flex_hs)
            rz_ext[i], iz_ext[i] = proj.re_z[i] * ca_d - proj.im_z[i] * sa_d, proj.re_z[i] * sa_d + proj.im_z[i] * ca_d
        else:
            plo, phi = int(c_all[i]) - (hy + h_psf) - CORE_HALF_SPAN_BP, int(c_all[i]) + (hy + h_psf) + CORE_HALF_SPAN_BP + 1
            if plo < 0 or phi > n_seq: valid_all[i] = False; m_fail += 1; continue
            sub_enc = enc[plo:phi].copy()
            sub_hm = np.zeros(phi - plo, dtype=bool) if hm_arr is None else hm_arr[plo:phi].copy()
            for h_lo, h_hi in spec.hidden_intervals:
                cl, ch = max(plo, h_lo), min(phi, h_hi)
                if ch > cl: sub_hm[cl - plo : ch - plo] = True
            if clip_m_to_f_domain or (arm not in HOLE_RADII_ARMS and arm != "Real_holes"):
                kf = np.zeros(phi - plo, dtype=bool); fl, fh = max(plo, spec.crop_start), min(phi, spec.crop_end)
                if fh > fl: kf[fl - plo : fh - plo] = spec.visible_base_mask[fl - spec.crop_start : fh - spec.crop_start]
                sub_hm |= ~kf
            sub_enc[sub_hm] = np.uint8(4)
            sf = project_sequence_field(sub_enc, hard_mask=sub_hm, omega=omega, min_unmasked_bonds=(PRODUCTION_MIN_BONDS if spec.evaluator_tier == "production" else spec.min_required_steps), detrend_degree=detrend_degree)
            li = (int(c_all[i]) + d_offs) - plo; ok_d = sf.valid_center[li]
            m_fracs.append(float(np.mean(ok_d[exp_all[i] > 0.0])) if bool(np.any(exp_all[i] > 0.0)) else 0.0)
            if not bool(np.all(ok_d[exp_all[i] > 0.0])): valid_all[i] = False; m_fail += 1; continue
            rz_ext[i], iz_ext[i], xb_all[i] = sf.re_z[li], sf.im_z[li], extract_12term_baseline_features(sf, li)
    nv, has_cnt = int(np.sum(valid_all)), (np.sum(counts_all, axis=1) > 0.0)
    n_emp = int(np.sum(valid_all & (~has_cnt)))
    ki = np.flatnonzero(valid_all if keep_empty_loci else (valid_all & has_cnt))
    zl = None if proj.re_z_left is None else (proj.re_z_left[ki] + 1j * proj.im_z_left[ki])  # type: ignore[index]
    zr = None if proj.re_z_right is None else (proj.re_z_right[ki] + 1j * proj.im_z_right[ki])  # type: ignore[index]
    rec = {"n_raw": n_raw, "n_valid_geom": nv, "n_kept": int(ki.size), "n_empty_excluded": n_emp, "empty_fraction": float(n_emp) / float(max(nv, 1)), "evaluator_tier": proj.evaluator_tier, "mean_retained_steps": float(np.mean(proj.n_retained_steps[valid_all])) if nv else 0.0, "mean_hidden_steps": float(np.mean(proj.hidden_steps[valid_all])) if nv else 0.0, "mean_natural_gap_steps": float(np.mean(proj.natural_gap_steps[valid_all])) if nv else 0.0, "mean_retained_taper_mass": float(np.mean(proj.retained_taper_mass[valid_all])) if nv else 0.0, "mean_noise_gain": float(np.nanmean(proj.noise_gain[valid_all])) if nv else float("nan"), "max_cond_g2": float(np.max(proj.cond_g2[valid_all])) if nv else float("inf"), "m_support_failures": m_fail, "m_mean_valid_center_frac": float(np.mean(m_fracs)) if m_fracs else 1.0}
    return MaskedLocalBatch(np.full(ki.size, str(chrom), dtype=object), c_all[ki], np.asarray([f"{chrom}:{int(c) // int(block_bp)}" for c in c_all[ki]], dtype=object), strata_all[ki], arm, family, hy, h_psf, counts_all[ki], exp_all[ki], xb_all[ki], rz_ext[ki], iz_ext[ki], proj.z[ki], valid_all[ki], None if xf_all is None else xf_all[ki], zl, zr, float(omega), n_emp, rec["empty_fraction"], rec)


@dataclass(frozen=True)
class FittedLocalModel:
    model_kind: str; family: str; arm: str; theta: np.ndarray; feature_mean_B: np.ndarray; feature_sd_B: np.ndarray
    kernel_spec: dict[str, Any]; p_B: int; feature_mean_flex: np.ndarray | None = None; feature_sd_flex: np.ndarray | None = None
    fixed_phase_unit: tuple[float, float] | None = None; ridge_l2: float = 0.0; converged: bool = True
    train_ll_nats: float = 0.0; n_train_loci: int = 0; n_train_dyads: float = 0.0; omega: float = OMEGA_10P3

    @property
    def theta_B(self) -> np.ndarray: return self.theta[: self.p_B]
    @property
    def beta_R(self) -> float:
        if self.model_kind in ("F_R", "M_R_pure"): return float(self.theta[self.p_B])
        if self.model_kind == "M_R_nested": return float(self.theta[self.p_B + 1])
        if self.model_kind == "F_R_2df": return float(math.hypot(float(self.theta[self.p_B]), float(self.theta[self.p_B + 1])))
        return 0.0
    def to_dict(self) -> dict[str, Any]:
        return {"model_kind": self.model_kind, "family": self.family, "arm": self.arm, "theta": self.theta.tolist(), "feature_mean_B": self.feature_mean_B.tolist(), "feature_sd_B": self.feature_sd_B.tolist(), "kernel_spec": self.kernel_spec, "p_B": int(self.p_B), "feature_mean_flex": None if self.feature_mean_flex is None else self.feature_mean_flex.tolist(), "feature_sd_flex": None if self.feature_sd_flex is None else self.feature_sd_flex.tolist(), "fixed_phase_unit": None if self.fixed_phase_unit is None else [float(self.fixed_phase_unit[0]), float(self.fixed_phase_unit[1])], "ridge_l2": float(self.ridge_l2), "converged": bool(self.converged), "train_ll_nats": float(self.train_ll_nats), "n_train_loci": int(self.n_train_loci), "n_train_dyads": float(self.n_train_dyads), "omega": float(self.omega)}
    def to_json(self) -> str: return json.dumps(self.to_dict(), sort_keys=True)
    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> FittedLocalModel:
        fpu = d.get("fixed_phase_unit")
        return cls(str(d["model_kind"]), str(d["family"]), str(d["arm"]), np.asarray(d["theta"], dtype=np.float64), np.asarray(d["feature_mean_B"], dtype=np.float64), np.asarray(d["feature_sd_B"], dtype=np.float64), dict(d["kernel_spec"]), int(d["p_B"]), None if d.get("feature_mean_flex") is None else np.asarray(d["feature_mean_flex"], dtype=np.float64), None if d.get("feature_sd_flex") is None else np.asarray(d["feature_sd_flex"], dtype=np.float64), None if fpu is None else (float(fpu[0]), float(fpu[1])), float(d.get("ridge_l2", 0.0)), bool(d.get("converged", True)), float(d.get("train_ll_nats", 0.0)), int(d.get("n_train_loci", 0)), float(d.get("n_train_dyads", 0.0)), float(d.get("omega", OMEGA_10P3)))
    @classmethod
    def from_json(cls, raw: str) -> FittedLocalModel: return cls.from_dict(json.loads(raw))


@dataclass(frozen=True)
class LocalForwardResult:
    log_probs_y: np.ndarray; probs_y: np.ndarray; locus_ll_nats: np.ndarray; locus_mean_ll: np.ndarray
    total_ll_nats: float; total_dyads: float; mean_ll_nats_per_dyad: float


def _standardizer(feat: np.ndarray, exp_ext: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    rows = feat[exp_ext > 0.0]
    if rows.shape[0] == 0: raise ValueError("Zero positive exposure support for standardization")
    mu, sd = np.mean(rows, axis=0), np.std(rows, axis=0)
    return mu, np.where(sd > 1e-8, sd, 1.0)


def _score_and_jac_local(theta: np.ndarray, mk: str, batch: MaskedLocalBatch, s0: int, s1: int, mean_b: np.ndarray, sd_b: np.ndarray, mean_f: np.ndarray | None, sd_f: np.ndarray | None, fpu: tuple[float, float] | None, need_jac: bool) -> tuple[np.ndarray, np.ndarray | None]:
    p_b = mean_b.size; xb_s = (batch.X_B_ext[s0:s1, :, :p_b] - mean_b) / sd_b
    s = np.einsum("blp,p->bl", xb_s, theta[:p_b])
    if mk in ("B_support", "B_local", "M_B"): return s, (xb_s if need_jac else None)
    rz, iz = batch.re_z_ext[s0:s1], batch.im_z_ext[s0:s1]
    if mk == "F_R":
        reg = -rz if fpu is None else (fpu[0] * (-rz) + fpu[1] * iz)
        return s + float(theta[p_b]) * reg, (np.concatenate([xb_s, reg[:, :, None]], axis=2) if need_jac else None)
    if mk == "F_R_2df":
        return s + float(theta[p_b]) * (-rz) + float(theta[p_b + 1]) * iz, (np.concatenate([xb_s, (-rz)[:, :, None], iz[:, :, None]], axis=2) if need_jac else None)
    if mk in ("F_Joint12", "F_Joint12_complex"):
        if batch.z_left is None or batch.z_right is None: raise ValueError(f"{mk} requires Joint12 batch with z_left/z_right")
        offs = batch.d_offsets.astype(np.float64)
        rl_c = evaluate_register_score(batch.z_left[s0:s1].real, batch.z_left[s0:s1].imag, offs, omega=batch.omega)
        rr_c = evaluate_register_score(batch.z_right[s0:s1].real, batch.z_right[s0:s1].imag, offs, omega=batch.omega)
        if mk == "F_Joint12":
            return s + float(theta[p_b]) * rl_c + float(theta[p_b + 1]) * rr_c, (np.concatenate([xb_s, rl_c[:, :, None], rr_c[:, :, None]], axis=2) if need_jac else None)
        rl_s = evaluate_register_score(batch.z_left[s0:s1].real, batch.z_left[s0:s1].imag, offs, omega=batch.omega, phase_unit=(0.0, 1.0))
        rr_s = evaluate_register_score(batch.z_right[s0:s1].real, batch.z_right[s0:s1].imag, offs, omega=batch.omega, phase_unit=(0.0, 1.0))
        cols = np.stack([rl_c, rl_s, rr_c, rr_s], axis=2)
        return s + np.einsum("blp,p->bl", cols, theta[p_b : p_b + 4]), (np.concatenate([xb_s, cols], axis=2) if need_jac else None)
    if mk == "flex_pos_ws":
        if batch.X_flex_ext is None or mean_f is None or sd_f is None: raise ValueError("flex_pos_ws requires X_flex_ext")
        xf_s = (batch.X_flex_ext[s0:s1] - mean_f) / sd_f
        return s + np.einsum("blp,p->bl", xf_s, theta[p_b:]), (np.concatenate([xb_s, xf_s], axis=2) if need_jac else None)
    az, env2 = np.hypot(rz, iz), (rz * rz + iz * iz)
    if mk == "M_B_env": return s + float(theta[p_b]) * env2, (np.concatenate([xb_s, env2[:, :, None]], axis=2) if need_jac else None)
    reg = -rz if fpu is None else (fpu[0] * (-rz) + fpu[1] * iz)
    if mk == "M_R_pure":
        beta = float(theta[p_b]); ba = beta * az
        return s + beta * reg - log_i0(ba), (np.concatenate([xb_s, (reg - az * (i1e(ba) / i0e(ba)))[:, :, None]], axis=2) if need_jac else None)
    if mk == "M_R_nested":
        gam, beta = float(theta[p_b]), float(theta[p_b + 1]); ba = beta * az
        return s + gam * env2 + beta * reg - log_i0(ba), (np.concatenate([xb_s, env2[:, :, None], (reg - az * (i1e(ba) / i0e(ba)))[:, :, None]], axis=2) if need_jac else None)
    raise ValueError(f"Unknown model_kind {mk!r}")


def _chunk_weights(theta: np.ndarray, mk: str, batch: MaskedLocalBatch, s0: int, s1: int, mb: np.ndarray, sb: np.ndarray, mf: np.ndarray | None, sf: np.ndarray | None, fpu: tuple[float, float] | None, need_jac: bool, c_off: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    ex = batch.exposure_ext[s0:s1]
    s_lat, jc = _score_and_jac_local(theta, mk, batch, s0, s1, mb, sb, mf, sf, fpu, need_jac)
    if c_off is not None: s_lat = s_lat + c_off[s0:s1, None]
    with np.errstate(divide="ignore"):
        log_w = np.where(ex > 0.0, s_lat + np.log(np.maximum(ex, 1e-300)), -np.inf)
    return log_w, np.where(ex > 0.0, np.exp(log_w - np.max(log_w, axis=1, keepdims=True)), 0.0), jc


def forward_local_log_probs(params_or_model: np.ndarray | Sequence[float] | FittedLocalModel | Mapping[str, Any], batch: MaskedLocalBatch, model_kind: str | None = None, kernel: AssayKernel | None = None, *, feature_mean_B: np.ndarray | None = None, feature_sd_B: np.ndarray | None = None, feature_mean_flex: np.ndarray | None = None, feature_sd_flex: np.ndarray | None = None, fixed_phase_unit: tuple[float, float] | None = None, constant_locus_offset: np.ndarray | None = None) -> LocalForwardResult:
    """Single shared observation-convolved forward path for Family F and Family M."""
    if batch.n_loci == 0: raise ValueError("Empty MaskedLocalBatch")
    if isinstance(params_or_model, (FittedLocalModel, Mapping)):
        fo = params_or_model if isinstance(params_or_model, FittedLocalModel) else FittedLocalModel.from_dict(params_or_model)
        theta, mk, kern = fo.theta, (fo.model_kind if model_kind is None else str(model_kind)), (AssayKernel.from_dict(fo.kernel_spec) if kernel is None else kernel)
        mb, sb, mf, sf, fpu = fo.feature_mean_B, fo.feature_sd_B, fo.feature_mean_flex, fo.feature_sd_flex, (fo.fixed_phase_unit if fixed_phase_unit is None else fixed_phase_unit)
    else:
        if model_kind is None or kernel is None: raise ValueError("Raw theta requires model_kind and kernel")
        theta, mk, kern, fpu = np.asarray(params_or_model, dtype=np.float64), str(model_kind), kernel, fixed_phase_unit
        pbe = 2 if mk == "B_support" else batch.p_B
        mb = np.zeros(pbe) if feature_mean_B is None else np.asarray(feature_mean_B, dtype=np.float64)
        sb = np.ones(pbe) if feature_sd_B is None else np.asarray(feature_sd_B, dtype=np.float64)
        mf = None if feature_mean_flex is None else np.asarray(feature_mean_flex, dtype=np.float64)
        sf = None if feature_sd_flex is None else np.asarray(feature_sd_flex, dtype=np.float64)
    if mk not in LOCAL_MODEL_KINDS or not np.all(np.isfinite(theta)): raise ValueError(f"Invalid model_kind={mk!r} or non-finite theta")
    k_mat, _ = kern.matrix_for_tile(batch.n_obs, batch.halo_bp)
    tots = batch.locus_totals
    if np.any(tots <= 0.0) or np.any(np.sum(batch.exposure_ext > 0.0, axis=1) == 0): raise ValueError("Refusing zero-support or zero-count locus")
    c_off = None if constant_locus_offset is None else np.asarray(constant_locus_offset, dtype=np.float64).ravel()
    if c_off is not None and c_off.shape != (batch.n_loci,): raise ValueError("constant_locus_offset length mismatch")
    log_p, probs, loc_ll = np.empty((batch.n_loci, batch.n_obs)), np.empty((batch.n_loci, batch.n_obs)), np.empty(batch.n_loci)
    with np.errstate(divide="ignore"):
        log_k = np.where(k_mat > 0.0, np.log(np.maximum(k_mat, 1e-300)), -np.inf)
    for s0 in range(0, batch.n_loci, 2048):
        s1 = min(batch.n_loci, s0 + 2048); cy, ex = batch.counts_y[s0:s1], batch.exposure_ext[s0:s1]
        if np.any((cy > 0.0) & (~((ex @ k_mat.T) > 0.0))): raise ValueError("Observed count at unreachable coordinate")
        log_w, w_hat, _ = _chunk_weights(theta, mk, batch, s0, s1, mb, sb, mf, sf, fpu, False, c_off)
        qt = w_hat @ k_mat.T; zn = np.sum(qt, axis=1, keepdims=True)
        under = np.any((cy > 0.0) & (qt <= 1e-260), axis=1) | (zn[:, 0] <= 1e-260)
        pb = np.divide(qt, np.maximum(zn, 1e-300))
        with np.errstate(divide="ignore"):
            lpb = np.where(qt > 0.0, np.log(np.maximum(qt, 1e-300)) - np.log(np.maximum(zn, 1e-300)), -np.inf)
        for ui in np.flatnonzero(under):
            lse = logsumexp(log_w[ui][None, :] + log_k, axis=1); lpb[ui] = lse - float(logsumexp(lse)); pb[ui] = np.exp(lpb[ui])
        probs[s0:s1], log_p[s0:s1], loc_ll[s0:s1] = pb, lpb, np.sum(cy * np.where(cy > 0.0, lpb, 0.0), axis=1)
    tot_ll, tot_dy = float(np.sum(loc_ll)), float(np.sum(tots))
    return LocalForwardResult(log_p, probs, loc_ll, loc_ll / tots, tot_ll, tot_dy, tot_ll / tot_dy)


def _nll_grad_fisher_local(theta: np.ndarray, batch: MaskedLocalBatch, mk: str, kernel: AssayKernel, mb: np.ndarray, sb: np.ndarray, mf: np.ndarray | None, sf: np.ndarray | None, fpu: tuple[float, float] | None, ridge_l2: float, need_fisher: bool) -> tuple[float, np.ndarray, np.ndarray | None]:
    fwd = forward_local_log_probs(theta, batch, mk, kernel, feature_mean_B=mb, feature_sd_B=sb, feature_mean_flex=mf, feature_sd_flex=sf, fixed_phase_unit=fpu)
    k_mat, k_bar = kernel.matrix_for_tile(batch.n_obs, batch.halo_bp)
    p_dim, p_b, tots = theta.size, mb.size, batch.locus_totals
    grad, fisher = np.zeros(p_dim), (np.zeros((p_dim, p_dim)) if need_fisher else None)
    for s0 in range(0, batch.n_loci, 1024):
        s1 = min(batch.n_loci, s0 + 1024); cy, nt = batch.counts_y[s0:s1], tots[s0:s1]
        _, wh, jc = _chunk_weights(theta, mk, batch, s0, s1, mb, sb, mf, sf, fpu, True)
        if jc is None: raise RuntimeError("Missing Jacobian")
        qt = wh @ k_mat.T; zn = np.maximum(np.sum(qt, axis=1), 1e-300)
        grad += np.einsum("bl,blp->p", wh * ((nt / zn)[:, None] * k_bar[None, :] - (np.where(cy > 0.0, cy / np.maximum(qt, 1e-300), 0.0) @ k_mat)), jc)
        if fisher is not None:
            bs, le, _ = jc.shape; qa = fwd.probs_y[s0:s1]
            kj = (k_mat @ (wh[:, :, None] * jc).swapaxes(0, 1).reshape(le, bs * p_dim)).reshape(batch.n_obs, bs, p_dim).swapaxes(0, 1)
            jb = np.where(qt[:, :, None] > 0.0, kj / np.maximum(qt[:, :, None], 1e-300), 0.0)
            fd = (jb - np.sum(qa[:, :, None] * jb, axis=1, keepdims=True)).reshape(-1, p_dim)
            fisher += (fd * (nt[:, None] * qa).reshape(-1, 1)).T @ fd
    nll = -fwd.total_ll_nats
    if ridge_l2 > 0.0:
        rsl = slice(p_b, p_dim) if mk == "flex_pos_ws" else slice(0, p_dim)
        nll += 0.5 * ridge_l2 * float(np.sum(theta[rsl] ** 2)); grad[rsl] += ridge_l2 * theta[rsl]
        if fisher is not None: ir = np.arange(rsl.start, rsl.stop); fisher[ir, ir] += ridge_l2
        if mk == "flex_pos_ws":
            nll += 0.5 * 1e-2 * float(np.sum(theta[:p_b] ** 2)); grad[:p_b] += 1e-2 * theta[:p_b]
            if fisher is not None: ib = np.arange(p_b); fisher[ib, ib] += 1e-2
    return nll, grad, fisher


def fit_local_model(batch: MaskedLocalBatch, kernel: AssayKernel, model_kind: str = "F_R", *, warm_start_B: FittedLocalModel | None = None, freeze_theta_B: bool = False, fixed_phase_unit: tuple[float, float] | None = None, ridge_l2: float = 1e-2, n_fisher_steps: int = 4, max_lbfgs_iter: int = 60) -> FittedLocalModel:
    """Fit masked local conditional model via damped PSD Fisher scoring + L-BFGS-B."""
    mk = str(model_kind)
    if mk not in LOCAL_MODEL_KINDS: raise ValueError(f"Unknown model_kind {mk!r}")
    p_b = 2 if mk == "B_support" else batch.p_B
    base_mk = "B_support" if mk == "B_support" else ("M_B" if batch.family == "M" else "B_local")
    mb, sb = (warm_start_B.feature_mean_B, warm_start_B.feature_sd_B) if (warm_start_B is not None and warm_start_B.p_B == p_b) else _standardizer(batch.X_B_ext[:, :, :p_b], batch.exposure_ext)
    mf = sf = None; eff_l2 = float(ridge_l2)
    extra = {"B_support": 0, "B_local": 0, "M_B": 0, "F_R": 1, "M_B_env": 1, "M_R_pure": 1, "F_R_2df": 2, "F_Joint12": 2, "M_R_nested": 2, "F_Joint12_complex": 4}.get(mk, 0)
    if mk == "flex_pos_ws":
        if batch.X_flex_ext is None: raise ValueError("flex_pos_ws requires X_flex_ext")
        mf, sf = _standardizer(batch.X_flex_ext, batch.exposure_ext); extra, eff_l2 = int(batch.X_flex_ext.shape[2]), (10.0 if eff_l2 <= 0.0 else eff_l2)
    if mk not in ("B_support", "B_local", "M_B") and warm_start_B is None:
        warm_start_B = fit_local_model(batch, kernel, base_mk, ridge_l2=(1e-2 if mk == "flex_pos_ws" else eff_l2), n_fisher_steps=4, max_lbfgs_iter=50)
        mb, sb = warm_start_B.feature_mean_B, warm_start_B.feature_sd_B
    theta = np.zeros(p_b + extra)
    if warm_start_B is not None and warm_start_B.p_B == p_b: theta[:p_b] = warm_start_B.theta_B
    if mk in ("F_R", "M_R_pure", "M_R_nested"):
        bi = p_b + 1 if mk == "M_R_nested" else p_b
        theta[bi] = max((-0.20, 0.0, 0.20), key=lambda b: forward_local_log_probs(np.concatenate([theta[:bi], [b], theta[bi + 1 :]]), batch, mk, kernel, feature_mean_B=mb, feature_sd_B=sb, fixed_phase_unit=fixed_phase_unit).total_ll_nats)
    active, damp = (np.arange(p_b, theta.size) if (freeze_theta_B and extra > 0) else np.arange(theta.size)), 1.0
    for _ in range(max(0, int(n_fisher_steps))):
        nll0, gr, fi = _nll_grad_fisher_local(theta, batch, mk, kernel, mb, sb, mf, sf, fixed_phase_unit, eff_l2, True)
        if fi is None or float(np.max(np.abs(gr[active]))) < 1e-6: break
        fa = 0.5 * (fi[np.ix_(active, active)] + fi[np.ix_(active, active)].T)
        step = np.linalg.solve(fa + (damp * max(1e-3, 1e-4 * float(np.mean(np.diag(fa))) if fa.size else 1.0)) * np.eye(active.size), -gr[active])
        if (sn := float(np.linalg.norm(step))) > 3.0: step *= 3.0 / sn
        accepted = False
        for alpha in (1.0, 0.5, 0.25, 0.1):
            cand = theta.copy(); cand[active] += alpha * step
            if _nll_grad_fisher_local(cand, batch, mk, kernel, mb, sb, mf, sf, fixed_phase_unit, eff_l2, False)[0] <= nll0 - 1e-12:
                theta, damp, accepted = cand, max(0.25, 0.5 * damp), True; break
        if not accepted: damp *= 4.0
    def _obj(xa: np.ndarray) -> tuple[float, np.ndarray]:
        th = theta.copy(); th[active] = xa
        val, ga, _ = _nll_grad_fisher_local(th, batch, mk, kernel, mb, sb, mf, sf, fixed_phase_unit, eff_l2, False)
        return val, ga[active]
    res = minimize(_obj, theta[active].copy(), method="L-BFGS-B", jac=True, options={"maxiter": int(max_lbfgs_iter), "ftol": 1e-12, "gtol": 1e-6})
    th_opt = theta.copy(); th_opt[active] = res.x
    fin = forward_local_log_probs(th_opt, batch, mk, kernel, feature_mean_B=mb, feature_sd_B=sb, feature_mean_flex=mf, feature_sd_flex=sf, fixed_phase_unit=fixed_phase_unit)
    return FittedLocalModel(mk, batch.family, batch.arm, th_opt, mb, sb, kernel.to_dict(), p_b, mf, sf, fixed_phase_unit, eff_l2, bool(res.success or res.status in (0, 1)), fin.total_ll_nats, batch.n_loci, fin.total_dyads, batch.omega)


def build_buffered_locus_folds(batch: MaskedLocalBatch, n_folds: int = 5, buffer_bp: int = 100_000, *, allow_unbuffered_random: bool = False, seed: int = 20270101) -> list[tuple[np.ndarray, np.ndarray]]:
    """Build spatially buffered block outer folds enforcing zero shared support or embargo breach."""
    kf, buf = int(n_folds), int(buffer_bp)
    if kf < 2: raise ValueError(f"n_folds must be >= 2, got {n_folds}")
    if allow_unbuffered_random:
        perm, ai = np.random.default_rng(seed).permutation(batch.n_loci), np.arange(batch.n_loci, dtype=np.int64)
        return [(np.setdiff1d(ai, te), np.sort(te)) for te in np.array_split(perm, min(kf, batch.n_loci)) if te.size > 0]
    bm: dict[str, tuple[str, int]] = {}
    for i in range(batch.n_loci):
        bid, ch, c = str(batch.block_ids[i]), str(batch.chroms[i]), int(batch.centers[i])
        if bid not in bm or c < bm[bid][1]: bm[bid] = (ch, c)
    sb = [b for b, _ in sorted(bm.items(), key=lambda kv: (kv[1][0], kv[1][1]))]
    if len(sb) < 2: raise ValueError(f"Buffered block CV requires >= 2 blocks, got {len(sb)}")
    ek = min(kf, len(sb)); fsets: list[set[str]] = [set() for _ in range(ek)]
    for ci, chnk in enumerate(np.array_split(np.arange(len(sb)), min(len(sb), 2 * ek))):
        for bi in chnk: fsets[ci % ek].add(sb[int(bi)])
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    for fs in fsets:
        if not fs: continue
        is_te = np.array([str(b) in fs for b in batch.block_ids], dtype=bool); te_i, keep_tr = np.flatnonzero(is_te), ~is_te
        if buf > 0:
            for ch in np.unique(batch.chroms[te_i]):
                tc, cand = te_i[batch.chroms[te_i] == ch], np.flatnonzero(keep_tr & (batch.chroms == ch))
                if cand.size: keep_tr[cand[np.any(np.abs(batch.centers[cand][:, None] - batch.centers[tc][None, :]) < buf, axis=1)]] = False
        tr_i = np.flatnonzero(keep_tr)
        if tr_i.size == 0: raise ValueError(f"Empty training fold after {buf} bp embargo")
        folds.append((tr_i, te_i))
    return folds


def _equal_block_stats(vals: np.ndarray, block_ids: np.ndarray, weights: np.ndarray | None = None, n_boot: int = 400, seed: int = 20270101) -> dict[str, Any]:
    ub, inv = np.unique(block_ids, return_inverse=True); nb = int(ub.size)
    b_m = np.bincount(inv, weights=vals, minlength=nb) / np.maximum(np.bincount(inv, minlength=nb).astype(np.float64), 1.0)
    eq_m, eq_se = float(np.mean(b_m)), (float(np.std(b_m, ddof=1) / math.sqrt(nb)) if nb >= 2 else 0.0)
    bi = np.random.default_rng(int(seed)).integers(0, nb, size=(int(n_boot), nb)) if (nb >= 2 and n_boot >= 20) else None
    eq_ci = [float(np.quantile(np.mean(b_m[bi], axis=1), 0.025)), float(np.quantile(np.mean(b_m[bi], axis=1), 0.975))] if bi is not None else [eq_m - 1.959964 * eq_se, eq_m + 1.959964 * eq_se]
    out: dict[str, Any] = {"n_blocks": nb, "equal_block_mean": eq_m, "equal_block_se": eq_se, "equal_block_ci95": eq_ci}
    if weights is not None:
        bw, bn = np.bincount(inv, weights=weights, minlength=nb), np.bincount(inv, weights=weights * vals, minlength=nb)
        tw = max(float(np.sum(bw)), 1e-15); cwm = float(np.sum(bn) / tw)
        if nb >= 2:
            res = bn - cwm * bw; cw_se = float(math.sqrt((nb / (nb - 1.0)) * float(np.sum(res * res)) / (tw * tw)))
            cw_ci = [float(np.quantile(np.sum(bn[bi], axis=1) / np.maximum(np.sum(bw[bi], axis=1), 1e-15), 0.025)), float(np.quantile(np.sum(bn[bi], axis=1) / np.maximum(np.sum(bw[bi], axis=1), 1e-15), 0.975))] if bi is not None else [cwm - 1.959964 * cw_se, cwm + 1.959964 * cw_se]
        else: cw_se, cw_ci = 0.0, [cwm, cwm]
        out.update({"count_weighted_mean": cwm, "count_weighted_se": cw_se, "count_weighted_ci95": cw_ci})
    return out


def compute_local_moments_and_calibration(probs_model: np.ndarray, probs_base: np.ndarray, counts_y: np.ndarray, y_offsets: np.ndarray, block_ids: Sequence[str] | np.ndarray, *, omega: float = OMEGA_10P3, strand: int = 1, train_bin_edges: np.ndarray | None = None, n_conc_bins: int = 5) -> dict[str, Any]:
    """Compute local circular moments ``Delta R(c)``, ``R_2``, continuous slope & 5-bin calibration."""
    pm, pb, cy = np.asarray(probs_model, dtype=np.float64), np.asarray(probs_base, dtype=np.float64), np.asarray(counts_y, dtype=np.float64)
    y_o, s_s = np.asarray(y_offsets, dtype=np.float64).ravel(), (1.0 if int(strand) >= 0 else -1.0)
    e1, e2 = np.exp(-1j * float(omega) * s_s * y_o), np.exp(-2j * float(omega) * s_s * y_o)
    p_obs = cy / np.maximum(np.sum(cy, axis=1, keepdims=True), 1e-15); w_i = np.sum(cy, axis=1); w_tot = max(float(np.sum(w_i)), 1e-15)
    drp, dro = (pm - pb) @ e1, (p_obs - pb) @ e1; conc = np.abs(drp)
    cw_mean_c = float(np.sum(w_i * conc) / w_tot); cw_rms_c = float(math.sqrt(float(np.sum(w_i * conc * conc) / w_tot)))
    cw_var_c = float(np.sum(w_i * ((conc - cw_mean_c) ** 2)) / w_tot)
    up = np.where(conc > 1e-15, drp / np.maximum(conc, 1e-15), 0.0 + 0.0j)
    op, oo = np.where(conc > 1e-15, np.real(dro * np.conj(up)), 0.0), np.where(conc > 1e-15, np.imag(dro * np.conj(up)), 0.0)
    den = float(np.sum(conc * conc)); slope = float(np.sum(np.real(dro * np.conj(drp))) / den) if den > 1e-15 else 0.0
    mm, mb = float(np.mean(np.abs(dro - drp) ** 2)), float(np.mean(np.abs(dro) ** 2))
    edges = np.asarray(train_bin_edges, dtype=np.float64) if train_bin_edges is not None else np.quantile(conc, np.linspace(0.0, 1.0, max(2, int(n_conc_bins) + 1))[1:-1])
    bids = np.searchsorted(edges, conc, side="right")
    bins_out = [{"bin_index": b + 1, "n_loci": int(np.sum(bids == b)), "n_dyads": float(np.sum(cy[bids == b])), "mean_pred_conc": float(np.mean(conc[bids == b])), "mean_obs_proj": float(np.mean(op[bids == b])), "mean_obs_orth": float(np.mean(oo[bids == b]))} for b in range(edges.size + 1) if bool(np.any(bids == b))]
    pblk = _equal_block_stats(op, np.asarray(block_ids, dtype=object), n_boot=0)
    return {"rms_pred_conc": float(math.sqrt(float(np.mean(conc * conc)))), "var_pred_conc": float(np.var(conc, ddof=1)) if conc.size > 1 else 0.0, "cw_rms_pred_conc": cw_rms_c, "cw_var_pred_conc": cw_var_c, "mean_pred_conc": float(np.mean(conc)), "calibration_slope": slope, "mean_obs_proj": float(np.mean(op)), "equal_block_obs_proj": pblk["equal_block_mean"], "equal_block_obs_proj_se": pblk["equal_block_se"], "mean_obs_orth": float(np.mean(oo)), "complex_mse_model": mm, "complex_mse_base": mb, "complex_mse_reduction": mb - mm, "mean_abs_r2_pred": float(np.mean(np.abs(pm @ e2))), "mean_abs_r2_obs": float(np.mean(np.abs(p_obs @ e2))), "mean_abs_dr2_pred": float(np.mean(np.abs((pm - pb) @ e2))), "mean_abs_dr2_obs": float(np.mean(np.abs((p_obs - pb) @ e2))), "bin_edges": edges.tolist(), "concentration_bins": bins_out}


@dataclass(frozen=True)
class LocalCVSummary:
    model_kind: str; baseline_kind: str; arm: str; family: str; readout_mode: str; n_loci: int; n_blocks: int; total_dyads: float
    equal_block_gain: float; equal_block_se: float; equal_block_ci95: list[float]
    count_weighted_gain: float; count_weighted_se: float; count_weighted_ci95: list[float]
    equal_block_abs_ll: float; equal_block_base_ll: float; oof_locus_gain: np.ndarray; oof_locus_ll: np.ndarray
    oof_base_ll: np.ndarray; oof_probs_model: np.ndarray; oof_probs_base: np.ndarray; moment_summary: dict[str, Any]
    full_fit: FittedLocalModel; fold_fits: tuple[FittedLocalModel, ...]; roundtrip_reload_max_err: float


def run_local_buffered_cv(batch: MaskedLocalBatch, kernel: AssayKernel, model_kind: str = "F_R", baseline_kind: str = "B_local", *, folds: Sequence[tuple[np.ndarray, np.ndarray]] | None = None, n_folds: int = 5, buffer_bp: int = 100_000, ridge_l2: float = 1e-2, flex_ridge_grid: Sequence[float] = (1.0, 10.0, 100.0, 1000.0), n_conc_bins: int = 5, n_boot: int = 400, seed: int = 20270101, frozen_source_folds: Sequence[FittedLocalModel] | None = None, frozen_base_folds: Sequence[FittedLocalModel] | None = None) -> LocalCVSummary:
    """Run spatially buffered block OOF CV (mask-refitted or frozen full-fit readout)."""
    uf = build_buffered_locus_folds(batch, n_folds=n_folds, buffer_bp=buffer_bp, seed=seed) if folds is None else list(folds)
    nl, no = batch.n_loci, batch.n_obs; om_ll, ob_ll, opm, opb = np.zeros(nl), np.zeros(nl), np.zeros((nl, no)), np.zeros((nl, no))
    ffits, tconcs, e1 = [], [], np.exp(-1j * float(batch.omega) * batch.y_offsets.astype(np.float64))
    readout = "frozen_full_fit" if frozen_source_folds is not None else "mask_refitted"
    for fi, (tri, tei) in enumerate(uf):
        trb, teb = batch.subset(tri), batch.subset(tei)
        fb = frozen_base_folds[fi] if frozen_base_folds is not None else fit_local_model(trb, kernel, baseline_kind, ridge_l2=(1e-2 if model_kind == "flex_pos_ws" else ridge_l2))
        sb = forward_local_log_probs(fb, teb, fb.model_kind, kernel); ob_ll[tei], opb[tei] = sb.locus_mean_ll, sb.probs_y
        if frozen_source_folds is not None: fm = frozen_source_folds[fi]
        elif model_kind == baseline_kind: fm = fb
        elif model_kind == "flex_pos_ws" and len(flex_ridge_grid) > 1 and trb.n_loci >= 8:
            nb_tr = len(np.unique(trb.block_ids))
            inf = build_buffered_locus_folds(trb, n_folds=min(3, max(2, nb_tr)), buffer_bp=0, allow_unbuffered_random=(nb_tr < 2), seed=seed + fi)
            br = max(flex_ridge_grid, key=lambda rg: sum(float(np.mean(forward_local_log_probs(fit_local_model(trb.subset(itr), kernel, "flex_pos_ws", ridge_l2=float(rg), n_fisher_steps=2, max_lbfgs_iter=25), trb.subset(ite), "flex_pos_ws", kernel).locus_mean_ll)) for itr, ite in inf))
            fm = fit_local_model(trb, kernel, "flex_pos_ws", warm_start_B=fb, ridge_l2=float(br))
        else: fm = fit_local_model(trb, kernel, model_kind, warm_start_B=(fb if fb.p_B == trb.p_B else None), ridge_l2=ridge_l2)
        sm = forward_local_log_probs(fm, teb, fm.model_kind, kernel); om_ll[tei], opm[tei] = sm.locus_mean_ll, sm.probs_y; ffits.append(fm)
        tconcs.append(np.abs((forward_local_log_probs(fm, trb, fm.model_kind, kernel).probs_y - forward_local_log_probs(fb, trb, fb.model_kind, kernel).probs_y) @ e1))
    full_fit = ffits[0] if frozen_source_folds is not None else fit_local_model(batch, kernel, model_kind, ridge_l2=ffits[0].ridge_l2)
    sub = batch.subset(np.arange(min(16, nl)))
    f0, f1 = forward_local_log_probs(full_fit, sub, full_fit.model_kind, kernel), forward_local_log_probs(FittedLocalModel.from_json(full_fit.to_json()), sub)
    with np.errstate(invalid="ignore"): rt_err = float(np.max(np.where(f0.log_probs_y == f1.log_probs_y, 0.0, np.abs(f0.log_probs_y - f1.log_probs_y))))
    if rt_err >= 1e-13: raise RuntimeError(f"Reload parity error {rt_err:.3e} >= 1e-13")
    gains = om_ll - ob_ll
    st, sa, sb_ = _equal_block_stats(gains, batch.block_ids, weights=batch.locus_totals, n_boot=n_boot, seed=seed), _equal_block_stats(om_ll, batch.block_ids, n_boot=0), _equal_block_stats(ob_ll, batch.block_ids, n_boot=0)
    tr_e = np.quantile(np.concatenate(tconcs), np.linspace(0.0, 1.0, max(2, int(n_conc_bins) + 1))[1:-1])
    moms = compute_local_moments_and_calibration(opm, opb, batch.counts_y, batch.y_offsets, batch.block_ids, omega=batch.omega, train_bin_edges=tr_e, n_conc_bins=n_conc_bins)
    return LocalCVSummary(model_kind, baseline_kind, batch.arm, batch.family, readout, nl, st["n_blocks"], float(np.sum(batch.locus_totals)), st["equal_block_mean"], st["equal_block_se"], st["equal_block_ci95"], st["count_weighted_mean"], st["count_weighted_se"], st["count_weighted_ci95"], sa["equal_block_mean"], sb_["equal_block_mean"], gains, om_ll, ob_ll, opm, opb, moms, full_fit, tuple(ffits), rt_err)


def evaluate_cross_species_local_transfer(source_fit: FittedLocalModel, target_batch: MaskedLocalBatch, kernel: AssayKernel, *, source_base_fit: FittedLocalModel | None = None, folds: Sequence[tuple[np.ndarray, np.ndarray]] | None = None, n_folds: int = 5, buffer_bp: int = 100_000, n_boot: int = 400, seed: int = 20270101) -> dict[str, Any]:
    """Cross-species transfer: frozen rotation + target nuisance vs recalibrated vs fully frozen."""
    uf = build_buffered_locus_folds(target_batch, n_folds=n_folds, buffer_bp=buffer_bp, seed=seed) if folds is None else list(folds)
    if source_fit.model_kind == "F_R_2df":
        bc, bs = float(source_fit.theta[source_fit.p_B]), float(source_fit.theta[source_fit.p_B + 1]); src_b = math.hypot(bc, bs)
        src_u: tuple[float, float] | None = (bc / src_b, bs / src_b) if src_b > 1e-12 else (1.0, 0.0)
    else: src_b, src_u = source_fit.beta_R, source_fit.fixed_phase_unit
    nl = target_batch.n_loci; ob, o_fr, o_rc, o_ff = np.zeros(nl), np.zeros(nl), np.zeros(nl), np.zeros(nl)
    for tri, tei in uf:
        trb, teb = target_batch.subset(tri), target_batch.subset(tei)
        fb = fit_local_model(trb, kernel, "B_local", ridge_l2=1e-2)
        ob[tei] = forward_local_log_probs(fb, teb, "B_local", kernel).locus_mean_ll
        o_fr[tei] = forward_local_log_probs(np.concatenate([fb.theta_B, [src_b]]), teb, "F_R", kernel, feature_mean_B=fb.feature_mean_B, feature_sd_B=fb.feature_sd_B, fixed_phase_unit=src_u).locus_mean_ll
        frc = fit_local_model(trb, kernel, "F_R", warm_start_B=fb, freeze_theta_B=True, fixed_phase_unit=src_u, ridge_l2=1e-2)
        o_rc[tei] = forward_local_log_probs(frc, teb, "F_R", kernel).locus_mean_ll
        o_ff[tei] = forward_local_log_probs(source_fit, teb, source_fit.model_kind, kernel).locus_mean_ll
    b_ff = ob if source_base_fit is None else forward_local_log_probs(source_base_fit, target_batch, source_base_fit.model_kind, kernel).locus_mean_ll
    return {"source_arm": source_fit.arm, "source_beta_R": src_b, "target_arm": target_batch.arm, "n_loci": nl, "frozen_rotation_target_nuisance": _equal_block_stats(o_fr - ob, target_batch.block_ids, weights=target_batch.locus_totals, n_boot=n_boot, seed=seed), "recalibrated_beta_target_nuisance": _equal_block_stats(o_rc - ob, target_batch.block_ids, weights=target_batch.locus_totals, n_boot=n_boot, seed=seed), "fully_frozen_transfer": _equal_block_stats(o_ff - b_ff, target_batch.block_ids, weights=target_batch.locus_totals, n_boot=n_boot, seed=seed)}


def evaluate_paired_arm_contrast(full_cv: LocalCVSummary, masked_cv: LocalCVSummary, block_ids: Sequence[str] | np.ndarray, *, n_boot: int = 1000, seed: int = 20270101) -> dict[str, Any]:
    """Paired joint block-bootstrap contrast: loss ``G_0 - G_m``, retention ``G_m / G_0``, & abs/base deltas."""
    g0, gm, l0, lm, b0, bm = full_cv.oof_locus_gain, masked_cv.oof_locus_gain, full_cv.oof_locus_ll, masked_cv.oof_locus_ll, full_cv.oof_base_ll, masked_cv.oof_base_ll
    if g0.shape != gm.shape: raise ValueError(f"Paired arms locus mismatch: {g0.shape} vs {gm.shape}")
    ub, inv = np.unique(np.asarray(block_ids, dtype=object), return_inverse=True); nb = int(ub.size)
    cnt = np.maximum(np.bincount(inv, minlength=nb).astype(np.float64), 1.0)
    bg0, bgm = np.bincount(inv, weights=g0, minlength=nb) / cnt, np.bincount(inv, weights=gm, minlength=nb) / cnt
    bdl, bdb = np.bincount(inv, weights=lm - l0, minlength=nb) / cnt, np.bincount(inv, weights=bm - b0, minlength=nb) / cnt
    G0, Gm, loss, adl, adb = float(np.mean(bg0)), float(np.mean(bgm)), float(np.mean(bg0 - bgm)), float(np.mean(bdl)), float(np.mean(bdb))
    if nb >= 2 and n_boot >= 20:
        bi = np.random.default_rng(int(seed)).integers(0, nb, size=(int(n_boot), nb))
        s0, sm, sdl, sdb = np.mean(bg0[bi], axis=1), np.mean(bgm[bi], axis=1), np.mean(bdl[bi], axis=1), np.mean(bdb[bi], axis=1)
        q = lambda a: [float(np.quantile(a, 0.025)), float(np.quantile(a, 0.975))]
        g0_ci, gm_ci, l_ci, dl_ci, db_ci = q(s0), q(sm), q(s0 - sm), q(sdl), q(sdb)
        supp = bool(G0 <= 0.0 or g0_ci[0] <= 0.0); ret, ret_ci = (None, None) if supp else (float(Gm / G0), q(sm / s0))
    else:
        g0_ci, gm_ci, l_ci, dl_ci, db_ci = [G0, G0], [Gm, Gm], [loss, loss], [adl, adl], [adb, adb]
        supp = bool(G0 <= 0.0); ret, ret_ci = (None, None) if supp else (float(Gm / G0), [float(Gm / G0), float(Gm / G0)])
    return {"n_blocks": nb, "G0_full": G0, "G0_ci95": g0_ci, "Gm_masked": Gm, "Gm_ci95": gm_ci, "paired_loss": loss, "paired_loss_ci95": l_ci, "retention_ratio": ret, "retention_ci95": ret_ci, "retention_suppressed": supp, "paired_abs_ll_delta": adl, "paired_abs_ll_delta_ci95": dl_ci, "paired_base_ll_delta": adb, "paired_base_ll_delta_ci95": db_ci}


def evaluate_joint_txy_txx_outer_folds(batch_one_sided: MaskedLocalBatch, z_opposite: np.ndarray, l_cc_bp: float, kernel: AssayKernel, *, folds: Sequence[tuple[np.ndarray, np.ndarray]] | None = None, n_folds: int = 5, buffer_bp: int = 100_000, n_boot: int = 500, seed: int = 20270101, z_opposite_origin_offset_bp: float = 0.0, gc_one_sided: np.ndarray | None = None, gc_opposite: np.ndarray | None = None) -> dict[str, Any]:
    """Joint outer-fold ``T_XY`` (physical dyad prediction) vs ``T_XX`` (sequence transport)."""
    z_opp, nl = np.asarray(z_opposite, dtype=np.complex128).ravel(), batch_one_sided.n_loci
    if z_opp.shape != (nl,): raise ValueError("z_opposite length mismatch")
    uf = build_buffered_locus_folds(batch_one_sided, n_folds=n_folds, buffer_bp=buffer_bp, seed=seed) if folds is None else list(folds)
    cv_p = run_local_buffered_cv(batch_one_sided, kernel, "F_R", "B_local", folds=uf, n_boot=n_boot, seed=seed)
    p_obs = batch_one_sided.counts_y / np.maximum(np.sum(batch_one_sided.counts_y, axis=1, keepdims=True), 1e-15)
    txy_vec = batch_one_sided.z_center * ((p_obs - cv_p.oof_probs_base) @ np.exp(1j * float(batch_one_sided.omega) * batch_one_sided.y_offsets.astype(np.float64)))
    zl, rot = batch_one_sided.z_center, complex(math.cos(float(batch_one_sided.omega) * float(z_opposite_origin_offset_bp)), math.sin(float(batch_one_sided.omega) * float(z_opposite_origin_offset_bp)))
    xl_m = np.ones((nl, 1)) if gc_one_sided is None else np.column_stack((np.ones(nl), np.asarray(gc_one_sided, dtype=np.float64), np.asarray(gc_one_sided, dtype=np.float64) ** 2))
    xr_m = np.ones((nl, 1)) if gc_opposite is None else np.column_stack((np.ones(nl), np.asarray(gc_opposite, dtype=np.float64), np.asarray(gc_opposite, dtype=np.float64) ** 2))
    txx_re, txx_dm, txx_bm = np.zeros(nl), np.zeros(nl), np.zeros(nl)
    for tri, tei in uf:
        bl = np.linalg.lstsq(xl_m[tri], np.column_stack((zl[tri].real, zl[tri].imag)), rcond=None)[0]
        br = np.linalg.lstsq(xr_m[tri], np.column_stack((z_opp[tri].real, z_opp[tri].imag)), rcond=None)[0]
        zl_c, zr_c = zl - (xl_m @ bl[:, 0] + 1j * (xl_m @ bl[:, 1])), z_opp - (xr_m @ br[:, 0] + 1j * (xr_m @ br[:, 1]))
        zl_r, zr_t = zl_c[tri] * rot, zr_c[tri]; a = float(np.sum((zl_r * np.conj(zr_t)).real)) / max(float(np.sum(np.abs(zl_r) ** 2)), 1e-15)
        zle, zre = zl_c[tei] * rot, zr_c[tei]; e0 = np.abs(zre) ** 2
        txx_re[tei], txx_dm[tei], txx_bm[tei] = (zle * np.conj(zre)).real, e0 - np.abs(zre - a * zle) ** 2, e0
    sxy, sxx_r, sxx_d = _equal_block_stats(-txy_vec.real, batch_one_sided.block_ids, n_boot=n_boot, seed=seed), _equal_block_stats(txx_re, batch_one_sided.block_ids, n_boot=n_boot, seed=seed), _equal_block_stats(txx_dm, batch_one_sided.block_ids, n_boot=n_boot, seed=seed)
    return {"arm": batch_one_sided.arm, "l_cc_bp": float(l_cc_bp), "n_loci": nl, "n_blocks": cv_p.n_blocks, "T_XY": {"oof_equal_block_gain": cv_p.equal_block_gain, "oof_equal_block_ci95": cv_p.equal_block_ci95, "oof_equal_block_se": cv_p.equal_block_se, "mean_complex_re": float(np.mean(txy_vec.real)), "mean_complex_im": float(np.mean(txy_vec.imag)), "canonical_align_equal_block": sxy["equal_block_mean"], "canonical_align_ci95": sxy["equal_block_ci95"]}, "T_XX": {"mean_re_cross": sxx_r["equal_block_mean"], "re_cross_se": sxx_r["equal_block_se"], "re_cross_ci95": sxx_r["equal_block_ci95"], "oof_delta_mse": sxx_d["equal_block_mean"], "oof_delta_mse_ci95": sxx_d["equal_block_ci95"], "oof_r2_gain": float(np.mean(txx_dm) / max(float(np.mean(txx_bm)), 1e-15))}}


def _exact_subset_cov(p: np.ndarray, k: int) -> np.ndarray:
    m = int(p.size)
    if k <= 1: return np.diag(p) - np.outer(p, p)
    if k >= m: return np.zeros((m, m), dtype=np.float64)
    def _esp(w: np.ndarray, deg: int) -> float:
        dp = np.zeros(deg + 1); dp[0] = 1.0
        for wi in w: dp[1:] += wi * dp[:-1]
        return float(dp[deg])
    z_all = _esp(p, k)
    if z_all <= 1e-300: return np.zeros((m, m), dtype=np.float64)
    mu = np.array([p[i] * _esp(np.delete(p, i), k - 1) / z_all for i in range(m)], dtype=np.float64)
    cov = np.diag(mu * (1.0 - mu))
    for i in range(m):
        for j in range(i + 1, m):
            cov[i, j] = cov[j, i] = (p[i] * p[j] * _esp(np.delete(p, [i, j]), k - 2) / z_all) - mu[i] * mu[j]
    return cov


def compute_schur_choice_information(X_sets: Sequence[np.ndarray], p_sets: Sequence[np.ndarray], target_cols: Sequence[int], *, block_ids: Sequence[Any] | np.ndarray | None = None, n_selected_sets: Sequence[int] | None = None, min_odds_ratio: float = 1.05, alpha: float = 0.05, power: float = 0.80) -> dict[str, Any]:
    """Compute Schur-complement choice Fisher information ``I_Schur = I_TT - I_TN I_NN^+ I_NT`` (§5.2)."""
    if len(X_sets) == 0 or len(X_sets) != len(p_sets): raise ValueError("X_sets and p_sets must match and be non-empty")
    p_tot, t_idx = int(np.asarray(X_sets[0]).shape[1]), np.asarray(target_cols, dtype=np.int64).ravel()
    if t_idx.size == 0 or np.any(t_idx < 0) or np.any(t_idx >= p_tot): raise ValueError(f"Invalid target_cols={target_cols!r}")
    n_idx, info = np.setdiff1d(np.arange(p_tot, dtype=np.int64), t_idx), np.zeros((p_tot, p_tot))
    b_arr = np.arange(len(X_sets), dtype=object) if block_ids is None else np.asarray(block_ids, dtype=object)
    blk_tr: dict[Any, float] = {}
    for i, (xr, pr) in enumerate(zip(X_sets, p_sets)):
        x, p = np.asarray(xr, dtype=np.float64), np.asarray(pr, dtype=np.float64).ravel()
        if x.ndim != 2 or x.shape[1] != p_tot or p.shape != (x.shape[0],) or np.any(p < 0.0) or float(np.sum(p)) <= 0.0: raise ValueError(f"Invalid choice set {i}")
        p = p / float(np.sum(p)); k_i = 1 if n_selected_sets is None else int(n_selected_sets[i])
        fi = ((x - (p @ x)[None, :]) * p[:, None]).T @ (x - (p @ x)[None, :]) if k_i <= 1 else (x.T @ _exact_subset_cov(p, k_i) @ x)
        info += fi; blk_tr[b_arr[i]] = blk_tr.get(b_arr[i], 0.0) + float(np.trace(fi[np.ix_(t_idx, t_idx)]))
    i_tt = info[np.ix_(t_idx, t_idx)]
    i_sc = (i_tt - info[np.ix_(t_idx, n_idx)] @ np.linalg.pinv(info[np.ix_(n_idx, n_idx)]) @ info[np.ix_(n_idx, t_idx)]) if n_idx.size else i_tt
    i_sc = 0.5 * (i_sc + i_sc.T); evals, evecs = np.linalg.eigh(i_sc); evals = np.maximum(evals, 0.0)
    lmin, lmax, df = float(evals[0]), float(evals[-1]), int(t_idx.size)
    crit, hi_nc = float(chi2.isf(float(alpha), df)), 16.0
    while float(ncx2.sf(crit, df, hi_nc)) < float(power) and hi_nc < 1e7: hi_nc *= 2.0
    ncp_req = float(brentq(lambda nc: float(ncx2.sf(crit, df, nc)) - float(power), 0.0, hi_nc, xtol=1e-11))
    se_w, tr_v = (float(1.0 / math.sqrt(lmin)) if lmin > 1e-15 else float("inf")), np.asarray(list(blk_tr.values()), dtype=np.float64)
    n_eff_b = float((np.sum(tr_v) ** 2) / max(float(np.sum(tr_v * tr_v)), 1e-30)) if tr_v.size else 0.0
    return {"n_choice_sets": len(X_sets), "n_blocks": int(tr_v.size), "n_eff_blocks": n_eff_b, "n_target_cols": df, "n_nuisance_cols": int(n_idx.size), "I_schur": i_sc.tolist(), "eigenvalues": evals.tolist(), "weakest_eigenvalue": lmin, "strongest_eigenvalue": lmax, "weakest_direction": evecs[:, 0].tolist(), "effective_rank": float((np.sum(evals) ** 2) / max(float(np.sum(evals * evals)), 1e-30)) if lmax > 0.0 else 0.0, "cond": float(lmax / lmin) if lmin > 1e-15 else float("inf"), "ncp_required": ncp_req, "se_weakest_direction": se_w, "mde_80_weakest_log_odds": math.sqrt(ncp_req / lmin) if lmin > 1e-15 else float("inf"), "power_at_min_odds_ratio": float(ncx2.sf(crit, df, (math.log(float(min_odds_ratio)) ** 2) * lmin)) if lmin > 0.0 else 0.0, "min_odds_ratio": float(min_odds_ratio)}
