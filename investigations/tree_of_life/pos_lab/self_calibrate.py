"""Map-Free Clade Rotational Template Self-Calibration (`pos_lab.self_calibrate`).

Event-blind split-flank complex CCA (RC conjugacy gauge, BBP-EB shrinkage toward
``WW-SS``, disjoint-chrom evaluation; ``core_02`` / ``core_method_synthesis.md``).
Strictly event-blind, zero AST ``assert``s (``-O`` safe), ``<200 MB`` streaming RAM.
FASTA guard limits & Tier-1 rule (Steer 239): matching uses exact registered contig
names (+ ``chr``-stripped bare aliases), so RefSeq aliases (e.g. ``NC_000002.12``)
and unplaced/random contigs (e.g. ``chr2_KI270715v1_random``) are NOT blocked under
``assembly="hg38"`` unless named in ``forbidden_chroms``/``SEALED_CHROMS_BY_ASSEMBLY``;
empty ``forbidden_chroms=()`` on an unregistered assembly disables the guard. Before
the first read for any Tier-1 organism, register a split with that FASTA's exact
contig names or label the data ``exposed calibration data`` (as *S. pombe* ``chrI+II``)."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, replace
import gzip
import math
from pathlib import Path
import time
from typing import Any

import numpy as np
from scipy.signal.windows import dpss

F0: float = 1.0 / 10.3
SB_HIGH_FREQS: np.ndarray = np.linspace(1.0 / 9.0, 1.0 / 7.5, 4, dtype=np.float64)
SB_LOW_FREQS: np.ndarray = np.linspace(1.0 / 13.5, 1.0 / 11.5, 4, dtype=np.float64)
DEFAULT_SB_FREQS: np.ndarray = np.concatenate([SB_HIGH_FREQS, SB_LOW_FREQS])
DEFAULT_WINDOW_LEN: int = 147
DEFAULT_GAP_BP: int = 30
MIN_GAP_BP: int = 12
DEFAULT_EB_KAPPA: float = 0.6

# ASCII -> {0: A, 1: C, 2: G, 3: T, 4: invalid/masked} (exact parity with weft_phase.dsp)
BASE_LUT: np.ndarray = np.full(256, 4, dtype=np.uint8)
BASE_LUT_UPPER_ONLY: np.ndarray = np.full(256, 4, dtype=np.uint8)
for _ch, _val in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3)):
    BASE_LUT[_ch] = _val
    BASE_LUT_UPPER_ONLY[_ch] = _val
for _ch, _val in ((ord("a"), 0), (ord("c"), 1), (ord("g"), 2), (ord("t"), 3)):
    BASE_LUT[_ch] = _val

DINUC_NAMES: tuple[str, ...] = (
    "AA", "AC", "AG", "AT", "CA", "CC", "CG", "CT",
    "GA", "GC", "GG", "GT", "TA", "TC", "TG", "TT",
)
RC_PERM: np.ndarray = np.array(
    [(3 - (d % 4)) * 4 + (3 - (d // 4)) for d in range(16)], dtype=np.int64
)
RC_MATRIX: np.ndarray = np.zeros((16, 16), dtype=np.float64)
RC_MATRIX[np.arange(16), RC_PERM] = 1.0

WW_INDICES: tuple[int, ...] = (0, 3, 12, 15)
SS_INDICES: tuple[int, ...] = (5, 6, 9, 10)
V_WW_SS: np.ndarray = np.zeros(16, dtype=np.float64)
V_WW_SS[list(WW_INDICES)] = 1.0
V_WW_SS[list(SS_INDICES)] = -1.0

def _with_bare(chroms: Sequence[str]) -> frozenset[str]:
    return frozenset(chroms) | frozenset(c[3:] for c in chroms if c.startswith("chr"))

# Canonical sealed (VAL_DEV + VAULT_FINAL) chromosome registry (SPLIT_PROTOCOL.md / TOL_STAGE0_LOCK.json)
_HUMAN_SEALED = _with_bare(("chr4", "chr6", "chr12", "chr14", "chr18", "chr21", "chr2", "chr8", "chr10", "chr16", "chr20"))
_MOUSE_SEALED = _with_bare(("chr4", "chr6", "chr12", "chr14", "chr18", "chr2", "chr8", "chr10", "chr16"))
_YEAST_SEALED = _with_bare(("chrIV", "chrVIII", "chrXII", "chrXVI", "chrII", "chrVI", "chrX", "chrXIV"))
_MAIZE_W22_SEALED = _with_bare(("chr2", "chr5", "chr8", "chr3", "chr6", "chr9"))
SEALED_CHROMS_BY_ASSEMBLY: dict[str, frozenset[str]] = {
    "hg38": _HUMAN_SEALED, "hg19": _HUMAN_SEALED, "grch38": _HUMAN_SEALED, "grch37": _HUMAN_SEALED,
    "mm9": _MOUSE_SEALED, "mm10": _MOUSE_SEALED, "mm39": _MOUSE_SEALED,
    "saccer3": _YEAST_SEALED, "saccer2": _YEAST_SEALED,
    "w22_v2": _MAIZE_W22_SEALED, "w22": _MAIZE_W22_SEALED, "zm_w22_v2": _MAIZE_W22_SEALED,
}

@dataclass(frozen=True)
class SplitFlankProjector:
    """Symmetric left/right flank quadratic-detrended DPSS-0 complex GLS projectors."""
    window_len: int; gap_bp: int; freqs: np.ndarray
    left_step_idx: np.ndarray; right_step_idx: np.ndarray; p_left: np.ndarray; p_right: np.ndarray


@dataclass(frozen=True)
class DisjointEvalReport:
    """Disjoint held-out comparison of EB, raw CCA, and canonical WW-SS templates."""

    n_eval_windows: int; eval_chroms: tuple[str, ...]
    r_eb: float; se_eb: float; z_eb: float
    r_cca: float; se_cca: float; z_cca: float
    r_ww_ss: float; se_ww_ss: float; z_ww_ss: float
    r_eb_sb_median: float; r_ww_ss_sb_median: float
    r_eb_sb_net: float; r_ww_ss_sb_net: float
    delta_eb_vs_ww_ss: float; se_delta_eb_vs_ww_ss: float; z_delta_eb_vs_ww_ss: float
    delta_cca_vs_ww_ss: float; se_delta_cca_vs_ww_ss: float; z_delta_cca_vs_ww_ss: float
    eb_beats_ww_ss: bool; cca_beats_ww_ss: bool

    def to_dict(self) -> dict[str, Any]:
        out = asdict(self)
        out["eval_chroms"] = list(self.eval_chroms)
        return out


@dataclass(frozen=True)
class CalibrationResult:
    """Output of event-blind split-flank complex CCA + BBP-EB template self-calibration."""

    w_eb: np.ndarray; w_cca: np.ndarray; w_ww_ss: np.ndarray; sigma_h: np.ndarray
    n_windows: int; window_len: int; gap_bp: int; f0: float; rank_eff: int
    rho_1: float; rho_1_raw: float; rho_mp: float
    gamma_sb_median: float; gamma_sb_max: float; rho_edge: float
    bbp_excess_ratio: float; effective_eb_weight: float; status: str
    rc_gauge_phi0_rad: float; rc_max_err: float; ww_ss_real_proj: float
    train_chroms: tuple[str, ...]; eval_report: DisjointEvalReport | None; elapsed_sec: float

    def to_dict(self) -> dict[str, Any]:
        scalars = (
            "n_windows", "window_len", "gap_bp", "f0", "rank_eff", "rho_1", "rho_1_raw",
            "rho_mp", "gamma_sb_median", "gamma_sb_max", "rho_edge", "bbp_excess_ratio",
            "effective_eb_weight", "status", "rc_gauge_phi0_rad", "rc_max_err",
            "ww_ss_real_proj", "elapsed_sec",
        )
        out: dict[str, Any] = {"dinuc_names": list(DINUC_NAMES)}
        for name in ("w_eb", "w_cca", "w_ww_ss"):
            vec = getattr(self, name)
            out[f"{name}_real"] = [float(x) for x in vec.real]
            out[f"{name}_imag"] = [float(x) for x in vec.imag]
        for key in scalars:
            out[key] = getattr(self, key)
        out["train_chroms"] = list(self.train_chroms)
        out["eval_report"] = None if self.eval_report is None else self.eval_report.to_dict()
        return out


def rc_conjugacy_error(w: np.ndarray) -> float:
    """Return ``max_d |w_d - (R * conj(w))_d|``."""
    arr = np.asarray(w, dtype=np.complex128)
    if arr.shape != (16,):
        raise ValueError(f"Expected length-16 complex weight vector, got shape {arr.shape}")
    return float(np.max(np.abs(arr - RC_MATRIX @ np.conj(arr))))

def apply_rc_gauge_fix(w_raw: np.ndarray) -> tuple[np.ndarray, float]:
    """Apply exact RC-conjugacy gauge rotation ``phi_0 = 0.5 * arg(w^T R w)`` and sign fix."""
    arr = np.asarray(w_raw, dtype=np.complex128)
    if arr.shape != (16,):
        raise ValueError(f"Expected length-16 complex vector, got shape {arr.shape}")
    z_rc = complex(np.dot(arr, RC_MATRIX @ arr))
    phi0 = 0.5 * float(np.angle(z_rc)) if abs(z_rc) > 1e-15 else 0.0
    w_rot = arr * np.exp(-1j * phi0)
    w_sym = 0.5 * (w_rot + RC_MATRIX @ np.conj(w_rot))
    ww_ss_proj = float(np.real(np.vdot(V_WW_SS, w_sym)))
    if abs(ww_ss_proj) > 1e-12:
        w_sym = -w_sym if ww_ss_proj < 0.0 else w_sym
    else:
        for val in w_sym:
            if abs(val.real) > 1e-12:
                w_sym = -w_sym if val.real < 0.0 else w_sym
                break
            if abs(val.imag) > 1e-12:
                w_sym = -w_sym if val.imag < 0.0 else w_sym
                break
    return w_sym, phi0

def _unit_variance_scale(w: np.ndarray, sigma_h: np.ndarray) -> np.ndarray:
    var = float(np.real(np.vdot(w, sigma_h @ w)))
    if var > 1e-18:
        return w / math.sqrt(var)
    norm = float(np.linalg.norm(w))
    return (w / norm) if norm > 1e-18 else w.copy()


def _build_flank_gls(t_flank: np.ndarray, freqs: np.ndarray, nw: float = 1.0) -> np.ndarray:
    """Weighted quadratic-detrended DPSS-0 complex GLS matrix for one flank (shared origin)."""
    n_pts = t_flank.size
    if n_pts < 16:
        raise ValueError(f"Flank requires at least 16 dinucleotide steps, got {n_pts}")
    taper = dpss(n_pts, nw, Kmax=1)[0]
    if np.any(taper <= 0.0):
        raise ValueError("Encountered non-positive DPSS-0 taper weights")
    sqw = np.sqrt(taper / float(np.sum(taper)))
    center = float(np.mean(t_flank))
    u = (t_flank - center) / max(float(np.max(np.abs(t_flank - center))), 1.0)
    q_mat, _ = np.linalg.qr(np.vstack([np.ones_like(u), u, u * u]).T * sqw[:, None])
    p_mat = np.empty((n_pts, freqs.size), dtype=np.complex128)
    for fi, freq in enumerate(freqs):
        ang = 2.0 * np.pi * float(freq) * t_flank
        cw = np.vstack([np.cos(ang), np.sin(ang)]).T * sqw[:, None]
        ctw = cw - q_mat @ (q_mat.T @ cw)
        m2 = np.linalg.solve(ctw.T @ ctw, ctw.T) * sqw[None, :]
        p_mat[:, fi] = m2[0] - 1j * m2[1]
    return p_mat


def build_split_flank_projector(
    *, window_len: int = DEFAULT_WINDOW_LEN, gap_bp: int = DEFAULT_GAP_BP,
    f0: float = F0, sb_freqs: np.ndarray | None = None, nw: float = 1.0,
) -> SplitFlankProjector:
    """Build symmetric left/right split-flank GLS projectors (enforces ``gap_bp >= 12``)."""
    if window_len < 60:
        raise ValueError(f"window_len must be >= 60, got {window_len}")
    if gap_bp < MIN_GAP_BP:
        raise ValueError(f"gap_bp must be >= {MIN_GAP_BP}, got {gap_bp}")
    if not (0.0 < f0 < 0.5):
        raise ValueError(f"f0 must lie in (0, 0.5), got {f0}")
    n_steps = window_len - 1
    t_steps = np.arange(n_steps, dtype=np.float64) - 0.5 * (n_steps - 1)
    half_gap = 0.5 * float(gap_bp)
    left_idx, right_idx = np.flatnonzero(t_steps <= -half_gap), np.flatnonzero(t_steps >= half_gap)
    if left_idx.size < 16 or left_idx.size != right_idx.size:
        raise ValueError(f"Invalid split geometry (L={window_len}, g={gap_bp}): {left_idx.size}/{right_idx.size}")
    sb = DEFAULT_SB_FREQS if sb_freqs is None else np.asarray(sb_freqs, dtype=np.float64)
    if sb.ndim != 1 or sb.size < 2:
        raise ValueError("sb_freqs must be a 1-D array with at least 2 frequencies")
    freqs = np.concatenate([np.array([float(f0)], dtype=np.float64), sb])
    return SplitFlankProjector(
        window_len=window_len, gap_bp=gap_bp, freqs=freqs,
        left_step_idx=left_idx, right_step_idx=right_idx,
        p_left=_build_flank_gls(t_steps[left_idx], freqs, nw=nw),
        p_right=_build_flank_gls(t_steps[right_idx], freqs, nw=nw),
    )


def encode_windows(seqs: Sequence[str], *, exclude_softmasked: bool = False) -> np.ndarray:
    """Encode equal-length DNA strings to ``uint8`` in ``{0:A, 1:C, 2:G, 3:T, 4:other}``."""
    if not seqs:
        return np.empty((0, 0), dtype=np.uint8)
    win_len = len(seqs[0])
    if any(len(s) != win_len for s in seqs):
        raise ValueError(f"All sequences must share equal length {win_len}")
    lut = BASE_LUT_UPPER_ONLY if exclude_softmasked else BASE_LUT
    buf = np.frombuffer("".join(seqs).encode("ascii", errors="replace"), dtype=np.uint8)
    return lut[buf.reshape(len(seqs), win_len)]


class _ChunkedSplitMoments:
    """Exact single-pass Chan parallel covariance accumulator for ``(Z_L, Z_R)`` chunks."""

    def __init__(self, n_freqs: int) -> None:
        self.n: int = 0
        self.mean_l = np.zeros((n_freqs, 16), dtype=np.complex128)
        self.mean_r = np.zeros((n_freqs, 16), dtype=np.complex128)
        self.s_ll = np.zeros((n_freqs, 16, 16), dtype=np.complex128)
        self.s_rr = np.zeros((n_freqs, 16, 16), dtype=np.complex128)
        self.s_lr = np.zeros((n_freqs, 16, 16), dtype=np.complex128)

    def update(self, zl: np.ndarray, zr: np.ndarray) -> None:
        batch_n = int(zl.shape[0])
        if batch_n == 0:
            return
        zl_f, zr_f = np.transpose(zl, (2, 0, 1)), np.transpose(zr, (2, 0, 1))
        ml_b, mr_b = np.mean(zl_f, axis=1), np.mean(zr_f, axis=1)
        dz_l, dz_r = zl_f - ml_b[:, None, :], zr_f - mr_b[:, None, :]
        dz_lt = dz_l.swapaxes(1, 2)
        s_ll_b, s_rr_b, s_lr_b = np.matmul(dz_lt, np.conj(dz_l)), np.matmul(dz_r.swapaxes(1, 2), np.conj(dz_r)), np.matmul(dz_lt, np.conj(dz_r))
        if self.n == 0:
            self.n, self.mean_l, self.mean_r, self.s_ll, self.s_rr, self.s_lr = batch_n, ml_b, mr_b, s_ll_b, s_rr_b, s_lr_b
            return
        new_n = self.n + batch_n
        dl, dr = ml_b - self.mean_l, mr_b - self.mean_r
        scale = (float(self.n) * float(batch_n)) / float(new_n)
        self.mean_l += (float(batch_n) / float(new_n)) * dl
        self.mean_r += (float(batch_n) / float(new_n)) * dr
        self.s_ll += s_ll_b + scale * (dl[:, :, None] * np.conj(dl[:, None, :]))
        self.s_rr += s_rr_b + scale * (dr[:, :, None] * np.conj(dr[:, None, :]))
        self.s_lr += s_lr_b + scale * (dl[:, :, None] * np.conj(dr[:, None, :]))
        self.n = new_n


def _project_chunk(enc_chunk: np.ndarray, proj: SplitFlankProjector) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact ``float64`` ``(Z_L, Z_R)`` of shape ``(B, 16, F)`` via C-level bincount."""
    batch_n, n_freqs = int(enc_chunk.shape[0]), int(proj.freqs.size)
    dinuc = enc_chunk[:, :-1].astype(np.int16) * 4 + enc_chunk[:, 1:].astype(np.int16)
    d_l, d_r = dinuc[:, proj.left_step_idx], dinuc[:, proj.right_step_idx]
    base = (np.arange(batch_n, dtype=np.int32) * 16)[:, None]
    idx_l, idx_r, ml = (base + d_l).ravel(), (base + d_r).ravel(), batch_n * 16
    pl_ri, pr_ri = np.hstack([proj.p_left.real, proj.p_left.imag]), np.hstack([proj.p_right.real, proj.p_right.imag])
    zl_ri, zr_ri = np.empty((ml, 2 * n_freqs), dtype=np.float64), np.empty((ml, 2 * n_freqs), dtype=np.float64)
    for col in range(2 * n_freqs):
        zl_ri[:, col] = np.bincount(idx_l, weights=np.broadcast_to(pl_ri[:, col], d_l.shape).ravel(), minlength=ml)
        zr_ri[:, col] = np.bincount(idx_r, weights=np.broadcast_to(pr_ri[:, col], d_r.shape).ravel(), minlength=ml)
    return (zl_ri[:, :n_freqs] + 1j * zl_ri[:, n_freqs:]).reshape(batch_n, 16, n_freqs), (zr_ri[:, :n_freqs] + 1j * zr_ri[:, n_freqs:]).reshape(batch_n, 16, n_freqs)

def _rc_pool_hermitian_cross(c_lr: np.ndarray) -> np.ndarray:
    h = 0.25 * (c_lr + c_lr.conj().T + RC_MATRIX @ c_lr.T @ RC_MATRIX + RC_MATRIX @ c_lr.conj() @ RC_MATRIX)
    return 0.5 * (h + h.conj().T)

def _rc_pool_within(s_l: np.ndarray, s_r: np.ndarray) -> np.ndarray:
    sh = 0.25 * (s_l + s_r + RC_MATRIX @ s_l.conj() @ RC_MATRIX + RC_MATRIX @ s_r.conj() @ RC_MATRIX)
    return 0.5 * (sh + sh.conj().T)

def _rank12_whitener(sigma_h: np.ndarray, max_rank: int = 12) -> tuple[np.ndarray, int]:
    evals, evecs = np.linalg.eigh(sigma_h)
    top_ev = float(evals[-1]) if evals.size else 0.0
    if top_ev <= 1e-18:
        raise ValueError("Degenerate within-flank covariance matrix")
    keep = np.flatnonzero(evals > top_ev * 1e-10)
    if keep.size == 0:
        raise ValueError("No positive eigenvalues in within-flank covariance")
    sel = keep[-min(max_rank, int(keep.size)) :]
    return evecs[:, sel] / np.sqrt(evals[sel])[None, :], int(sel.size)


def evaluate_templates_on_windows(
    eval_windows: np.ndarray, *, w_eb: np.ndarray, w_cca: np.ndarray, w_ww_ss: np.ndarray,
    projector: SplitFlankProjector, eval_chroms: Sequence[str] = (), chunk_size: int = 4096,
) -> DisjointEvalReport:
    """Evaluate fixed ``(w_eb, w_cca, w_ww_ss)`` on disjoint held-out genomic windows."""
    arr = np.asarray(eval_windows, dtype=np.uint8)
    if arr.ndim != 2 or arr.shape[1] != projector.window_len:
        raise ValueError(f"Expected eval_windows of shape (N, {projector.window_len}), got {arr.shape}")
    clean = arr[np.all(arr < 4, axis=1)]
    n_eval = int(clean.shape[0])
    if n_eval < 20:
        raise ValueError(f"Need at least 20 clean held-out windows, got {n_eval}")

    n_freqs = int(projector.freqs.size)
    w_conjs = tuple(np.conj(np.asarray(w, dtype=np.complex128)) for w in (w_eb, w_cca, w_ww_ss))
    u_l0, u_r0 = np.empty((3, n_eval), dtype=np.complex128), np.empty((3, n_eval), dtype=np.complex128)
    sum_l, sum_r = np.zeros((3, n_freqs), dtype=np.complex128), np.zeros((3, n_freqs), dtype=np.complex128)
    sum_ll, sum_rr = np.zeros((3, n_freqs), dtype=np.float64), np.zeros((3, n_freqs), dtype=np.float64)
    sum_lr = np.zeros((3, n_freqs), dtype=np.complex128)
    for start in range(0, n_eval, chunk_size):
        stop = min(start + chunk_size, n_eval)
        chunk = clean[start:stop]
        dinuc = chunk[:, :-1].astype(np.int16) * 4 + chunk[:, 1:].astype(np.int16)
        d_l, d_r = dinuc[:, projector.left_step_idx], dinuc[:, projector.right_step_idx]
        for wi, wc in enumerate(w_conjs):
            vl, vr = wc[d_l] @ projector.p_left, wc[d_r] @ projector.p_right
            u_l0[wi, start:stop], u_r0[wi, start:stop] = vl[:, 0], vr[:, 0]
            sum_l[wi] += np.sum(vl, axis=0); sum_r[wi] += np.sum(vr, axis=0)
            sum_ll[wi] += np.sum(vl.real ** 2 + vl.imag ** 2, axis=0)
            sum_rr[wi] += np.sum(vr.real ** 2 + vr.imag ** 2, axis=0)
            sum_lr[wi] += np.sum(vl * np.conj(vr), axis=0)
    r_f0, se_f0, z_f0, sb_meds = [], [], [], []
    contrib = np.empty((3, n_eval), dtype=np.float64)
    for wi in range(3):
        ul, ur = u_l0[wi] - np.mean(u_l0[wi]), u_r0[wi] - np.mean(u_r0[wi])
        vl_0, vr_0 = float(np.mean(ul.real ** 2 + ul.imag ** 2)), float(np.mean(ur.real ** 2 + ur.imag ** 2))
        c_vec = np.real(ul * np.conj(ur)) / math.sqrt(max(vl_0 * vr_0, 1e-30))
        contrib[wi] = c_vec
        r_val, se_val = float(np.mean(c_vec)), float(np.std(c_vec, ddof=1) / math.sqrt(n_eval))
        r_f0.append(r_val); se_f0.append(se_val); z_f0.append((r_val / se_val) if se_val > 1e-15 else 0.0)
        ml, mr = sum_l[wi] / n_eval, sum_r[wi] / n_eval
        vl_a = np.maximum(sum_ll[wi] / n_eval - (ml.real ** 2 + ml.imag ** 2), 1e-30)
        vr_a = np.maximum(sum_rr[wi] / n_eval - (mr.real ** 2 + mr.imag ** 2), 1e-30)
        sb_meds.append(float(np.median((np.real(sum_lr[wi] / n_eval - ml * np.conj(mr)) / np.sqrt(vl_a * vr_a))[1:])))

    def _paired(i: int, j: int) -> tuple[float, float, float]:
        diff = contrib[i] - contrib[j]
        mean_d, se_d = float(np.mean(diff)), float(np.std(diff, ddof=1) / math.sqrt(n_eval))
        return mean_d, se_d, ((mean_d / se_d) if se_d > 1e-15 else 0.0)

    d_eb, se_d_eb, z_d_eb = _paired(0, 2)
    d_cca, se_d_cca, z_d_cca = _paired(1, 2)
    return DisjointEvalReport(
        n_eval_windows=n_eval, eval_chroms=tuple(eval_chroms),
        r_eb=r_f0[0], se_eb=se_f0[0], z_eb=z_f0[0], r_cca=r_f0[1], se_cca=se_f0[1], z_cca=z_f0[1],
        r_ww_ss=r_f0[2], se_ww_ss=se_f0[2], z_ww_ss=z_f0[2],
        r_eb_sb_median=sb_meds[0], r_ww_ss_sb_median=sb_meds[2],
        r_eb_sb_net=r_f0[0] - sb_meds[0], r_ww_ss_sb_net=r_f0[2] - sb_meds[2],
        delta_eb_vs_ww_ss=d_eb, se_delta_eb_vs_ww_ss=se_d_eb, z_delta_eb_vs_ww_ss=z_d_eb,
        delta_cca_vs_ww_ss=d_cca, se_delta_cca_vs_ww_ss=se_d_cca, z_delta_cca_vs_ww_ss=z_d_cca,
        eb_beats_ww_ss=(d_eb > 0.0), cca_beats_ww_ss=(d_cca > 0.0),
    )


def calibrate_template_from_windows(
    windows_enc: np.ndarray, *, eval_windows_enc: np.ndarray | None = None,
    window_len: int = DEFAULT_WINDOW_LEN, gap_bp: int = DEFAULT_GAP_BP, f0: float = F0,
    sb_freqs: np.ndarray | None = None, sideband_subtract: bool = True,
    eb_kappa: float = DEFAULT_EB_KAPPA, train_chroms: Sequence[str] = (),
    eval_chroms: Sequence[str] = (), chunk_size: int = 4096,
) -> CalibrationResult:
    """Run event-blind split-flank complex CCA + BBP-EB shrinkage on encoded ``uint8`` windows."""
    t_start = time.perf_counter()
    if eb_kappa <= 0.0:
        raise ValueError(f"eb_kappa must be positive, got {eb_kappa}")
    arr = np.asarray(windows_enc, dtype=np.uint8)
    if arr.ndim != 2 or arr.shape[1] != window_len:
        raise ValueError(f"Expected windows_enc of shape (N, {window_len}), got {arr.shape}")
    clean = arr[np.all(arr < 4, axis=1)]
    n_win = int(clean.shape[0])
    if n_win < 50:
        raise ValueError(f"Need at least 50 clean (N-free) windows for CCA, got {n_win}")

    proj = build_split_flank_projector(window_len=window_len, gap_bp=gap_bp, f0=f0, sb_freqs=sb_freqs)
    n_freqs = int(proj.freqs.size)
    acc = _ChunkedSplitMoments(n_freqs)
    for start in range(0, n_win, chunk_size):
        acc.update(*_project_chunk(clean[start : min(start + chunk_size, n_win)], proj))

    inv_n = 1.0 / float(acc.n)
    h_list = [_rc_pool_hermitian_cross(acc.s_lr[fi] * inv_n) for fi in range(n_freqs)]
    sh_list = [_rc_pool_within(acc.s_ll[fi] * inv_n, acc.s_rr[fi] * inv_n) for fi in range(n_freqs)]
    sigma_h0 = sh_list[0]
    w_whiten0, rank_eff = _rank12_whitener(sigma_h0, max_rank=12)

    m0_raw = w_whiten0.conj().T @ h_list[0] @ w_whiten0
    rho_1_raw = float(np.linalg.eigvalsh(0.5 * (m0_raw + m0_raw.conj().T))[-1])
    sb_leading = []
    for fi in range(1, n_freqs):
        w_k, _ = _rank12_whitener(sh_list[fi], max_rank=12)
        m_k = w_k.conj().T @ h_list[fi] @ w_k
        sb_leading.append(float(np.linalg.eigvalsh(0.5 * (m_k + m_k.conj().T))[-1]))
    gamma_sb_median, gamma_sb_max = float(np.median(sb_leading)), float(np.max(sb_leading))

    h_target = (h_list[0] - np.mean(h_list[1:], axis=0)) if sideband_subtract else h_list[0]
    h_target = 0.5 * (h_target + h_target.conj().T)
    m_target = w_whiten0.conj().T @ h_target @ w_whiten0
    eigvals, eigvecs = np.linalg.eigh(0.5 * (m_target + m_target.conj().T))
    rho_1 = float(eigvals[-1])

    w_cca_sym, phi0 = apply_rc_gauge_fix(w_whiten0 @ eigvecs[:, -1])
    w_cca = _unit_variance_scale(w_cca_sym, sigma_h0)
    w_ww_ss = _unit_variance_scale(V_WW_SS.astype(np.complex128), sigma_h0)

    rho_mp = math.sqrt(float(rank_eff) / float(acc.n))
    rho_edge = max(rho_mp, max(gamma_sb_median, 0.0))
    bbp_excess_ratio = (rho_1 / rho_edge) if rho_edge > 1e-18 else 0.0
    excess = max(rho_1 - rho_edge, 0.0)
    denom_eb = (excess * excess) + ((eb_kappa * rho_edge) ** 2)
    alpha_eb = (excess * excess / denom_eb) if (excess > 0.0 and denom_eb > 0.0) else 0.0
    status = (
        "NO_IMPROVEMENT_OVER_WW_SS" if bbp_excess_ratio < 1.25
        else ("SHRUNK_TO_WW_SS" if bbp_excess_ratio < 1.80 else "CLADE_CALIBRATED")
    )
    w_eb_sym, _ = apply_rc_gauge_fix(alpha_eb * w_cca + (1.0 - alpha_eb) * w_ww_ss)
    w_eb = _unit_variance_scale(w_eb_sym, sigma_h0)
    eval_rep = (
        None if eval_windows_enc is None else evaluate_templates_on_windows(
            eval_windows_enc, w_eb=w_eb, w_cca=w_cca, w_ww_ss=w_ww_ss,
            projector=proj, eval_chroms=eval_chroms, chunk_size=chunk_size,
        )
    )
    return CalibrationResult(
        w_eb=w_eb, w_cca=w_cca, w_ww_ss=w_ww_ss, sigma_h=sigma_h0,
        n_windows=acc.n, window_len=window_len, gap_bp=gap_bp, f0=float(f0),
        rank_eff=rank_eff, rho_1=rho_1, rho_1_raw=rho_1_raw, rho_mp=rho_mp,
        gamma_sb_median=gamma_sb_median, gamma_sb_max=gamma_sb_max, rho_edge=rho_edge,
        bbp_excess_ratio=bbp_excess_ratio, effective_eb_weight=alpha_eb, status=status,
        rc_gauge_phi0_rad=phi0, rc_max_err=rc_conjugacy_error(w_eb),
        ww_ss_real_proj=float(np.real(np.vdot(V_WW_SS, w_eb))),
        train_chroms=tuple(train_chroms), eval_report=eval_rep,
        elapsed_sec=time.perf_counter() - t_start,
    )


def _open_maybe_gzip_bytes(path: Path):
    with path.open("rb") as probe:
        magic = probe.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else path.open("rb")


def _load_mask_bed(
    bed_path: Path, allowed_chroms: frozenset[str], forbidden_chroms: frozenset[str],
) -> dict[str, list[tuple[int, int]]]:
    forb_lc = frozenset(c.lower() for c in forbidden_chroms)
    masks: dict[str, list[tuple[int, int]]] = {}
    with _open_maybe_gzip_bytes(bed_path) as fh:
        for raw_line in fh:
            if not raw_line or raw_line.startswith((b"#", b"track", b"browser")):
                continue
            parts = raw_line.split(None, 3)
            if len(parts) < 3:
                continue
            chrom = parts[0].decode("ascii", errors="replace")
            if chrom in forbidden_chroms or chrom.lower() in forb_lc or chrom not in allowed_chroms:
                continue
            s_bp, e_bp = int(parts[1]), int(parts[2])
            if e_bp > s_bp:
                masks.setdefault(chrom, []).append((s_bp, e_bp))
    return masks


class _WindowReservoir:
    """Bounded-memory uniform streaming reservoir of clean disjoint ``uint8`` windows."""

    def __init__(self, max_windows: int, window_len: int, seed: int) -> None:
        if max_windows < 50:
            raise ValueError(f"max_windows must be >= 50, got {max_windows}")
        self.max_windows, self.window_len = int(max_windows), int(window_len)
        self.rng = np.random.default_rng(seed)
        self.seen, self.filled, self.buf, self.chroms_seen = 0, 0, None, []

    def add_chromosome(self, chrom: str, wins: np.ndarray) -> None:
        m = int(wins.shape[0])
        if m == 0:
            return
        self.chroms_seen.append(chrom)
        if self.buf is None:
            self.buf = np.empty((min(self.max_windows, max(m, 4096)), self.window_len), dtype=np.uint8)
        idx = 0
        if self.filled < self.max_windows:
            take = min(m, self.max_windows - self.filled)
            if self.filled + take > self.buf.shape[0]:
                grown = np.empty((min(self.max_windows, max(self.filled + take, self.buf.shape[0] * 2)), self.window_len), dtype=np.uint8)
                grown[: self.filled] = self.buf[: self.filled]
                self.buf = grown
            self.buf[self.filled : self.filled + take] = wins[:take]
            self.filled += take; self.seen += take; idx = take
        rem = m - idx
        if rem > 0:
            slots = (self.rng.random(rem) * np.arange(self.seen + 1, self.seen + rem + 1, dtype=np.float64)).astype(np.int64)
            for k in np.flatnonzero(slots < self.max_windows):
                self.buf[int(slots[k])] = wins[idx + int(k)]
            self.seen += rem

    def finalize(self) -> np.ndarray:
        return np.empty((0, self.window_len), dtype=np.uint8) if (self.buf is None or self.filled == 0) else self.buf[: self.filled]

def _extract_disjoint_windows_from_contig(
    seq_bytes: bytes, *, window_len: int, stride_bp: int, lut: np.ndarray,
    mask_intervals: Sequence[tuple[int, int]] | None,
) -> np.ndarray:
    n_bp = len(seq_bytes)
    if n_bp < window_len:
        return np.empty((0, window_len), dtype=np.uint8)
    arr = lut[np.frombuffer(seq_bytes, dtype=np.uint8)]
    if mask_intervals:
        arr = arr.copy()
        for s_bp, e_bp in mask_intervals:
            lo, hi = max(0, int(s_bp)), min(n_bp, int(e_bp))
            if hi > lo:
                arr[lo:hi] = 4
    n_slots = (n_bp - window_len) // stride_bp + 1
    if n_slots <= 0:
        return np.empty((0, window_len), dtype=np.uint8)
    cs = np.empty(n_bp + 1, dtype=np.int32); cs[0] = 0
    np.cumsum((arr >= 4).astype(np.int32), out=cs[1:])
    starts = np.arange(n_slots, dtype=np.int64) * stride_bp
    clean_mask = (cs[starts + window_len] - cs[starts]) == 0
    if not np.any(clean_mask):
        return np.empty((0, window_len), dtype=np.uint8)
    return np.ascontiguousarray(np.lib.stride_tricks.sliding_window_view(arr, window_len)[::stride_bp][clean_mask])


def _resolve_forbidden_chroms(
    assembly: str | None, forbidden_chroms: Sequence[str] | None,
) -> frozenset[str]:
    if assembly is None and forbidden_chroms is None:
        raise ValueError("Explicit assembly (e.g. 'hg38','hg19','mm9','sacCer3','W22_v2') or forbidden_chroms required")
    if forbidden_chroms is not None and isinstance(forbidden_chroms, (str, bytes)):
        raise ValueError("forbidden_chroms must be a sequence of chromosome names, not a string")
    base: set[str] = set()
    if assembly is not None:
        key = str(assembly).strip().lower()
        if key in SEALED_CHROMS_BY_ASSEMBLY:
            base.update(SEALED_CHROMS_BY_ASSEMBLY[key])
        elif forbidden_chroms is None:
            raise ValueError(f"Unregistered assembly {assembly!r}; pass locked assembly or explicit forbidden_chroms")
    if forbidden_chroms is not None:
        base.update(str(c) for c in forbidden_chroms)
    return frozenset(base)

def _iter_fasta_contigs(fasta_path: Path, allowed_chroms: frozenset[str], forbidden_chroms: frozenset[str]):
    if not allowed_chroms:
        raise ValueError("allowed_chroms must be non-empty")
    forb_lc = frozenset(c.lower() for c in forbidden_chroms)
    cur_chrom: str | None = None
    keep_cur, chunks = False, []
    with _open_maybe_gzip_bytes(fasta_path) as fh:
        for line in fh:
            if line.startswith(b">"):
                if cur_chrom is not None and keep_cur:
                    yield cur_chrom, b"".join(chunks)
                raw_chrom = line[1:].split(None, 1)[0].decode("ascii", errors="replace")
                if raw_chrom in forbidden_chroms or raw_chrom.lower() in forb_lc or raw_chrom not in allowed_chroms:
                    cur_chrom, keep_cur, chunks = None, False, []
                    continue
                cur_chrom, keep_cur, chunks = raw_chrom, True, []
            elif keep_cur:
                chunks.append(line.strip())
    if cur_chrom is not None and keep_cur:
        yield cur_chrom, b"".join(chunks)

def calibrate_template_from_fasta(
    fasta_path: str | Path, *, dev_chroms: Sequence[str],
    assembly: str | None = None, forbidden_chroms: Sequence[str] | None = None,
    eval_chroms: Sequence[str] | None = None, mask_bed: str | Path | None = None,
    mask_intervals: Mapping[str, Sequence[tuple[int, int]]] | None = None,
    window_len: int = DEFAULT_WINDOW_LEN, gap_bp: int = DEFAULT_GAP_BP,
    stride_bp: int | None = None, f0: float = F0, sb_freqs: np.ndarray | None = None,
    max_windows: int = 100_000, max_eval_windows: int | None = None,
    seed: int = 20261230, sideband_subtract: bool = True,
    eb_kappa: float = DEFAULT_EB_KAPPA, exclude_softmasked: bool = False,
) -> CalibrationResult:
    """Stream masked FASTA under DEV split guards (Steer 239: exact-name match only;
    RefSeq/random aliases need explicit registration; empty ``forbidden_chroms=()`` on
    unregistered assembly disables guard; register exact FASTA split or label exposed).
    """
    t_start = time.perf_counter()
    if dev_chroms is None or isinstance(dev_chroms, (str, bytes)):
        raise ValueError("dev_chroms must be an explicit non-empty sequence of chromosome names")
    dev_set = frozenset(str(c) for c in dev_chroms)
    if not dev_set:
        raise ValueError("dev_chroms cannot be empty")
    if eval_chroms is not None and isinstance(eval_chroms, (str, bytes)):
        raise ValueError("eval_chroms must be a sequence of chromosome names, not a string")
    eval_set = None if eval_chroms is None else frozenset(str(c) for c in eval_chroms)
    if eval_set is not None and not eval_set:
        raise ValueError("eval_chroms cannot be empty when explicitly provided")
    forbidden = _resolve_forbidden_chroms(assembly, forbidden_chroms)
    forb_lc = frozenset(c.lower() for c in forbidden)
    requested = dev_set if eval_set is None else (dev_set | eval_set)
    sealed_hits = sorted(c for c in requested if (c in forbidden or c.lower() in forb_lc))
    if sealed_hits:
        raise ValueError(f"Sealed/forbidden chromosomes requested (assembly={assembly!r}): {sealed_hits}")
    if eval_set is not None and (dev_set & eval_set):
        raise ValueError(f"dev_chroms and eval_chroms must be disjoint; overlap={sorted(dev_set & eval_set)}")
    path, eff_stride = Path(fasta_path), (window_len if stride_bp is None else int(stride_bp))
    if not path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    if eff_stride < window_len:
        raise ValueError(f"stride_bp ({eff_stride}) must be >= window_len ({window_len})")
    merged_masks: dict[str, list[tuple[int, int]]] = {}
    if mask_bed is not None:
        bed_p = Path(mask_bed)
        if not bed_p.is_file():
            raise FileNotFoundError(f"mask_bed file not found: {bed_p}")
        merged_masks.update(_load_mask_bed(bed_p, requested, forbidden))
    if mask_intervals is not None:
        for chrom, ivals in mask_intervals.items():
            if chrom in requested and chrom not in forbidden and chrom.lower() not in forb_lc:
                merged_masks.setdefault(chrom, []).extend((int(a), int(b)) for a, b in ivals)
    lut = BASE_LUT_UPPER_ONLY if exclude_softmasked else BASE_LUT
    train_res = _WindowReservoir(max_windows=max_windows, window_len=window_len, seed=seed)
    eval_res = None if eval_set is None else _WindowReservoir(max_windows if max_eval_windows is None else int(max_eval_windows), window_len, seed + 1)
    for chrom, raw_bytes in _iter_fasta_contigs(path, requested, forbidden):
        if chrom in forbidden or chrom.lower() in forb_lc or chrom not in requested:
            continue
        wins = _extract_disjoint_windows_from_contig(
            raw_bytes, window_len=window_len, stride_bp=eff_stride, lut=lut, mask_intervals=merged_masks.get(chrom),
        )
        if chrom in dev_set:
            train_res.add_chromosome(chrom, wins)
        elif eval_res is not None and eval_set is not None and chrom in eval_set:
            eval_res.add_chromosome(chrom, wins)

    train_wins = train_res.finalize()
    if train_wins.shape[0] < 50:
        raise ValueError(f"Insufficient clean training windows from {path}: {train_wins.shape[0]}")
    eval_wins = None if eval_res is None else eval_res.finalize()
    if eval_res is not None and (eval_wins is None or eval_wins.shape[0] < 20):
        raise ValueError(f"Insufficient clean evaluation windows from {path}: {0 if eval_wins is None else eval_wins.shape[0]}")

    res = calibrate_template_from_windows(
        train_wins, eval_windows_enc=eval_wins, window_len=window_len, gap_bp=gap_bp,
        f0=f0, sb_freqs=sb_freqs, sideband_subtract=sideband_subtract, eb_kappa=eb_kappa,
        train_chroms=tuple(train_res.chroms_seen),
        eval_chroms=() if eval_res is None else tuple(eval_res.chroms_seen),
    )
    return replace(res, elapsed_sec=time.perf_counter() - t_start)
