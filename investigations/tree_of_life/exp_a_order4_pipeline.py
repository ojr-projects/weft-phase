"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Frozen Unified Order-4 Analysis Pipeline.

Single frozen mathematical module used by:
  - Order 2 full-DEV-scale blind null calibration,
  - Order 3 full-DEV-scale blind power waterfall, and
  - (post-signoff only, gated by O.J.R.-signed lock file) Order 4 real DEV evaluation.

Satisfies Opus Passes 39–40 Steers 169–184 and freezes O.J.R.'s 2026-12-28 & 2026-12-29 rulings:
  1. Strict `tol_guard` (`DEV` = `chr1, chr4, chr7, chr10` ONLY; `VAL_DEV`/`VAULT_FINAL`
     hard-refused), hard Order-4 execution refusal guard (`Order4ExecutionLockedError`),
     and comprehensive pre-execution input validator (`validate_order4_inputs`, Steer 177).
     ZERO AST `assert` statements; every runtime guard remains active under `python3 -O`.
  2. Primary mask `±10` (`124` interior dinucleotide steps, dropping every step touching
     `[-10, +10]`); calibrated sensitivity masks `±7` (`130` steps), `±8` (`128` steps),
     and `±15` (`114` steps, zero-inspected outer check).
  3. Primary endpoint `bound_B_primary_ts` under exact genome-wide `31-mer` `E4_gw`
     eligibility, `100-kb` block clustering, `mode="panel_restricted"` (`G = 17` active
     plants; 5,000-unit floor exception recorded with `D_min = 10 kb` thinning pre-registered
     as a Col-1 directional & effect-size consistency check, plus `bound_B_inv_m_coord`,
     `singleton_1p1t`, `bound_B_strict`, `bound_C_ts`, `bound_C_all`, and `clean_bound_B_ts`
     sensitivities). Pre-detection target MDE `OR_min = 1.05` per within-tile SD,
     two-sided `alpha = 0.025` (no Exp B recycling).
  4. Frozen `20`-column primary nuisance basis `X_order4` (Steer 181: `11` palindromic
     motif/shoulder positions `d = 0..10` + cubic GC + distinct 3-mer complexity + softmask
     + `imm31` + flank GC asymmetry + `outer_pm15_gc_c` + `outer_pm15_ww_ss`), fitted fresh
     via streaming warm-started damped conditional-multinomial Newton-Raphson with scale-aware
     gradient + step convergence (`max_grad <= 1e-8` or `||step||_inf <= 1e-10` with relative
     gradient check; explicit `converged=False` -> `NUMERICAL_FAILURE`, never silently mapped
     to scientific `FAIL`). Legacy `nuisance_dim=18` toggle kept strictly for comparative
     diagnostic replay.
  5. Frozen 5-gate decision stack (`Col 1 -> Col 2 -> Col 3 -> Col 4 -> Col 5`) + deterministic
     final verdict engine (`compute_order4_verdict` -> `PASS / FAIL / AMBIGUOUS / NUMERICAL_FAILURE`,
     Steer 179):
       - Col 1: 1-df reflection-even `f0 = 1/10.3` masked score, `100-kb` block-clustered
         two-sided `alpha = 0.025`.
       - Col 2: 5-fold buffered `100-kb` CV paired OOF `Delta_LL` (`Model 2 > Model 1`,
         block-clustered lower CI > 0) + non-gating `Model 2 vs Model 3` on widened ridge
         grid `[1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6]`.
       - Col 3: Simultaneous off-band specificity across `76` live 1-df off-band rivals
         (`2.0 bp` structurally zero in `is_half=False` 1-df) via
         `choice_lab.clustered_cv.simultaneous_specificity_test(..., mode="panel_restricted")`.
       - Col 4: `{3, 6, 9} bp` coding & `{15, 30, 10} bp` comb nuisance checks + 17-plant
         LOPO sign consistency (`17/17` training sign match & `>= 14/17` positive held-out).
       - Col 5 (`Steer 180 [BLOCKING]` & `Steer 183 [WORDING]`): Recovery-rate-corrected
         Border-Recovery Gate fitting identical `X_order4 (20-col) + z_f0` on `left_only`,
         `right_only`, and `concordant` strata with empirical `q_hat = 2*N_C / (2*N_C + N_L + N_R)`,
         joint `100-kb` block-clustered `beta_corr` & 95% CI, `artefact_share_corr`, and
         3-way status `PASS_BORDER / FAIL_BORDER_ARTEFACT / AMBIGUOUS_BORDER_NOISE` (plus
         `NUMERICAL_FAILURE`).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys
from typing import Any, Iterator, Mapping, Sequence

import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tol_guard as tg
from investigations.tree_of_life.choice_lab import clustered_cv as ccv
from investigations.tree_of_life.choice_lab import likelihood as clik
from investigations.tree_of_life.choice_lab import projector as cproj

# ---------------------------------------------------------------------------
# 1. Frozen Pre-Outcome Rulings & Governance Constants (O.J.R., 2026-12-28 / 2026-12-29)
# ---------------------------------------------------------------------------
PIPELINE_VERSION: str = "order4_unified_v2.0_20col_frozen"

DEV_CHROMS_ORDER: tuple[str, ...] = ("chr10", "chr7", "chr4", "chr1")
DEV_CHROMS: frozenset[str] = frozenset(DEV_CHROMS_ORDER)
VAL_DEV_CHROMS: frozenset[str] = frozenset({"chr2", "chr5", "chr8"})
VAULT_FINAL_CHROMS: frozenset[str] = frozenset({"chr3", "chr6", "chr9"})
SEALED_CHROMS: frozenset[str] = VAL_DEV_CHROMS | VAULT_FINAL_CHROMS

PRIMARY_MASK_RADIUS: int = 10
SENSITIVITY_MASK_RADII: tuple[int, ...] = (7, 8, 15)
ALL_MASK_RADII: tuple[int, ...] = (10, 7, 8, 15)
EXPECTED_VALID_STEPS_BY_MASK: dict[int, int] = {
    10: 124,
    7: 130,
    8: 128,
    15: 114,
}

PRIMARY_ENDPOINT: str = "bound_B_primary_ts"
SENSITIVITY_ENDPOINTS: tuple[str, ...] = (
    "thinned_10kb",
    "bound_B_inv_m_coord",
    "singleton_1p1t",
    "bound_B_strict",
    "bound_C_ts",
    "bound_C_all",
    "clean_bound_B_ts",
)
ELIGIBILITY_MASK_NAME: str = "E4_gw_exact_31mer"
INFERENCE_MODE: str = "panel_restricted"

TARGET_MDE_OR: float = 1.05
ALPHA_TWO_SIDED: float = 0.025
Z_CRIT_TWO_SIDED: float = float(norm.ppf(1.0 - ALPHA_TWO_SIDED / 2.0))  # 2.2414027276...
Z_CI95: float = 1.959963984540054
N_CV_FOLDS: int = 5
BUFFER_BP: float = 100_000.0
TILE_BP: int = 500
BLOCK_BP: int = 100_000
TILES_PER_BLOCK: int = BLOCK_BP // TILE_BP  # 200
WIN_L: int = 147
HALF_L: int = 73
SEG_LEN: int = TILE_BP + WIN_L - 1  # 646
N_STEPS: int = WIN_L - 1  # 146

N_ACTIVE_PLANTS: int = 17
MIN_PLANTS_CONSISTENT: int = 14  # Exact binomial two-sided p = 0.0127 <= 0.025 for G = 17
N_LIVE_OFFBAND_RIVALS_1DF: int = 76  # 77 off-band grid entries minus structurally zero 2.0 bp Nyquist in 1-df

NUISANCE_L2_STABILIZER: float = 1e-6
MODEL3_L2_POS_GRID: tuple[float, ...] = (1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6)
BORDER_GATE_EXPLAINED_FRAC_LIMIT: float = 0.50
BORDER_GATE_Q_CLAMP: tuple[float, float] = (0.01, 0.99)
BORDER_GATE_UNEVEN_QC_GRID: tuple[float, ...] = (0.37, 0.40, 0.45, 0.50, 0.55)
BORDER_GATE_SHARED_BIAS_CAVEAT: str = (
    "Border pass cannot rule out recovery bias shared identically by both borders"
)
BORDER_GATE_FAIL_ARTEFACT_MEANING: str = (
    "artefact or noisy single-border calls "
    "(cannot be told apart from a border artefact or noisy single-border calls)"
)
OR_MIN_SCALE_NOTE: str = (
    "OR_min = 1.05 is a pre-detection target; observed primary OR is post-detection "
    "(~1.046 expected at true pre-detection OR = 1.05), while recovery-corrected OR "
    "estimates the pre-detection effect under equal recovery."
)
BORDER_STATUS_VALUES: frozenset[str] = frozenset({
    "PASS_BORDER",
    "FAIL_BORDER_ARTEFACT",
    "AMBIGUOUS_BORDER_NOISE",
    "AMBIGUOUS_BORDER_UNEVEN_RECOVERY",
    "NUMERICAL_FAILURE",
})
ORDER4_VERDICT_VALUES: frozenset[str] = frozenset({
    "PASS",
    "FAIL",
    "AMBIGUOUS",
    "NUMERICAL_FAILURE",
})

ORDER4_NUISANCE_LEGACY_18_COL_NAMES: tuple[str, ...] = (
    "pal_0",
    "pal_1",
    "pal_2",
    "pal_3",
    "pal_4",
    "pal_5",
    "pal_6",
    "pal_7",
    "pal_8",
    "pal_9",
    "pal_10",
    "gc_c",
    "gc_c2",
    "gc_c3",
    "d3mer_147",
    "soft_147",
    "imm31",
    "flank_gc_asym",
)
OUTER_PM15_DIAG_COL_NAMES: tuple[str, ...] = (
    "outer_pm15_gc_c",
    "outer_pm15_ww_ss",
)
ORDER4_NUISANCE_COL_NAMES: tuple[str, ...] = (
    ORDER4_NUISANCE_LEGACY_18_COL_NAMES + OUTER_PM15_DIAG_COL_NAMES
)
N_ORDER4_NUISANCE_COLS: int = len(ORDER4_NUISANCE_COL_NAMES)  # 20
N_NUIS_COLS: int = N_ORDER4_NUISANCE_COLS  # 20
N_LEGACY_NUISANCE_COLS: int = len(ORDER4_NUISANCE_LEGACY_18_COL_NAMES)  # 18

DEFAULT_NEWTON_MAX_ITER: int = 40
DEFAULT_NEWTON_GRAD_TOL: float = 1e-8
DEFAULT_NEWTON_STEP_TOL: float = 1e-10
DEFAULT_REAL_MIN_N_BOOT: int = 2000
DEFAULT_REAL_MIN_STRATUM_EVENTS: int = 1000

ORDER4_AUTH_LOCK_PATH: Path = REPO_ROOT / "splits" / "EXP_A_ORDER4_EXECUTION_LOCK.json"

# 16-bit popcount lookup table for exact fast 64-bit bitmask distinct-3mer counting
_POP16: np.ndarray = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)


class Order4ExecutionLockedError(RuntimeError):
    """Raised whenever real Order-4 DEV evaluation is attempted without O.J.R. authorization."""


def _require(cond: bool, msg: str, exc_type: type[Exception] = RuntimeError) -> None:
    """Explicit runtime guard (NEVER stripped under `python3 -O`, zero AST `assert`)."""
    if not cond:
        raise exc_type(msg)


def enforce_dev_only_guards(
    chroms: Sequence[str] | None = None,
    *,
    track: str = "exp_a_maize_mu",
    check_corduroy_so: bool = True,
) -> dict[str, Any]:
    """Enforce `tol_guard` locks, frozen Corduroy binary hash, and `DEV`-only chromosome barrier."""
    locks = tg.enforce_tol_locks(track=track)
    so_sha = tg.check_frozen_corduroy_so() if check_corduroy_so else None
    check_list = DEV_CHROMS_ORDER if chroms is None else list(chroms)
    _require(len(check_list) > 0, "chroms must be non-empty", ValueError)
    for cname in check_list:
        tg.guard_split_assignment(str(cname), DEV_CHROMS, SEALED_CHROMS)
    return {
        "locks": locks,
        "corduroy_so_sha256": so_sha,
        "checked_dev_chroms": list(check_list),
    }


def verify_order4_authorization(
    lock_path: Path | str = ORDER4_AUTH_LOCK_PATH,
    *,
    pipeline_path: Path | None = None,
) -> dict[str, Any]:
    """Hard refusal guard preventing real Order-4 `y_obs` evaluation until O.J.R. signs off.

    Active under `python3 -O`. Verifies:
      1. `tol_guard` locks still keep `VAL_DEV` and `VAULT_FINAL` sealed.
      2. Explicit O.J.R.-authorized pre-registration lock file exists at `lock_path`.
      3. Lock JSON explicitly sets `authorized_by == "O.J.R."`, `allow_real_dev_order4 is True`,
         `track == "exp_a_maize_mu"`, `val_dev_sealed is True`, `vault_final_sealed is True`,
         non-empty `pre_registration_pass`, and `frozen_pipeline_sha256` matching this file.
    """
    enforce_dev_only_guards(DEV_CHROMS_ORDER, track="exp_a_maize_mu", check_corduroy_so=True)

    lp = Path(lock_path)
    if not lp.is_file():
        raise Order4ExecutionLockedError(
            f"ORDER-4 REAL DEV EXECUTION LOCKED: missing O.J.R.-authorized pre-registration "
            f"lock file at {lp}. Wave 2 blinded calibration/power runs must NEVER evaluate "
            f"real y_obs."
        )
    try:
        payload = json.loads(lp.read_text(encoding="utf-8"))
    except Exception as exc:
        raise Order4ExecutionLockedError(
            f"ORDER-4 REAL DEV EXECUTION LOCKED: unreadable lock JSON at {lp}: {exc}"
        ) from exc

    if not isinstance(payload, Mapping):
        raise Order4ExecutionLockedError("ORDER-4 LOCK INVALID: top-level JSON must be an object.")
    if payload.get("authorized_by") != "O.J.R.":
        raise Order4ExecutionLockedError(
            f"ORDER-4 LOCK INVALID: authorized_by must be 'O.J.R.', got {payload.get('authorized_by')!r}"
        )
    if payload.get("allow_real_dev_order4") is not True:
        raise Order4ExecutionLockedError(
            f"ORDER-4 LOCK INVALID: allow_real_dev_order4 must be True, got {payload.get('allow_real_dev_order4')!r}"
        )
    if payload.get("track") != "exp_a_maize_mu":
        raise Order4ExecutionLockedError(
            f"ORDER-4 LOCK INVALID: track must be 'exp_a_maize_mu', got {payload.get('track')!r}"
        )
    if payload.get("val_dev_sealed") is not True or payload.get("vault_final_sealed") is not True:
        raise Order4ExecutionLockedError(
            "ORDER-4 LOCK INVALID: val_dev_sealed and vault_final_sealed must both remain True."
        )
    pr_pass = payload.get("pre_registration_pass")
    if not isinstance(pr_pass, str) or not pr_pass.strip():
        raise Order4ExecutionLockedError(
            "ORDER-4 LOCK INVALID: non-empty pre_registration_pass string is required."
        )

    this_file = Path(__file__).resolve() if pipeline_path is None else Path(pipeline_path).resolve()
    actual_sha = tg.sha256_file(this_file)
    expected_sha = payload.get("frozen_pipeline_sha256")
    if expected_sha != actual_sha:
        raise Order4ExecutionLockedError(
            f"ORDER-4 LOCK INVALID: frozen_pipeline_sha256 mismatch "
            f"(lock={expected_sha!r}, actual={actual_sha!r})."
        )

    return {
        "lock_path": str(lp),
        "authorized_by": payload["authorized_by"],
        "pre_registration_pass": pr_pass,
        "frozen_pipeline_sha256": actual_sha,
    }


def get_order4_frozen_spec() -> dict[str, Any]:
    """Return the complete JSON-serializable frozen Order-4 pre-outcome specification."""
    return {
        "pipeline_version": PIPELINE_VERSION,
        "pipeline_sha256": tg.sha256_file(Path(__file__).resolve()),
        "dev_chroms": list(DEV_CHROMS_ORDER),
        "sealed_chroms": sorted(SEALED_CHROMS),
        "primary_mask_radius_bp": PRIMARY_MASK_RADIUS,
        "sensitivity_mask_radii_bp": list(SENSITIVITY_MASK_RADII),
        "expected_valid_steps_by_mask": {str(k): v for k, v in EXPECTED_VALID_STEPS_BY_MASK.items()},
        "primary_endpoint": PRIMARY_ENDPOINT,
        "sensitivity_endpoints": list(SENSITIVITY_ENDPOINTS),
        "eligibility_mask": ELIGIBILITY_MASK_NAME,
        "inference_mode": INFERENCE_MODE,
        "n_active_plants": N_ACTIVE_PLANTS,
        "min_plants_consistent_lopo": MIN_PLANTS_CONSISTENT,
        "target_mde_or_pre_detection": TARGET_MDE_OR,
        "alpha_two_sided": ALPHA_TWO_SIDED,
        "z_crit_two_sided": Z_CRIT_TWO_SIDED,
        "n_cv_folds": N_CV_FOLDS,
        "cv_buffer_bp": BUFFER_BP,
        "block_bp": BLOCK_BP,
        "n_order4_nuisance_cols": N_ORDER4_NUISANCE_COLS,
        "order4_nuisance_col_names": list(ORDER4_NUISANCE_COL_NAMES),
        "legacy_18col_nuisance_names": list(ORDER4_NUISANCE_LEGACY_18_COL_NAMES),
        "nuisance_l2_stabilizer": NUISANCE_L2_STABILIZER,
        "n_live_offband_rivals_1df": N_LIVE_OFFBAND_RIVALS_1DF,
        "nyquist_2bp_1df_status": "structurally_zero_in_is_half_False_even_1df",
        "model3_l2_pos_grid": list(MODEL3_L2_POS_GRID),
        "border_gate_explained_frac_limit": BORDER_GATE_EXPLAINED_FRAC_LIMIT,
        "border_gate_mode": "recovery_rate_corrected_3way",
        "border_gate_ruling_a_enabled": True,
        "border_gate_uneven_qc_grid": list(BORDER_GATE_UNEVEN_QC_GRID),
        "border_gate_fail_meaning": BORDER_GATE_FAIL_ARTEFACT_MEANING,
        "border_gate_shared_bias_caveat": BORDER_GATE_SHARED_BIAS_CAVEAT,
        "or_min_scale_note": OR_MIN_SCALE_NOTE,
        "thinned_10kb_reading": "col1_directional_and_effect_size_consistency_check",
        "order4_auth_lock_path": str(ORDER4_AUTH_LOCK_PATH),
    }


def wilson_ci_95(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Approximate 95% Wilson score interval for binomial proportion k / n."""
    if n <= 0:
        return (0.0, 1.0)
    p = float(k) / float(n)
    z2 = z * z
    denom = 1.0 + z2 / float(n)
    center = (p + z2 / (2.0 * float(n))) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * float(n))) / float(n))
    return (round(max(0.0, center - half), 5), round(min(1.0, center + half), 5))


# ---------------------------------------------------------------------------
# 2. Frozen choice_lab Projectors (All 4 Masks: ±10, ±7, ±8, ±15)
# ---------------------------------------------------------------------------
def build_order4_projectors(
    mask_radii: Sequence[int] = ALL_MASK_RADII,
) -> tuple[cproj.CompetitorGrid, dict[int, dict[str, Any]]]:
    """Instantiate `choice_lab.projector.BatchProjector` on the frozen 91-freq competitor grid.

    Uses pure reflection-even 1-df weights (`weights_cos`) on the `is_half=False` half-integer
    step axis (`146` steps). At exact Nyquist `P = 2.0 bp` (`f = 0.5`), `cos(pi * t) == 0`
    identically on half-integer steps, leaving exactly `76` live 1-df off-band rivals.
    """
    grid = cproj.build_competitor_grid()
    _require(grid.n_freqs == 91, f"Expected 91-freq competitor grid, got {grid.n_freqs}")
    _require(abs(float(grid.freqs[grid.f0_index]) - cproj.F0_TARGET) < 1e-12, "f0_index mismatch")

    proj_info: dict[int, dict[str, Any]] = {}
    for mr_raw in mask_radii:
        mr = int(mr_raw)
        _require(
            mr in EXPECTED_VALID_STEPS_BY_MASK,
            f"Unsupported mask radius ±{mr}; expected subset of {sorted(EXPECTED_VALID_STEPS_BY_MASK)}",
            ValueError,
        )
        span = (-float(mr), float(mr))
        bp = cproj.BatchProjector(
            grid.freqs,
            channel="WW-SS",
            is_half=False,
            win_bases=WIN_L,
            protected_base_span=span,
            taper="dpss",
            nw=1.0,
        )
        op = bp.canonical_operator
        _require(bool(np.all(op.valid)), f"Invalid frequency in canonical operator for mask ±{mr}")
        exp_steps = EXPECTED_VALID_STEPS_BY_MASK[mr]
        _require(
            int(op.n_valid_steps) == exp_steps,
            f"Mask ±{mr} expected {exp_steps} valid steps, got {op.n_valid_steps}",
        )

        nyq_mask = op.is_nyquist
        nyq_indices = np.flatnonzero(nyq_mask)
        _require(nyq_indices.size == 1, f"Expected 1 Nyquist entry, got {nyq_indices.size}")
        nyq_idx = int(nyq_indices[0])
        _require(
            op.nyquist_parity[nyq_idx] == "odd",
            f"Expected odd Nyquist parity on is_half=False step axis, got {op.nyquist_parity[nyq_idx]!r}",
        )

        # Pure reflection-even 1-df weights: beta_cos (2.0 bp Nyquist is structurally 0.0!)
        w_cos = np.ascontiguousarray(op.weights_cos, dtype=np.float64)
        _require(
            float(np.max(np.abs(w_cos[:, nyq_idx]))) == 0.0,
            "Nyquist 2.0 bp weights_cos must be identically 0.0 in is_half=False 1-df",
        )

        live_offband_mask = grid.offband_rival_mask & (~nyq_mask)
        live_offband_idx = np.flatnonzero(live_offband_mask)
        _require(
            int(live_offband_idx.size) == N_LIVE_OFFBAND_RIVALS_1DF,
            f"Expected {N_LIVE_OFFBAND_RIVALS_1DF} live 1-df off-band rivals, got {live_offband_idx.size}",
        )

        live_coding_idx = np.flatnonzero(grid.coding_harmonic_mask & (~nyq_mask))  # {3, 6, 9} bp
        offband_comb_idx = np.flatnonzero(grid.comb_harmonic_mask & grid.offband_rival_mask)  # {15, 30} bp
        comb_10bp_hits = np.flatnonzero(grid.comb_harmonic_mask & grid.target_band_mask)
        _require(comb_10bp_hits.size == 1, f"Expected 1 in-band 10 bp comb entry, got {comb_10bp_hits.size}")

        flank_base_idx = np.flatnonzero(~bp.protected_base_mask)
        proj_info[mr] = {
            "mask_radius": mr,
            "span": span,
            "batch_projector": bp,
            "op": op,
            "w_cos_1df": w_cos,  # (146, 91), exact reflection-even 1-df operator
            "w_sin_f0": np.ascontiguousarray(op.weights_sin[:, grid.f0_index], dtype=np.float64),
            "nyq_idx": nyq_idx,
            "live_offband_1df_indices": live_offband_idx,  # (76,)
            "live_coding_1df_indices": live_coding_idx,  # {9, 6, 3} bp
            "offband_comb_1df_indices": offband_comb_idx,  # {30, 15} bp
            "comb_10bp_index": int(comb_10bp_hits[0]),
            "n_valid_steps": int(op.n_valid_steps),
            "cond_f0": float(op.cond[grid.f0_index]),
            "cond_max": float(np.max(op.cond)),
            "flank_base_idx": flank_base_idx,  # (126,) for ±10, (132,) for ±7, (130,) for ±8, (116,) for ±15
        }
    return grid, proj_info


# ---------------------------------------------------------------------------
# 3. Frozen 18-Column Nuisance Design (`build_order4_nuisance`)
# ---------------------------------------------------------------------------
def _normalize_pwm_pm15(pwm_pm15: np.ndarray) -> np.ndarray:
    """Coerce a (31, 4) or (31, 5) PWM array to canonical (31, 5) float64 with col 4 = 0.0."""
    arr = np.asarray(pwm_pm15, dtype=np.float64)
    _require(
        arr.ndim == 2 and arr.shape[0] == 31 and arr.shape[1] in (4, 5),
        f"pwm_pm15 must have shape (31, 4) or (31, 5), got {arr.shape}",
        ValueError,
    )
    _require(bool(np.all(np.isfinite(arr))), "pwm_pm15 must contain only finite values", ValueError)
    if arr.shape[1] == 5:
        out = arr.copy()
        out[:, 4] = 0.0
        return out
    out = np.zeros((31, 5), dtype=np.float64)
    out[:, :4] = arr
    return out


def distinct_3mers_in_147bp_fast(code_seg: np.ndarray) -> np.ndarray:
    """Exact count of distinct valid ACGT 3-mers in every 147-bp window of a 646-bp segment.

    A 147-bp window spans 145 consecutive 3-mers (`145 = 128 + 16 + 1`). Uses exact 64-bit
    presence-mask power-of-2 bit-OR folding across the 644 3-mers of the 646-bp slice,
    returning length-500 uint8 counts matching brute-force window counting bit-for-bit.
    """
    code = np.asarray(code_seg, dtype=np.uint8)
    _require(code.ndim == 1 and code.size >= WIN_L, f"code_seg must be 1-D with len >= {WIN_L}", ValueError)
    b0 = code[:-2]
    b1 = code[1:-1]
    b2 = code[2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    k3 = (
        (b0.astype(np.uint64) << np.uint64(4))
        | (b1.astype(np.uint64) << np.uint64(2))
        | b2.astype(np.uint64)
    )
    bits = np.where(valid, np.uint64(1) << np.where(valid, k3, np.uint64(0)), np.uint64(0))

    or2 = bits[:-1] | bits[1:]
    or4 = or2[:-2] | or2[2:]
    or8 = or4[:-4] | or4[4:]
    or16 = or8[:-8] | or8[8:]
    or32 = or16[:-16] | or16[16:]
    or64 = or32[:-32] | or32[32:]
    or128 = or64[:-64] | or64[64:]

    n_out = code.size - WIN_L + 1  # 500 for SEG_LEN = 646
    w_mask = or128[:n_out] | or16[128 : 128 + n_out] | bits[144 : 144 + n_out]
    cnt = (
        _POP16[(w_mask & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(16)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(32)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((w_mask >> np.uint64(48)) & np.uint64(0xFFFF)).astype(np.uint32)]
    )
    return cnt.astype(np.uint8)


def distinct_3mers_batch_windows(win_acgt: np.ndarray) -> np.ndarray:
    """Exact count of distinct valid ACGT 3-mers per window for a 2-D `(N, L)` base matrix."""
    arr = np.asarray(win_acgt, dtype=np.uint8)
    _require(arr.ndim == 2 and arr.shape[1] >= 3, f"Expected 2-D (N, L>=3) array, got {arr.shape}", ValueError)
    n, length = arr.shape
    b0 = arr[:, :-2]
    b1 = arr[:, 1:-1]
    b2 = arr[:, 2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    k3 = (
        (b0.astype(np.uint64) << np.uint64(4))
        | (b1.astype(np.uint64) << np.uint64(2))
        | b2.astype(np.uint64)
    )
    bits = np.zeros(n, dtype=np.uint64)
    one = np.uint64(1)
    for pos in range(length - 2):
        v = valid[:, pos]
        if np.any(v):
            bits[v] |= one << k3[v, pos]
    cnt = (
        _POP16[(bits & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((bits >> np.uint64(16)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((bits >> np.uint64(32)) & np.uint64(0xFFFF)).astype(np.uint32)]
        + _POP16[((bits >> np.uint64(48)) & np.uint64(0xFFFF)).astype(np.uint32)]
    )
    return cnt.astype(np.float64)


def _resolve_include_outer_pm15(
    include_outer_pm15_comp: bool | None,
    nuisance_dim: int | None,
) -> bool:
    """Resolve frozen 20-col primary default vs explicit legacy 18-col toggle."""
    if nuisance_dim is not None:
        dim = int(nuisance_dim)
        _require(
            dim in (N_LEGACY_NUISANCE_COLS, N_ORDER4_NUISANCE_COLS),
            f"nuisance_dim must be 20 (frozen primary) or 18 (legacy diagnostic), got {dim}",
            ValueError,
        )
        want_outer = dim == N_ORDER4_NUISANCE_COLS
        if include_outer_pm15_comp is not None and bool(include_outer_pm15_comp) != want_outer:
            raise ValueError(
                f"Conflicting nuisance arguments: include_outer_pm15_comp={include_outer_pm15_comp} "
                f"vs nuisance_dim={dim}"
            )
        return want_outer
    if include_outer_pm15_comp is None:
        return True
    return bool(include_outer_pm15_comp)


def build_order4_nuisance(
    tile_data: Mapping[str, Any],
    *,
    include_outer_pm15_comp: bool | None = None,
    nuisance_dim: int | None = None,
) -> np.ndarray:
    """Build the frozen 20-column Order-4 nuisance design matrix `X_order4` (Steer 181).

    Default (`include_outer_pm15_comp=True` / `nuisance_dim=20`, frozen primary & real Order 4):
      - `0..10`: `pal_mat` (`11` palindromic base-position PWM log-odds columns `d = 0..10`,
                 covering the `[-7, +7]` core [`d = 0..7`] + `±8..±10` shoulder [`d = 8..10`])
      - `11..13`: `gc_c`, `gc_c^2`, `gc_c^3` (cubic 147-bp GC composition centered at 0.50)
      - `14`: `d3mer_147` (distinct valid ACGT 3-mers in 147-bp window divided by 64.0)
      - `15`: `soft_147` (softmasked base fraction in 147-bp window)
      - `16`: `imm31` (immediate 31-bp both-flank uniqueness indicator)
      - `17`: `flank_gc_asym` (`|gc_l50 - gc_r50|` across `[-54,-5]` vs `[+5,+54]`)
      - `18`: `outer_pm15_gc_c` (mean GC centered at 0.50 across the `±11..±15` outer band)
      - `19`: `outer_pm15_ww_ss` (mean WW-SS step balance across the `±11..±15` outer band)

    Legacy diagnostic toggle: pass `nuisance_dim=18` (or `include_outer_pm15_comp=False`) ONLY
    for comparative diagnostic replay; default and real Order 4 ALWAYS use 20 columns.

    Accepts either:
      (a) Packed tile format: `packed_seg` (`uint8 (646,)`), `e4_mask` (`bool (500,)`) or
          `idx_cand` (`int (m,)`), `pwm_pm15` (`(31, 4|5)`), optional `imm31` (`(500,)` or `(m,)`),
          optional `d3mer_147_tile` (`(500,)`).
      (b) Explicit window batch format: `win147_b` (`uint8 (m, 147)`), `win147_s` (`uint8 (m, 147)`),
          `pwm_pm15` (`(31, 4|5)`), optional `imm31` (`(m,)`).
    """
    use_outer = _resolve_include_outer_pm15(include_outer_pm15_comp, nuisance_dim)
    _require("pwm_pm15" in tile_data, "tile_data must include 'pwm_pm15'", ValueError)
    pwm = _normalize_pwm_pm15(tile_data["pwm_pm15"])

    if "packed_seg" in tile_data:
        packed_seg = np.asarray(tile_data["packed_seg"], dtype=np.uint8)
        _require(
            packed_seg.ndim == 1 and packed_seg.size == SEG_LEN,
            f"packed_seg must have shape ({SEG_LEN},), got {packed_seg.shape}",
            ValueError,
        )
        if "idx_cand" in tile_data and tile_data["idx_cand"] is not None:
            idx_cand = np.asarray(tile_data["idx_cand"], dtype=np.int64)
        else:
            _require("e4_mask" in tile_data, "tile_data must provide 'e4_mask' or 'idx_cand'", ValueError)
            e4_mask = np.asarray(tile_data["e4_mask"], dtype=bool)
            _require(
                e4_mask.ndim == 1 and e4_mask.size == TILE_BP,
                f"e4_mask must have shape ({TILE_BP},), got {e4_mask.shape}",
                ValueError,
            )
            idx_cand = np.flatnonzero(e4_mask)

        m = int(idx_cand.size)
        n_cols = N_ORDER4_NUISANCE_COLS if use_outer else N_LEGACY_NUISANCE_COLS
        if m == 0:
            return np.zeros((0, n_cols), dtype=np.float64)

        code = packed_seg & np.uint8(7)
        soft = ((packed_seg >> np.uint8(3)) & np.uint8(1)).astype(np.float64)
        is_gc = ((code == 1) | (code == 2)).astype(np.float64)
        pos_seg = HALF_L + idx_cand  # (m,)

        # 11-column palindromic motif + shoulder basis (d = 0..10)
        pal_mat = np.empty((m, 11), dtype=np.float64)
        pal_mat[:, 0] = pwm[15, code[pos_seg]]
        for d_off in range(1, 11):
            pal_mat[:, d_off] = pwm[15 - d_off, code[pos_seg - d_off]] + pwm[15 + d_off, code[pos_seg + d_off]]

        # Prefix sums for exact O(1) per-candidate 147-bp and 50-bp flank averages
        cs_gc = np.empty(SEG_LEN + 1, dtype=np.float64)
        cs_gc[0] = 0.0
        np.cumsum(is_gc, out=cs_gc[1:])
        gc_147 = (cs_gc[idx_cand + WIN_L] - cs_gc[idx_cand]) / float(WIN_L)
        gc_c = gc_147 - 0.50

        # Left50 = [c-54, c-4) -> seg indices [19+j, 69+j); Right50 = [c+5, c+55) -> [78+j, 128+j)
        gc_l50 = (cs_gc[idx_cand + 69] - cs_gc[idx_cand + 19]) / 50.0
        gc_r50 = (cs_gc[idx_cand + 128] - cs_gc[idx_cand + 78]) / 50.0
        flank_gc_asym = np.abs(gc_l50 - gc_r50)

        cs_soft = np.empty(SEG_LEN + 1, dtype=np.float64)
        cs_soft[0] = 0.0
        np.cumsum(soft, out=cs_soft[1:])
        soft_147 = (cs_soft[idx_cand + WIN_L] - cs_soft[idx_cand]) / float(WIN_L)

        if "d3mer_147_tile" in tile_data and tile_data["d3mer_147_tile"] is not None:
            d3_tile = np.asarray(tile_data["d3mer_147_tile"], dtype=np.float64)
            _require(d3_tile.shape == (TILE_BP,), f"d3mer_147_tile shape {d3_tile.shape} != ({TILE_BP},)", ValueError)
            d3mer_147 = d3_tile[idx_cand] / 64.0
        else:
            d3mer_147 = distinct_3mers_in_147bp_fast(code)[idx_cand].astype(np.float64) / 64.0

        imm_raw = tile_data.get("imm31")
        if imm_raw is None:
            imm31 = np.ones(m, dtype=np.float64)
        else:
            imm_arr = np.asarray(imm_raw, dtype=np.float64)
            if imm_arr.shape == (TILE_BP,):
                imm31 = imm_arr[idx_cand]
            elif imm_arr.shape == (m,):
                imm31 = imm_arr
            else:
                raise ValueError(f"imm31 must have shape ({TILE_BP},) or ({m},), got {imm_arr.shape}")

        cols = [
            pal_mat,
            gc_c[:, None],
            (gc_c * gc_c)[:, None],
            (gc_c * gc_c * gc_c)[:, None],
            d3mer_147[:, None],
            soft_147[:, None],
            imm31[:, None],
            flank_gc_asym[:, None],
        ]

        if use_outer:
            # Local composition strictly in the outer ±11..±15 band (10 bases, 8 interior steps)
            gc_out = (
                (cs_gc[idx_cand + HALF_L - 10] - cs_gc[idx_cand + HALF_L - 15])
                + (cs_gc[idx_cand + HALF_L + 16] - cs_gc[idx_cand + HALF_L + 11])
            ) / 10.0 - 0.50
            is_w = (code == 0) | (code == 3)
            is_s = (code == 1) | (code == 2)
            step_ww_ss = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
            cs_ww = np.empty(SEG_LEN, dtype=np.float64)
            cs_ww[0] = 0.0
            np.cumsum(step_ww_ss, out=cs_ww[1:])
            # Steps within [-15..-11] are indices [HALF_L-15 .. HALF_L-12] (4 steps);
            # steps within [+11..+15] are indices [HALF_L+11 .. HALF_L+14] (4 steps).
            ww_out = (
                (cs_ww[idx_cand + HALF_L - 11] - cs_ww[idx_cand + HALF_L - 15])
                + (cs_ww[idx_cand + HALF_L + 15] - cs_ww[idx_cand + HALF_L + 11])
            ) / 8.0
            cols.extend([gc_out[:, None], ww_out[:, None]])

        X = np.hstack(cols)
        _require(bool(np.all(np.isfinite(X))), "Non-finite values produced in build_order4_nuisance")
        return X

    # Explicit window-batch input format: win147_b (m, 147), win147_s (m, 147)
    _require("win147_b" in tile_data, "tile_data must include 'packed_seg' or 'win147_b'", ValueError)
    win_b = np.asarray(tile_data["win147_b"], dtype=np.uint8)
    _require(
        win_b.ndim == 2 and win_b.shape[1] == WIN_L,
        f"win147_b must have shape (m, {WIN_L}), got {win_b.shape}",
        ValueError,
    )
    m = int(win_b.shape[0])
    n_cols = N_ORDER4_NUISANCE_COLS if use_outer else N_LEGACY_NUISANCE_COLS
    if m == 0:
        return np.zeros((0, n_cols), dtype=np.float64)

    win_s_raw = tile_data.get("win147_s")
    if win_s_raw is None:
        win_s = np.zeros((m, WIN_L), dtype=np.float64)
    else:
        win_s = np.asarray(win_s_raw, dtype=np.float64)
        _require(win_s.shape == (m, WIN_L), f"win147_s shape {win_s.shape} != {(m, WIN_L)}", ValueError)

    code_c = np.minimum(win_b, np.uint8(4))
    pal_mat = np.empty((m, 11), dtype=np.float64)
    pal_mat[:, 0] = pwm[15, code_c[:, HALF_L]]
    for d_off in range(1, 11):
        pal_mat[:, d_off] = pwm[15 - d_off, code_c[:, HALF_L - d_off]] + pwm[15 + d_off, code_c[:, HALF_L + d_off]]

    is_gc = (code_c == 1) | (code_c == 2)
    gc_c = np.mean(is_gc, axis=1, dtype=np.float64) - 0.50
    gc_l50 = np.mean(is_gc[:, 19:69], axis=1, dtype=np.float64)
    gc_r50 = np.mean(is_gc[:, 78:128], axis=1, dtype=np.float64)
    flank_gc_asym = np.abs(gc_l50 - gc_r50)
    soft_147 = np.mean(win_s, axis=1, dtype=np.float64)
    d3mer_147 = distinct_3mers_batch_windows(code_c) / 64.0

    imm_raw = tile_data.get("imm31")
    if imm_raw is None:
        imm31 = np.ones(m, dtype=np.float64)
    else:
        imm31 = np.asarray(imm_raw, dtype=np.float64)
        _require(imm31.shape == (m,), f"imm31 shape {imm31.shape} != ({m},)", ValueError)

    cols = [
        pal_mat,
        gc_c[:, None],
        (gc_c * gc_c)[:, None],
        (gc_c * gc_c * gc_c)[:, None],
        d3mer_147[:, None],
        soft_147[:, None],
        imm31[:, None],
        flank_gc_asym[:, None],
    ]
    if use_outer:
        out_idx = np.array([HALF_L - 15, HALF_L - 14, HALF_L - 13, HALF_L - 12, HALF_L - 11,
                            HALF_L + 11, HALF_L + 12, HALF_L + 13, HALF_L + 14, HALF_L + 15], dtype=np.int64)
        gc_out = np.mean(is_gc[:, out_idx], axis=1, dtype=np.float64) - 0.50
        is_w = (code_c == 0) | (code_c == 3)
        step_ww_ss = (is_w[:, :-1] & is_w[:, 1:]).astype(np.float64) - (is_gc[:, :-1] & is_gc[:, 1:]).astype(np.float64)
        step_out_idx = np.array([HALF_L - 15, HALF_L - 14, HALF_L - 13, HALF_L - 12,
                                 HALF_L + 11, HALF_L + 12, HALF_L + 13, HALF_L + 14], dtype=np.int64)
        ww_out = np.mean(step_ww_ss[:, step_out_idx], axis=1, dtype=np.float64)
        cols.extend([gc_out[:, None], ww_out[:, None]])

    X = np.hstack(cols)
    _require(bool(np.all(np.isfinite(X))), "Non-finite values produced in build_order4_nuisance")
    return X


def build_order4_tile_features(
    packed_seg: np.ndarray,
    e4_mask: np.ndarray,
    pwm_pm15: np.ndarray,
    proj_info: Mapping[int, Mapping[str, Any]],
    *,
    imm31_mask: np.ndarray | None = None,
    mask_radii: Sequence[int] = ALL_MASK_RADII,
    include_outer_pm15_comp: bool | None = None,
    nuisance_dim: int | None = None,
    include_pos_flank_for_mask: int | None = None,
    d3mer_147_tile: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute exact `X_order4`, masked 1-df projections `Z_by_mask`, and optional Model-3 basis for one tile."""
    use_outer = _resolve_include_outer_pm15(include_outer_pm15_comp, nuisance_dim)
    idx_cand = np.flatnonzero(np.asarray(e4_mask, dtype=bool))
    m = int(idx_cand.size)
    X_order4 = build_order4_nuisance(
        {
            "packed_seg": packed_seg,
            "idx_cand": idx_cand,
            "pwm_pm15": pwm_pm15,
            "imm31": imm31_mask,
            "d3mer_147_tile": d3mer_147_tile,
        },
        include_outer_pm15_comp=use_outer,
    )

    code = packed_seg & np.uint8(7)
    is_w = (code == 0) | (code == 3)
    is_s = (code == 1) | (code == 2)
    step_ww_ss = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
    sw = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS)[idx_cand]  # (m, 146)

    Z_by_mask: dict[int, np.ndarray] = {}
    for mr in mask_radii:
        Z_by_mask[int(mr)] = sw @ proj_info[int(mr)]["w_cos_1df"]  # (m, 91)

    out: dict[str, Any] = {
        "idx_cand": idx_cand,
        "m": m,
        "X_order4": X_order4,
        "Z_by_mask": Z_by_mask,
    }
    if include_pos_flank_for_mask is not None:
        mr_p = int(include_pos_flank_for_mask)
        flank_idx = proj_info[mr_p]["flank_base_idx"]
        ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
        bw = np.lib.stride_tricks.sliding_window_view(ws_base, WIN_L)[idx_cand]  # (m, 147)
        out["X_pos_flank"] = np.ascontiguousarray(bw[:, flank_idx], dtype=np.float64)
    return out


# ---------------------------------------------------------------------------
# 4. Streaming Tile Sources & Sparse Draw Representation
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TileChunk:
    """Contiguous streaming chunk of tiles for batched Newton & score passes."""

    tile_indices: np.ndarray  # (C,) int64 global tile IDs in this chunk
    tile_sizes: np.ndarray  # (C,) int64 number of eligible candidates m_t per tile
    tile_starts: np.ndarray  # (C,) int64 start row of each tile inside chunk
    cand_to_local_tile: np.ndarray  # (M_c,) int64 local tile index in [0..C-1]
    X_chunk: np.ndarray  # (M_c, p) float64 nuisance matrix
    Z_chunk: np.ndarray | None = None  # (M_c, F) float64 optional projection matrix
    X_pos_chunk: np.ndarray | None = None  # (M_c, p_pos) float64 optional Model-3 basis
    cand_local_pos: np.ndarray | None = None  # (M_c,) int64 candidate position in [0..499]


@dataclass(frozen=True)
class SparseDrawEvents:
    """Compact sparse event representation for one draw (real or simulated, `< 2 MB` at 153k events).

    `tile_idx[e]` is global tile index in `[0..T-1]`; `local_cand_idx[e]` is the 0-based
    candidate index within that tile's eligible candidates (`0..m_t-1`); `weight[e]` is the
    event weight (1.0 for standard equal plant-event weight, `1/m_coord` for unique-coord
    sensitivity); optional `plant_idx[e]` is plant index in `[0..G-1]`.
    """

    tile_idx: np.ndarray  # (E,) int32/int64
    local_cand_idx: np.ndarray  # (E,) int32/int64
    weight: np.ndarray  # (E,) float64
    plant_idx: np.ndarray | None = None  # (E,) int16/int64


class StackedTileSource:
    """In-memory stacked tile source implementing the exact chunk streaming protocol."""

    def __init__(
        self,
        X_all: np.ndarray,
        tile_sizes: Sequence[int] | np.ndarray,
        tile_block_idx: Sequence[int] | np.ndarray,
        *,
        Z_by_mask: Mapping[int, np.ndarray] | None = None,
        X_pos_by_mask: Mapping[int, np.ndarray] | None = None,
        tile_chroms: Sequence[str] | None = None,
    ) -> None:
        X_arr = np.asarray(X_all, dtype=np.float64)
        _require(X_arr.ndim == 2 and X_arr.shape[0] > 0, "X_all must be non-empty 2-D", ValueError)
        _require(bool(np.all(np.isfinite(X_arr))), "X_all must be finite", ValueError)
        sz = np.asarray(tile_sizes, dtype=np.int64)
        _require(sz.ndim == 1 and sz.size > 0 and bool(np.all(sz > 0)), "tile_sizes must be positive 1-D", ValueError)
        _require(int(np.sum(sz)) == X_arr.shape[0], "sum(tile_sizes) must equal X_all.shape[0]", ValueError)
        blk = np.asarray(tile_block_idx, dtype=np.int64)
        _require(blk.shape == (sz.size,), "tile_block_idx length must match n_tiles", ValueError)
        if tile_chroms is not None:
            _require(len(tile_chroms) == int(sz.size), "tile_chroms length must match n_tiles", ValueError)

        self.X_all = np.ascontiguousarray(X_arr, dtype=np.float64)
        self.tile_sizes = sz
        self.tile_offsets = np.zeros(sz.size + 1, dtype=np.int64)
        np.cumsum(sz, out=self.tile_offsets[1:])
        self.tile_block_idx = blk
        self.tile_chroms: tuple[str, ...] | None = None if tile_chroms is None else tuple(str(c) for c in tile_chroms)
        self.Z_by_mask: dict[int, np.ndarray] = {}
        if Z_by_mask is not None:
            for mr, zm in Z_by_mask.items():
                z_arr = np.ascontiguousarray(np.asarray(zm, dtype=np.float64))
                _require(z_arr.shape[0] == X_arr.shape[0], f"Z_by_mask[{mr}] rows mismatch X_all", ValueError)
                self.Z_by_mask[int(mr)] = z_arr
        self.X_pos_by_mask: dict[int, np.ndarray] = {}
        if X_pos_by_mask is not None:
            for mr, xp in X_pos_by_mask.items():
                xp_arr = np.ascontiguousarray(np.asarray(xp, dtype=np.float64))
                _require(xp_arr.shape[0] == X_arr.shape[0], f"X_pos_by_mask[{mr}] rows mismatch X_all", ValueError)
                self.X_pos_by_mask[int(mr)] = xp_arr

    @property
    def n_tiles(self) -> int:
        return int(self.tile_sizes.size)

    @property
    def n_nuis(self) -> int:
        return int(self.X_all.shape[1])

    def iter_chunks(
        self,
        *,
        chunk_tiles: int = 300,
        active_tile_mask: np.ndarray | None = None,
        mask_radius: int | None = None,
        include_pos_flank: bool = False,
    ) -> Iterator[TileChunk]:
        if active_tile_mask is not None:
            am = np.asarray(active_tile_mask, dtype=bool)
            _require(am.shape == (self.n_tiles,), "active_tile_mask shape mismatch", ValueError)
            sel_tiles = np.flatnonzero(am & (self.tile_sizes > 0))
        else:
            sel_tiles = np.flatnonzero(self.tile_sizes > 0)

        step = max(1, int(chunk_tiles))
        for i0 in range(0, sel_tiles.size, step):
            tids = sel_tiles[i0 : i0 + step]
            sizes = self.tile_sizes[tids]
            starts = np.zeros(tids.size, dtype=np.int64)
            if tids.size > 1:
                np.cumsum(sizes[:-1], out=starts[1:])
            c_to_lt = np.repeat(np.arange(tids.size, dtype=np.int64), sizes)

            # Fast contiguous slice when tiles are consecutive
            is_contig = (tids.size == 1) or bool(np.all(np.diff(tids) == 1))
            if is_contig:
                r0 = int(self.tile_offsets[tids[0]])
                r1 = int(self.tile_offsets[tids[-1] + 1])
                X_c = self.X_all[r0:r1]
                Z_c = self.Z_by_mask[int(mask_radius)][r0:r1] if (mask_radius is not None and int(mask_radius) in self.Z_by_mask) else None
                Xp_c = self.X_pos_by_mask[int(mask_radius)][r0:r1] if (include_pos_flank and mask_radius is not None and int(mask_radius) in self.X_pos_by_mask) else None
            else:
                rows = np.concatenate([
                    np.arange(int(self.tile_offsets[t]), int(self.tile_offsets[t + 1]), dtype=np.int64)
                    for t in tids.tolist()
                ])
                X_c = self.X_all[rows]
                Z_c = self.Z_by_mask[int(mask_radius)][rows] if (mask_radius is not None and int(mask_radius) in self.Z_by_mask) else None
                Xp_c = self.X_pos_by_mask[int(mask_radius)][rows] if (include_pos_flank and mask_radius is not None and int(mask_radius) in self.X_pos_by_mask) else None

            yield TileChunk(
                tile_indices=tids,
                tile_sizes=sizes,
                tile_starts=starts,
                cand_to_local_tile=c_to_lt,
                X_chunk=X_c,
                Z_chunk=Z_c,
                X_pos_chunk=Xp_c,
            )


class PackedTileSource:
    """Streaming full-DEV packed tile cache (`~65-95 MB` RAM for 44,821 tiles, ~20M candidates)."""

    def __init__(
        self,
        tile_seq_packed: np.ndarray,
        tile_e4_mask: np.ndarray,
        pwm_pm15: np.ndarray,
        tile_block_idx: Sequence[int] | np.ndarray,
        proj_info: Mapping[int, Mapping[str, Any]],
        *,
        tile_imm31_mask: np.ndarray | None = None,
        d3mer_147_cache: np.ndarray | None = None,
        include_outer_pm15_comp: bool | None = None,
        nuisance_dim: int | None = None,
        tile_chroms: Sequence[str] | None = None,
    ) -> None:
        use_outer = _resolve_include_outer_pm15(include_outer_pm15_comp, nuisance_dim)
        seq = np.asarray(tile_seq_packed, dtype=np.uint8)
        e4 = np.asarray(tile_e4_mask, dtype=bool)
        _require(seq.ndim == 2 and seq.shape[1] == SEG_LEN, f"tile_seq_packed must be (T, {SEG_LEN})", ValueError)
        _require(e4.shape == (seq.shape[0], TILE_BP), f"tile_e4_mask must be (T, {TILE_BP})", ValueError)
        blk = np.asarray(tile_block_idx, dtype=np.int64)
        _require(blk.shape == (seq.shape[0],), "tile_block_idx length must match n_tiles", ValueError)
        if tile_chroms is not None:
            _require(len(tile_chroms) == int(seq.shape[0]), "tile_chroms length must match n_tiles", ValueError)

        self.tile_seq_packed = seq
        self.tile_e4_mask = e4
        self.pwm_pm15 = _normalize_pwm_pm15(pwm_pm15)
        self.tile_block_idx = blk
        self.proj_info = proj_info
        self.tile_imm31_mask = None if tile_imm31_mask is None else np.asarray(tile_imm31_mask)
        self.d3mer_147_cache = None if d3mer_147_cache is None else np.asarray(d3mer_147_cache, dtype=np.uint8)
        self.include_outer_pm15_comp = bool(use_outer)
        self.tile_chroms: tuple[str, ...] | None = None if tile_chroms is None else tuple(str(c) for c in tile_chroms)
        self.tile_sizes = np.sum(e4, axis=1, dtype=np.int64)
        self._n_nuis = N_ORDER4_NUISANCE_COLS if self.include_outer_pm15_comp else N_LEGACY_NUISANCE_COLS

    @property
    def n_tiles(self) -> int:
        return int(self.tile_seq_packed.shape[0])

    @property
    def n_nuis(self) -> int:
        return self._n_nuis

    def iter_chunks(
        self,
        *,
        chunk_tiles: int = 300,
        active_tile_mask: np.ndarray | None = None,
        mask_radius: int | None = None,
        include_pos_flank: bool = False,
    ) -> Iterator[TileChunk]:
        if active_tile_mask is not None:
            am = np.asarray(active_tile_mask, dtype=bool)
            _require(am.shape == (self.n_tiles,), "active_tile_mask shape mismatch", ValueError)
            sel_tiles = np.flatnonzero(am & (self.tile_sizes > 0))
        else:
            sel_tiles = np.flatnonzero(self.tile_sizes > 0)

        step = max(1, int(chunk_tiles))
        need_z = mask_radius is not None
        mr_int = int(mask_radius) if need_z else PRIMARY_MASK_RADIUS
        w_cos = self.proj_info[mr_int]["w_cos_1df"] if need_z else None
        flank_idx = self.proj_info[mr_int]["flank_base_idx"] if (include_pos_flank and need_z) else None

        for i0 in range(0, sel_tiles.size, step):
            tids = sel_tiles[i0 : i0 + step]
            x_list: list[np.ndarray] = []
            z_list: list[np.ndarray] = []
            xp_list: list[np.ndarray] = []
            sz_list: list[int] = []
            loc_pos_list: list[np.ndarray] = []

            for t in tids.tolist():
                seg = self.tile_seq_packed[t]
                e4_t = self.tile_e4_mask[t]
                idx_c = np.flatnonzero(e4_t)
                m_t = int(idx_c.size)
                sz_list.append(m_t)
                loc_pos_list.append(idx_c)
                if m_t == 0:
                    continue
                imm_t = None if self.tile_imm31_mask is None else self.tile_imm31_mask[t]
                d3_t = None if self.d3mer_147_cache is None else self.d3mer_147_cache[t]
                X_t = build_order4_nuisance(
                    {
                        "packed_seg": seg,
                        "idx_cand": idx_c,
                        "pwm_pm15": self.pwm_pm15,
                        "imm31": imm_t,
                        "d3mer_147_tile": d3_t,
                    },
                    include_outer_pm15_comp=self.include_outer_pm15_comp,
                )
                x_list.append(X_t)
                if need_z:
                    code = seg & np.uint8(7)
                    is_w = (code == 0) | (code == 3)
                    is_s = (code == 1) | (code == 2)
                    step_ww_ss = (is_w[:-1] & is_w[1:]).astype(np.float64) - (is_s[:-1] & is_s[1:]).astype(np.float64)
                    sw = np.lib.stride_tricks.sliding_window_view(step_ww_ss, N_STEPS)[idx_c]
                    z_list.append(sw @ w_cos)
                    if include_pos_flank and flank_idx is not None:
                        ws_base = np.where(is_w, 1.0, np.where(is_s, -1.0, 0.0))
                        bw = np.lib.stride_tricks.sliding_window_view(ws_base, WIN_L)[idx_c]
                        xp_list.append(bw[:, flank_idx])

            sizes = np.asarray(sz_list, dtype=np.int64)
            starts = np.zeros(tids.size, dtype=np.int64)
            if tids.size > 1:
                np.cumsum(sizes[:-1], out=starts[1:])
            c_to_lt = np.repeat(np.arange(tids.size, dtype=np.int64), sizes)
            X_c = np.vstack(x_list) if x_list else np.zeros((0, self._n_nuis), dtype=np.float64)
            Z_c = np.vstack(z_list) if (need_z and z_list) else None
            Xp_c = np.vstack(xp_list) if (include_pos_flank and xp_list) else None
            loc_p = np.concatenate(loc_pos_list) if loc_pos_list else np.zeros(0, dtype=np.int64)

            yield TileChunk(
                tile_indices=tids,
                tile_sizes=sizes,
                tile_starts=starts,
                cand_to_local_tile=c_to_lt,
                X_chunk=X_c,
                Z_chunk=Z_c,
                X_pos_chunk=Xp_c,
                cand_local_pos=loc_p,
            )


def build_buffered_block_folds(
    uniq_blocks: Sequence[int] | np.ndarray,
    chrom_names: Sequence[str],
    block_weights: Sequence[float] | np.ndarray,
    *,
    n_folds: int = N_CV_FOLDS,
    buffer_bp: float = BUFFER_BP,
) -> dict[str, Any]:
    """Build 5-fold buffered `100-kb` genomic-block CV splits via `choice_lab.clustered_cv`."""
    ub = np.asarray(uniq_blocks, dtype=np.int64)
    n_blocks = int(ub.size)
    blk_chrom_idx = (ub // 100_000).astype(np.int64)
    blk_id_in_chr = (ub % 100_000).astype(np.int64)
    blk_contigs = [str(chrom_names[int(ci)]) for ci in blk_chrom_idx]
    blk_coords = blk_id_in_chr.astype(np.float64) * float(BLOCK_BP) + 0.5 * float(BLOCK_BP)
    blk_ids = [f"{chrom_names[int(ci)]}_b{int(bi)}" for ci, bi in zip(blk_chrom_idx, blk_id_in_chr)]
    bw = np.maximum(np.asarray(block_weights, dtype=np.float64), 1.0)

    folds = ccv.assign_buffered_block_folds(
        contigs=blk_contigs,
        coords=blk_coords,
        block_ids=blk_ids,
        n_folds=int(n_folds),
        buffer_bp=float(buffer_bp),
        set_weights=bw,
    )
    fold_of_block = np.full(n_blocks, -1, dtype=np.int64)
    train_mask_by_fold = np.zeros((int(n_folds), n_blocks), dtype=bool)
    val_mask_by_fold = np.zeros((int(n_folds), n_blocks), dtype=bool)
    for f_i, fld in enumerate(folds):
        fold_of_block[fld.val_idx] = f_i
        val_mask_by_fold[f_i, fld.val_idx] = True
        train_mask_by_fold[f_i, fld.train_idx] = True
    _require(bool(np.all(fold_of_block >= 0)), "Some genomic blocks unassigned to CV folds")
    return {
        "folds": folds,
        "blk_ids": blk_ids,
        "blk_contigs": blk_contigs,
        "blk_coords": blk_coords,
        "fold_of_block": fold_of_block,
        "train_mask_by_fold": train_mask_by_fold,
        "val_mask_by_fold": val_mask_by_fold,
        "n_embargoed_per_fold": [int(f.n_embargoed) for f in folds],
    }


def _index_sparse_draws_by_tile(
    draws: Sequence[SparseDrawEvents],
    n_tiles: int,
) -> list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]]:
    """Pre-sort each draw's sparse events by tile_idx with CSR tile offsets for O(1) chunk lookup."""
    indexed: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]] = []
    for d in draws:
        t_idx = np.asarray(d.tile_idx, dtype=np.int64)
        c_idx = np.asarray(d.local_cand_idx, dtype=np.int64)
        w = np.asarray(d.weight, dtype=np.float64)
        _require(t_idx.shape == c_idx.shape == w.shape and t_idx.ndim == 1, "SparseDrawEvents shape mismatch", ValueError)
        if t_idx.size > 0:
            _require(int(np.min(t_idx)) >= 0 and int(np.max(t_idx)) < n_tiles, "tile_idx out of range", ValueError)
        order = np.argsort(t_idx, kind="mergesort")
        t_s = t_idx[order]
        c_s = c_idx[order]
        w_s = w[order]
        p_s = None if d.plant_idx is None else np.asarray(d.plant_idx, dtype=np.int64)[order]
        counts = np.bincount(t_s, minlength=n_tiles)
        offs = np.zeros(n_tiles + 1, dtype=np.int64)
        np.cumsum(counts, out=offs[1:])
        indexed.append((offs, c_s, w_s, p_s))
    return indexed


def compute_sufficient_stats_batch(
    tile_source: StackedTileSource | PackedTileSource,
    draws: Sequence[SparseDrawEvents],
    *,
    train_mask_by_fold: np.ndarray | None = None,
    chunk_tiles: int = 300,
) -> dict[str, Any]:
    """Compute exact multinomial sufficient stats `S_X (R, p)` and `K_tile (R, T)` in one pass.

    When `train_mask_by_fold` `(n_folds, B)` is supplied, also computes leak-free per-fold
    training sufficient stats `S_X_fold (R, n_folds, p)` and `K_tile_fold (R, n_folds, T)`
    strictly on `train_mask_by_fold[c]` (validation & embargoed tiles contribute 0.0).
    """
    n_draws = len(draws)
    _require(n_draws >= 1, "draws must be non-empty", ValueError)
    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    indexed = _index_sparse_draws_by_tile(draws, n_tiles)

    S_X_full = np.zeros((n_draws, p), dtype=np.float64)
    K_tile_full = np.zeros((n_draws, n_tiles), dtype=np.float64)

    n_folds = 0 if train_mask_by_fold is None else int(train_mask_by_fold.shape[0])
    S_X_fold = np.zeros((n_draws, n_folds, p), dtype=np.float64) if n_folds > 0 else None
    K_tile_fold = np.zeros((n_draws, n_folds, n_tiles), dtype=np.float64) if n_folds > 0 else None
    tile_train_masks = (
        train_mask_by_fold[:, tile_source.tile_block_idx] if train_mask_by_fold is not None else None
    )

    for r, (offs, _, w_s, _) in enumerate(indexed):
        for t in range(n_tiles):
            a, b = int(offs[t]), int(offs[t + 1])
            if a < b:
                K_tile_full[r, t] = float(np.sum(w_s[a:b]))
        if K_tile_fold is not None and tile_train_masks is not None:
            for c in range(n_folds):
                K_tile_fold[r, c] = np.where(tile_train_masks[c], K_tile_full[r], 0.0)

    for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles):
        tids = chunk.tile_indices
        starts = chunk.tile_starts
        X_c = chunk.X_chunk
        for r, (offs, c_s, w_s, _) in enumerate(indexed):
            rows_r: list[np.ndarray] = []
            wts_r: list[np.ndarray] = []
            t_local_r: list[np.ndarray] = []
            for loc_i, t in enumerate(tids.tolist()):
                a, b = int(offs[t]), int(offs[t + 1])
                if a < b:
                    rows_r.append(starts[loc_i] + c_s[a:b])
                    wts_r.append(w_s[a:b])
                    if n_folds > 0:
                        t_local_r.append(np.full(b - a, t, dtype=np.int64))
            if not rows_r:
                continue
            r_all = np.concatenate(rows_r)
            w_all = np.concatenate(wts_r)
            X_ev = X_c[r_all]
            S_X_full[r] += w_all @ X_ev
            if S_X_fold is not None and tile_train_masks is not None:
                t_ev = np.concatenate(t_local_r)
                for c in range(n_folds):
                    in_tr = tile_train_masks[c, t_ev]
                    if np.any(in_tr):
                        S_X_fold[r, c] += w_all[in_tr] @ X_ev[in_tr]

    return {
        "S_X_full": S_X_full,
        "K_tile_full": K_tile_full,
        "S_X_fold": S_X_fold,
        "K_tile_fold": K_tile_fold,
        "indexed_draws": indexed,
    }


# ---------------------------------------------------------------------------
# 5. Fast, Exact Per-Draw Warm-Started Streaming Multinomial Newton MLE
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class NullBatchFitResult:
    """Converged exact conditional-multinomial Newton MLEs across a batch of R draws."""

    theta: np.ndarray  # (R, p) float64
    grad_max: np.ndarray  # (R,) float64
    penalized_loglik: np.ndarray  # (R,) float64
    unpenalized_loglik: np.ndarray  # (R,) float64
    n_iter: np.ndarray  # (R,) int32
    converged: np.ndarray  # (R,) bool
    fisher_xx: np.ndarray  # (R, p, p) float64 unpenalized Fisher info at converged theta
    l2_penalty: np.ndarray  # (p,) float64


def _resolve_l2_vec(p: int, l2_penalty: float | Sequence[float] | np.ndarray) -> np.ndarray:
    if np.isscalar(l2_penalty):
        val = float(l2_penalty)
        _require(math.isfinite(val) and val >= 0.0, f"l2_penalty must be finite >= 0, got {val}", ValueError)
        return np.full(p, val, dtype=np.float64)
    arr = np.asarray(l2_penalty, dtype=np.float64)
    _require(arr.shape == (p,) and bool(np.all(np.isfinite(arr))) and bool(np.all(arr >= 0.0)), "Invalid l2_penalty vector", ValueError)
    return arr


def _equilibrated_spd_solve(H: np.ndarray, g: np.ndarray, rcond: float = 1e-12) -> np.ndarray:
    """Solve symmetric PSD linear system `H @ step = g` with diagonal equilibration & eigh fallback."""
    sym = 0.5 * (H + H.T)
    diag_h = np.diag(sym)
    d_eq = 1.0 / np.sqrt(np.maximum(diag_h, 1e-30))
    H_eq = (d_eq[:, None] * sym) * d_eq[None, :]
    g_eq = d_eq * g
    try:
        y = np.linalg.solve(H_eq, g_eq)
        if np.all(np.isfinite(y)):
            return d_eq * y
    except np.linalg.LinAlgError:
        pass
    ev, vec = np.linalg.eigh(0.5 * (H_eq + H_eq.T))
    max_ev = float(np.max(ev)) if ev.size else 0.0
    if max_ev <= 0.0:
        return np.zeros_like(g)
    keep = ev > (rcond * max_ev)
    inv_ev = np.where(keep, 1.0 / np.where(keep, ev, 1.0), 0.0)
    y = vec @ (inv_ev * (vec.T @ g_eq))
    return d_eq * y


def _pinv_sym(mat: np.ndarray, rcond: float = 1e-10) -> np.ndarray:
    sym = 0.5 * (mat + mat.T)
    ev, vec = np.linalg.eigh(sym)
    max_ev = float(np.max(ev)) if ev.size else 0.0
    if max_ev <= 0.0:
        return np.zeros_like(sym)
    keep = ev > (rcond * max_ev)
    inv_ev = np.where(keep, 1.0 / np.where(keep, ev, 1.0), 0.0)
    out = (vec * inv_ev[None, :]) @ vec.T
    return 0.5 * (out + out.T)


def _eval_obj_only_batch(
    tile_source: StackedTileSource | PackedTileSource,
    Theta: np.ndarray,  # (R_a, p)
    S_X: np.ndarray,  # (R_a, p)
    K_tile: np.ndarray,  # (R_a, T)
    l2_vec: np.ndarray,  # (p,)
    *,
    active_tile_mask: np.ndarray | None,
    chunk_tiles: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Objective-only streaming pass for Armijo step-halving line search (no Hessian)."""
    r_a = Theta.shape[0]
    ll_lse = np.zeros(r_a, dtype=np.float64)
    for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=active_tile_mask):
        if chunk.X_chunk.shape[0] == 0:
            continue
        k_c = K_tile[:, chunk.tile_indices]  # (R_a, C)
        if not np.any(k_c > 0.0):
            continue
        eta = chunk.X_chunk @ Theta.T  # (M_c, R_a)
        starts = chunk.tile_starts
        c_to_lt = chunk.cand_to_local_tile
        mx = np.maximum.reduceat(eta, starts, axis=0)  # (C, R_a)
        ex = np.exp(eta - mx[c_to_lt])
        sm = np.add.reduceat(ex, starts, axis=0)  # (C, R_a)
        lse = mx + np.log(sm)  # (C, R_a)
        ll_lse += np.sum(k_c * lse.T, axis=1)

    unpen_ll = np.sum(Theta * S_X, axis=1) - ll_lse
    pen_ll = unpen_ll - 0.5 * np.sum((Theta * Theta) * l2_vec[None, :], axis=1)
    return pen_ll, unpen_ll


def _eval_grad_hess_batch(
    tile_source: StackedTileSource | PackedTileSource,
    Theta: np.ndarray,  # (R_a, p)
    S_X: np.ndarray,  # (R_a, p)
    K_tile: np.ndarray,  # (R_a, T)
    l2_vec: np.ndarray,  # (p,)
    *,
    active_tile_mask: np.ndarray | None,
    chunk_tiles: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Streaming exact objective, gradient, and unpenalized Fisher Hessian across R_a draws."""
    r_a, p = Theta.shape
    ll_lse = np.zeros(r_a, dtype=np.float64)
    grad_exp = np.zeros((r_a, p), dtype=np.float64)
    fisher_xx = np.zeros((r_a, p, p), dtype=np.float64)

    for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=active_tile_mask):
        if chunk.X_chunk.shape[0] == 0:
            continue
        k_c = K_tile[:, chunk.tile_indices]  # (R_a, C)
        if not np.any(k_c > 0.0):
            continue
        X_c = chunk.X_chunk  # (M_c, p)
        starts = chunk.tile_starts
        c_to_lt = chunk.cand_to_local_tile

        eta = X_c @ Theta.T  # (M_c, R_a)
        mx = np.maximum.reduceat(eta, starts, axis=0)  # (C, R_a)
        ex = np.exp(eta - mx[c_to_lt])
        sm = np.add.reduceat(ex, starts, axis=0)  # (C, R_a)
        lse = mx + np.log(sm)
        ll_lse += np.sum(k_c * lse.T, axis=1)

        P = ex / sm[c_to_lt]  # (M_c, R_a)
        K_cand = k_c.T[c_to_lt]  # (M_c, R_a)
        W = P * K_cand  # (M_c, R_a)
        grad_exp += W.T @ X_c  # (R_a, p)

        # Exact tile-centered Fisher accumulation per draw in chunk:
        # sum_t k_t * (sum_j p_{tj} x_{tj} x_{tj}^T - mu_t mu_t^T)
        for j in range(r_a):
            k_j = k_c[j]
            if not np.any(k_j > 0.0):
                continue
            w_j = W[:, j]
            mu_j = np.add.reduceat(P[:, j : j + 1] * X_c, starts, axis=0)  # (C, p)
            H_j = (X_c * w_j[:, None]).T @ X_c - (mu_j * k_j[:, None]).T @ mu_j
            fisher_xx[j] += 0.5 * (H_j + H_j.T)

    unpen_ll = np.sum(Theta * S_X, axis=1) - ll_lse
    pen_ll = unpen_ll - 0.5 * np.sum((Theta * Theta) * l2_vec[None, :], axis=1)
    grad = S_X - grad_exp - Theta * l2_vec[None, :]
    return pen_ll, unpen_ll, grad, fisher_xx


def fit_order4_null_batch(
    tile_source: StackedTileSource | PackedTileSource,
    S_X: np.ndarray,
    K_tile: np.ndarray,
    *,
    l2_penalty: float | Sequence[float] | np.ndarray = NUISANCE_L2_STABILIZER,
    warm_start: str | np.ndarray | None = "pooled",
    active_tile_mask: np.ndarray | None = None,
    r_batch: int = 32,
    chunk_tiles: int = 300,
    max_iter: int = DEFAULT_NEWTON_MAX_ITER,
    grad_tol: float = DEFAULT_NEWTON_GRAD_TOL,
    step_tol: float = DEFAULT_NEWTON_STEP_TOL,
) -> NullBatchFitResult:
    """Fit exact conditional-multinomial null MLE `theta_r` fresh in EVERY draw `r = 0..R-1`.

    NEVER hard-codes nuisance coefficients. Streams tiles in chunks of `chunk_tiles` across
    batches of `r_batch` draws simultaneously with warm-started damped Newton-Raphson +
    Armijo step-halving line search, converging to `< 1e-9` max gradient and `< 1e-9`
    parity vs cold-start Newton and `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`.

    When `active_tile_mask` is supplied (e.g. CV training fold), inactive tiles are NEVER
    read during either warm-start estimation or Newton iterations, guaranteeing bit-identical
    zero leakage when held-out / embargoed tiles are scrambled.
    """
    S_arr = np.asarray(S_X, dtype=np.float64)
    if S_arr.ndim == 1:
        S_arr = S_arr[None, :]
    K_arr = np.asarray(K_tile, dtype=np.float64)
    if K_arr.ndim == 1:
        K_arr = K_arr[None, :]
    n_draws, p = S_arr.shape
    _require(p == tile_source.n_nuis, f"S_X cols {p} != tile_source.n_nuis {tile_source.n_nuis}", ValueError)
    _require(
        K_arr.shape == (n_draws, tile_source.n_tiles),
        f"K_tile shape {K_arr.shape} != {(n_draws, tile_source.n_tiles)}",
        ValueError,
    )
    l2_vec = _resolve_l2_vec(p, l2_penalty)

    # Zero out K_tile on inactive tiles defensively (in addition to chunk skipping!)
    if active_tile_mask is not None:
        am = np.asarray(active_tile_mask, dtype=bool)
        _require(am.shape == (tile_source.n_tiles,), "active_tile_mask shape mismatch", ValueError)
        K_eff = np.where(am[None, :], K_arr, 0.0)
    else:
        am = None
        K_eff = K_arr

    # Resolve warm-start strictly from active tiles (never touching inactive tiles!)
    if warm_start is None:
        theta_init_all = np.zeros((n_draws, p), dtype=np.float64)
    elif isinstance(warm_start, str):
        _require(warm_start == "pooled", f"Unknown warm_start string: {warm_start!r}", ValueError)
        if n_draws > 1:
            # Fit pooled average sufficient statistics strictly on active tiles from zeros
            pool_S = np.mean(S_arr, axis=0, keepdims=True)
            pool_K = np.mean(K_eff, axis=0, keepdims=True)
            pool_fit = fit_order4_null_batch(
                tile_source,
                pool_S,
                pool_K,
                l2_penalty=l2_vec,
                warm_start=None,
                active_tile_mask=am,
                r_batch=1,
                chunk_tiles=chunk_tiles,
                max_iter=max_iter,
                grad_tol=max(grad_tol, 1e-8),
                step_tol=step_tol,
            )
            theta_init_all = np.repeat(pool_fit.theta, n_draws, axis=0)
        else:
            theta_init_all = np.zeros((n_draws, p), dtype=np.float64)
    else:
        ws = np.asarray(warm_start, dtype=np.float64)
        if ws.shape == (p,):
            theta_init_all = np.repeat(ws[None, :], n_draws, axis=0)
        elif ws.shape == (n_draws, p):
            theta_init_all = ws.copy()
        else:
            raise ValueError(f"warm_start must have shape ({p},) or ({n_draws}, {p}), got {ws.shape}")

    theta_out = np.zeros((n_draws, p), dtype=np.float64)
    grad_max_out = np.full(n_draws, np.inf, dtype=np.float64)
    pen_ll_out = np.zeros(n_draws, dtype=np.float64)
    unpen_ll_out = np.zeros(n_draws, dtype=np.float64)
    n_iter_out = np.zeros(n_draws, dtype=np.int32)
    conv_out = np.zeros(n_draws, dtype=bool)
    fisher_out = np.zeros((n_draws, p, p), dtype=np.float64)

    rb = max(1, int(r_batch))
    diag_l2 = np.diag(l2_vec)

    for b0 in range(0, n_draws, rb):
        b1 = min(n_draws, b0 + rb)
        m_b = b1 - b0
        Th = theta_init_all[b0:b1].copy()
        S_b = S_arr[b0:b1]
        K_b = K_eff[b0:b1]

        done = np.zeros(m_b, dtype=bool)
        iters = np.zeros(m_b, dtype=np.int32)
        gmax = np.full(m_b, np.inf, dtype=np.float64)
        pll_fin = np.zeros(m_b, dtype=np.float64)
        ull_fin = np.zeros(m_b, dtype=np.float64)
        fxx_fin = np.zeros((m_b, p, p), dtype=np.float64)

        for it in range(max_iter + 1):
            act = np.flatnonzero(~done)
            if act.size == 0:
                break

            pen_ll, unpen_ll, grad, fxx = _eval_grad_hess_batch(
                tile_source,
                Th[act],
                S_b[act],
                K_b[act],
                l2_vec,
                active_tile_mask=am,
                chunk_tiles=chunk_tiles,
            )
            g_inf = np.max(np.abs(grad), axis=1)
            gmax[act] = g_inf
            pll_fin[act] = pen_ll
            ull_fin[act] = unpen_ll
            fxx_fin[act] = fxx

            # Compute exact Newton step for all active draws to verify BOTH gradient AND parameter convergence
            n_act_cur = int(act.size)
            all_steps = np.zeros((n_act_cur, p), dtype=np.float64)
            all_dd = np.zeros(n_act_cur, dtype=np.float64)
            step_inf = np.zeros(n_act_cur, dtype=np.float64)
            for loc_j in range(n_act_cur):
                H_pen = fxx[loc_j] + diag_l2
                st = _equilibrated_spd_solve(H_pen, grad[loc_j])
                step_inf[loc_j] = float(np.max(np.abs(st)))
                dd = float(np.dot(grad[loc_j], st))
                # Affine-invariant Newton decrement cap (never throttles tiny-scale cols like gc_c^3)
                qnorm = math.sqrt(max(0.0, dd))
                if qnorm > 50.0:
                    scale_q = 50.0 / qnorm
                    st = st * scale_q
                    dd = dd * scale_q
                all_steps[loc_j] = st
                all_dd[loc_j] = dd

            # Scale-aware + absolute convergence check (avoids float64 cancellation stalls at 2x+ N):
            # Converged when finite AND ((g_inf <= grad_tol and step_inf <= max(step_tol, 1e-9))
            # OR (step_inf <= step_tol and rel_grad <= max(grad_tol * 1e-2, 1e-10))).
            n_ev_act = np.maximum(np.sum(K_b[act], axis=1), 1.0)
            rel_g = g_inf / n_ev_act
            finite_act = np.isfinite(pen_ll) & np.isfinite(g_inf) & np.isfinite(step_inf)
            conv_abs = (g_inf <= grad_tol) & (step_inf <= max(step_tol, 1e-9))
            conv_rel = (step_inf <= step_tol) & (rel_g <= max(grad_tol * 1e-2, 1e-10))
            newly_conv = finite_act & (conv_abs | conv_rel)
            if np.any(newly_conv):
                done[act[newly_conv]] = True

            if it == max_iter:
                break

            rem_local = np.flatnonzero(~newly_conv)
            if rem_local.size == 0:
                break

            n_rem = int(rem_local.size)
            rem_idx = act[rem_local]
            steps = all_steps[rem_local]
            dir_deriv = all_dd[rem_local]

            # Batched Armijo step-halving line search with scale-relative float64 ULP tolerance
            alphas = np.ones(n_rem, dtype=np.float64)
            accepted = np.zeros(n_rem, dtype=bool)
            base_ll = pen_ll[rem_local]
            ll_tol = 1e-12 * np.maximum(1.0, np.abs(base_ll))
            Th_rem_base = Th[rem_idx].copy()

            for _ls in range(25):
                pend = np.flatnonzero(~accepted)
                if pend.size == 0:
                    break
                Th_try = Th_rem_base[pend] + alphas[pend, None] * steps[pend]
                try_pll, _ = _eval_obj_only_batch(
                    tile_source,
                    Th_try,
                    S_b[rem_idx[pend]],
                    K_b[rem_idx[pend]],
                    l2_vec,
                    active_tile_mask=am,
                    chunk_tiles=chunk_tiles,
                )
                ok = np.isfinite(try_pll) & (
                    try_pll >= base_ll[pend] + 1e-4 * alphas[pend] * np.maximum(0.0, dir_deriv[pend]) - ll_tol[pend]
                )
                if np.any(ok):
                    acc_p = pend[ok]
                    Th[rem_idx[acc_p]] = Th_try[ok]
                    accepted[acc_p] = True
                if np.any(~ok):
                    alphas[pend[~ok]] *= 0.5

            iters[rem_idx] = it + 1

        theta_out[b0:b1] = Th
        grad_max_out[b0:b1] = gmax
        pen_ll_out[b0:b1] = pll_fin
        unpen_ll_out[b0:b1] = ull_fin
        n_iter_out[b0:b1] = iters
        conv_out[b0:b1] = done
        fisher_out[b0:b1] = fxx_fin

    return NullBatchFitResult(
        theta=theta_out,
        grad_max=grad_max_out,
        penalized_loglik=pen_ll_out,
        unpenalized_loglik=unpen_ll_out,
        n_iter=n_iter_out,
        converged=conv_out,
        fisher_xx=fisher_out,
        l2_penalty=l2_vec,
    )


def _solve_1d_cumulant_mle(
    U: np.ndarray,
    V: np.ndarray,
    K3: np.ndarray,
    K4: np.ndarray,
    n_iter: int = 5,
) -> np.ndarray:
    """Vectorized damped Newton solve of U - V*b - 0.5*K3*b^2 - (1/6)*K4*b^3 = 0."""
    safe_V = np.maximum(V, 1e-12)
    zero_v = V <= 1e-12
    b = np.where(zero_v, 0.0, np.clip(U / safe_V, -5.0, 5.0))
    for _ in range(n_iter):
        g = U - safe_V * b - 0.5 * K3 * (b * b) - (1.0 / 6.0) * K4 * (b * b * b)
        h = safe_V + K3 * b + 0.5 * K4 * (b * b)
        h_safe = np.maximum(h, 0.25 * safe_V)
        step = np.clip(g / h_safe, -1.0, 1.0)
        b = np.where(zero_v, 0.0, np.clip(b + step, -5.0, 5.0))
    return b


# ---------------------------------------------------------------------------
# 6. End-to-End Per-Draw Whole-DEV + 5-Fold Buffered CV Scorer
# ---------------------------------------------------------------------------
def fit_order4_cv_and_scores_batch(
    tile_source: StackedTileSource | PackedTileSource,
    draws: Sequence[SparseDrawEvents],
    cv_info: Mapping[str, Any],
    grid: cproj.CompetitorGrid,
    *,
    mask_radius: int = PRIMARY_MASK_RADIUS,
    n_plants: int = N_ACTIVE_PLANTS,
    l2_penalty: float = NUISANCE_L2_STABILIZER,
    warm_start: str | None = "pooled",
    r_batch: int = 16,
    chunk_tiles: int = 300,
    include_model3: bool = True,
    exact_oof_f0: bool = True,
    exact_oof_all_freqs: bool = False,
    max_iter: int = DEFAULT_NEWTON_MAX_ITER,
    grad_tol: float = DEFAULT_NEWTON_GRAD_TOL,
    step_tol: float = DEFAULT_NEWTON_STEP_TOL,
    raise_on_nonconvergence: bool = False,
) -> dict[str, Any]:
    """Run the frozen Order-4 per-draw fitting & 5-fold buffered CV scoring pipeline.

    For EVERY draw `r = 0..R-1`:
      1. Fits whole-DEV null `theta_full[r]` fresh via `fit_order4_null_batch` (Col 1 & LOPO).
      2. Fits each of the 5 buffered `100-kb` CV training-fold nulls `theta_fold[r, c]` fresh
         strictly on `train_mask_by_fold[c]` (zero validation or embargoed tile access!).
      3. Computes per-draw W-orthogonalization matrices `P_full[r]` and `P_fold[r, c]` using
         each draw's OWN fitted null probabilities!
      4. Accumulates exact per-block scores & cumulants `(U_blk_full, V_blk_full, K3_blk_full,
         K4_blk_full)` for Col 1, per-plant `(U_plant_full, V_plant_full)` for 17-plant LOPO,
         leak-free 5-fold `beta_fold (R, 5, 91)` and paired OOF `Delta_LL` per block
         `oof_dll_blk (R, B, 91)` for Col 2 & Col 3, plus Model-3 `(U_pos_fold, I_pos_res_fold)`
         for widened-grid non-gating `Model 2 vs Model 3`.
    """
    n_draws = len(draws)
    _require(n_draws >= 1, "draws must be non-empty", ValueError)
    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    n_freqs = int(grid.n_freqs)
    f0_idx = int(grid.f0_index)
    mr = int(mask_radius)

    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)  # (F, B)
    val_masks = np.asarray(cv_info["val_mask_by_fold"], dtype=bool)  # (F, B)
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)  # (B,)
    n_folds, n_blocks = train_masks.shape
    tile_block_idx = tile_source.tile_block_idx
    tile_train_masks = train_masks[:, tile_block_idx]  # (F, T)
    tile_fold = fold_of_block[tile_block_idx]  # (T,)

    # Step 1: Exact sufficient statistics (whole-DEV and strictly leak-free per training fold)
    sstats = compute_sufficient_stats_batch(
        tile_source,
        draws,
        train_mask_by_fold=train_masks,
        chunk_tiles=chunk_tiles,
    )
    S_X_full = sstats["S_X_full"]
    K_tile_full = sstats["K_tile_full"]
    S_X_fold = sstats["S_X_fold"]
    K_tile_fold = sstats["K_tile_fold"]
    indexed_draws = sstats["indexed_draws"]

    # Step 2: Fit whole-DEV null & 5 training-fold nulls fresh in every single draw
    full_fit = fit_order4_null_batch(
        tile_source,
        S_X_full,
        K_tile_full,
        l2_penalty=l2_penalty,
        warm_start=warm_start,
        active_tile_mask=None,
        r_batch=r_batch,
        chunk_tiles=chunk_tiles,
        max_iter=max_iter,
        grad_tol=grad_tol,
        step_tol=step_tol,
    )
    nonconv_details: list[str] = []
    if not bool(np.all(full_fit.converged)):
        msg = f"Whole-DEV null fit failed to converge (max grad={float(np.max(full_fit.grad_max))})"
        nonconv_details.append(msg)
        if raise_on_nonconvergence:
            raise RuntimeError(msg)

    fold_fits: list[NullBatchFitResult] = []
    theta_fold = np.zeros((n_draws, n_folds, p), dtype=np.float64)
    fisher_xx_fold = np.zeros((n_draws, n_folds, p, p), dtype=np.float64)
    converged_folds = np.zeros((n_draws, n_folds), dtype=bool)
    for c in range(n_folds):
        ff = fit_order4_null_batch(
            tile_source,
            S_X_fold[:, c, :],
            K_tile_fold[:, c, :],
            l2_penalty=l2_penalty,
            warm_start=warm_start,
            active_tile_mask=tile_train_masks[c],
            r_batch=r_batch,
            chunk_tiles=chunk_tiles,
            max_iter=max_iter,
            grad_tol=grad_tol,
            step_tol=step_tol,
        )
        converged_folds[:, c] = ff.converged
        if not bool(np.all(ff.converged)):
            msg = f"Fold {c} null fit failed to converge (max grad={float(np.max(ff.grad_max))})"
            nonconv_details.append(msg)
            if raise_on_nonconvergence:
                raise RuntimeError(msg)
        fold_fits.append(ff)
        theta_fold[:, c, :] = ff.theta
        fisher_xx_fold[:, c, :, :] = ff.fisher_xx
    all_converged_per_draw = full_fit.converged & np.all(converged_folds, axis=1)

    # Block event counts per draw (R, B)
    block_k = np.zeros((n_draws, n_blocks), dtype=np.float64)
    for r in range(n_draws):
        block_k[r] = np.bincount(tile_block_idx, weights=K_tile_full[r], minlength=n_blocks)

    # Step 3 (Pass A): Exact per-draw Fisher cross-info I_zx (whole-DEV and per training fold)
    # plus within-tile SD of Z (weighted uniformly over tiles' candidates, matching within_set_sd)
    # and Model 3 Fisher matrices when enabled.
    I_zx_full = np.zeros((n_draws, n_freqs, p), dtype=np.float64)
    I_zx_fold = np.zeros((n_draws, n_folds, n_freqs, p), dtype=np.float64)
    ss_within_z = np.zeros(n_freqs, dtype=np.float64)
    dof_within_z = 0.0

    # Determine Model-3 dimension lazily on first chunk if include_model3=True
    p_pos = 0
    I_px_fold: np.ndarray | None = None
    I_pp_fold: np.ndarray | None = None
    I_px_val_fold: np.ndarray | None = None
    I_pp_val_fold: np.ndarray | None = None
    I_xx_val_fold = np.zeros((n_draws, n_folds, p, p), dtype=np.float64)

    rb = max(1, int(r_batch))

    for chunk in tile_source.iter_chunks(
        chunk_tiles=chunk_tiles,
        mask_radius=mr,
        include_pos_flank=include_model3,
    ):
        if chunk.X_chunk.shape[0] == 0:
            continue
        _require(chunk.Z_chunk is not None, f"TileSource did not provide Z_chunk for mask ±{mr}")
        X_c = chunk.X_chunk
        Z_c = chunk.Z_chunk
        Xp_c = chunk.X_pos_chunk if include_model3 else None
        tids = chunk.tile_indices
        sizes = chunk.tile_sizes
        starts = chunk.tile_starts
        c_to_lt = chunk.cand_to_local_tile
        n_t_c = tids.size

        if include_model3 and Xp_c is not None and p_pos == 0:
            p_pos = int(Xp_c.shape[1])
            I_px_fold = np.zeros((n_draws, n_folds, p_pos, p), dtype=np.float64)
            I_pp_fold = np.zeros((n_draws, n_folds, p_pos, p_pos), dtype=np.float64)
            I_px_val_fold = np.zeros((n_draws, n_folds, p_pos, p), dtype=np.float64)
            I_pp_val_fold = np.zeros((n_draws, n_folds, p_pos, p_pos), dtype=np.float64)

        # Within-tile unweighted SS for pooled within-tile SD
        z_tile_mean = np.add.reduceat(Z_c, starts, axis=0) / np.maximum(sizes[:, None].astype(np.float64), 1.0)
        zd = Z_c - z_tile_mean[c_to_lt]
        ss_within_z += np.sum(zd * zd, axis=0)
        dof_within_z += float(np.sum(np.maximum(sizes - 1, 0)))

        # Whole-DEV I_zx_full across batches of draws
        for b0 in range(0, n_draws, rb):
            b1 = min(n_draws, b0 + rb)
            k_c = K_tile_full[b0:b1, tids]  # (R_b, C)
            if np.any(k_c > 0.0):
                eta = X_c @ full_fit.theta[b0:b1].T
                mx = np.maximum.reduceat(eta, starts, axis=0)
                ex = np.exp(eta - mx[c_to_lt])
                sm = np.add.reduceat(ex, starts, axis=0)
                P = ex / sm[c_to_lt]
                W = P * k_c.T[c_to_lt]
                for loc_r in range(b1 - b0):
                    r = b0 + loc_r
                    k_j = k_c[loc_r]
                    if not np.any(k_j > 0.0):
                        continue
                    p_j = P[:, loc_r : loc_r + 1]
                    w_j = W[:, loc_r : loc_r + 1]
                    mu_x = np.add.reduceat(p_j * X_c, starts, axis=0)
                    mu_z = np.add.reduceat(p_j * Z_c, starts, axis=0)
                    I_zx_full[r] += (Z_c * w_j).T @ X_c - (mu_z * k_j[:, None]).T @ mu_x

            # Per-fold training & validation Fisher matrices
            for c in range(n_folds):
                tr_c = tile_train_masks[c, tids]
                va_c = tile_fold[tids] == c
                k_tr_c = np.where(tr_c[None, :], K_tile_full[b0:b1, tids], 0.0)
                k_va_c = np.where(va_c[None, :], K_tile_full[b0:b1, tids], 0.0)
                if not np.any(k_tr_c > 0.0) and not (include_model3 and np.any(k_va_c > 0.0)):
                    continue
                eta_f = X_c @ theta_fold[b0:b1, c, :].T
                mx_f = np.maximum.reduceat(eta_f, starts, axis=0)
                ex_f = np.exp(eta_f - mx_f[c_to_lt])
                sm_f = np.add.reduceat(ex_f, starts, axis=0)
                P_f = ex_f / sm_f[c_to_lt]

                for loc_r in range(b1 - b0):
                    r = b0 + loc_r
                    p_j = P_f[:, loc_r : loc_r + 1]
                    k_tr_j = k_tr_c[loc_r]
                    if np.any(k_tr_j > 0.0):
                        w_tr = p_j * k_tr_j[c_to_lt, None]
                        mu_x = np.add.reduceat(p_j * X_c, starts, axis=0)
                        mu_z = np.add.reduceat(p_j * Z_c, starts, axis=0)
                        I_zx_fold[r, c] += (Z_c * w_tr).T @ X_c - (mu_z * k_tr_j[:, None]).T @ mu_x
                        if include_model3 and Xp_c is not None and I_px_fold is not None and I_pp_fold is not None:
                            mu_p = np.add.reduceat(p_j * Xp_c, starts, axis=0)
                            I_px_fold[r, c] += (Xp_c * w_tr).T @ X_c - (mu_p * k_tr_j[:, None]).T @ mu_x
                            I_pp_fold[r, c] += (Xp_c * w_tr).T @ Xp_c - (mu_p * k_tr_j[:, None]).T @ mu_p

                    if include_model3 and Xp_c is not None and I_px_val_fold is not None and I_pp_val_fold is not None:
                        k_va_j = k_va_c[loc_r]
                        if np.any(k_va_j > 0.0):
                            w_va = p_j * k_va_j[c_to_lt, None]
                            mu_x = np.add.reduceat(p_j * X_c, starts, axis=0)
                            mu_p = np.add.reduceat(p_j * Xp_c, starts, axis=0)
                            I_xx_val_fold[r, c] += (X_c * w_va).T @ X_c - (mu_x * k_va_j[:, None]).T @ mu_x
                            I_px_val_fold[r, c] += (Xp_c * w_va).T @ X_c - (mu_p * k_va_j[:, None]).T @ mu_x
                            I_pp_val_fold[r, c] += (Xp_c * w_va).T @ Xp_c - (mu_p * k_va_j[:, None]).T @ mu_p

    sd_within = np.sqrt(np.maximum(ss_within_z / max(1.0, dof_within_z), 1e-18))

    # Build exact per-draw W-orthogonalization matrices P_full (R, 91, p) and P_fold (R, F, 91, p)
    l2_diag = np.diag(_resolve_l2_vec(p, l2_penalty))
    P_full = np.zeros((n_draws, n_freqs, p), dtype=np.float64)
    P_fold = np.zeros((n_draws, n_folds, n_freqs, p), dtype=np.float64)
    P_pos_fold = np.zeros((n_draws, n_folds, p_pos, p), dtype=np.float64) if p_pos > 0 else None
    I_pos_res_tr_fold = np.zeros((n_draws, n_folds, p_pos, p_pos), dtype=np.float64) if p_pos > 0 else None
    I_pos_res_va_fold = np.zeros((n_draws, n_folds, p_pos, p_pos), dtype=np.float64) if p_pos > 0 else None

    for r in range(n_draws):
        inv_full = _pinv_sym(full_fit.fisher_xx[r] + l2_diag)
        P_full[r] = I_zx_full[r] @ inv_full
        for c in range(n_folds):
            inv_c = _pinv_sym(fisher_xx_fold[r, c] + l2_diag)
            P_fold[r, c] = I_zx_fold[r, c] @ inv_c
            if p_pos > 0 and P_pos_fold is not None and I_px_fold is not None and I_pp_fold is not None:
                P_pc = I_px_fold[r, c] @ inv_c
                P_pos_fold[r, c] = P_pc
                res_tr = (
                    I_pp_fold[r, c]
                    - I_px_fold[r, c] @ P_pc.T
                    - P_pc @ I_px_fold[r, c].T
                    + P_pc @ fisher_xx_fold[r, c] @ P_pc.T
                )
                I_pos_res_tr_fold[r, c] = 0.5 * (res_tr + res_tr.T)
                if I_px_val_fold is not None and I_pp_val_fold is not None and I_pos_res_va_fold is not None:
                    res_va = (
                        I_pp_val_fold[r, c]
                        - I_px_val_fold[r, c] @ P_pc.T
                        - P_pc @ I_px_val_fold[r, c].T
                        + P_pc @ I_xx_val_fold[r, c] @ P_pc.T
                    )
                    I_pos_res_va_fold[r, c] = 0.5 * (res_va + res_va.T)

    # Step 4 (Pass B): Exact per-draw scores & cumulants for Col 1 (whole-DEV), LOPO, CV training
    # folds (beta_fold), CV validation blocks (Col 2 & Col 3), and Model 3.
    U_blk_full = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    V_blk_full = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    K3_blk_full = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    K4_blk_full = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    U_plant_full = np.zeros((n_draws, n_plants), dtype=np.float64)
    V_plant_full = np.zeros((n_draws, n_plants), dtype=np.float64)

    U_tr_fold = np.zeros((n_draws, n_folds, n_freqs), dtype=np.float64)
    V_tr_fold = np.zeros((n_draws, n_folds, n_freqs), dtype=np.float64)
    K3_tr_fold = np.zeros((n_draws, n_folds, n_freqs), dtype=np.float64)
    K4_tr_fold = np.zeros((n_draws, n_folds, n_freqs), dtype=np.float64)

    U_blk_cv = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    V_blk_cv = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    K3_blk_cv = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    K4_blk_cv = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)

    U_pos_tr_fold = np.zeros((n_draws, n_folds, p_pos), dtype=np.float64) if p_pos > 0 else None
    U_pos_va_fold = np.zeros((n_draws, n_folds, p_pos), dtype=np.float64) if p_pos > 0 else None
    # Per-fold-in-train Model-3 scores for leak-free inner CV ridge tuning
    U_pos_by_val_fold = np.zeros((n_draws, n_folds, n_folds, p_pos), dtype=np.float64) if p_pos > 0 else None
    I_pos_by_val_fold = np.zeros((n_draws, n_folds, n_folds, p_pos, p_pos), dtype=np.float64) if p_pos > 0 else None

    for chunk in tile_source.iter_chunks(
        chunk_tiles=chunk_tiles,
        mask_radius=mr,
        include_pos_flank=(p_pos > 0),
    ):
        if chunk.X_chunk.shape[0] == 0:
            continue
        X_c = chunk.X_chunk
        Z_c = chunk.Z_chunk
        _require(Z_c is not None, "Missing Z_chunk in Pass B")
        Xp_c = chunk.X_pos_chunk if p_pos > 0 else None
        tids = chunk.tile_indices
        starts = chunk.tile_starts
        c_to_lt = chunk.cand_to_local_tile
        blks_c = tile_block_idx[tids]
        folds_c = tile_fold[tids]

        # Pre-gather sparse event rows per draw in this chunk
        chunk_ev: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None] | None] = []
        for r, (offs, c_s, w_s, p_s) in enumerate(indexed_draws):
            r_list: list[np.ndarray] = []
            w_list: list[np.ndarray] = []
            lt_list: list[np.ndarray] = []
            p_list: list[np.ndarray] = []
            for loc_i, t in enumerate(tids.tolist()):
                a, b = int(offs[t]), int(offs[t + 1])
                if a < b:
                    r_list.append(starts[loc_i] + c_s[a:b])
                    w_list.append(w_s[a:b])
                    lt_list.append(np.full(b - a, loc_i, dtype=np.int64))
                    if p_s is not None:
                        p_list.append(p_s[a:b])
            if not r_list:
                chunk_ev.append(None)
            else:
                chunk_ev.append((
                    np.concatenate(r_list),
                    np.concatenate(w_list),
                    np.concatenate(lt_list),
                    np.concatenate(p_list) if p_list else None,
                ))

        for r in range(n_draws):
            k_full_r = K_tile_full[r, tids]
            ev_r = chunk_ev[r]
            has_full = bool(np.any(k_full_r > 0.0))

            # --- Whole-DEV (Col 1 + LOPO) ---
            if has_full:
                eta = X_c @ full_fit.theta[r]
                mx = np.maximum.reduceat(eta, starts)
                ex = np.exp(eta - mx[c_to_lt])
                sm = np.add.reduceat(ex, starts)
                p_r = ex / sm[c_to_lt]

                Zp = Z_c - X_c @ P_full[r].T  # (M_c, 91)
                mu_z = np.add.reduceat(p_r[:, None] * Zp, starts, axis=0)  # (C, 91)
                Zc = Zp - mu_z[c_to_lt]
                Zc2 = Zc * Zc
                v_t = np.add.reduceat(p_r[:, None] * Zc2, starts, axis=0)
                k3_t = np.add.reduceat(p_r[:, None] * (Zc2 * Zc), starts, axis=0)
                m4_t = np.add.reduceat(p_r[:, None] * (Zc2 * Zc2), starts, axis=0)
                k4_t = m4_t - 3.0 * (v_t * v_t)

                np.add.at(V_blk_full[r], blks_c, k_full_r[:, None] * v_t)
                np.add.at(K3_blk_full[r], blks_c, k_full_r[:, None] * k3_t)
                np.add.at(K4_blk_full[r], blks_c, k_full_r[:, None] * k4_t)

                if ev_r is not None:
                    ev_rows, ev_w, ev_lt, ev_pl = ev_r
                    ev_blks = blks_c[ev_lt]
                    u_ev = ev_w[:, None] * Zc[ev_rows]
                    np.add.at(U_blk_full[r], ev_blks, u_ev)
                    if ev_pl is not None:
                        np.add.at(U_plant_full[r], ev_pl, u_ev[:, f0_idx])
                        np.add.at(V_plant_full[r], ev_pl, ev_w * v_t[ev_lt, f0_idx])

            # --- 5-Fold Buffered CV (strictly fold-specific theta_fold[r, c] & P_fold[r, c]) ---
            if not has_full:
                continue
            for c in range(n_folds):
                tr_mask_c = tile_train_masks[c, tids]
                va_mask_c = folds_c == c
                k_tr_c = np.where(tr_mask_c, k_full_r, 0.0)
                k_va_c = np.where(va_mask_c, k_full_r, 0.0)
                has_tr = bool(np.any(k_tr_c > 0.0))
                has_va = bool(np.any(k_va_c > 0.0))
                if not (has_tr or has_va):
                    continue

                eta_f = X_c @ theta_fold[r, c]
                mx_f = np.maximum.reduceat(eta_f, starts)
                ex_f = np.exp(eta_f - mx_f[c_to_lt])
                sm_f = np.add.reduceat(ex_f, starts)
                p_f = ex_f / sm_f[c_to_lt]

                Zp_f = Z_c - X_c @ P_fold[r, c].T
                mu_zf = np.add.reduceat(p_f[:, None] * Zp_f, starts, axis=0)
                Zc_f = Zp_f - mu_zf[c_to_lt]
                Zc2_f = Zc_f * Zc_f
                v_tf = np.add.reduceat(p_f[:, None] * Zc2_f, starts, axis=0)
                k3_tf = np.add.reduceat(p_f[:, None] * (Zc2_f * Zc_f), starts, axis=0)
                m4_tf = np.add.reduceat(p_f[:, None] * (Zc2_f * Zc2_f), starts, axis=0)
                k4_tf = m4_tf - 3.0 * (v_tf * v_tf)

                if has_tr:
                    V_tr_fold[r, c] += k_tr_c @ v_tf
                    K3_tr_fold[r, c] += k_tr_c @ k3_tf
                    K4_tr_fold[r, c] += k_tr_c @ k4_tf

                if has_va:
                    va_loc = np.flatnonzero(va_mask_c)
                    va_blks = blks_c[va_loc]
                    kv_sub = k_va_c[va_loc]
                    np.add.at(V_blk_cv[r], va_blks, kv_sub[:, None] * v_tf[va_loc])
                    np.add.at(K3_blk_cv[r], va_blks, kv_sub[:, None] * k3_tf[va_loc])
                    np.add.at(K4_blk_cv[r], va_blks, kv_sub[:, None] * k4_tf[va_loc])

                if ev_r is not None:
                    ev_rows, ev_w, ev_lt, _ = ev_r
                    in_tr_ev = tr_mask_c[ev_lt]
                    if has_tr and np.any(in_tr_ev):
                        U_tr_fold[r, c] += ev_w[in_tr_ev] @ Zc_f[ev_rows[in_tr_ev]]
                    in_va_ev = va_mask_c[ev_lt]
                    if has_va and np.any(in_va_ev):
                        va_ev_blks = blks_c[ev_lt[in_va_ev]]
                        np.add.at(U_blk_cv[r], va_ev_blks, ev_w[in_va_ev, None] * Zc_f[ev_rows[in_va_ev]])

                # Model 3 orthogonalized scores for fold c (and inner-fold split j != c for ridge tuning)
                if p_pos > 0 and Xp_c is not None and P_pos_fold is not None and U_pos_tr_fold is not None and U_pos_va_fold is not None:
                    Xpp = Xp_c - X_c @ P_pos_fold[r, c].T
                    mu_pp = np.add.reduceat(p_f[:, None] * Xpp, starts, axis=0)
                    Xpc = Xpp - mu_pp[c_to_lt]
                    if ev_r is not None:
                        ev_rows, ev_w, ev_lt, _ = ev_r
                        in_tr_ev = tr_mask_c[ev_lt]
                        if has_tr and np.any(in_tr_ev):
                            U_pos_tr_fold[r, c] += ev_w[in_tr_ev] @ Xpc[ev_rows[in_tr_ev]]
                            if U_pos_by_val_fold is not None:
                                tr_ev_f = folds_c[ev_lt[in_tr_ev]]
                                for j_f in range(n_folds):
                                    if j_f == c:
                                        continue
                                    m_j = tr_ev_f == j_f
                                    if np.any(m_j):
                                        U_pos_by_val_fold[r, c, j_f] += ev_w[in_tr_ev][m_j] @ Xpc[ev_rows[in_tr_ev][m_j]]
                        in_va_ev = va_mask_c[ev_lt]
                        if has_va and np.any(in_va_ev):
                            U_pos_va_fold[r, c] += ev_w[in_va_ev] @ Xpc[ev_rows[in_va_ev]]
                    if has_tr and I_pos_by_val_fold is not None:
                        for j_f in range(n_folds):
                            if j_f == c:
                                continue
                            k_j_sub = np.where(tr_mask_c & (folds_c == j_f), k_full_r, 0.0)
                            if np.any(k_j_sub > 0.0):
                                w_jf = p_f * k_j_sub[c_to_lt]
                                I_pos_by_val_fold[r, c, j_f] += (Xpc * w_jf[:, None]).T @ Xpc

    # Step 5: Solve exact training-fold 1-D MLE beta_fold (R, 5, 91) strictly from training folds!
    beta_fold = _solve_1d_cumulant_mle(U_tr_fold, V_tr_fold, K3_tr_fold, K4_tr_fold)

    # Evaluate OOF Delta_LL per block (R, B, 91) via 4th-order cumulant expansion at draw's own fitted null
    oof_dll_blk = np.zeros((n_draws, n_blocks, n_freqs), dtype=np.float64)
    for c in range(n_folds):
        vb = np.flatnonzero(val_masks[c])
        if vb.size == 0:
            continue
        bf = beta_fold[:, c, :][:, None, :]
        bf2 = bf * bf
        bf3 = bf2 * bf
        bf4 = bf2 * bf2
        oof_dll_blk[:, vb, :] = (
            bf * U_blk_cv[:, vb, :]
            - 0.5 * bf2 * V_blk_cv[:, vb, :]
            - (1.0 / 6.0) * bf3 * K3_blk_cv[:, vb, :]
            - (1.0 / 24.0) * bf4 * K4_blk_cv[:, vb, :]
        )

    # Optional exact logsumexp OOF Delta_LL replacement on f0 (or all 91 freqs)
    if exact_oof_f0 or exact_oof_all_freqs:
        oof_exact = np.zeros((n_draws, n_blocks, n_freqs if exact_oof_all_freqs else 1), dtype=np.float64)
        for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles, mask_radius=mr):
            if chunk.X_chunk.shape[0] == 0:
                continue
            X_c = chunk.X_chunk
            Z_c = chunk.Z_chunk
            _require(Z_c is not None, "Missing Z_chunk in exact OOF pass")
            tids = chunk.tile_indices
            starts = chunk.tile_starts
            c_to_lt = chunk.cand_to_local_tile
            blks_c = tile_block_idx[tids]
            folds_c = tile_fold[tids]

            for r, (offs, c_s, w_s, _) in enumerate(indexed_draws):
                k_r = K_tile_full[r, tids]
                if not np.any(k_r > 0.0):
                    continue
                for c in range(n_folds):
                    va_mask_c = folds_c == c
                    if not np.any(k_r[va_mask_c] > 0.0):
                        continue
                    eta1 = X_c @ theta_fold[r, c]
                    mx1 = np.maximum.reduceat(eta1, starts)
                    lse1 = mx1 + np.log(np.add.reduceat(np.exp(eta1 - mx1[c_to_lt]), starts))

                    va_loc = np.flatnonzero(va_mask_c)
                    va_blks = blks_c[va_loc]
                    k_va = k_r[va_loc]

                    if exact_oof_all_freqs:
                        Zp = Z_c - X_c @ P_fold[r, c].T
                        bf_c = beta_fold[r, c]  # (91,)
                        eta2 = eta1[:, None] + Zp * bf_c[None, :]
                        mx2 = np.maximum.reduceat(eta2, starts, axis=0)
                        lse2 = mx2 + np.log(np.add.reduceat(np.exp(eta2 - mx2[c_to_lt]), starts, axis=0))
                        # Subtract k_t * (lse2 - lse1)
                        np.add.at(oof_exact[r], va_blks, -k_va[:, None] * (lse2[va_loc] - lse1[va_loc, None]))
                        for loc_i in va_loc.tolist():
                            t = int(tids[loc_i])
                            a, b = int(offs[t]), int(offs[t + 1])
                            if a < b:
                                rows_t = starts[loc_i] + c_s[a:b]
                                oof_exact[r, int(blks_c[loc_i])] += (w_s[a:b] @ Zp[rows_t]) * bf_c
                    else:
                        zp0 = Z_c[:, f0_idx] - X_c @ P_fold[r, c, f0_idx]
                        bf0 = float(beta_fold[r, c, f0_idx])
                        eta2 = eta1 + bf0 * zp0
                        mx2 = np.maximum.reduceat(eta2, starts)
                        lse2 = mx2 + np.log(np.add.reduceat(np.exp(eta2 - mx2[c_to_lt]), starts))
                        np.add.at(oof_exact[r, :, 0], va_blks, -k_va * (lse2[va_loc] - lse1[va_loc]))
                        for loc_i in va_loc.tolist():
                            t = int(tids[loc_i])
                            a, b = int(offs[t]), int(offs[t + 1])
                            if a < b:
                                rows_t = starts[loc_i] + c_s[a:b]
                                oof_exact[r, int(blks_c[loc_i]), 0] += float(np.dot(w_s[a:b], zp0[rows_t])) * bf0

        if exact_oof_all_freqs:
            oof_dll_blk = oof_exact
        else:
            oof_dll_blk[:, :, f0_idx] = oof_exact[:, :, 0]

    return {
        "mask_radius": mr,
        "full_fit": full_fit,
        "theta_fold": theta_fold,
        "converged_full": full_fit.converged,
        "converged_folds": converged_folds,
        "all_converged": all_converged_per_draw,
        "numerical_failure": bool(not np.all(all_converged_per_draw)),
        "nonconvergence_details": nonconv_details,
        "P_full": P_full,
        "P_fold": P_fold,
        "sd_within": sd_within,
        "block_k": block_k,
        "U_blk_full": U_blk_full,
        "V_blk_full": V_blk_full,
        "K3_blk_full": K3_blk_full,
        "K4_blk_full": K4_blk_full,
        "U_plant_full": U_plant_full,
        "V_plant_full": V_plant_full,
        "beta_fold": beta_fold,
        "oof_dll_blk": oof_dll_blk,
        "model3_inputs": (
            None
            if p_pos == 0
            else {
                "p_pos": p_pos,
                "U_pos_tr_fold": U_pos_tr_fold,
                "U_pos_va_fold": U_pos_va_fold,
                "I_pos_res_tr_fold": I_pos_res_tr_fold,
                "I_pos_res_va_fold": I_pos_res_va_fold,
                "U_pos_by_val_fold": U_pos_by_val_fold,
                "I_pos_by_val_fold": I_pos_by_val_fold,
            }
        ),
    }


# ---------------------------------------------------------------------------
# 7. Dedicated Recovery-Rate-Corrected Border-Recovery Gate (`Steer 180 & 183`)
# ---------------------------------------------------------------------------
def _fit_multinomial_with_block_influence(
    tile_source: StackedTileSource | PackedTileSource,
    draw_events: SparseDrawEvents,
    z_f0_per_chunk_source: Sequence[np.ndarray] | None,
    *,
    mask_radius: int = PRIMARY_MASK_RADIUS,
    f0_idx: int = 44,
    n_blocks: int,
    l2_nuisance: float = NUISANCE_L2_STABILIZER,
    chunk_tiles: int = 300,
    max_iter: int = DEFAULT_NEWTON_MAX_ITER,
    grad_tol: float = DEFAULT_NEWTON_GRAD_TOL,
    step_tol: float = DEFAULT_NEWTON_STEP_TOL,
) -> dict[str, Any]:
    """Fit exact `[X_order4, z_f0]` conditional-multinomial MLE + `100-kb` block influence vector.

    Uses `l2 = [l2_nuisance] * p + [0.0]`, matching `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`
    to `< 1e-9`. Uses scale-aware gradient + step convergence (`max_grad <= 1e-8` OR
    `||step||_inf <= 1e-10` with relative gradient check) so `0/40` convergence failures
    occur even at `2x` real stratum sizes. Returns `beta_f0`, `se_block`, `psi_block`
    (`(n_blocks,)` block influence contribution for exact joint covariance across strata),
    `n_events`, `n_blocks_active`, and explicit `converged` flag.
    """
    n_tiles = tile_source.n_tiles
    p = tile_source.n_nuis
    p_tot = p + 1
    tile_block_idx = tile_source.tile_block_idx
    offs, c_s, w_s, _ = _index_sparse_draws_by_tile([draw_events], n_tiles)[0]

    K_tile = np.zeros(n_tiles, dtype=np.float64)
    for t in range(n_tiles):
        a, b = int(offs[t]), int(offs[t + 1])
        if a < b:
            K_tile[t] = float(np.sum(w_s[a:b]))
    n_events = float(np.sum(K_tile))
    if n_events < 10.0:
        return {
            "converged": False,
            "n_events": n_events,
            "n_blocks_active": 0,
            "beta_f0": float("nan"),
            "se_block": float("nan"),
            "z_block": 0.0,
            "p_block": 1.0,
            "psi_block": np.zeros(n_blocks, dtype=np.float64),
            "active_block_mask": np.zeros(n_blocks, dtype=bool),
            "grad_max": float("inf"),
        }

    # Precompute sufficient stat S_tot = sum_t [X_t, z_t]^T y_t once
    S_tot = np.zeros(p_tot, dtype=np.float64)
    active_tiles = K_tile > 0.0

    def _iter_xz_chunks() -> Iterator[tuple[TileChunk, np.ndarray]]:
        if z_f0_per_chunk_source is not None:
            for ch_i, chunk in enumerate(tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=active_tiles)):
                yield chunk, z_f0_per_chunk_source[ch_i]
        else:
            for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=active_tiles, mask_radius=mask_radius):
                _require(chunk.Z_chunk is not None, f"Missing Z_chunk for mask ±{mask_radius}")
                yield chunk, chunk.Z_chunk[:, f0_idx]

    for chunk, z_c in _iter_xz_chunks():
        if chunk.X_chunk.shape[0] == 0:
            continue
        tids = chunk.tile_indices
        starts = chunk.tile_starts
        for loc_i, t in enumerate(tids.tolist()):
            a, b = int(offs[t]), int(offs[t + 1])
            if a < b:
                rows_t = starts[loc_i] + c_s[a:b]
                wt = w_s[a:b]
                S_tot[:p] += wt @ chunk.X_chunk[rows_t]
                S_tot[p] += float(np.dot(wt, z_c[rows_t]))

    l2_vec = np.full(p_tot, float(l2_nuisance), dtype=np.float64)
    l2_vec[p] = 0.0
    diag_l2 = np.diag(l2_vec)
    theta = np.zeros(p_tot, dtype=np.float64)

    def _obj_grad_hess(th: np.ndarray, need_hess: bool) -> tuple[float, np.ndarray, np.ndarray | None]:
        ll_lse = 0.0
        g_exp = np.zeros(p_tot, dtype=np.float64)
        H = np.zeros((p_tot, p_tot), dtype=np.float64) if need_hess else None
        for chunk, z_c in _iter_xz_chunks():
            if chunk.X_chunk.shape[0] == 0:
                continue
            X_aug = np.column_stack([chunk.X_chunk, z_c])
            starts = chunk.tile_starts
            c_to_lt = chunk.cand_to_local_tile
            k_c = K_tile[chunk.tile_indices]
            eta = X_aug @ th
            mx = np.maximum.reduceat(eta, starts)
            ex = np.exp(eta - mx[c_to_lt])
            sm = np.add.reduceat(ex, starts)
            lse = mx + np.log(sm)
            ll_lse += float(np.dot(k_c, lse))
            if need_hess and H is not None:
                p_vec = ex / sm[c_to_lt]
                w_vec = p_vec * k_c[c_to_lt]
                g_exp += w_vec @ X_aug
                mu = np.add.reduceat(p_vec[:, None] * X_aug, starts, axis=0)
                H_c = (X_aug * w_vec[:, None]).T @ X_aug - (mu * k_c[:, None]).T @ mu
                H += 0.5 * (H_c + H_c.T)
        unpen_ll = float(np.dot(th, S_tot)) - ll_lse
        pen_ll = unpen_ll - 0.5 * float(np.dot(l2_vec, th * th))
        grad = S_tot - g_exp - l2_vec * th
        return pen_ll, grad, H

    converged = False
    grad_max = float("inf")
    step_inf = float("inf")
    H_fin = np.eye(p_tot, dtype=np.float64)
    grad_scale = max(1.0, float(n_events))
    for _it in range(max_iter + 1):
        pen_ll, grad, H = _obj_grad_hess(theta, need_hess=True)
        _require(H is not None, "Missing Hessian")
        grad_max = float(np.max(np.abs(grad)))
        H_fin = H + diag_l2
        step = _equilibrated_spd_solve(H_fin, grad)
        step_inf = float(np.max(np.abs(step)))
        rel_grad = grad_max / grad_scale
        is_finite = bool(math.isfinite(pen_ll) and np.all(np.isfinite(grad)) and np.all(np.isfinite(step)))
        if is_finite and (
            (grad_max <= grad_tol and step_inf <= max(step_tol, 1e-9))
            or (step_inf <= step_tol and rel_grad <= max(grad_tol * 1e-2, 1e-10))
        ):
            converged = True
            break
        if _it == max_iter:
            break
        directional = float(np.dot(grad, step))
        qnorm = math.sqrt(max(0.0, directional))
        if qnorm > 50.0:
            scale_q = 50.0 / qnorm
            step = step * scale_q
            directional = directional * scale_q
        ll_tol = 1e-12 * max(1.0, abs(pen_ll))
        alpha = 1.0
        accepted = False
        for _ls in range(25):
            th_try = theta + alpha * step
            ll_try, _, _ = _obj_grad_hess(th_try, need_hess=False)
            if math.isfinite(ll_try) and ll_try >= pen_ll + 1e-4 * alpha * max(0.0, directional) - ll_tol:
                theta = th_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    # Exact 100-kb block score & influence vector psi_b = (H_fin^-1 @ U_b)[-1]
    U_blk = np.zeros((n_blocks, p_tot), dtype=np.float64)
    blk_k = np.bincount(tile_block_idx, weights=K_tile, minlength=n_blocks)
    act_blk = blk_k > 0.0
    for chunk, z_c in _iter_xz_chunks():
        if chunk.X_chunk.shape[0] == 0:
            continue
        X_aug = np.column_stack([chunk.X_chunk, z_c])
        tids = chunk.tile_indices
        starts = chunk.tile_starts
        c_to_lt = chunk.cand_to_local_tile
        blks_c = tile_block_idx[tids]
        k_c = K_tile[tids]
        eta = X_aug @ theta
        mx = np.maximum.reduceat(eta, starts)
        ex = np.exp(eta - mx[c_to_lt])
        sm = np.add.reduceat(ex, starts)
        p_vec = ex / sm[c_to_lt]
        mu = np.add.reduceat(p_vec[:, None] * X_aug, starts, axis=0)  # (C, p_tot)
        np.add.at(U_blk, blks_c, -k_c[:, None] * mu)
        for loc_i, t in enumerate(tids.tolist()):
            a, b = int(offs[t]), int(offs[t + 1])
            if a < b:
                rows_t = starts[loc_i] + c_s[a:b]
                U_blk[int(blks_c[loc_i])] += w_s[a:b] @ X_aug[rows_t]

    H_inv = _pinv_sym(H_fin)
    psi_all = U_blk @ H_inv[:, p]  # (n_blocks,) influence of each block on beta_f0
    n_act = int(np.sum(act_blk))
    if n_act >= 2:
        psi_a = psi_all[act_blk]
        psi_c = psi_a - float(np.mean(psi_a))
        var_b = (float(n_act) / float(n_act - 1)) * float(np.dot(psi_c, psi_c))
        se_b = math.sqrt(max(var_b, 1e-18))
    else:
        se_b = math.sqrt(max(float(H_inv[p, p]), 1e-18))

    beta_f0 = float(theta[p])
    z_blk = beta_f0 / se_b
    p_blk = float(2.0 * norm.sf(abs(z_blk)))
    return {
        "converged": converged,
        "grad_max": grad_max,
        "n_events": n_events,
        "n_blocks_active": n_act,
        "beta_f0": beta_f0,
        "se_block": se_b,
        "z_block": z_blk,
        "p_block": p_blk,
        "psi_block": psi_all,
        "active_block_mask": act_blk,
        "theta_full": theta,
    }


def _fit_within_detected_concordance_logistic(
    X_det: np.ndarray,
    z_det: np.ndarray,
    y_conc: np.ndarray,
    w_det: np.ndarray,
    blk_det: np.ndarray,
    *,
    n_blocks: int,
    l2_nuisance: float = NUISANCE_L2_STABILIZER,
    max_iter: int = DEFAULT_NEWTON_MAX_ITER,
    grad_tol: float = DEFAULT_NEWTON_GRAD_TOL,
    step_tol: float = DEFAULT_NEWTON_STEP_TOL,
) -> dict[str, Any]:
    """Fit `P(concordant | detected)` logistic regression `[1, X_order4, z_f0]` with 100-kb block SE."""
    n = int(y_conc.size)
    if n < 20 or float(np.sum(y_conc > 0.5)) < 5.0 or float(np.sum(y_conc < 0.5)) < 5.0:
        return {
            "converged": False,
            "n_detected": n,
            "n_concordant": int(np.sum(y_conc > 0.5)),
            "delta_conc_given_det": 0.0,
            "se_block": float("nan"),
            "z_block": 0.0,
            "p_block": 1.0,
            "grad_max": float("inf"),
        }

    p = X_det.shape[1]
    A = np.column_stack([np.ones(n, dtype=np.float64), X_det, z_det])  # (n, p + 2)
    p_tot = p + 2
    l2_vec = np.zeros(p_tot, dtype=np.float64)
    l2_vec[1 : 1 + p] = float(l2_nuisance)
    diag_l2 = np.diag(l2_vec)

    # Initialize intercept at log-odds of empirical concordance rate
    p_bar = np.clip(float(np.dot(w_det, y_conc)) / max(float(np.sum(w_det)), 1e-12), 1e-4, 1.0 - 1e-4)
    theta = np.zeros(p_tot, dtype=np.float64)
    theta[0] = math.log(p_bar / (1.0 - p_bar))

    def _obj_grad_hess(th: np.ndarray, need_hess: bool) -> tuple[float, np.ndarray, np.ndarray | None]:
        eta = A @ th
        # Stable log-likelihood: sum w * (y * eta - log(1 + exp(eta)))
        softplus = np.logaddexp(0.0, eta)
        ll = float(np.dot(w_det, y_conc * eta - softplus))
        pen_ll = ll - 0.5 * float(np.dot(l2_vec, th * th))
        prob = expit(eta)
        res = w_det * (y_conc - prob)
        grad = A.T @ res - l2_vec * th
        if not need_hess:
            return pen_ll, grad, None
        wt_h = w_det * prob * (1.0 - prob)
        H = (A * wt_h[:, None]).T @ A
        H = 0.5 * (H + H.T) + diag_l2
        return pen_ll, grad, H

    converged = False
    grad_max = float("inf")
    step_inf = float("inf")
    H_fin = np.eye(p_tot, dtype=np.float64)
    grad_scale = max(1.0, float(np.sum(w_det)))
    for _it in range(max_iter + 1):
        pen_ll, grad, H = _obj_grad_hess(theta, need_hess=True)
        _require(H is not None, "Missing Hessian in logistic fit")
        grad_max = float(np.max(np.abs(grad)))
        H_fin = H
        step = _equilibrated_spd_solve(H_fin, grad)
        step_inf = float(np.max(np.abs(step)))
        rel_grad = grad_max / grad_scale
        is_finite = bool(math.isfinite(pen_ll) and np.all(np.isfinite(grad)) and np.all(np.isfinite(step)))
        if is_finite and (
            (grad_max <= grad_tol and step_inf <= max(step_tol, 1e-9))
            or (step_inf <= step_tol and rel_grad <= max(grad_tol * 1e-2, 1e-10))
        ):
            converged = True
            break
        if _it == max_iter:
            break
        directional = float(np.dot(grad, step))
        qnorm = math.sqrt(max(0.0, directional))
        if qnorm > 50.0:
            scale_q = 50.0 / qnorm
            step = step * scale_q
            directional = directional * scale_q
        ll_tol = 1e-12 * max(1.0, abs(pen_ll))
        alpha = 1.0
        accepted = False
        for _ls in range(25):
            th_try = theta + alpha * step
            ll_try, _, _ = _obj_grad_hess(th_try, need_hess=False)
            if math.isfinite(ll_try) and ll_try >= pen_ll + 1e-4 * alpha * max(0.0, directional) - ll_tol:
                theta = th_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    prob_fin = expit(A @ theta)
    res_fin = w_det * (y_conc - prob_fin)
    U_blk = np.zeros((n_blocks, p_tot), dtype=np.float64)
    np.add.at(U_blk, blk_det, res_fin[:, None] * A)
    act_blk = np.bincount(blk_det, weights=w_det, minlength=n_blocks) > 0.0
    n_act = int(np.sum(act_blk))

    H_inv = _pinv_sym(H_fin)
    if n_act >= 2:
        U_a = U_blk[act_blk]
        U_c = U_a - np.mean(U_a, axis=0, keepdims=True)
        meat = (float(n_act) / float(n_act - 1)) * (U_c.T @ U_c)
        cov = H_inv @ meat @ H_inv
        se_b = math.sqrt(max(float(cov[-1, -1]), 1e-18))
    else:
        se_b = math.sqrt(max(float(H_inv[-1, -1]), 1e-18))

    delta = float(theta[-1])
    z_blk = delta / se_b
    p_blk = float(2.0 * norm.sf(abs(z_blk)))
    return {
        "converged": converged,
        "grad_max": grad_max,
        "n_detected": n,
        "n_concordant": int(np.sum(y_conc > 0.5)),
        "n_blocks_active": n_act,
        "delta_conc_given_det": delta,
        "se_block": se_b,
        "z_block": z_blk,
        "p_block": p_blk,
    }


def evaluate_border_uneven_recovery_grid(
    *,
    beta_single_avg: float,
    beta_C: float,
    q_hat: float,
    sd_within_f0: float,
    qc_grid: Sequence[float] = BORDER_GATE_UNEVEN_QC_GRID,
    explained_frac_limit: float = BORDER_GATE_EXPLAINED_FRAC_LIMIT,
) -> dict[str, Any]:
    """Evaluate Pass 41 Ruling A (Steer 194) uneven-recovery artefact share across a committed `qC` grid.

    Under exact empirical stratum conservation `q_hat = 2*N_C / (2*N_C + N_L + N_R)`:
      - `qL(qC) = q_hat * (1 - qC) / (1 - q_hat)` for `qC >= q_hat`
      - `multiplier = 2 * (1 - qC) / (1 - 2*qC + 2*qL)`
      - `artefact_share_uneven = multiplier * (beta_C - beta_single_avg) / beta_C`
      - `beta_corr_uneven = beta_C - multiplier * (beta_C - beta_single_avg)`
      - `or_corr_uneven = exp(beta_corr_uneven * sd_within_f0)`
    """
    delta_art = float(beta_C) - float(beta_single_avg)
    grid_rows: list[dict[str, Any]] = []
    max_share = -float("inf")
    any_nan = False
    worst_or_corr = float("nan")

    for q_c_raw in qc_grid:
        q_c_req = float(q_c_raw)
        if not (0.0 < q_c_req < 1.0):
            raise ValueError(f"uneven_qc_grid values must lie strictly in (0, 1), got {q_c_req}")
        clamped = bool(q_c_req < q_hat)
        q_c_eff = float(max(q_c_req, q_hat))
        q_l = float(q_hat * (1.0 - q_c_eff) / max(1.0 - q_hat, 1e-12))
        denom = float(1.0 - 2.0 * q_c_eff + 2.0 * q_l)
        if denom <= 1e-9:
            identifiable = False
            mult = float("inf")
            share = float("inf")
            beta_corr_u = float("nan")
            or_corr_u = float("nan")
            passes_lim = False
        else:
            identifiable = True
            mult = float((2.0 * (1.0 - q_c_eff)) / denom)
            if math.isfinite(beta_C) and abs(beta_C) > 1e-12 and math.isfinite(delta_art):
                share = float((mult * delta_art) / beta_C)
                beta_corr_u = float(beta_C - mult * delta_art)
                or_corr_u = float(math.exp(beta_corr_u * sd_within_f0)) if math.isfinite(beta_corr_u) else float("nan")
                passes_lim = bool(math.isfinite(share) and (share < explained_frac_limit))
            else:
                share = float("nan")
                beta_corr_u = float("nan")
                or_corr_u = float("nan")
                passes_lim = False

        if math.isnan(share):
            any_nan = True
        elif share > max_share:
            max_share = share
            worst_or_corr = or_corr_u

        grid_rows.append({
            "qC": q_c_req,
            "qC_effective": q_c_eff,
            "clamped_to_q_hat": clamped,
            "qL": q_l,
            "denom": denom,
            "identifiable": identifiable,
            "multiplier": mult,
            "artefact_share_uneven": share,
            "beta_corr_uneven": beta_corr_u,
            "or_corr_uneven": or_corr_u,
            "passes_limit": passes_lim,
        })

    if not grid_rows:
        return {
            "qc_grid": [],
            "uneven_recovery_grid": [],
            "max_artefact_share_uneven": float("nan"),
            "or_corr_uneven_at_max_share": float("nan"),
            "uneven_recovery_all_below_limit": True,
        }
    return {
        "qc_grid": [float(v) for v in qc_grid],
        "uneven_recovery_grid": grid_rows,
        "max_artefact_share_uneven": float("nan") if any_nan else float(max_share),
        "or_corr_uneven_at_max_share": float("nan") if any_nan else float(worst_or_corr),
        "uneven_recovery_all_below_limit": bool(all(r["passes_limit"] for r in grid_rows)),
    }


def _border_status_meaning(border_status: str) -> str:
    """Human-readable status description (Steers 194 & 196)."""
    if border_status == "PASS_BORDER":
        return (
            "consistent single-border and concordant effects with artefact share < 50% "
            "across equal and committed uneven-recovery range; "
            + BORDER_GATE_SHARED_BIAS_CAVEAT
        )
    if border_status == "FAIL_BORDER_ARTEFACT":
        return BORDER_GATE_FAIL_ARTEFACT_MEANING
    if border_status == "AMBIGUOUS_BORDER_UNEVEN_RECOVERY":
        return (
            "passes equal-recovery checks, but artefact share reaches >= 50% at one or more "
            "points of the committed uneven-recovery range (Pass 41 Ruling A / Steer 194)"
        )
    if border_status == "AMBIGUOUS_BORDER_NOISE":
        return (
            "single-border estimates are too noisy or attenuated without a significant "
            "concordance tilt to separate signal from artefact"
        )
    return "non-converged or non-finite border stratum fit (NUMERICAL_FAILURE)"


def classify_border_recovery_from_fits(
    *,
    beta_L: float,
    se_L: float,
    p_L: float,
    n_L: float,
    n_blocks_L: int,
    conv_L: bool,
    psi_L: np.ndarray,
    active_L: np.ndarray,
    beta_R: float,
    se_R: float,
    p_R: float,
    n_R: float,
    n_blocks_R: int,
    conv_R: bool,
    psi_R: np.ndarray,
    active_R: np.ndarray,
    beta_C: float,
    se_C: float,
    p_C: float,
    n_C: float,
    n_blocks_C: int,
    conv_C: bool,
    psi_C: np.ndarray,
    active_C: np.ndarray,
    log_delta: float,
    log_se: float,
    log_z: float,
    log_p: float,
    log_conv: bool,
    sd_within_f0: float,
    alpha: float = ALPHA_TWO_SIDED,
    explained_frac_limit: float = BORDER_GATE_EXPLAINED_FRAC_LIMIT,
    uneven_qc_grid: Sequence[float] | None = BORDER_GATE_UNEVEN_QC_GRID,
    theta_L: np.ndarray | None = None,
    theta_R: np.ndarray | None = None,
    theta_C: np.ndarray | None = None,
    log_n_detected: int = 0,
    log_n_concordant: int = 0,
    log_n_blocks_active: int = 0,
    return_evidence_arrays: bool = False,
) -> dict[str, Any]:
    """Pure border-gate classification & Ruling-A uneven-recovery evaluation from fitted stratum outputs.

    Used identically by live `evaluate_border_recovery_gate` AND `recompute_border_gate_from_evidence_npz`
    so `.npz`-recomputed border gates are bit-identical to live runs (Steer 192).
    """
    psi_L_arr = np.asarray(psi_L, dtype=np.float64)
    psi_R_arr = np.asarray(psi_R, dtype=np.float64)
    psi_C_arr = np.asarray(psi_C, dtype=np.float64)
    act_L_arr = np.asarray(active_L, dtype=bool)
    act_R_arr = np.asarray(active_R, dtype=bool)
    act_C_arr = np.asarray(active_C, dtype=bool)

    q_denom = 2.0 * n_C + n_L + n_R
    q_hat_raw = (2.0 * n_C) / max(q_denom, 1e-12) if q_denom > 0.0 else 0.5
    q_lo, q_hi = BORDER_GATE_Q_CLAMP
    q_hat = float(min(max(q_hat_raw, q_lo), q_hi))
    q_hat_clamped = bool(q_hat != q_hat_raw)

    # Paired 100-kb block-clustered sandwich variance for (beta_L - beta_R)
    act_lr = act_L_arr | act_R_arr
    n_act_lr = int(np.sum(act_lr))
    diff_LR = beta_L - beta_R
    if n_act_lr >= 2 and math.isfinite(diff_LR):
        psi_diff = psi_L_arr[act_lr] - psi_R_arr[act_lr]
        psi_diff_c = psi_diff - float(np.mean(psi_diff))
        var_lr = (float(n_act_lr) / float(n_act_lr - 1)) * float(np.dot(psi_diff_c, psi_diff_c))
        se_lr = math.sqrt(max(var_lr, 1e-18))
        z_lr = diff_LR / se_lr
        p_lr = float(2.0 * norm.sf(abs(z_lr)))
    else:
        se_lr = float("nan")
        z_lr = 0.0
        p_lr = 1.0

    # Recovery-corrected biological log-OR and exact joint 100-kb block-clustered SE & 95% CI
    beta_single_avg = 0.5 * (beta_L + beta_R)
    delta_art = beta_C - beta_single_avg
    beta_corr = 2.0 * (1.0 - q_hat) * beta_single_avg - (1.0 - 2.0 * q_hat) * beta_C

    act_all = act_L_arr | act_R_arr | act_C_arr
    n_act_all = int(np.sum(act_all))
    if n_act_all >= 2 and math.isfinite(beta_corr):
        psi_corr = (
            (1.0 - q_hat) * psi_L_arr[act_all]
            + (1.0 - q_hat) * psi_R_arr[act_all]
            - (1.0 - 2.0 * q_hat) * psi_C_arr[act_all]
        )
        psi_corr_c = psi_corr - float(np.mean(psi_corr))
        var_corr = (float(n_act_all) / float(n_act_all - 1)) * float(np.dot(psi_corr_c, psi_corr_c))
        se_corr = math.sqrt(max(var_corr, 1e-18))
        z_corr = beta_corr / se_corr
        p_corr = float(2.0 * norm.sf(abs(z_corr)))
        ci95_corr = (beta_corr - Z_CI95 * se_corr, beta_corr + Z_CI95 * se_corr)
    else:
        se_corr = float("nan")
        z_corr = 0.0
        p_corr = 1.0
        ci95_corr = (float("nan"), float("nan"))

    # --- Steer 180 + Pass 41 Ruling A (Steer 194) 5-State Classification ---
    strata_ok = bool(
        conv_L
        and conv_R
        and conv_C
        and log_conv
        and math.isfinite(beta_L)
        and math.isfinite(beta_R)
        and math.isfinite(beta_C)
        and math.isfinite(se_lr)
        and math.isfinite(se_corr)
        and math.isfinite(float(log_p))
    )

    sign_C = 1 if (math.isfinite(beta_C) and beta_C > 0.0) else (-1 if (math.isfinite(beta_C) and beta_C < 0.0) else 0)
    sign_L = 1 if (math.isfinite(beta_L) and beta_L > 0.0) else (-1 if (math.isfinite(beta_L) and beta_L < 0.0) else 0)
    sign_R = 1 if (math.isfinite(beta_R) and beta_R > 0.0) else (-1 if (math.isfinite(beta_R) and beta_R < 0.0) else 0)

    explained_frac = (
        abs(delta_art) / max(abs(beta_C), 1e-12)
        if (math.isfinite(beta_C) and math.isfinite(delta_art))
        else float("inf")
    )
    if math.isfinite(beta_C) and abs(beta_C) > 1e-12 and math.isfinite(delta_art):
        artefact_share_corr = float((2.0 * (1.0 - q_hat) * delta_art) / beta_C)
    else:
        artefact_share_corr = float("nan")

    delta_cd = float(log_delta)
    p_cd = float(log_p)
    same_sign_recov = (sign_C != 0) and (int(np.sign(delta_cd)) == sign_C)

    single_border_noise_flag = bool(
        (not math.isfinite(se_corr))
        or (not math.isfinite(beta_C))
        or (Z_CI95 * se_corr >= 0.5 * abs(beta_C))
    )

    lr_same_sign_as_C = bool((sign_C != 0) and (sign_L == sign_C) and (sign_R == sign_C))
    fail_a_sign = bool((not strata_ok) or (not lr_same_sign_as_C))
    fail_a_asym = bool(strata_ok and math.isfinite(p_lr) and (p_lr <= alpha))
    beta_L_opposes_sig = bool(
        strata_ok and (sign_C != 0) and (sign_L == -sign_C) and (float(p_L) <= alpha)
    )
    beta_R_opposes_sig = bool(
        strata_ok and (sign_C != 0) and (sign_R == -sign_C) and (float(p_R) <= alpha)
    )
    fail_a_oppose = bool(beta_L_opposes_sig or beta_R_opposes_sig)

    fail_b_recovery = bool(
        strata_ok
        and math.isfinite(artefact_share_corr)
        and (artefact_share_corr >= explained_frac_limit)
        and (p_cd <= alpha)
        and same_sign_recov
    )

    beta_corr_ci_excludes_beta_C = bool(
        strata_ok
        and (
            ((sign_C > 0) and (ci95_corr[1] < beta_C))
            or ((sign_C < 0) and (ci95_corr[0] > beta_C))
        )
    )
    beta_corr_nonpos_in_C_dir = bool(strata_ok and (sign_C != 0) and ((sign_C * beta_corr) <= 0.0))
    fail_c_corr_reversed = bool(beta_corr_nonpos_in_C_dir and beta_corr_ci_excludes_beta_C)

    beta_corr_ci_same_side_of_zero = bool(
        strata_ok
        and (
            ((sign_C > 0) and (ci95_corr[0] > 0.0))
            or ((sign_C < 0) and (ci95_corr[1] < 0.0))
        )
    )

    # Ruling A (Steer 194): uneven-recovery artefact share across committed qC grid
    eff_qc_grid = tuple(float(v) for v in uneven_qc_grid) if uneven_qc_grid is not None else ()
    uneven_info = evaluate_border_uneven_recovery_grid(
        beta_single_avg=beta_single_avg,
        beta_C=beta_C,
        q_hat=q_hat,
        sd_within_f0=sd_within_f0,
        qc_grid=eff_qc_grid,
        explained_frac_limit=explained_frac_limit,
    )

    fail_reasons: list[str] = []
    if not strata_ok:
        border_status = "NUMERICAL_FAILURE"
        fail_reasons.append("stratum_or_logistic_nonconverged")
    elif fail_a_asym or fail_a_oppose or fail_b_recovery or fail_c_corr_reversed:
        border_status = "FAIL_BORDER_ARTEFACT"
        if fail_a_asym:
            fail_reasons.append("rule_a_left_vs_right_asymmetry")
        if fail_a_oppose:
            fail_reasons.append("rule_a_single_border_significantly_opposes_concordant")
        if fail_b_recovery:
            fail_reasons.append("rule_b_recovery_corrected_artefact_share_ge_50pct")
        if fail_c_corr_reversed:
            fail_reasons.append("rule_c_beta_corr_nonpositive_ci_excludes_concordant")
    elif (
        (not beta_corr_ci_same_side_of_zero)
        or (not math.isfinite(artefact_share_corr))
        or (artefact_share_corr >= explained_frac_limit)
        or (not lr_same_sign_as_C)
    ):
        border_status = "AMBIGUOUS_BORDER_NOISE"
        if not beta_corr_ci_same_side_of_zero:
            fail_reasons.append("ambiguous_beta_corr_ci95_includes_zero")
        if (not math.isfinite(artefact_share_corr)) or (artefact_share_corr >= explained_frac_limit):
            fail_reasons.append("ambiguous_attenuated_single_border_without_sig_concordance_tilt")
        if not lr_same_sign_as_C:
            fail_reasons.append("ambiguous_noisy_single_border_sign_disagreement")
    elif eff_qc_grid and (not uneven_info["uneven_recovery_all_below_limit"]):
        # Pass 41 Ruling A (Steer 194): existing checks passed, but uneven-recovery share >= 0.50!
        # Can ONLY downgrade PASS_BORDER -> AMBIGUOUS_BORDER_UNEVEN_RECOVERY (never changes FAIL).
        border_status = "AMBIGUOUS_BORDER_UNEVEN_RECOVERY"
        fail_reasons.append("ruling_a_uneven_recovery_artefact_share_ge_50pct")
    else:
        border_status = "PASS_BORDER"

    passes = border_status == "PASS_BORDER"

    def _safe_or(b: float) -> float:
        return float(math.exp(b * sd_within_f0)) if math.isfinite(b) else float("nan")

    left_or = _safe_or(beta_L)
    right_or = _safe_or(beta_R)
    conc_or = _safe_or(beta_C)
    corr_or = _safe_or(beta_corr)
    ci95_corr_or = [_safe_or(ci95_corr[0]), _safe_or(ci95_corr[1])]

    out: dict[str, Any] = {
        "border_status": border_status,
        "border_status_meaning": _border_status_meaning(border_status),
        "fail_artefact_meaning": BORDER_GATE_FAIL_ARTEFACT_MEANING,
        "passes_border_gate": bool(passes),
        "numerical_failure": bool(border_status == "NUMERICAL_FAILURE"),
        "fail_a_sign": bool(fail_a_sign),
        "fail_a_oppose": bool(fail_a_oppose),
        "fail_a_asym": bool(fail_a_asym),
        "fail_b_recovery": bool(fail_b_recovery),
        "fail_c_corr_reversed": bool(fail_c_corr_reversed),
        "ruling_a_downgraded_to_ambiguous": bool(border_status == "AMBIGUOUS_BORDER_UNEVEN_RECOVERY"),
        "single_border_noise_flag": bool(single_border_noise_flag),
        "fail_reasons": fail_reasons,
        "alpha": float(alpha),
        "explained_frac_limit": float(explained_frac_limit),
        "sd_within_f0": float(sd_within_f0),
        "q_hat": float(q_hat),
        "q_hat_raw": float(q_hat_raw),
        "q_hat_clamped": bool(q_hat_clamped),
        "beta_single_avg": float(beta_single_avg),
        "delta_art": float(delta_art),
        "beta_corr": float(beta_corr),
        "se_corr_block": float(se_corr),
        "z_corr": float(z_corr),
        "p_corr": float(p_corr),
        "ci95_beta_corr": [float(ci95_corr[0]), float(ci95_corr[1])],
        "artefact_share_corr": float(artefact_share_corr),
        "explained_frac": float(explained_frac),
        "uneven_recovery_qc_grid": list(eff_qc_grid),
        "uneven_recovery_grid": uneven_info["uneven_recovery_grid"],
        "max_artefact_share_uneven": float(uneven_info["max_artefact_share_uneven"]),
        "or_corr_uneven_at_max_share": float(uneven_info["or_corr_uneven_at_max_share"]),
        "uneven_recovery_all_below_limit": bool(uneven_info["uneven_recovery_all_below_limit"]),
        "beta_left_only": float(beta_L),
        "beta_right_only": float(beta_R),
        "beta_concordant": float(beta_C),
        "left_only_or": left_or,
        "right_only_or": right_or,
        "concordant_or": conc_or,
        "border_corrected_or": corr_or,
        "ci95_border_corrected_or": ci95_corr_or,
        "or_corrected": corr_or,
        "or_corrected_ci95_low": float(ci95_corr_or[0]),
        "or_corrected_ci95_high": float(ci95_corr_or[1]),
        "or_corrected_ci95": list(ci95_corr_or),
        "or_corrected_scale": "recovery_corrected_equal_q_pre_detection_estimate",
        "or_left_only": left_or,
        "or_right_only": right_or,
        "or_concordant": conc_or,
        "se_left_only_block": float(se_L),
        "se_right_only_block": float(se_R),
        "se_concordant_block": float(se_C),
        "p_left_only_block": float(p_L),
        "p_right_only_block": float(p_R),
        "p_concordant_block": float(p_C),
        "diff_left_minus_right": float(diff_LR),
        "se_left_minus_right_block": float(se_lr),
        "z_left_minus_right": float(z_lr),
        "p_left_minus_right": float(p_lr),
        "delta_conc_given_det": delta_cd,
        "se_conc_given_det_block": float(log_se),
        "z_conc_given_det": float(log_z),
        "p_conc_given_det": p_cd,
        "border_caveat": BORDER_GATE_SHARED_BIAS_CAVEAT,
        "n_events_by_stratum": {
            "left_only": int(round(n_L)),
            "right_only": int(round(n_R)),
            "concordant": int(round(n_C)),
        },
        "n_blocks_by_stratum": {
            "left_only": int(n_blocks_L),
            "right_only": int(n_blocks_R),
            "concordant": int(n_blocks_C),
            "lr_union": n_act_lr,
            "all_union": n_act_all,
        },
        "convergence": {
            "left_only": bool(conv_L),
            "right_only": bool(conv_R),
            "concordant": bool(conv_C),
            "logistic_conc_given_det": bool(log_conv),
        },
    }
    if return_evidence_arrays:
        out["evidence_arrays"] = {
            "psi_left": psi_L_arr.copy(),
            "psi_right": psi_R_arr.copy(),
            "psi_conc": psi_C_arr.copy(),
            "active_blocks_left": act_L_arr.copy(),
            "active_blocks_right": act_R_arr.copy(),
            "active_blocks_conc": act_C_arr.copy(),
            "theta_left": np.asarray(theta_L, dtype=np.float64).copy() if theta_L is not None else np.zeros(0, dtype=np.float64),
            "theta_right": np.asarray(theta_R, dtype=np.float64).copy() if theta_R is not None else np.zeros(0, dtype=np.float64),
            "theta_conc": np.asarray(theta_C, dtype=np.float64).copy() if theta_C is not None else np.zeros(0, dtype=np.float64),
            "log_n_detected": int(log_n_detected),
            "log_n_concordant": int(log_n_concordant),
            "log_n_blocks_active": int(log_n_blocks_active),
        }
    return out


def evaluate_border_recovery_gate(
    tile_source: StackedTileSource | PackedTileSource,
    left_only_events: SparseDrawEvents,
    right_only_events: SparseDrawEvents,
    concordant_events: SparseDrawEvents,
    *,
    n_blocks: int,
    sd_within_f0: float,
    mask_radius: int = PRIMARY_MASK_RADIUS,
    f0_idx: int = 44,
    alpha: float = ALPHA_TWO_SIDED,
    explained_frac_limit: float = BORDER_GATE_EXPLAINED_FRAC_LIMIT,
    uneven_qc_grid: Sequence[float] | None = BORDER_GATE_UNEVEN_QC_GRID,
    l2_nuisance: float = NUISANCE_L2_STABILIZER,
    chunk_tiles: int = 300,
    max_iter: int = DEFAULT_NEWTON_MAX_ITER,
    grad_tol: float = DEFAULT_NEWTON_GRAD_TOL,
    step_tol: float = DEFAULT_NEWTON_STEP_TOL,
    return_evidence_arrays: bool = False,
) -> dict[str, Any]:
    """Evaluate Steers 180, 183, 194 (Ruling A), 196 & 197 Recovery-Rate-Corrected Border Gate (Col 5).

    Fits the identical `[X_order4, z_f0]` conditional-multinomial choice model on
    `left_only` (`beta_L`), `right_only` (`beta_R`), and `concordant` (`beta_C`) strata
    plus the within-detected `P(concordant | detected)` logistic slope (`100-kb` block-clustered).

    Recovery-rate correction under independent single-border detection probability
    `q_hat = clip(2 * N_conc / (2 * N_conc + N_L + N_R), 0.01, 0.99)`:
      - `beta_single_avg = 0.5 * (beta_L + beta_R)`
      - `delta_art = beta_C - beta_single_avg`
      - `beta_corr = 2 * (1 - q_hat) * beta_single_avg - (1 - 2 * q_hat) * beta_C`
        (exact `100-kb` block-clustered `se_corr` & 95% CI from joint influence functions;
        reported as `or_corrected`, `or_corrected_ci95_low`, `or_corrected_ci95_high`)
      - `artefact_share_corr = 2 * (1 - q_hat) * delta_art / beta_C` (signed relative to `beta_C`)

    Pass 41 Ruling A (Steer 194) uneven-recovery check across committed `uneven_qc_grid`:
      - At every `qC` in `uneven_qc_grid`, computes coupled `qL = q_hat * (1 - qC) / (1 - q_hat)`
        and multiplier `M(qC, qL) = 2*(1 - qC) / (1 - 2*qC + 2*qL)`.
      - Existing `FAIL_BORDER_ARTEFACT` / `AMBIGUOUS_BORDER_NOISE` / `NUMERICAL_FAILURE` states
        are unchanged; Ruling A can ONLY downgrade `PASS_BORDER` -> `AMBIGUOUS_BORDER_UNEVEN_RECOVERY`
        when `artefact_share_uneven >= explained_frac_limit` at any grid point.

    5-state outcome (`border_status`):
      - `NUMERICAL_FAILURE`: any stratum or logistic fit fails convergence or yields non-finite estimates.
      - `FAIL_BORDER_ARTEFACT`: artefact or noisy single-border calls (cannot be told apart from a
          border artefact or noisy single-border calls):
          (a) significant L-vs-R asymmetry (`p_LR <= alpha`) OR either `beta_L`/`beta_R`
              significantly opposes `beta_C` (`p <= alpha`), OR
          (b) `p_cd <= alpha` in the same direction as `beta_C` AND `artefact_share_corr >= 0.50`, OR
          (c) `beta_corr` is `<= 0` in the `beta_C` direction AND its 95% CI excludes `beta_C`.
      - `AMBIGUOUS_BORDER_NOISE`: not `NUMERICAL_FAILURE` and not `FAIL_BORDER_ARTEFACT`,
          but `beta_corr` 95% CI includes `0`, OR single-border attenuation (`artefact_share_corr >= 0.50`)
          occurs without a significant `P(concordant | detected)` tilt, OR single-border sign is noisy.
      - `AMBIGUOUS_BORDER_UNEVEN_RECOVERY`: passes equal-recovery checks, but Ruling A uneven-recovery
          artefact share reaches `>= 0.50` at one or more points of `uneven_qc_grid`.
      - `PASS_BORDER`: consistent L/R (`p_LR > alpha`, both `beta_L` and `beta_R` same sign as `beta_C`),
          `artefact_share_corr < 0.50`, `beta_corr` 95% CI strictly on the same side of `0` as `beta_C`,
          AND `artefact_share_uneven < 0.50` at EVERY point of `uneven_qc_grid`.

    Steer 183 caveat: Border pass cannot rule out recovery bias shared identically by both borders.
    Pass `return_evidence_arrays=True` (Steer 192) to include raw block influence vectors (`psi_left`,
    `psi_right`, `psi_conc`), active block masks, and stratum coefficient vectors for `.npz` archival.
    """
    fit_L = _fit_multinomial_with_block_influence(
        tile_source,
        left_only_events,
        None,
        mask_radius=mask_radius,
        f0_idx=f0_idx,
        n_blocks=n_blocks,
        l2_nuisance=l2_nuisance,
        chunk_tiles=chunk_tiles,
        max_iter=max_iter,
        grad_tol=grad_tol,
        step_tol=step_tol,
    )
    fit_R = _fit_multinomial_with_block_influence(
        tile_source,
        right_only_events,
        None,
        mask_radius=mask_radius,
        f0_idx=f0_idx,
        n_blocks=n_blocks,
        l2_nuisance=l2_nuisance,
        chunk_tiles=chunk_tiles,
        max_iter=max_iter,
        grad_tol=grad_tol,
        step_tol=step_tol,
    )
    fit_C = _fit_multinomial_with_block_influence(
        tile_source,
        concordant_events,
        None,
        mask_radius=mask_radius,
        f0_idx=f0_idx,
        n_blocks=n_blocks,
        l2_nuisance=l2_nuisance,
        chunk_tiles=chunk_tiles,
        max_iter=max_iter,
        grad_tol=grad_tol,
        step_tol=step_tol,
    )

    # Extract event-level [X_order4, z_f0] across all detected events for P(concordant | detected)
    n_tiles = tile_source.n_tiles
    tile_block_idx = tile_source.tile_block_idx
    idx_L = _index_sparse_draws_by_tile([left_only_events], n_tiles)[0]
    idx_R = _index_sparse_draws_by_tile([right_only_events], n_tiles)[0]
    idx_C = _index_sparse_draws_by_tile([concordant_events], n_tiles)[0]

    any_tile = np.zeros(n_tiles, dtype=bool)
    for offs_s, _, _, _ in (idx_L, idx_R, idx_C):
        any_tile |= np.diff(offs_s) > 0

    X_det_list: list[np.ndarray] = []
    z_det_list: list[np.ndarray] = []
    y_det_list: list[np.ndarray] = []
    w_det_list: list[np.ndarray] = []
    blk_det_list: list[np.ndarray] = []

    for chunk in tile_source.iter_chunks(chunk_tiles=chunk_tiles, active_tile_mask=any_tile, mask_radius=mask_radius):
        if chunk.X_chunk.shape[0] == 0:
            continue
        _require(chunk.Z_chunk is not None, "Missing Z_chunk in border logistic extraction")
        tids = chunk.tile_indices
        starts = chunk.tile_starts
        z_f0_c = chunk.Z_chunk[:, f0_idx]
        for y_val, (offs_s, c_s, w_s, _) in ((0.0, idx_L), (0.0, idx_R), (1.0, idx_C)):
            for loc_i, t in enumerate(tids.tolist()):
                a, b = int(offs_s[t]), int(offs_s[t + 1])
                if a < b:
                    rows_t = starts[loc_i] + c_s[a:b]
                    cnt = b - a
                    X_det_list.append(chunk.X_chunk[rows_t])
                    z_det_list.append(z_f0_c[rows_t])
                    y_det_list.append(np.full(cnt, y_val, dtype=np.float64))
                    w_det_list.append(w_s[a:b])
                    blk_det_list.append(np.full(cnt, int(tile_block_idx[t]), dtype=np.int64))

    if X_det_list:
        log_fit = _fit_within_detected_concordance_logistic(
            np.vstack(X_det_list),
            np.concatenate(z_det_list),
            np.concatenate(y_det_list),
            np.concatenate(w_det_list),
            np.concatenate(blk_det_list),
            n_blocks=n_blocks,
            l2_nuisance=l2_nuisance,
            max_iter=max_iter,
            grad_tol=grad_tol,
            step_tol=step_tol,
        )
    else:
        log_fit = {
            "converged": False,
            "n_detected": 0,
            "n_concordant": 0,
            "n_blocks_active": 0,
            "delta_conc_given_det": 0.0,
            "se_block": float("nan"),
            "z_block": 0.0,
            "p_block": 1.0,
            "grad_max": float("inf"),
        }

    return classify_border_recovery_from_fits(
        beta_L=float(fit_L["beta_f0"]),
        se_L=float(fit_L["se_block"]),
        p_L=float(fit_L["p_block"]),
        n_L=float(fit_L["n_events"]),
        n_blocks_L=int(fit_L["n_blocks_active"]),
        conv_L=bool(fit_L["converged"]),
        psi_L=fit_L["psi_block"],
        active_L=fit_L["active_block_mask"],
        beta_R=float(fit_R["beta_f0"]),
        se_R=float(fit_R["se_block"]),
        p_R=float(fit_R["p_block"]),
        n_R=float(fit_R["n_events"]),
        n_blocks_R=int(fit_R["n_blocks_active"]),
        conv_R=bool(fit_R["converged"]),
        psi_R=fit_R["psi_block"],
        active_R=fit_R["active_block_mask"],
        beta_C=float(fit_C["beta_f0"]),
        se_C=float(fit_C["se_block"]),
        p_C=float(fit_C["p_block"]),
        n_C=float(fit_C["n_events"]),
        n_blocks_C=int(fit_C["n_blocks_active"]),
        conv_C=bool(fit_C["converged"]),
        psi_C=fit_C["psi_block"],
        active_C=fit_C["active_block_mask"],
        log_delta=float(log_fit["delta_conc_given_det"]),
        log_se=float(log_fit["se_block"]),
        log_z=float(log_fit["z_block"]),
        log_p=float(log_fit["p_block"]),
        log_conv=bool(log_fit["converged"]),
        sd_within_f0=float(sd_within_f0),
        alpha=float(alpha),
        explained_frac_limit=float(explained_frac_limit),
        uneven_qc_grid=uneven_qc_grid,
        theta_L=fit_L.get("theta_full"),
        theta_R=fit_R.get("theta_full"),
        theta_C=fit_C.get("theta_full"),
        log_n_detected=int(log_fit.get("n_detected", 0)),
        log_n_concordant=int(log_fit.get("n_concordant", 0)),
        log_n_blocks_active=int(log_fit.get("n_blocks_active", 0)),
        return_evidence_arrays=return_evidence_arrays,
    )


# ---------------------------------------------------------------------------
# 8. Exact Frozen 5-Gate Decision Function (`evaluate_order4_gates`)
# ---------------------------------------------------------------------------
def _evaluate_model3_widened_ridge(
    model3_inputs: Mapping[str, Any],
    oof_dll_f0_per_ev: np.ndarray,
    n_events_per_draw: np.ndarray,
    *,
    l2_pos_grid: Sequence[float] = MODEL3_L2_POS_GRID,
) -> dict[str, Any]:
    """Non-gating Model 2 vs Model 3 comparison on widened ridge grid `[1e0..1e6]`."""
    U_tr = model3_inputs["U_pos_tr_fold"]  # (R, F, p_pos)
    U_va = model3_inputs["U_pos_va_fold"]  # (R, F, p_pos)
    I_tr = model3_inputs["I_pos_res_tr_fold"]  # (R, F, p_pos, p_pos)
    I_va = model3_inputs["I_pos_res_va_fold"]  # (R, F, p_pos, p_pos)
    U_by_j = model3_inputs["U_pos_by_val_fold"]  # (R, F, F, p_pos)
    I_by_j = model3_inputs["I_pos_by_val_fold"]  # (R, F, F, p_pos, p_pos)

    n_reps, n_folds, p_pos = U_tr.shape
    eye_p = np.eye(p_pos, dtype=np.float64)
    grid_vals = [float(v) for v in l2_pos_grid]
    _require(len(grid_vals) >= 1 and all(v > 0.0 for v in grid_vals), "l2_pos_grid must be strictly positive", ValueError)

    oof_dll_m3 = np.zeros(n_reps, dtype=np.float64)
    sel_l2_counts: dict[str, int] = defaultdict(int)
    n_at_max = 0
    n_at_min = 0
    total_fold_fits = n_reps * n_folds

    for r in range(n_reps):
        for c in range(n_folds):
            inner_folds = [j for j in range(n_folds) if j != c]
            best_in_ll = -np.inf
            best_l2 = grid_vals[0]
            for l2 in grid_vals:
                in_ll = 0.0
                for j in inner_folds:
                    I_in_tr = I_tr[r, c] - I_by_j[r, c, j]
                    U_in_tr = U_tr[r, c] - U_by_j[r, c, j]
                    U_in_va = U_by_j[r, c, j]
                    I_in_va = I_by_j[r, c, j]
                    b_in = _equilibrated_spd_solve(I_in_tr + l2 * eye_p, U_in_tr)
                    in_ll += float(np.dot(b_in, U_in_va) - 0.5 * (b_in @ I_in_va @ b_in))
                if in_ll > best_in_ll:
                    best_in_ll = in_ll
                    best_l2 = l2

            sel_l2_counts[str(best_l2)] += 1
            if best_l2 == grid_vals[-1]:
                n_at_max += 1
            if best_l2 == grid_vals[0]:
                n_at_min += 1
            b_out = _equilibrated_spd_solve(I_tr[r, c] + best_l2 * eye_p, U_tr[r, c])
            oof_dll_m3[r] += float(np.dot(b_out, U_va[r, c]) - 0.5 * (b_out @ I_va[r, c] @ b_out))

    oof_dll_m3_per_ev = oof_dll_m3 / np.maximum(n_events_per_draw, 1.0)
    diff_m2_m3 = oof_dll_f0_per_ev - oof_dll_m3_per_ev
    return {
        "non_gating": True,
        "n_pos_cols": int(p_pos),
        "l2_pos_grid": grid_vals,
        "oof_delta_ll_m3_vs_m1_per_event_mean": round(float(np.mean(oof_dll_m3_per_ev)), 7),
        "oof_delta_ll_m3_vs_m1_per_event_sd": round(float(np.std(oof_dll_m3_per_ev, ddof=1)) if n_reps > 1 else 0.0, 7),
        "oof_delta_ll_m2_vs_m3_per_event_mean": round(float(np.mean(diff_m2_m3)), 7),
        "oof_delta_ll_m2_vs_m3_per_event_sd": round(float(np.std(diff_m2_m3, ddof=1)) if n_reps > 1 else 0.0, 7),
        "frac_reps_m2_beats_m3": round(float(np.mean(diff_m2_m3 > 0.0)), 5),
        "frac_folds_at_grid_max": round(float(n_at_max) / float(max(total_fold_fits, 1)), 5),
        "frac_folds_at_grid_min": round(float(n_at_min) / float(max(total_fold_fits, 1)), 5),
        "selected_l2_counts_across_folds": dict(sorted(sel_l2_counts.items(), key=lambda kv: float(kv[0]))),
    }


def evaluate_order4_gates(
    cv_scores: Mapping[str, Any],
    cv_info: Mapping[str, Any],
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    plant_names: Sequence[str],
    *,
    border_gate_results: Mapping[str, Any] | Sequence[Mapping[str, Any]] | None = None,
    unit_plant_ids: Sequence[Any] | None = None,
    alpha: float = ALPHA_TWO_SIDED,
    n_boot_spec: int = 400,
    min_plants_consistent: int = MIN_PLANTS_CONSISTENT,
    expected_sign: int = 0,
    seed: int = 20261228,
) -> dict[str, Any]:
    """Evaluate the exact frozen 5-gate Order-4 decision stack across `R >= 1` draws.

    Gates (cumulative `Col 1 -> Col 2 -> Col 3 -> Col 4 -> Col 5`):
      - Col 1 (`Fixed-score test`): 1-df reflection-even `f0 = 1/10.3` masked score, `100-kb`
        block-clustered two-sided `alpha = 0.025`.
      - Col 2 (`+ Positive OOF Delta_LL`): 5-fold buffered `100-kb` CV paired OOF `Delta_LL`
        (`Model 2 > Model 1`, block-clustered lower CI `> 0`) + non-gating `Model 2 vs Model 3`
        on widened ridge grid `[1e0..1e6]`.
      - Col 3 (`+ Simultaneous off-band specificity`): `choice_lab.clustered_cv.simultaneous_specificity_test`
        in `mode="panel_restricted"` across the `76` live 1-df off-band rivals (`2.0 bp`
        structurally zero in `is_half=False` 1-df), re-selecting the strongest rival inside
        every shared `100-kb` block bootstrap.
      - Col 4 (`+ Coding/comb & LOPO plant consistency`): `{3, 6, 9} bp` coding & `{15, 30, 10} bp`
        comb nuisance checks + leave-one-plant-out sign consistency (`>= 14/17` active plants).
      - Col 5 (`+ Recovery-Corrected Border Gate`, `Steer 180 [BLOCKING]`): requires
        `border_status == "PASS_BORDER"`; propagates `NUMERICAL_FAILURE` and
        `AMBIGUOUS_BORDER_NOISE` explicitly without silently collapsing them to scientific `FAIL`.
    """
    mr = int(cv_scores["mask_radius"])
    pinfo = proj_info[mr]
    f0_idx = int(grid.f0_index)
    live_offband_idx = pinfo["live_offband_1df_indices"]  # (76,)
    live_coding_idx = pinfo["live_coding_1df_indices"]  # {9, 6, 3} bp
    offband_comb_idx = pinfo["offband_comb_1df_indices"]  # {30, 15} bp
    comb_10bp_idx = int(pinfo["comb_10bp_index"])
    _require(int(live_offband_idx.size) == N_LIVE_OFFBAND_RIVALS_1DF, "Expected 76 live 1-df off-band rivals")

    # Enforce explicit panel-restricted group-count policy on the 17 active plants
    n_pl_unique, panel_warn = ccv.enforce_group_count_policy(
        list(plant_names), mode=INFERENCE_MODE, min_groups=20
    )
    _require(n_pl_unique == len(plant_names), "plant_names must contain unique plant identifiers", ValueError)

    U_blk_full = np.asarray(cv_scores["U_blk_full"], dtype=np.float64)  # (R, B, 91)
    V_blk_full = np.asarray(cv_scores["V_blk_full"], dtype=np.float64)
    K3_blk_full = np.asarray(cv_scores["K3_blk_full"], dtype=np.float64)
    K4_blk_full = np.asarray(cv_scores["K4_blk_full"], dtype=np.float64)
    U_plant_full = np.asarray(cv_scores["U_plant_full"], dtype=np.float64)  # (R, G)
    V_plant_full = np.asarray(cv_scores["V_plant_full"], dtype=np.float64)
    oof_dll_blk = np.asarray(cv_scores["oof_dll_blk"], dtype=np.float64)  # (R, B, 91)
    block_k = np.asarray(cv_scores["block_k"], dtype=np.float64)  # (R, B)
    sd_f0 = float(cv_scores["sd_within"][f0_idx])

    n_reps, n_blocks, n_freqs = U_blk_full.shape
    _require(n_freqs == grid.n_freqs, f"Expected {grid.n_freqs} freqs, got {n_freqs}")
    z_crit = float(norm.ppf(1.0 - float(alpha) / 2.0))

    # Track per-draw numerical convergence failures explicitly
    cv_all_conv_raw = cv_scores.get("all_converged")
    if cv_all_conv_raw is None:
        cv_all_conv = np.ones(n_reps, dtype=bool)
    else:
        cv_all_conv = np.asarray(cv_all_conv_raw, dtype=bool)
        _require(cv_all_conv.shape == (n_reps,), "cv_scores['all_converged'] shape mismatch", ValueError)
    num_fail_reasons: list[str] = list(cv_scores.get("nonconvergence_details", []))

    # --- Col 1: Fixed-score test (1-df reflection-even f0=1/10.3, 100-kb block-clustered, alpha=0.025) ---
    U_f0_blk = U_blk_full[:, :, f0_idx]  # (R, B)
    V_f0_blk = V_blk_full[:, :, f0_idx]
    K3_f0_blk = K3_blk_full[:, :, f0_idx]
    K4_f0_blk = K4_blk_full[:, :, f0_idx]

    U_tot = np.sum(U_f0_blk, axis=1)
    V_tot = np.sum(V_f0_blk, axis=1)
    K3_tot = np.sum(K3_f0_blk, axis=1)
    K4_tot = np.sum(K4_f0_blk, axis=1)
    beta_hat_full = _solve_1d_cumulant_mle(U_tot, V_tot, K3_tot, K4_tot)
    or_hat_full = np.exp(beta_hat_full * sd_f0)

    z_col1 = np.zeros(n_reps, dtype=np.float64)
    p_col1 = np.ones(n_reps, dtype=np.float64)
    deff_col1 = np.ones(n_reps, dtype=np.float64)
    se_beta_col1 = np.full(n_reps, np.nan, dtype=np.float64)
    n_blk_act_arr = np.zeros(n_reps, dtype=np.int64)
    n_events_arr = np.sum(block_k, axis=1)

    for r in range(n_reps):
        act_b = block_k[r] > 0.0
        b_cnt = int(np.sum(act_b))
        n_blk_act_arr[r] = b_cnt
        _require(b_cnt >= 2, f"Draw {r} has fewer than 2 active blocks ({b_cnt})")
        w_v = V_f0_blk[r, act_b] / max(float(V_tot[r]), 1e-18)
        e_b = U_f0_blk[r, act_b] - float(U_tot[r]) * w_v
        var_blk = (float(b_cnt) / float(b_cnt - 1)) * float(np.dot(e_b, e_b))
        se_blk = math.sqrt(max(var_blk, 1e-18))
        z_col1[r] = float(U_tot[r]) / se_blk
        p_col1[r] = float(2.0 * norm.sf(abs(z_col1[r])))
        deff_col1[r] = var_blk / max(float(V_tot[r]), 1e-18)
        se_beta_col1[r] = se_blk / max(float(V_tot[r]), 1e-18)

    col1_finite = np.isfinite(z_col1) & np.isfinite(beta_hat_full) & np.isfinite(or_hat_full) & np.isfinite(se_beta_col1)
    if not bool(np.all(col1_finite)):
        num_fail_reasons.append("col1_nonfinite_statistics")
    col1_raw = col1_finite & (np.abs(z_col1) >= z_crit)
    sign_match = (np.sign(beta_hat_full) == int(expected_sign)) if expected_sign != 0 else np.ones(n_reps, dtype=bool)

    # --- Col 2 & Col 3: Direct call to `choice_lab.clustered_cv.simultaneous_specificity_test` ---
    blk_ids_all = list(cv_info["blk_ids"])
    rival_keys = [int(fi) for fi in live_offband_idx.tolist()]
    coding_key_set = set(int(fi) for fi in live_coding_idx.tolist())
    comb_key_set = set(int(fi) for fi in offband_comb_idx.tolist())

    col2_raw = np.zeros(n_reps, dtype=bool)
    col3_raw = np.zeros(n_reps, dtype=bool)
    col4_coding_comb_ok = np.zeros(n_reps, dtype=bool)
    oof_dll_f0_per_ev = np.sum(oof_dll_blk[:, :, f0_idx], axis=1) / np.maximum(n_events_arr, 1.0)
    spec_margins = np.zeros(n_reps, dtype=np.float64)
    spec_lb_pct = np.zeros(n_reps, dtype=np.float64)
    spec_lb_stud = np.zeros(n_reps, dtype=np.float64)
    strongest_rival_periods = np.zeros(n_reps, dtype=np.float64)
    verdict_counts: dict[str, int] = defaultdict(int)
    inference_scope_seen = INFERENCE_MODE
    gain_10p0_arr = np.zeros(n_reps, dtype=np.float64)
    gain_30p0_arr = np.zeros(n_reps, dtype=np.float64)

    for r in range(n_reps):
        inf_mask_r = block_k[r] > 0.0
        tgt_r = oof_dll_blk[r, :, f0_idx]
        riv_dict = {fi: oof_dll_blk[r, :, fi] for fi in rival_keys}
        pl_arg = unit_plant_ids if (unit_plant_ids is not None and len(unit_plant_ids) == n_blocks) else None
        spec = ccv.simultaneous_specificity_test(
            target_gain_per_set=tgt_r,
            rival_gains_per_set=riv_dict,
            k_per_set=block_k[r],
            block_ids=blk_ids_all,
            informative_mask=inf_mask_r,
            plant_ids=pl_arg,
            mode=INFERENCE_MODE,
            min_groups=20,
            alpha=float(alpha),
            n_boot=int(n_boot_spec),
            seed=int(seed) + r * 31,
        )
        inference_scope_seen = str(getattr(spec, "inference_scope", INFERENCE_MODE))
        col2_raw[r] = bool(spec.target_gain_ci_two_sided[0] > 0.0)
        col3_raw[r] = bool(spec.passes_specificity)
        spec_margins[r] = float(spec.observed_margin)
        spec_lb_pct[r] = float(spec.lower_bound_percentile)
        spec_lb_stud[r] = float(spec.lower_bound_studentized)
        strongest_rival_periods[r] = float(grid.periods_bp[int(spec.strongest_rival_obs)])
        verdict_counts[str(spec.verdict)] += 1

        max_cod = max(spec.per_rival_gain_obs[k] for k in coding_key_set)
        max_cmb = max(spec.per_rival_gain_obs[k] for k in comb_key_set)
        gain_10p0 = float(np.sum(oof_dll_blk[r, inf_mask_r, comb_10bp_idx]) / max(float(n_events_arr[r]), 1.0))
        idx_30 = int(offband_comb_idx[int(np.argmin(np.abs(grid.periods_bp[offband_comb_idx] - 30.0)))])
        gain_30p0 = float(spec.per_rival_gain_obs[idx_30])
        gain_10p0_arr[r] = gain_10p0
        gain_30p0_arr[r] = gain_30p0

        comb_30_10_artifact = (gain_30p0 > 0.25 * spec.target_gain_obs) and (gain_10p0 > spec.target_gain_obs)
        col4_coding_comb_ok[r] = bool(
            (spec.target_gain_obs > 0.0)
            and (max(max_cod, max_cmb) < 0.5 * spec.target_gain_obs)
            and (not comb_30_10_artifact)
        )

    # --- Col 4b: Leave-One-Plant-Out (LOPO) Sign Consistency (`G = 17`, `>= 14/17`) ---
    lopo_folds = ccv.assign_leave_one_plant_out_folds(list(plant_names))
    n_plants = len(lopo_folds)
    lopo_train_sign_all_ok = np.ones(n_reps, dtype=bool)
    lopo_heldout_pos_count = np.zeros(n_reps, dtype=np.int32)
    pooled_sign = np.sign(beta_hat_full)

    for fld in lopo_folds:
        tr_p = fld.train_idx
        va_p = int(fld.val_idx[0])
        U_tr_p = np.sum(U_plant_full[:, tr_p], axis=1)
        V_tr_p = np.sum(V_plant_full[:, tr_p], axis=1)
        beta_lopo_tr = U_tr_p / np.maximum(V_tr_p, 1e-12)
        lopo_train_sign_all_ok &= (np.sign(beta_lopo_tr) == pooled_sign) & (pooled_sign != 0)
        dll_va_p = beta_lopo_tr * U_plant_full[:, va_p] - 0.5 * (beta_lopo_tr * beta_lopo_tr) * V_plant_full[:, va_p]
        lopo_heldout_pos_count += (dll_va_p > 0.0).astype(np.int32)

    col4_lopo_ok = lopo_train_sign_all_ok & (lopo_heldout_pos_count >= int(min_plants_consistent))

    # --- Col 5: Recovery-Corrected Border-Recovery Gate (`Steers 180, 194, 196, 197`) ---
    border_evaluated = border_gate_results is not None
    col5_raw: np.ndarray | None = None
    border_num_fail = np.zeros(n_reps, dtype=bool)
    border_diag: dict[str, Any] | None = None
    col5_border_status_single = "NOT_EVALUATED"
    col5_or_corr_single: float | None = None
    col5_or_corr_ci95_single: list[float] | None = None
    col5_max_art_uneven_single: float | None = None
    if border_gate_results is not None:
        if isinstance(border_gate_results, Mapping):
            _require(n_reps == 1, "Single border_gate_results dict requires n_reps == 1", ValueError)
            b_list_raw = [border_gate_results]
        else:
            b_list_raw = list(border_gate_results)
            _require(len(b_list_raw) == n_reps, f"border_gate_results length {len(b_list_raw)} != n_reps {n_reps}", ValueError)
        # Keep JSON-safe copies in per_draw (strip raw numpy evidence_arrays if present)
        b_list = [
            {k: v for k, v in b.items() if k != "evidence_arrays"}
            for b in b_list_raw
        ]
        b_statuses = [str(b.get("border_status", "PASS_BORDER" if b.get("passes_border_gate") else "FAIL_BORDER_ARTEFACT")) for b in b_list]
        col5_raw = np.array([st == "PASS_BORDER" for st in b_statuses], dtype=bool)
        border_num_fail = np.array([st == "NUMERICAL_FAILURE" for st in b_statuses], dtype=bool)
        if bool(np.any(border_num_fail)):
            num_fail_reasons.append("border_gate_numerical_failure")
        status_counts: dict[str, int] = defaultdict(int)
        for st in b_statuses:
            status_counts[st] += 1
        col5_border_status_single = b_statuses[0] if n_reps == 1 else "MULTI_DRAW"
        if n_reps == 1:
            b0 = b_list[0]
            c_or = b0.get("or_corrected", b0.get("border_corrected_or"))
            if c_or is not None:
                col5_or_corr_single = float(c_or)
            c_ci = b0.get("or_corrected_ci95", b0.get("ci95_border_corrected_or"))
            if isinstance(c_ci, (list, tuple)) and len(c_ci) == 2:
                col5_or_corr_ci95_single = [float(c_ci[0]), float(c_ci[1])]
            m_un = b0.get("max_artefact_share_uneven")
            if m_un is not None:
                col5_max_art_uneven_single = float(m_un)
        art_shares = [float(b.get("artefact_share_corr", b.get("explained_frac", float("nan")))) for b in b_list]
        finite_art = [v for v in art_shares if math.isfinite(v)]
        uneven_shares = [float(b.get("max_artefact_share_uneven", float("nan"))) for b in b_list]
        finite_uneven = [v for v in uneven_shares if math.isfinite(v)]
        border_diag = {
            "pass_count_marginal": int(np.sum(col5_raw)),
            "status_counts": dict(sorted(status_counts.items())),
            "fail_a_sign_count": int(sum(1 for b in b_list if b.get("fail_a_sign"))),
            "fail_a_asym_count": int(sum(1 for b in b_list if b.get("fail_a_asym"))),
            "fail_b_recovery_count": int(sum(1 for b in b_list if b.get("fail_b_recovery"))),
            "ruling_a_ambiguous_count": int(sum(1 for st in b_statuses if st == "AMBIGUOUS_BORDER_UNEVEN_RECOVERY")),
            "mean_artefact_share_corr": round(float(np.mean(finite_art)), 5) if finite_art else float("nan"),
            "mean_max_artefact_share_uneven": round(float(np.mean(finite_uneven)), 5) if finite_uneven else float("nan"),
            "mean_explained_frac": round(float(np.mean([b["explained_frac"] for b in b_list])), 5),
            "mean_p_left_minus_right": round(float(np.mean([b["p_left_minus_right"] for b in b_list])), 5),
            "mean_p_conc_given_det": round(float(np.mean([b["p_conc_given_det"] for b in b_list])), 5),
            "fail_artefact_meaning": BORDER_GATE_FAIL_ARTEFACT_MEANING,
            "border_caveat": BORDER_GATE_SHARED_BIAS_CAVEAT,
            "per_draw": b_list if n_reps == 1 else None,
        }

    # Any draw with numerical failure NEVER passes scientific gates and is flagged explicitly
    num_fail_draw = (~cv_all_conv) | (~col1_finite) | border_num_fail
    valid_draw = ~num_fail_draw

    # --- Cumulative 5-Gate Waterfall ---
    pass_col1 = valid_draw & col1_raw
    pass_col2 = pass_col1 & col2_raw
    pass_col3 = pass_col2 & col3_raw
    pass_col4 = pass_col3 & col4_coding_comb_ok & col4_lopo_ok
    pass_col5 = (pass_col4 & col5_raw) if col5_raw is not None else None

    def _rate_block(mask_b: np.ndarray) -> dict[str, Any]:
        k = int(np.sum(mask_b))
        lo, hi = wilson_ci_95(k, n_reps)
        return {
            "pass_count": k,
            "n_reps": int(n_reps),
            "rate": round(float(k) / float(n_reps), 5),
            "wilson_ci95_approx": [lo, hi],
        }

    # --- Non-Gating Model 2 vs Model 3 (Widened Ridge Grid `[1e0..1e6]`) ---
    m3_summary = None
    if cv_scores.get("model3_inputs") is not None:
        m3_summary = _evaluate_model3_widened_ridge(
            cv_scores["model3_inputs"],
            oof_dll_f0_per_ev,
            n_events_arr,
            l2_pos_grid=MODEL3_L2_POS_GRID,
        )

    waterfall: dict[str, Any] = {
        "col1_fixed_score": _rate_block(pass_col1),
        "col2_pos_oof_gain": _rate_block(pass_col2),
        "col3_beats_rivals_76_live": _rate_block(pass_col3),
        "col4_coding_comb_and_lopo": _rate_block(pass_col4),
        "col5_border_recovery_gate": _rate_block(pass_col5) if pass_col5 is not None else None,
    }

    mean_beta = float(np.mean(beta_hat_full))
    mean_se_beta = float(np.mean(se_beta_col1))
    if math.isfinite(mean_beta) and math.isfinite(mean_se_beta):
        or_ci95_lo = round(float(math.exp((mean_beta - Z_CI95 * mean_se_beta) * sd_f0)), 5)
        or_ci95_hi = round(float(math.exp((mean_beta + Z_CI95 * mean_se_beta) * sd_f0)), 5)
    else:
        or_ci95_lo, or_ci95_hi = float("nan"), float("nan")

    return {
        "pipeline_version": PIPELINE_VERSION,
        "mask_radius_bp": mr,
        "n_valid_steps": int(pinfo["n_valid_steps"]),
        "n_live_offband_rivals_1df": N_LIVE_OFFBAND_RIVALS_1DF,
        "inference_mode": INFERENCE_MODE,
        "inference_scope": inference_scope_seen,
        "panel_restricted_warning": panel_warn,
        "alpha_two_sided": float(alpha),
        "n_reps": int(n_reps),
        "n_events_mean": round(float(np.mean(n_events_arr)), 1),
        "n_blocks_active_mean": round(float(np.mean(n_blk_act_arr)), 1),
        "n_plants": int(n_plants),
        "border_gate_evaluated": border_evaluated,
        "numerical_failure": bool(np.any(num_fail_draw)),
        "numerical_failure_draws": num_fail_draw.tolist(),
        "numerical_failure_reasons": sorted(set(num_fail_reasons)),
        "waterfall": waterfall,
        "per_draw_passes": {
            "col1": pass_col1.tolist(),
            "col2": pass_col2.tolist(),
            "col3": pass_col3.tolist(),
            "col4": pass_col4.tolist(),
            "col5": None if pass_col5 is None else pass_col5.tolist(),
        },
        "step_diagnostics": {
            "col1_median_abs_z_block": round(float(np.median(np.abs(z_col1))), 4),
            "col1_z_block": round(float(z_col1[0]), 4) if n_reps == 1 else round(float(np.mean(z_col1)), 4),
            "col1_p_block": float(p_col1[0]) if n_reps == 1 else float(np.mean(p_col1)),
            "col1_mean_p_block": round(float(np.mean(p_col1)), 6),
            "col1_mean_deff_100kb": round(float(np.mean(deff_col1)), 4),
            "col1_beta_hat": float(beta_hat_full[0]) if n_reps == 1 else mean_beta,
            "col1_se_beta_hat": round(mean_se_beta, 6) if math.isfinite(mean_se_beta) else float("nan"),
            "col1_sd_within_f0": float(sd_f0),
            "col1_or_hat": float(or_hat_full[0]) if n_reps == 1 else float(np.mean(or_hat_full)),
            "col1_or_ci95": [or_ci95_lo, or_ci95_hi],
            "col1_mean_beta_hat": round(mean_beta, 6),
            "col1_sd_beta_hat": round(float(np.std(beta_hat_full, ddof=1)) if n_reps > 1 else 0.0, 6),
            "col1_mean_or_hat": round(float(np.mean(or_hat_full)), 5),
            "col1_sd_or_hat": round(float(np.std(or_hat_full, ddof=1)) if n_reps > 1 else 0.0, 5),
            "col1_sign_recovery_given_pass": round(
                float(np.mean(sign_match[pass_col1])) if np.any(pass_col1) else 0.0, 5
            ),
            "col2_oof_delta_ll_per_event_mean": round(float(np.mean(oof_dll_f0_per_ev)), 7),
            "col2_oof_delta_ll_per_event_sd": round(float(np.std(oof_dll_f0_per_ev, ddof=1)) if n_reps > 1 else 0.0, 7),
            "col3_observed_margin_mean": round(float(np.mean(spec_margins)), 7),
            "col3_lb_percentile_mean": round(float(np.mean(spec_lb_pct)), 7),
            "col3_lb_studentized_mean": round(float(np.mean(spec_lb_stud)), 7),
            "col3_strongest_rival_period_median_bp": round(float(np.median(strongest_rival_periods)), 3),
            "col3_verdict_counts": dict(sorted(verdict_counts.items())),
            "col4_coding_comb_pass_given_col3": round(
                float(np.mean(col4_coding_comb_ok[pass_col3])) if np.any(pass_col3) else 0.0, 5
            ),
            "col4_lopo_pass_given_col3": round(
                float(np.mean(col4_lopo_ok[pass_col3])) if np.any(pass_col3) else 0.0, 5
            ),
            "col4_lopo_mean_positive_plants": round(float(np.mean(lopo_heldout_pos_count)), 3),
            "col4_comb_10p0_gain_mean": round(float(np.mean(gain_10p0_arr)), 7),
            "col4_comb_30p0_gain_mean": round(float(np.mean(gain_30p0_arr)), 7),
            "col5_border_status": col5_border_status_single,
            "col5_or_corrected": col5_or_corr_single,
            "col5_or_corrected_ci95": col5_or_corr_ci95_single,
            "col5_or_corrected_ci95_low": None if col5_or_corr_ci95_single is None else col5_or_corr_ci95_single[0],
            "col5_or_corrected_ci95_high": None if col5_or_corr_ci95_single is None else col5_or_corr_ci95_single[1],
            "col5_max_artefact_share_uneven": col5_max_art_uneven_single,
            "col5_border_gate": border_diag,
        },
        "model2_vs_model3": m3_summary,
    }


# ---------------------------------------------------------------------------
# 8b. Steer 192 Evidence Extraction & Exact Bit-Identical `.npz` Gate Recomputation
# ---------------------------------------------------------------------------
def extract_border_evidence_arrays(
    border_gate_result: Mapping[str, Any],
    *,
    block_ids: Sequence[Any] | None = None,
) -> dict[str, np.ndarray]:
    """Extract all raw stratum fit & block-influence arrays from a border gate result for `.npz` archival."""
    ev_arrs = border_gate_result.get("evidence_arrays")
    _require(
        isinstance(ev_arrs, Mapping),
        "border_gate_result missing 'evidence_arrays'; call evaluate_border_recovery_gate(..., return_evidence_arrays=True)",
        ValueError,
    )
    n_ev = border_gate_result["n_events_by_stratum"]
    n_blk = border_gate_result["n_blocks_by_stratum"]
    conv = border_gate_result["convergence"]
    out: dict[str, np.ndarray] = {
        "has_border": np.array(True, dtype=bool),
        "border_psi_left": np.asarray(ev_arrs["psi_left"], dtype=np.float64),
        "border_psi_right": np.asarray(ev_arrs["psi_right"], dtype=np.float64),
        "border_psi_conc": np.asarray(ev_arrs["psi_conc"], dtype=np.float64),
        "border_active_left": np.asarray(ev_arrs["active_blocks_left"], dtype=bool),
        "border_active_right": np.asarray(ev_arrs["active_blocks_right"], dtype=bool),
        "border_active_conc": np.asarray(ev_arrs["active_blocks_conc"], dtype=bool),
        "border_theta_left": np.asarray(ev_arrs["theta_left"], dtype=np.float64),
        "border_theta_right": np.asarray(ev_arrs["theta_right"], dtype=np.float64),
        "border_theta_conc": np.asarray(ev_arrs["theta_conc"], dtype=np.float64),
        "border_beta_L": np.array(float(border_gate_result["beta_left_only"]), dtype=np.float64),
        "border_beta_R": np.array(float(border_gate_result["beta_right_only"]), dtype=np.float64),
        "border_beta_C": np.array(float(border_gate_result["beta_concordant"]), dtype=np.float64),
        "border_se_L": np.array(float(border_gate_result["se_left_only_block"]), dtype=np.float64),
        "border_se_R": np.array(float(border_gate_result["se_right_only_block"]), dtype=np.float64),
        "border_se_C": np.array(float(border_gate_result["se_concordant_block"]), dtype=np.float64),
        "border_p_L": np.array(float(border_gate_result["p_left_only_block"]), dtype=np.float64),
        "border_p_R": np.array(float(border_gate_result["p_right_only_block"]), dtype=np.float64),
        "border_p_C": np.array(float(border_gate_result["p_concordant_block"]), dtype=np.float64),
        "border_n_L": np.array(float(n_ev["left_only"]), dtype=np.float64),
        "border_n_R": np.array(float(n_ev["right_only"]), dtype=np.float64),
        "border_n_C": np.array(float(n_ev["concordant"]), dtype=np.float64),
        "border_n_blocks_L": np.array(int(n_blk["left_only"]), dtype=np.int64),
        "border_n_blocks_R": np.array(int(n_blk["right_only"]), dtype=np.int64),
        "border_n_blocks_C": np.array(int(n_blk["concordant"]), dtype=np.int64),
        "border_conv_L": np.array(bool(conv["left_only"]), dtype=bool),
        "border_conv_R": np.array(bool(conv["right_only"]), dtype=bool),
        "border_conv_C": np.array(bool(conv["concordant"]), dtype=bool),
        "border_log_delta": np.array(float(border_gate_result["delta_conc_given_det"]), dtype=np.float64),
        "border_log_se": np.array(float(border_gate_result["se_conc_given_det_block"]), dtype=np.float64),
        "border_log_z": np.array(float(border_gate_result["z_conc_given_det"]), dtype=np.float64),
        "border_log_p": np.array(float(border_gate_result["p_conc_given_det"]), dtype=np.float64),
        "border_log_conv": np.array(bool(conv["logistic_conc_given_det"]), dtype=bool),
        "border_log_n_detected": np.array(int(ev_arrs.get("log_n_detected", 0)), dtype=np.int64),
        "border_log_n_concordant": np.array(int(ev_arrs.get("log_n_concordant", 0)), dtype=np.int64),
        "border_log_n_blocks_active": np.array(int(ev_arrs.get("log_n_blocks_active", 0)), dtype=np.int64),
        "border_sd_within_f0": np.array(float(border_gate_result["sd_within_f0"]), dtype=np.float64),
        "border_alpha": np.array(float(border_gate_result["alpha"]), dtype=np.float64),
        "border_explained_frac_limit": np.array(float(border_gate_result["explained_frac_limit"]), dtype=np.float64),
        "border_uneven_qc_grid": np.asarray(border_gate_result["uneven_recovery_qc_grid"], dtype=np.float64),
    }
    if block_ids is not None:
        out["border_block_ids"] = np.asarray([str(b) for b in block_ids], dtype=str)
    return out


def recompute_border_gate_from_evidence_npz(
    npz_or_mapping: Path | str | Mapping[str, Any],
    *,
    return_evidence_arrays: bool = False,
) -> dict[str, Any]:
    """Recompute the exact Col-5 Border-Recovery Gate bit-identically from saved `.npz` arrays (Steer 192)."""
    if isinstance(npz_or_mapping, (Path, str)):
        with np.load(Path(npz_or_mapping), allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
    else:
        data = dict(npz_or_mapping)

    _require(bool(np.asarray(data.get("has_border", False)).item()), "Evidence archive does not contain border arrays", ValueError)
    qc_grid_arr = np.asarray(data["border_uneven_qc_grid"], dtype=np.float64)
    return classify_border_recovery_from_fits(
        beta_L=float(np.asarray(data["border_beta_L"]).item()),
        se_L=float(np.asarray(data["border_se_L"]).item()),
        p_L=float(np.asarray(data["border_p_L"]).item()),
        n_L=float(np.asarray(data["border_n_L"]).item()),
        n_blocks_L=int(np.asarray(data["border_n_blocks_L"]).item()),
        conv_L=bool(np.asarray(data["border_conv_L"]).item()),
        psi_L=np.asarray(data["border_psi_left"], dtype=np.float64),
        active_L=np.asarray(data["border_active_left"], dtype=bool),
        beta_R=float(np.asarray(data["border_beta_R"]).item()),
        se_R=float(np.asarray(data["border_se_R"]).item()),
        p_R=float(np.asarray(data["border_p_R"]).item()),
        n_R=float(np.asarray(data["border_n_R"]).item()),
        n_blocks_R=int(np.asarray(data["border_n_blocks_R"]).item()),
        conv_R=bool(np.asarray(data["border_conv_R"]).item()),
        psi_R=np.asarray(data["border_psi_right"], dtype=np.float64),
        active_R=np.asarray(data["border_active_right"], dtype=bool),
        beta_C=float(np.asarray(data["border_beta_C"]).item()),
        se_C=float(np.asarray(data["border_se_C"]).item()),
        p_C=float(np.asarray(data["border_p_C"]).item()),
        n_C=float(np.asarray(data["border_n_C"]).item()),
        n_blocks_C=int(np.asarray(data["border_n_blocks_C"]).item()),
        conv_C=bool(np.asarray(data["border_conv_C"]).item()),
        psi_C=np.asarray(data["border_psi_conc"], dtype=np.float64),
        active_C=np.asarray(data["border_active_conc"], dtype=bool),
        log_delta=float(np.asarray(data["border_log_delta"]).item()),
        log_se=float(np.asarray(data["border_log_se"]).item()),
        log_z=float(np.asarray(data["border_log_z"]).item()),
        log_p=float(np.asarray(data["border_log_p"]).item()),
        log_conv=bool(np.asarray(data["border_log_conv"]).item()),
        sd_within_f0=float(np.asarray(data["border_sd_within_f0"]).item()),
        alpha=float(np.asarray(data["border_alpha"]).item()),
        explained_frac_limit=float(np.asarray(data["border_explained_frac_limit"]).item()),
        uneven_qc_grid=tuple(float(v) for v in qc_grid_arr.tolist()),
        theta_L=np.asarray(data["border_theta_left"], dtype=np.float64) if "border_theta_left" in data else None,
        theta_R=np.asarray(data["border_theta_right"], dtype=np.float64) if "border_theta_right" in data else None,
        theta_C=np.asarray(data["border_theta_conc"], dtype=np.float64) if "border_theta_conc" in data else None,
        log_n_detected=int(np.asarray(data.get("border_log_n_detected", 0)).item()),
        log_n_concordant=int(np.asarray(data.get("border_log_n_concordant", 0)).item()),
        log_n_blocks_active=int(np.asarray(data.get("border_log_n_blocks_active", 0)).item()),
        return_evidence_arrays=return_evidence_arrays,
    )


def extract_order4_evidence_arrays(
    cv_scores: Mapping[str, Any],
    cv_info: Mapping[str, Any],
    grid: cproj.CompetitorGrid,
    proj_info: Mapping[int, Mapping[str, Any]],
    plant_names: Sequence[str],
    *,
    border_gate_result: Mapping[str, Any] | None = None,
    border_block_ids: Sequence[Any] | None = None,
    alpha: float = ALPHA_TWO_SIDED,
    n_boot_spec: int = DEFAULT_REAL_MIN_N_BOOT,
    min_plants_consistent: int = MIN_PLANTS_CONSISTENT,
    expected_sign: int = 0,
    seed: int = 20261228,
) -> dict[str, np.ndarray]:
    """Package ALL raw arrays required by Pass 41 Steer 192 into a flat `np.savez_compressed`-ready dict.

    Contains block IDs & counts, U/V/K3/K4, held-out gains across ALL 91 frequencies
    (`freqs_bp`, `oof_dll_blk`, `oof_dll_per_freq`, `per_rival_gains`), fold slopes (`beta_fold`),
    nuisance fits (`beta_nuis` / `theta_full`, `theta_fold`, `fisher_xx_full`, `P_full`, `P_fold`),
    plant scores (`U_plant_full`, `V_plant_full`), optional Model 3 inputs, and optional border fits
    with block influences (`border_psi_left`, `border_psi_right`, `border_psi_conc`).
    """
    mr = int(cv_scores["mask_radius"])
    pinfo = proj_info[mr]
    live_offband_idx = np.asarray(pinfo["live_offband_1df_indices"], dtype=np.int64)
    block_k = np.asarray(cv_scores["block_k"], dtype=np.float64)
    oof_dll_blk = np.asarray(cv_scores["oof_dll_blk"], dtype=np.float64)
    n_ev_per_draw = np.maximum(np.sum(block_k, axis=1), 1.0)  # (R,)
    oof_dll_per_freq = np.sum(oof_dll_blk, axis=1) / n_ev_per_draw[:, None]  # (R, 91)
    per_rival_gains = oof_dll_per_freq[:, live_offband_idx]  # (R, 76)

    full_fit = cv_scores["full_fit"]
    theta_full = np.asarray(full_fit.theta, dtype=np.float64)
    fisher_xx_full = np.asarray(full_fit.fisher_xx, dtype=np.float64)

    out: dict[str, np.ndarray] = {
        "evidence_schema_version": np.array("order4_steer192_v1", dtype=str),
        "mask_radius": np.array(mr, dtype=np.int64),
        "f0_idx": np.array(int(grid.f0_index), dtype=np.int64),
        "freqs": np.asarray(grid.freqs, dtype=np.float64),
        "freqs_bp": np.asarray(grid.periods_bp, dtype=np.float64),
        "periods_bp": np.asarray(grid.periods_bp, dtype=np.float64),
        "live_offband_1df_indices": live_offband_idx,
        "alpha": np.array(float(alpha), dtype=np.float64),
        "n_boot_spec": np.array(int(n_boot_spec), dtype=np.int64),
        "min_plants_consistent": np.array(int(min_plants_consistent), dtype=np.int64),
        "expected_sign": np.array(int(expected_sign), dtype=np.int64),
        "seed": np.array(int(seed), dtype=np.int64),
        "plant_names": np.asarray([str(p) for p in plant_names], dtype=str),
        "blk_ids": np.asarray([str(b) for b in cv_info["blk_ids"]], dtype=str),
        "blk_contigs": np.asarray([str(c) for c in cv_info["blk_contigs"]], dtype=str),
        "blk_coords": np.asarray(cv_info["blk_coords"], dtype=np.float64),
        "fold_of_block": np.asarray(cv_info["fold_of_block"], dtype=np.int64),
        "train_mask_by_fold": np.asarray(cv_info["train_mask_by_fold"], dtype=bool),
        "val_mask_by_fold": np.asarray(cv_info["val_mask_by_fold"], dtype=bool),
        "block_k": block_k,
        "sd_within": np.asarray(cv_scores["sd_within"], dtype=np.float64),
        "U_blk_full": np.asarray(cv_scores["U_blk_full"], dtype=np.float64),
        "V_blk_full": np.asarray(cv_scores["V_blk_full"], dtype=np.float64),
        "K3_blk_full": np.asarray(cv_scores["K3_blk_full"], dtype=np.float64),
        "K4_blk_full": np.asarray(cv_scores["K4_blk_full"], dtype=np.float64),
        "U_plant_full": np.asarray(cv_scores["U_plant_full"], dtype=np.float64),
        "V_plant_full": np.asarray(cv_scores["V_plant_full"], dtype=np.float64),
        "oof_dll_blk": oof_dll_blk,
        "oof_dll_per_freq": oof_dll_per_freq,
        "per_rival_gains": per_rival_gains,
        "beta_fold": np.asarray(cv_scores["beta_fold"], dtype=np.float64),
        "beta_nuis": theta_full,
        "theta_full": theta_full,
        "fisher_xx_full": fisher_xx_full,
        "theta_fold": np.asarray(cv_scores["theta_fold"], dtype=np.float64),
        "P_full": np.asarray(cv_scores["P_full"], dtype=np.float64),
        "P_fold": np.asarray(cv_scores["P_fold"], dtype=np.float64),
        "converged_full": np.asarray(cv_scores["converged_full"], dtype=bool),
        "converged_folds": np.asarray(cv_scores["converged_folds"], dtype=bool),
        "all_converged": np.asarray(cv_scores["all_converged"], dtype=bool),
        "nonconvergence_details": np.asarray([str(x) for x in cv_scores.get("nonconvergence_details", [])], dtype=str),
    }

    m3 = cv_scores.get("model3_inputs")
    if m3 is not None:
        out["has_model3"] = np.array(True, dtype=bool)
        out["m3_p_pos"] = np.array(int(m3["p_pos"]), dtype=np.int64)
        out["m3_U_pos_tr_fold"] = np.asarray(m3["U_pos_tr_fold"], dtype=np.float64)
        out["m3_U_pos_va_fold"] = np.asarray(m3["U_pos_va_fold"], dtype=np.float64)
        out["m3_I_pos_res_tr_fold"] = np.asarray(m3["I_pos_res_tr_fold"], dtype=np.float64)
        out["m3_I_pos_res_va_fold"] = np.asarray(m3["I_pos_res_va_fold"], dtype=np.float64)
        out["m3_U_pos_by_val_fold"] = np.asarray(m3["U_pos_by_val_fold"], dtype=np.float64)
        out["m3_I_pos_by_val_fold"] = np.asarray(m3["I_pos_by_val_fold"], dtype=np.float64)
    else:
        out["has_model3"] = np.array(False, dtype=bool)

    if border_gate_result is not None:
        out.update(extract_border_evidence_arrays(border_gate_result, block_ids=border_block_ids))
    else:
        out["has_border"] = np.array(False, dtype=bool)
    return out


def recompute_gates_from_evidence_npz(
    npz_or_mapping: Path | str | Mapping[str, Any],
    *,
    grid: cproj.CompetitorGrid | None = None,
    proj_info: Mapping[int, Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Recompute ALL 5 Order-4 gates bit-identically from a Steer-192 `.npz` evidence archive."""
    if isinstance(npz_or_mapping, (Path, str)):
        with np.load(Path(npz_or_mapping), allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
    else:
        data = dict(npz_or_mapping)

    mr = int(np.asarray(data["mask_radius"]).item())
    if grid is None or proj_info is None or mr not in proj_info:
        grid, proj_info = build_order4_projectors(mask_radii=(mr,))

    model3_inputs = None
    if bool(np.asarray(data.get("has_model3", False)).item()):
        model3_inputs = {
            "p_pos": int(np.asarray(data["m3_p_pos"]).item()),
            "U_pos_tr_fold": np.asarray(data["m3_U_pos_tr_fold"], dtype=np.float64),
            "U_pos_va_fold": np.asarray(data["m3_U_pos_va_fold"], dtype=np.float64),
            "I_pos_res_tr_fold": np.asarray(data["m3_I_pos_res_tr_fold"], dtype=np.float64),
            "I_pos_res_va_fold": np.asarray(data["m3_I_pos_res_va_fold"], dtype=np.float64),
            "U_pos_by_val_fold": np.asarray(data["m3_U_pos_by_val_fold"], dtype=np.float64),
            "I_pos_by_val_fold": np.asarray(data["m3_I_pos_by_val_fold"], dtype=np.float64),
        }

    cv_scores_rec: dict[str, Any] = {
        "mask_radius": mr,
        "sd_within": np.asarray(data["sd_within"], dtype=np.float64),
        "block_k": np.asarray(data["block_k"], dtype=np.float64),
        "U_blk_full": np.asarray(data["U_blk_full"], dtype=np.float64),
        "V_blk_full": np.asarray(data["V_blk_full"], dtype=np.float64),
        "K3_blk_full": np.asarray(data["K3_blk_full"], dtype=np.float64),
        "K4_blk_full": np.asarray(data["K4_blk_full"], dtype=np.float64),
        "U_plant_full": np.asarray(data["U_plant_full"], dtype=np.float64),
        "V_plant_full": np.asarray(data["V_plant_full"], dtype=np.float64),
        "oof_dll_blk": np.asarray(data["oof_dll_blk"], dtype=np.float64),
        "all_converged": np.asarray(data["all_converged"], dtype=bool),
        "nonconvergence_details": [str(x) for x in np.asarray(data["nonconvergence_details"]).tolist()],
        "model3_inputs": model3_inputs,
    }
    cv_info_rec: dict[str, Any] = {
        "blk_ids": [str(b) for b in np.asarray(data["blk_ids"]).tolist()],
        "blk_contigs": [str(c) for c in np.asarray(data["blk_contigs"]).tolist()],
        "blk_coords": np.asarray(data["blk_coords"], dtype=np.float64),
        "fold_of_block": np.asarray(data["fold_of_block"], dtype=np.int64),
        "train_mask_by_fold": np.asarray(data["train_mask_by_fold"], dtype=bool),
        "val_mask_by_fold": np.asarray(data["val_mask_by_fold"], dtype=bool),
    }
    plant_names = [str(p) for p in np.asarray(data["plant_names"]).tolist()]

    border_res = None
    if bool(np.asarray(data.get("has_border", False)).item()):
        border_res = recompute_border_gate_from_evidence_npz(data, return_evidence_arrays=False)

    return evaluate_order4_gates(
        cv_scores_rec,
        cv_info_rec,
        grid,
        proj_info,
        plant_names,
        border_gate_results=border_res,
        alpha=float(np.asarray(data["alpha"]).item()),
        n_boot_spec=int(np.asarray(data["n_boot_spec"]).item()),
        min_plants_consistent=int(np.asarray(data["min_plants_consistent"]).item()),
        expected_sign=int(np.asarray(data["expected_sign"]).item()),
        seed=int(np.asarray(data["seed"]).item()),
    )


# ---------------------------------------------------------------------------
# 9. Hard Input Validator (`Steer 177 [BLOCKING]`)
# ---------------------------------------------------------------------------
def _canonical_event_arrays(
    ev: SparseDrawEvents,
    *,
    include_plant: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
    """Return canonically sorted copies of `(tile_idx, local_cand_idx, weight, plant_idx)`."""
    t_arr = np.asarray(ev.tile_idx, dtype=np.int64)
    c_arr = np.asarray(ev.local_cand_idx, dtype=np.int64)
    w_arr = np.asarray(ev.weight, dtype=np.float64)
    p_arr = None if (ev.plant_idx is None or not include_plant) else np.asarray(ev.plant_idx, dtype=np.int64)
    if t_arr.size == 0:
        return t_arr, c_arr, w_arr, p_arr
    if p_arr is not None:
        order = np.lexsort((w_arr, p_arr, c_arr, t_arr))
        return t_arr[order], c_arr[order], w_arr[order], p_arr[order]
    order = np.lexsort((w_arr, c_arr, t_arr))
    return t_arr[order], c_arr[order], w_arr[order], None


def _validate_single_event_stratum(
    name: str,
    ev: Any,
    *,
    n_tiles: int,
    tile_sizes: np.ndarray,
    n_plants: int,
    require_plant_idx: bool,
    min_events: int,
) -> int:
    """Validate one `SparseDrawEvents` stratum; raises `ValueError` on any fault."""
    if not isinstance(ev, SparseDrawEvents):
        raise ValueError(f"{name}: expected SparseDrawEvents instance, got {type(ev).__name__}")
    t_raw = np.asarray(ev.tile_idx)
    c_raw = np.asarray(ev.local_cand_idx)
    w_raw = np.asarray(ev.weight, dtype=np.float64)

    if t_raw.ndim != 1 or c_raw.ndim != 1 or w_raw.ndim != 1:
        raise ValueError(f"{name}: tile_idx, local_cand_idx, and weight must be 1-D arrays")
    if not (t_raw.size == c_raw.size == w_raw.size):
        raise ValueError(
            f"{name}: length mismatch tile_idx={t_raw.size}, local_cand_idx={c_raw.size}, weight={w_raw.size}"
        )
    n_ev = int(t_raw.size)
    if n_ev == 0:
        raise ValueError(f"{name}: stratum is empty (0 events)")
    if n_ev < int(min_events):
        raise ValueError(f"{name}: stratum has only {n_ev} events, below minimum required {min_events}")

    if not np.issubdtype(t_raw.dtype, np.integer):
        raise ValueError(f"{name}: tile_idx must be integer dtype, got {t_raw.dtype}")
    if not np.issubdtype(c_raw.dtype, np.integer):
        raise ValueError(f"{name}: local_cand_idx must be integer dtype, got {c_raw.dtype}")

    t_arr = t_raw.astype(np.int64, copy=False)
    c_arr = c_raw.astype(np.int64, copy=False)

    t_min, t_max = int(np.min(t_arr)), int(np.max(t_arr))
    if t_min < 0 or t_max >= n_tiles:
        raise ValueError(f"{name}: tile_idx out of bounds [0, {n_tiles - 1}] (min={t_min}, max={t_max})")

    c_min = int(np.min(c_arr))
    if c_min < 0:
        raise ValueError(f"{name}: negative local_cand_idx detected (min={c_min})")
    max_allowed = tile_sizes[t_arr]
    oob_mask = c_arr >= max_allowed
    if bool(np.any(oob_mask)):
        bad_i = int(np.flatnonzero(oob_mask)[0])
        raise ValueError(
            f"{name}: local_cand_idx={int(c_arr[bad_i])} >= tile_size={int(max_allowed[bad_i])} "
            f"at event {bad_i} (tile {int(t_arr[bad_i])})"
        )

    if not bool(np.all(np.isfinite(w_raw))):
        raise ValueError(f"{name}: non-finite (NaN/Inf) event weight detected")
    if bool(np.any(w_raw <= 0.0)):
        raise ValueError(
            f"{name}: non-positive event weight detected (min={float(np.min(w_raw))})"
        )

    if require_plant_idx and ev.plant_idx is None:
        raise ValueError(f"{name}: plant_idx is required and cannot be None")
    if ev.plant_idx is not None:
        p_raw = np.asarray(ev.plant_idx)
        if p_raw.ndim != 1 or p_raw.size != n_ev:
            raise ValueError(f"{name}: plant_idx shape {p_raw.shape} != ({n_ev},)")
        if not np.issubdtype(p_raw.dtype, np.integer):
            raise ValueError(f"{name}: plant_idx must be integer dtype, got {p_raw.dtype}")
        p_arr = p_raw.astype(np.int64, copy=False)
        p_min, p_max = int(np.min(p_arr)), int(np.max(p_arr))
        if p_min < 0 or p_max >= n_plants:
            raise ValueError(
                f"{name}: plant_idx out of bounds [0, {n_plants - 1}] (min={p_min}, max={p_max})"
            )

    return n_ev


def validate_order4_inputs(
    tile_source: StackedTileSource | PackedTileSource,
    primary_events: SparseDrawEvents,
    left_only_events: SparseDrawEvents,
    right_only_events: SparseDrawEvents,
    concordant_events: SparseDrawEvents,
    cv_info: Mapping[str, Any],
    plant_names: Sequence[str],
    *,
    mask_radii: Sequence[int] = ALL_MASK_RADII,
    n_boot_spec: int = DEFAULT_REAL_MIN_N_BOOT,
    expected_counts: Mapping[str, int] | None = None,
    dropped_unexplained: int = 0,
    expected_n_plants: int | None = N_ACTIVE_PLANTS,
    expected_n_nuis: int | None = N_ORDER4_NUISANCE_COLS,
    min_buffer_bp: float = BUFFER_BP,
    tile_chroms: Sequence[str] | None = None,
    pwm_pm15: np.ndarray | None = None,
    min_stratum_events: int | None = None,
    require_real_defaults: bool = True,
) -> dict[str, Any]:
    """Hard pre-execution validator closing Pass 40 Steer 177 [BLOCKING] (zero AST asserts).

    Refuses EVERY malformed input class with explicit `ValueError`:
      1. Invalid tile source, wrong nuisance dimension (20 required by default), or zero/non-finite motif PWM.
      2. Out-of-bounds or negative `cand_idx`, out-of-bounds `tile_idx`, NaN/Inf/non-positive `weight`,
         or missing/out-of-range `plant_idx`.
      3. `concordant_events` not matching `primary_events` identically (canonical sorted equality on
         `tile_idx`, `local_cand_idx`, `plant_idx`, `weight`, and count).
      4. `left_only_events` and `right_only_events` identical arrays.
      5. Mismatch against `expected_counts`, undersized strata (`< min_stratum_events`), or `dropped_unexplained != 0`.
      6. Wrong active plant count (`!= 17` by default) or any plant with 0 primary events.
      7. Non-`DEV` chromosome names on tiles OR `cv_info["blk_contigs"]`, or tile/block chrom mismatch.
      8. Missing or violated spatial `>= 100 kb` CV fold buffer (`|coord_tr - coord_va| <= min_buffer_bp`).
      9. Missing `PRIMARY_MASK_RADIUS (10)` in `mask_radii`, or `n_boot_spec < 2000` when `require_real_defaults=True`.
    """
    # 1. Tile source & nuisance dimension & motif PWM
    if not isinstance(tile_source, (StackedTileSource, PackedTileSource)):
        raise ValueError(f"tile_source must be StackedTileSource or PackedTileSource, got {type(tile_source).__name__}")
    n_tiles = int(tile_source.n_tiles)
    if n_tiles <= 0:
        raise ValueError(f"tile_source must have > 0 tiles, got {n_tiles}")
    tile_sizes = np.asarray(tile_source.tile_sizes, dtype=np.int64)
    if tile_sizes.shape != (n_tiles,) or int(np.sum(tile_sizes)) <= 0:
        raise ValueError("tile_source.tile_sizes must be non-empty with positive total candidates")

    if expected_n_nuis is not None and int(tile_source.n_nuis) != int(expected_n_nuis):
        raise ValueError(
            f"tile_source.n_nuis={tile_source.n_nuis} != expected_n_nuis={int(expected_n_nuis)} "
            f"(20-col primary nuisance basis required)"
        )
    if require_real_defaults and int(tile_source.n_nuis) != N_ORDER4_NUISANCE_COLS:
        raise ValueError(
            f"Real Order-4 requires {N_ORDER4_NUISANCE_COLS}-column nuisance matrix, got {tile_source.n_nuis}"
        )

    pwm_check = pwm_pm15
    if pwm_check is None and isinstance(tile_source, PackedTileSource):
        pwm_check = tile_source.pwm_pm15
    if pwm_check is not None:
        pwm_arr = _normalize_pwm_pm15(pwm_check)
        if not bool(np.all(np.isfinite(pwm_arr))) or float(np.max(np.abs(pwm_arr))) <= 0.0:
            raise ValueError("Motif PWM must be finite and non-zero (max(|pwm|) > 0)")
    elif isinstance(tile_source, StackedTileSource):
        if tile_source.X_all.shape[1] < 11 or float(np.max(np.abs(tile_source.X_all[:, :11]))) <= 0.0:
            raise ValueError("StackedTileSource motif columns (0..10) are identically zero")

    # 2. Masks & bootstrap defaults
    mr_list = [int(m) for m in mask_radii]
    if len(mr_list) == 0:
        raise ValueError("mask_radii must be non-empty")
    for mr in mr_list:
        if mr not in EXPECTED_VALID_STEPS_BY_MASK:
            raise ValueError(f"Unsupported mask radius ±{mr}; expected subset of {sorted(EXPECTED_VALID_STEPS_BY_MASK)}")
    if PRIMARY_MASK_RADIUS not in mr_list:
        raise ValueError(
            f"Primary mask ±{PRIMARY_MASK_RADIUS} MUST be included in mask_radii (got {mr_list})"
        )
    if require_real_defaults and int(n_boot_spec) < DEFAULT_REAL_MIN_N_BOOT:
        raise ValueError(
            f"Real Order-4 requires n_boot_spec >= {DEFAULT_REAL_MIN_N_BOOT}, got {n_boot_spec}"
        )
    if int(n_boot_spec) < 1:
        raise ValueError(f"n_boot_spec must be >= 1, got {n_boot_spec}")

    # 3. Unexplained drops
    if int(dropped_unexplained) != 0:
        raise ValueError(
            f"dropped_unexplained must be 0, got {int(dropped_unexplained)}"
        )

    # 4. Plants
    p_names = [str(p) for p in plant_names]
    if len(p_names) == 0 or any(not p.strip() for p in p_names):
        raise ValueError("plant_names must contain non-empty strings")
    if len(set(p_names)) != len(p_names):
        raise ValueError("plant_names must contain unique plant identifiers")
    n_plants = len(p_names)
    if expected_n_plants is not None and n_plants != int(expected_n_plants):
        raise ValueError(
            f"Expected exactly {int(expected_n_plants)} plants, got {n_plants}"
        )

    # 5. Individual event strata validation
    eff_min_stratum = (
        int(min_stratum_events)
        if min_stratum_events is not None
        else (DEFAULT_REAL_MIN_STRATUM_EVENTS if require_real_defaults else 10)
    )
    n_prim = _validate_single_event_stratum(
        "primary_events",
        primary_events,
        n_tiles=n_tiles,
        tile_sizes=tile_sizes,
        n_plants=n_plants,
        require_plant_idx=True,
        min_events=eff_min_stratum,
    )
    n_left = _validate_single_event_stratum(
        "left_only_events",
        left_only_events,
        n_tiles=n_tiles,
        tile_sizes=tile_sizes,
        n_plants=n_plants,
        require_plant_idx=False,
        min_events=eff_min_stratum,
    )
    n_right = _validate_single_event_stratum(
        "right_only_events",
        right_only_events,
        n_tiles=n_tiles,
        tile_sizes=tile_sizes,
        n_plants=n_plants,
        require_plant_idx=False,
        min_events=eff_min_stratum,
    )
    n_conc = _validate_single_event_stratum(
        "concordant_events",
        concordant_events,
        n_tiles=n_tiles,
        tile_sizes=tile_sizes,
        n_plants=n_plants,
        require_plant_idx=True,
        min_events=eff_min_stratum,
    )

    # Verify every expected plant has >= 1 primary event
    prim_plants = np.asarray(primary_events.plant_idx, dtype=np.int64)
    plant_counts = np.bincount(prim_plants, minlength=n_plants)
    empty_plants = [p_names[i] for i in range(n_plants) if int(plant_counts[i]) == 0]
    if empty_plants:
        raise ValueError(
            f"All {n_plants} active plants must have >= 1 primary event; empty plants: {empty_plants}"
        )

    # 6. Concordant border stratum MUST exactly match primary_events (after canonical sort)
    if n_conc != n_prim:
        raise ValueError(
            f"concordant_events count ({n_conc}) != primary_events count ({n_prim}); "
            "concordant stratum must equal primary event set"
        )
    pt, pc, pw, pp = _canonical_event_arrays(primary_events, include_plant=True)
    ct, cc, cw, cp = _canonical_event_arrays(concordant_events, include_plant=True)
    if (
        (not np.array_equal(pt, ct))
        or (not np.array_equal(pc, cc))
        or (pp is None)
        or (cp is None)
        or (not np.array_equal(pp, cp))
        or (not np.allclose(pw, cw, rtol=0.0, atol=1e-12))
    ):
        raise ValueError(
            "concordant_events does not identically match primary_events "
            "(tile_idx, local_cand_idx, plant_idx, and weight must match exactly after canonical sort)"
        )

    # 7. Left-only and right-only border strata MUST NOT be identical arrays
    if left_only_events is right_only_events:
        raise ValueError("left_only_events and right_only_events cannot be the same object/array")
    if n_left == n_right:
        lt, lc, lw, _ = _canonical_event_arrays(left_only_events, include_plant=False)
        rt, rc, rw, _ = _canonical_event_arrays(right_only_events, include_plant=False)
        if np.array_equal(lt, rt) and np.array_equal(lc, rc) and np.allclose(lw, rw, rtol=0.0, atol=1e-12):
            raise ValueError("left_only_events and right_only_events are identical arrays")

    # 8. Exact expected counts check when provided
    actual_counts = {
        "primary": n_prim,
        "bound_B_primary_ts": n_prim,
        "concordant": n_conc,
        "left_only": n_left,
        "right_only": n_right,
    }
    if expected_counts is not None:
        for k, exp_v in expected_counts.items():
            if k not in actual_counts:
                raise ValueError(f"Unknown key {k!r} in expected_counts; valid keys: {sorted(actual_counts)}")
            if int(actual_counts[k]) != int(exp_v):
                raise ValueError(
                    f"Exact count mismatch for {k!r}: expected {int(exp_v)}, got {int(actual_counts[k])}"
                )

    # 9. CV fold metadata, DEV-only chromosomes (tiles + folds), and >= 100 kb spatial buffer
    for req_key in ("blk_contigs", "blk_coords", "fold_of_block", "train_mask_by_fold", "val_mask_by_fold"):
        if req_key not in cv_info:
            raise ValueError(f"cv_info missing required key {req_key!r}")

    blk_contigs = [str(c) for c in cv_info["blk_contigs"]]
    blk_coords = np.asarray(cv_info["blk_coords"], dtype=np.float64)
    fold_of_block = np.asarray(cv_info["fold_of_block"], dtype=np.int64)
    train_masks = np.asarray(cv_info["train_mask_by_fold"], dtype=bool)
    val_masks = np.asarray(cv_info["val_mask_by_fold"], dtype=bool)

    n_blocks = len(blk_contigs)
    if n_blocks < 2:
        raise ValueError(f"cv_info must contain >= 2 genomic blocks, got {n_blocks}")
    if blk_coords.shape != (n_blocks,) or not bool(np.all(np.isfinite(blk_coords))):
        raise ValueError("cv_info['blk_coords'] must be finite 1-D of length n_blocks")
    if fold_of_block.shape != (n_blocks,) or bool(np.any(fold_of_block < 0)):
        raise ValueError("cv_info['fold_of_block'] has invalid shape or unassigned blocks")
    if train_masks.ndim != 2 or val_masks.ndim != 2 or train_masks.shape != val_masks.shape or train_masks.shape[1] != n_blocks:
        raise ValueError("cv_info train_mask_by_fold / val_mask_by_fold shape mismatch")

    tile_blk = np.asarray(tile_source.tile_block_idx, dtype=np.int64)
    if int(np.min(tile_blk)) < 0 or int(np.max(tile_blk)) >= n_blocks:
        raise ValueError(
            f"tile_source.tile_block_idx out of bounds [0, {n_blocks - 1}]"
        )

    # Verify DEV-only chromosomes on CV fold blocks
    bad_fold_chroms = sorted(set(c for c in blk_contigs if c not in DEV_CHROMS))
    if bad_fold_chroms:
        raise ValueError(
            f"Non-DEV chromosomes found in cv_info['blk_contigs']: {bad_fold_chroms} "
            f"(only {sorted(DEV_CHROMS)} permitted)"
        )

    # Verify DEV-only chromosomes on tiles (explicit argument or tile_source.tile_chroms)
    eff_tile_chroms = tile_chroms if tile_chroms is not None else getattr(tile_source, "tile_chroms", None)
    if eff_tile_chroms is not None:
        tc_list = [str(c) for c in eff_tile_chroms]
        if len(tc_list) != n_tiles:
            raise ValueError(f"tile_chroms length ({len(tc_list)}) != n_tiles ({n_tiles})")
        bad_tile_chroms = sorted(set(c for c in tc_list if c not in DEV_CHROMS))
        if bad_tile_chroms:
            raise ValueError(
                f"Non-DEV chromosomes found in tile_chroms: {bad_tile_chroms} "
                f"(only {sorted(DEV_CHROMS)} permitted)"
            )
        # Ensure tile chromosome matches its block's chromosome
        for t_i in range(n_tiles):
            b_chr = blk_contigs[int(tile_blk[t_i])]
            if tc_list[t_i] != b_chr:
                raise ValueError(
                    f"Tile {t_i} chrom {tc_list[t_i]!r} != block {int(tile_blk[t_i])} chrom {b_chr!r}"
                )

    # Verify spatial >= 100 kb fold buffer explicitly across every fold and chromosome
    n_folds = int(train_masks.shape[0])
    if n_folds < 2:
        raise ValueError(f"cv_info must have >= 2 folds, got {n_folds}")
    min_sep_observed = float("inf")
    blk_contig_arr = np.asarray(blk_contigs, dtype=object)
    for f_i in range(n_folds):
        tr_m = train_masks[f_i]
        va_m = val_masks[f_i]
        if not bool(np.any(tr_m)) or not bool(np.any(va_m)):
            raise ValueError(f"Fold {f_i} has empty training or validation set")
        if bool(np.any(tr_m & va_m)):
            raise ValueError(f"Fold {f_i} has overlapping training and validation blocks")
        for chrom in sorted(set(blk_contigs)):
            c_mask = blk_contig_arr == chrom
            tr_c = blk_coords[tr_m & c_mask]
            va_c = blk_coords[va_m & c_mask]
            if tr_c.size == 0 or va_c.size == 0:
                continue
            va_sorted = np.sort(va_c)
            pos = np.searchsorted(va_sorted, tr_c)
            d_min = float("inf")
            has_r = pos < va_sorted.size
            if bool(np.any(has_r)):
                d_min = min(d_min, float(np.min(np.abs(va_sorted[pos[has_r]] - tr_c[has_r]))))
            has_l = pos > 0
            if bool(np.any(has_l)):
                d_min = min(d_min, float(np.min(np.abs(tr_c[has_l] - va_sorted[pos[has_l] - 1]))))
            min_sep_observed = min(min_sep_observed, d_min)
            if d_min <= float(min_buffer_bp):
                raise ValueError(
                    f"Spatial CV buffer violated on fold {f_i} ({chrom}): "
                    f"min train-val block center distance = {d_min:.1f} bp <= {float(min_buffer_bp):.1f} bp"
                )

    return {
        "validated": True,
        "n_tiles": n_tiles,
        "n_nuis": int(tile_source.n_nuis),
        "n_blocks": n_blocks,
        "n_folds": n_folds,
        "n_plants_active": n_plants,
        "dev_chroms_verified": sorted(set(blk_contigs)),
        "min_cv_train_val_distance_bp": min_sep_observed if math.isfinite(min_sep_observed) else None,
        "counts": {
            "primary": n_prim,
            "concordant": n_conc,
            "left_only": n_left,
            "right_only": n_right,
        },
        "dropped_unexplained": 0,
        "mask_radii": mr_list,
        "n_boot_spec": int(n_boot_spec),
    }


# ---------------------------------------------------------------------------
# 10. Deterministic Final Verdict Engine (`Steers 179, 194, 196, 197, 200`)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Order4Verdict:
    """Deterministic final verdict mapping all Order-4 masks and endpoints (Steers 179, 194, 196, 197, 200)."""

    verdict: str  # "PASS", "FAIL", "AMBIGUOUS", "NUMERICAL_FAILURE"
    sub_label: str
    direction: str  # "positive", "negative_anti_phase", "none"
    reason_codes: tuple[str, ...]
    primary_mask: str
    primary_or_hat: float
    primary_or_ci95: tuple[float, float]
    or_corrected: float | None
    or_corrected_ci95_low: float | None
    or_corrected_ci95_high: float | None
    primary_p_col1: float
    primary_gates_passed: dict[str, bool]
    border_status: str
    border_status_meaning: str
    meets_or_min_1p05: bool
    meets_or_min_1p05_uncorrected: bool
    meets_or_min_1p05_corrected: bool | None
    uncorrected_only_meets_or_min: bool
    or_min_scale_note: str
    thinned_10kb_col1_consistent: bool | None
    thinned_10kb_summary: dict[str, Any] | None
    mask_consistency: dict[str, Any]
    secondary_endpoint_summary: dict[str, Any]
    non_gating_conflicts: tuple[dict[str, Any], ...]
    summary_text: str
    border_caveat: str

    def to_dict(self) -> dict[str, Any]:
        corr_ci = (
            [self.or_corrected_ci95_low, self.or_corrected_ci95_high]
            if (self.or_corrected_ci95_low is not None and self.or_corrected_ci95_high is not None)
            else None
        )
        return {
            "verdict": self.verdict,
            "sub_label": self.sub_label,
            "direction": self.direction,
            "reason_codes": list(self.reason_codes),
            "primary_mask": self.primary_mask,
            "primary_or_hat": self.primary_or_hat,
            "primary_or_ci95": [self.primary_or_ci95[0], self.primary_or_ci95[1]],
            "or_corrected": self.or_corrected,
            "or_corrected_ci95_low": self.or_corrected_ci95_low,
            "or_corrected_ci95_high": self.or_corrected_ci95_high,
            "or_corrected_ci95": corr_ci,
            "primary_p_col1": self.primary_p_col1,
            "primary_gates_passed": dict(self.primary_gates_passed),
            "border_status": self.border_status,
            "border_status_meaning": self.border_status_meaning,
            "meets_or_min_1p05": self.meets_or_min_1p05,
            "meets_or_min_1p05_uncorrected": self.meets_or_min_1p05_uncorrected,
            "meets_or_min_1p05_corrected": self.meets_or_min_1p05_corrected,
            "uncorrected_only_meets_or_min": self.uncorrected_only_meets_or_min,
            "or_min_scale_note": self.or_min_scale_note,
            "thinned_10kb_col1_consistent": self.thinned_10kb_col1_consistent,
            "thinned_10kb_summary": self.thinned_10kb_summary,
            "mask_consistency": self.mask_consistency,
            "secondary_endpoint_summary": self.secondary_endpoint_summary,
            "non_gating_conflicts": [dict(c) for c in self.non_gating_conflicts],
            "summary_text": self.summary_text,
            "border_caveat": self.border_caveat,
        }


def _extract_single_draw_gate_info(gate_res: Mapping[str, Any]) -> dict[str, Any]:
    """Extract normalized single-draw fields from an `evaluate_order4_gates` result mapping."""
    wf = gate_res.get("waterfall", {})
    diag = gate_res.get("step_diagnostics", {})

    def _pass(key: str) -> bool:
        blk = wf.get(key)
        if blk is None:
            return False
        return int(blk.get("pass_count", 0)) >= 1

    or_hat = float(diag.get("col1_or_hat", diag.get("col1_mean_or_hat", float("nan"))))
    beta_hat = float(diag.get("col1_beta_hat", diag.get("col1_mean_beta_hat", float("nan"))))
    p_col1 = float(diag.get("col1_p_block", diag.get("col1_mean_p_block", float("nan"))))
    ci_raw = diag.get("col1_or_ci95")
    if isinstance(ci_raw, (list, tuple)) and len(ci_raw) == 2:
        or_ci95 = (float(ci_raw[0]), float(ci_raw[1]))
    else:
        or_ci95 = (or_hat, or_hat)

    border_status = str(diag.get("col5_border_status", "NOT_EVALUATED"))
    b0: Mapping[str, Any] | None = None
    b_diag = diag.get("col5_border_gate")
    if isinstance(b_diag, Mapping) and isinstance(b_diag.get("per_draw"), list) and b_diag["per_draw"]:
        b0 = b_diag["per_draw"][0]
        if border_status in ("NOT_EVALUATED", "MULTI_DRAW"):
            border_status = str(
                b0.get("border_status", "PASS_BORDER" if b0.get("passes_border_gate") else "FAIL_BORDER_ARTEFACT")
            )

    or_corr_raw = diag.get("col5_or_corrected")
    if or_corr_raw is None and b0 is not None:
        or_corr_raw = b0.get("or_corrected", b0.get("border_corrected_or"))
    or_corrected: float | None = None
    if or_corr_raw is not None:
        v = float(or_corr_raw)
        if math.isfinite(v) and v > 0.0:
            or_corrected = v

    corr_ci_raw = diag.get("col5_or_corrected_ci95")
    if corr_ci_raw is None and b0 is not None:
        corr_ci_raw = b0.get("or_corrected_ci95", b0.get("ci95_border_corrected_or"))
    or_corr_lo: float | None = None
    or_corr_hi: float | None = None
    if isinstance(corr_ci_raw, (list, tuple)) and len(corr_ci_raw) == 2:
        lo_v, hi_v = float(corr_ci_raw[0]), float(corr_ci_raw[1])
        if math.isfinite(lo_v) and math.isfinite(hi_v):
            or_corr_lo, or_corr_hi = lo_v, hi_v

    num_fail = bool(gate_res.get("numerical_failure", False)) or (border_status == "NUMERICAL_FAILURE")
    if not (math.isfinite(or_hat) and or_hat > 0.0 and math.isfinite(p_col1)):
        num_fail = True

    return {
        "col1": _pass("col1_fixed_score"),
        "col2": _pass("col2_pos_oof_gain"),
        "col3": _pass("col3_beats_rivals_76_live"),
        "col4": _pass("col4_coding_comb_and_lopo"),
        "col5": _pass("col5_border_recovery_gate"),
        "border_gate_evaluated": bool(gate_res.get("border_gate_evaluated", False)),
        "border_status": border_status,
        "or_hat": or_hat,
        "or_ci95": or_ci95,
        "or_corrected": or_corrected,
        "or_corrected_ci95_low": or_corr_lo,
        "or_corrected_ci95_high": or_corr_hi,
        "beta_hat": beta_hat,
        "p_col1": p_col1,
        "numerical_failure": num_fail,
        "numerical_failure_reasons": list(gate_res.get("numerical_failure_reasons", [])),
    }


def _ci_overlaps(ci_a: tuple[float, float], ci_b: tuple[float, float]) -> bool:
    if not (all(math.isfinite(x) for x in ci_a) and all(math.isfinite(x) for x in ci_b)):
        return False
    return (ci_a[0] <= ci_b[1]) and (ci_b[0] <= ci_a[1])


def compute_order4_verdict(
    primary_mask_result: Mapping[str, Any],
    *,
    sensitivity_mask_results: Mapping[str, Mapping[str, Any]] | None = None,
    secondary_endpoint_results: Mapping[str, Mapping[str, Any]] | None = None,
    or_min: float = TARGET_MDE_OR,
) -> Order4Verdict:
    """Compute the single deterministic Order-4 verdict (`PASS / FAIL / AMBIGUOUS / NUMERICAL_FAILURE`).

    Implements O.J.R.'s 2026-12-29 approved rulings & Pass 40–41 Steers 179, 194, 196, 197, 200:
      1. `NUMERICAL_FAILURE`: any convergence or non-finite failure in primary (`±10`) or any
         sensitivity mask (`±7, ±8, ±15`). NEVER silently mapped to scientific `FAIL`.
      2. Primary `±10` gates Col 1..4 fail -> `FAIL` with exact stopping-gate sub-label.
      3. Primary `±10` Col 1..4 pass, Col 5 border status:
           - `FAIL_BORDER_ARTEFACT` (artefact or noisy single-border calls) -> `FAIL` (`FAIL_BORDER_ARTEFACT`).
           - `AMBIGUOUS_BORDER_NOISE` -> `AMBIGUOUS` (`AMBIGUOUS_BORDER_NOISE`).
           - `AMBIGUOUS_BORDER_UNEVEN_RECOVERY` (Pass 41 Ruling A / Steer 194) -> `AMBIGUOUS`
             (`AMBIGUOUS_BORDER_UNEVEN_RECOVERY`).
           - `PASS_BORDER` -> check mask sensitivity (`±10` vs `±15`) and pre-registered
             `thinned_10kb` Col-1 consistency.
      4. Mask disagreement: if `±15` has opposite sign to `±10`, OR `±15` fails Col 1 with
         a 95% OR CI disjoint from `±10`'s 95% OR CI -> `AMBIGUOUS` (`AMBIGUOUS_MASK_DISAGREEMENT`).
      5. Mandatory `thinned_10kb` reading (Steer 200 wording): pre-registered strictly as a
         **Col-1 directional & effect-size consistency check** (same sign + overlapping 95% OR CI).
         NEVER fails primary on thinned Col 4 (since Order 3 showed 97% Col-1 vs 0% Col-4 power
         at OR=1.05). **Any** opposite-sign reversal on `thinned_10kb` (whether Col-1 significant
         or non-significant), disjoint 95% OR CI, or numerical failure downgrades a primary pass
         to `AMBIGUOUS`.
      6. Non-gating conflicts (Steer 200): `±7`, `±8`, `±15`'s border check, and the six
         non-thinned secondary endpoints cannot change a primary `PASS` per O.J.R.'s ruling,
         but EVERY directional/CI/border conflict or numerical failure among them is recorded
         in `non_gating_conflicts` and named explicitly in `summary_text`.
      7. Direction, scale & `OR_min = 1.05` (Steer 197):
           - `OR_min = 1.05` is a **pre-detection** target; observed primary OR is post-detection
             (`~1.046` expected at true pre-detection `OR = 1.05`).
           - Reports primary recovery-corrected OR + 95% CI (`or_corrected`, `or_corrected_ci95_low`,
             `or_corrected_ci95_high`) alongside observed OR; compares `OR_min` against `or_corrected`
             when available (falling back to observed OR only when border gate is absent) and sets
             `uncorrected_only_meets_or_min = True` whenever ONLY the uncorrected OR reaches `1.05`.
           - Negative significant OR (`OR < 1`) is explicitly labeled `"negative_anti_phase"`.
    """
    prim = _extract_single_draw_gate_info(primary_mask_result)
    sens_map = dict(sensitivity_mask_results) if sensitivity_mask_results is not None else {}
    sec_map = dict(secondary_endpoint_results) if secondary_endpoint_results is not None else {}

    prim_gates = {
        "col1": prim["col1"],
        "col2": prim["col2"],
        "col3": prim["col3"],
        "col4": prim["col4"],
        "col5": prim["col5"],
    }

    # Summarize sensitivity masks & collect non-gating conflicts (Steer 200)
    mask_consistency: dict[str, Any] = {}
    num_fail_masks: list[str] = []
    non_gating_conflicts: list[dict[str, Any]] = []
    if prim["numerical_failure"]:
        num_fail_masks.append(f"pm{PRIMARY_MASK_RADIUS}")

    prim_or_valid = bool(math.isfinite(prim["or_hat"]) and prim["or_hat"] > 0.0)

    for m_key, m_res in sens_map.items():
        mk = str(m_key)
        mi = _extract_single_draw_gate_info(m_res)
        if mi["numerical_failure"]:
            num_fail_masks.append(mk)
        same_dir = (
            prim_or_valid
            and math.isfinite(mi["or_hat"])
            and mi["or_hat"] > 0.0
            and (int(np.sign(math.log(mi["or_hat"]))) == int(np.sign(math.log(prim["or_hat"]))))
        )
        ov_m = _ci_overlaps(mi["or_ci95"], prim["or_ci95"])
        mask_consistency[mk] = {
            "or_hat": mi["or_hat"],
            "or_ci95": [mi["or_ci95"][0], mi["or_ci95"][1]],
            "or_corrected": mi["or_corrected"],
            "p_col1": mi["p_col1"],
            "col1": mi["col1"],
            "col5": mi["col5"],
            "border_status": mi["border_status"],
            "same_direction_as_primary": bool(same_dir),
            "ci95_overlaps_primary": bool(ov_m),
            "numerical_failure": mi["numerical_failure"],
        }
        # Non-gating conflicts in sensitivity masks (Steer 200):
        # - For ±7, ±8 (and any non-pm15 mask): direction reversal, disjoint CI, or border failure/ambiguity
        # - For ±15: border failure/ambiguity (since only ±15 sign & CI-disjoint attenuation gate primary PASS)
        if not mi["numerical_failure"]:
            if mk != "pm15":
                if prim_or_valid and (not same_dir):
                    non_gating_conflicts.append({
                        "source": mk,
                        "category": "opposite_sign_significant" if mi["col1"] else "opposite_sign_directional",
                        "detail": (
                            f"{mk} points in opposite direction (OR={mi['or_hat']:.4f}, p={mi['p_col1']:.3g}, "
                            f"col1={mi['col1']})"
                        ),
                        "gating": False,
                    })
                elif prim_or_valid and (not ov_m):
                    non_gating_conflicts.append({
                        "source": mk,
                        "category": "disjoint_ci95",
                        "detail": (
                            f"{mk} 95% OR CI [{mi['or_ci95'][0]:.4f}, {mi['or_ci95'][1]:.4f}] "
                            f"does not overlap primary ±10 CI [{prim['or_ci95'][0]:.4f}, {prim['or_ci95'][1]:.4f}]"
                        ),
                        "gating": False,
                    })
            if mi["border_status"] not in ("PASS_BORDER", "NOT_EVALUATED"):
                non_gating_conflicts.append({
                    "source": mk,
                    "category": "border_non_pass",
                    "detail": f"{mk} border check status={mi['border_status']}",
                    "gating": False,
                })

    # Summarize secondary endpoints (including mandatory thinned_10kb Col-1 reading & Steer 200 conflicts)
    secondary_summary: dict[str, Any] = {}
    thinned_consistent: bool | None = None
    thinned_summary: dict[str, Any] | None = None
    thinned_sig_opposite = False

    for ep_name, ep_res in sec_map.items():
        ep = str(ep_name)
        ei = _extract_single_draw_gate_info(ep_res)
        same_dir_ep = (
            prim_or_valid
            and math.isfinite(ei["or_hat"])
            and ei["or_hat"] > 0.0
            and (int(np.sign(math.log(ei["or_hat"]))) == int(np.sign(math.log(prim["or_hat"]))))
        )
        ov_ep = _ci_overlaps(ei["or_ci95"], prim["or_ci95"])
        ep_entry = {
            "or_hat": ei["or_hat"],
            "or_ci95": [ei["or_ci95"][0], ei["or_ci95"][1]],
            "or_corrected": ei["or_corrected"],
            "p_col1": ei["p_col1"],
            "col1": ei["col1"],
            "col2": ei["col2"],
            "col3": ei["col3"],
            "col4": ei["col4"],
            "col5": ei["col5"],
            "border_status": ei["border_status"],
            "same_direction_as_primary": bool(same_dir_ep),
            "ci95_overlaps_primary": bool(ov_ep),
            "numerical_failure": ei["numerical_failure"],
        }
        secondary_summary[ep] = ep_entry
        if ep == "thinned_10kb":
            thinned_consistent = bool(same_dir_ep and ov_ep and (not ei["numerical_failure"]))
            thinned_sig_opposite = bool(ei["col1"] and (not same_dir_ep))
            thinned_summary = dict(ep_entry)
            thinned_summary["col1_directional_effect_consistent"] = thinned_consistent
            thinned_summary["reading_rule"] = (
                "Pre-registered Col-1 directional & effect-size consistency check: any opposite-sign "
                "reversal (significant or non-significant), disjoint 95% OR CI, or numerical failure "
                "downgrades a primary pass to AMBIGUOUS (Col-4 failure expected at OR=1.05 and never fails primary)"
            )
            if ei["numerical_failure"]:
                non_gating_conflicts.append({
                    "source": ep,
                    "category": "numerical_failure",
                    "detail": f"{ep} experienced numerical failure ({ei['numerical_failure_reasons']})",
                    "gating": False,
                })
        else:
            # Non-thinned secondary endpoints NEVER alter a primary PASS -> record ALL conflicts/failures!
            if ei["numerical_failure"]:
                non_gating_conflicts.append({
                    "source": ep,
                    "category": "numerical_failure",
                    "detail": f"{ep} experienced numerical failure ({ei['numerical_failure_reasons']})",
                    "gating": False,
                })
            else:
                if prim_or_valid and (not same_dir_ep):
                    non_gating_conflicts.append({
                        "source": ep,
                        "category": "opposite_sign_significant" if ei["col1"] else "opposite_sign_directional",
                        "detail": (
                            f"{ep} points in opposite direction (OR={ei['or_hat']:.4f}, "
                            f"p={ei['p_col1']:.3g}, col1={ei['col1']})"
                        ),
                        "gating": False,
                    })
                elif prim_or_valid and (not ov_ep):
                    non_gating_conflicts.append({
                        "source": ep,
                        "category": "disjoint_ci95",
                        "detail": (
                            f"{ep} 95% OR CI [{ei['or_ci95'][0]:.4f}, {ei['or_ci95'][1]:.4f}] "
                            f"does not overlap primary ±10 CI [{prim['or_ci95'][0]:.4f}, {prim['or_ci95'][1]:.4f}]"
                        ),
                        "gating": False,
                    })
                if ei["border_status"] not in ("PASS_BORDER", "NOT_EVALUATED"):
                    non_gating_conflicts.append({
                        "source": ep,
                        "category": "border_non_pass",
                        "detail": f"{ep} border check status={ei['border_status']}",
                        "gating": False,
                    })

    b_status_meaning = _border_status_meaning(prim["border_status"])
    conflicts_tuple = tuple(non_gating_conflicts)
    conflicts_phrase = ""
    if conflicts_tuple:
        conflicts_phrase = (
            " Non-gating conflicts/numerical failures noted (do not alter verdict per ruling): "
            + "; ".join(c["detail"] for c in conflicts_tuple)
            + "."
        )

    # 1. NUMERICAL_FAILURE takes top priority (NEVER silently mapped to scientific FAIL)
    if num_fail_masks:
        codes = tuple(["NUMERICAL_FAILURE_CONVERGENCE"] + [f"NUMERICAL_FAILURE_{m.upper()}" for m in sorted(set(num_fail_masks))])
        summary = (
            f"NUMERICAL_FAILURE: Non-converged or non-finite fit detected in mask(s) {', '.join(sorted(set(num_fail_masks)))}. "
            f"No scientific PASS or FAIL verdict is declared; inspect solver convergence diagnostics before interpretation."
            f"{conflicts_phrase}"
        )
        return Order4Verdict(
            verdict="NUMERICAL_FAILURE",
            sub_label="NUMERICAL_FAILURE",
            direction="none",
            reason_codes=codes,
            primary_mask=f"pm{PRIMARY_MASK_RADIUS}",
            primary_or_hat=prim["or_hat"],
            primary_or_ci95=prim["or_ci95"],
            or_corrected=prim["or_corrected"],
            or_corrected_ci95_low=prim["or_corrected_ci95_low"],
            or_corrected_ci95_high=prim["or_corrected_ci95_high"],
            primary_p_col1=prim["p_col1"],
            primary_gates_passed=prim_gates,
            border_status=prim["border_status"],
            border_status_meaning=b_status_meaning,
            meets_or_min_1p05=False,
            meets_or_min_1p05_uncorrected=False,
            meets_or_min_1p05_corrected=None,
            uncorrected_only_meets_or_min=False,
            or_min_scale_note=OR_MIN_SCALE_NOTE,
            thinned_10kb_col1_consistent=thinned_consistent,
            thinned_10kb_summary=thinned_summary,
            mask_consistency=mask_consistency,
            secondary_endpoint_summary=secondary_summary,
            non_gating_conflicts=conflicts_tuple,
            summary_text=summary,
            border_caveat=BORDER_GATE_SHARED_BIAS_CAVEAT,
        )

    # Effect-size, recovery-corrected scale & direction diagnostics on primary ±10 (Steer 197)
    log_or_prim = math.log(prim["or_hat"])
    log_or_min = math.log(float(or_min))
    meets_or_min_uncorr = bool(abs(log_or_prim) >= log_or_min - 1e-12)
    or_corr_val = prim["or_corrected"]
    meets_or_min_corr: bool | None = (
        bool(abs(math.log(or_corr_val)) >= log_or_min - 1e-12) if (or_corr_val is not None) else None
    )
    uncorrected_only_meets = bool(meets_or_min_uncorr and (meets_or_min_corr is False))
    meets_or_min = meets_or_min_corr if (meets_or_min_corr is not None) else meets_or_min_uncorr

    if prim["col1"]:
        direction = "positive" if log_or_prim > 0.0 else "negative_anti_phase"
    else:
        direction = "none"

    reason_codes: list[str] = []

    # 2. Primary Col 1..4 checks
    if not prim["col1"]:
        reason_codes.append("PRIMARY_COL1_NOT_SIGNIFICANT")
        verdict = "FAIL"
        sub_label = "FAIL_NO_SIGNAL"
    elif not prim["col2"]:
        reason_codes.append("PRIMARY_COL2_OOF_GAIN_NOT_POSITIVE")
        verdict = "FAIL"
        sub_label = "FAIL_NO_OOF_GAIN"
    elif not prim["col3"]:
        reason_codes.append("PRIMARY_COL3_OFFBAND_RIVALS_NOT_BEATEN")
        verdict = "FAIL"
        sub_label = "FAIL_OFFBAND_NONSPECIFIC"
    elif not prim["col4"]:
        reason_codes.append("PRIMARY_COL4_CODING_COMB_OR_LOPO_FAILED")
        verdict = "FAIL"
        sub_label = "FAIL_CODING_COMB_OR_LOPO"
    else:
        # Col 1..4 ALL passed -> evaluate Col 5 Border-Recovery Gate (incl. Ruling A / Steer 194)
        b_stat = prim["border_status"]
        if b_stat == "FAIL_BORDER_ARTEFACT":
            reason_codes.append("PRIMARY_COL5_BORDER_ARTEFACT_OR_NOISY_SINGLE_BORDER")
            verdict = "FAIL"
            sub_label = "FAIL_BORDER_ARTEFACT"
        elif b_stat == "AMBIGUOUS_BORDER_UNEVEN_RECOVERY":
            reason_codes.append("PRIMARY_COL5_BORDER_UNEVEN_RECOVERY_AMBIGUOUS")
            verdict = "AMBIGUOUS"
            sub_label = "AMBIGUOUS_BORDER_UNEVEN_RECOVERY"
        elif b_stat == "AMBIGUOUS_BORDER_NOISE":
            reason_codes.append("PRIMARY_COL5_BORDER_NOISE_AMBIGUOUS")
            verdict = "AMBIGUOUS"
            sub_label = "AMBIGUOUS_BORDER_NOISE"
        elif b_stat != "PASS_BORDER":
            reason_codes.append("PRIMARY_COL5_BORDER_NOT_EVALUATED")
            verdict = "AMBIGUOUS"
            sub_label = "AMBIGUOUS_BORDER_NOT_EVALUATED"
        else:
            # All 5 primary ±10 gates passed! Check sensitivity masks (±15) & thinned_10kb Col-1 reading.
            pm15_info = mask_consistency.get("pm15")
            mask_disagree = False
            if pm15_info is not None:
                if not pm15_info["same_direction_as_primary"]:
                    mask_disagree = True
                    reason_codes.append("MASK_PM10_VS_PM15_SIGN_MISMATCH")
                elif (not pm15_info["col1"]) and (not pm15_info["ci95_overlaps_primary"]):
                    mask_disagree = True
                    reason_codes.append("MASK_PM10_VS_PM15_ATTENUATION_DISAGREEMENT")
                else:
                    reason_codes.append("MASK_PM15_DIRECTION_CONSISTENT")

            thin_disagree = False
            if thinned_summary is not None:
                if thinned_sig_opposite:
                    thin_disagree = True
                    reason_codes.append("THINNED_10KB_SIGNIFICANT_OPPOSITE_SIGN")
                elif not thinned_consistent:
                    thin_disagree = True
                    reason_codes.append("THINNED_10KB_COL1_EFFECT_INCONSISTENT")
                else:
                    reason_codes.append("THINNED_10KB_COL1_CONSISTENT")

            if mask_disagree:
                verdict = "AMBIGUOUS"
                sub_label = "AMBIGUOUS_MASK_DISAGREEMENT"
            elif thin_disagree:
                verdict = "AMBIGUOUS"
                sub_label = "AMBIGUOUS_THINNED_10KB_INCONSISTENT"
            else:
                verdict = "PASS"
                reason_codes.append("ALL_FIVE_PRIMARY_GATES_PASSED")
                if direction == "positive":
                    reason_codes.append("DIRECTION_POSITIVE")
                    if meets_or_min:
                        sub_label = "PASS_MEETS_OR_MIN"
                        reason_codes.append("MEETS_OR_MIN_1P05")
                    else:
                        sub_label = "PASS_SIGNIFICANT_BELOW_OR_MIN"
                        reason_codes.append("BELOW_OR_MIN_1P05")
                else:
                    reason_codes.append("DIRECTION_NEGATIVE_ANTI_PHASE")
                    if meets_or_min:
                        sub_label = "PASS_ANTI_PHASE_MEETS_OR_MIN"
                        reason_codes.append("MEETS_OR_MIN_1P05")
                    else:
                        sub_label = "PASS_ANTI_PHASE_BELOW_OR_MIN"
                        reason_codes.append("BELOW_OR_MIN_1P05")
                if uncorrected_only_meets:
                    reason_codes.append("UNCORRECTED_ONLY_MEETS_OR_MIN_1P05")

    # Plain-English deterministic summary (Steers 194, 196, 197, 200)
    dir_phrase = (
        "in-phase positive rotational preference (OR > 1)"
        if direction == "positive"
        else ("anti-phase negative rotational preference (OR < 1)" if direction == "negative_anti_phase" else "no significant rotational preference")
    )
    corr_phrase = ""
    if or_corr_val is not None:
        if prim["or_corrected_ci95_low"] is not None and prim["or_corrected_ci95_high"] is not None:
            corr_phrase = (
                f"; recovery-corrected OR = {or_corr_val:.4f} "
                f"(95% CI [{prim['or_corrected_ci95_low']:.4f}, {prim['or_corrected_ci95_high']:.4f}])"
            )
        else:
            corr_phrase = f"; recovery-corrected OR = {or_corr_val:.4f}"
    or_phrase = (
        f"primary ±10 observed post-detection OR = {prim['or_hat']:.4f} "
        f"(95% CI [{prim['or_ci95'][0]:.4f}, {prim['or_ci95'][1]:.4f}], Col-1 p = {prim['p_col1']:.3g}){corr_phrase}"
    )
    if uncorrected_only_meets:
        or_min_phrase = (
            f"reaches pre-detection target OR_min = {or_min:.2f} ONLY on the uncorrected observed OR "
            f"(recovery-corrected OR = {or_corr_val:.4f} lies below {or_min:.2f}; {OR_MIN_SCALE_NOTE})"
        )
    elif meets_or_min:
        or_min_phrase = f"meets the pre-detection target effect size OR_min = {or_min:.2f} ({OR_MIN_SCALE_NOTE})"
    else:
        or_min_phrase = (
            f"is statistically significant and border-validated, but lies below the pre-detection "
            f"target effect size OR_min = {or_min:.2f} ({OR_MIN_SCALE_NOTE})"
        )
    thin_phrase = ""
    if thinned_summary is not None:
        thin_phrase = (
            f" 10-kb thinned Col-1 check: OR = {thinned_summary['or_hat']:.4f} "
            f"(p = {thinned_summary['p_col1']:.3g}, consistent={thinned_consistent}; Col-4 non-gating by pre-registration)."
        )

    if verdict == "PASS":
        summary_text = (
            f"PASS ({sub_label}): All 5 primary ±10 gates passed with {dir_phrase}; {or_phrase}, which {or_min_phrase}. "
            f"Border status: {prim['border_status']} ({b_status_meaning}).{thin_phrase}{conflicts_phrase}"
        )
    elif verdict == "AMBIGUOUS":
        summary_text = (
            f"AMBIGUOUS ({sub_label}): Primary ±10 Col 1–4 passed ({dir_phrase}; {or_phrase}), "
            f"but decision is held as AMBIGUOUS due to {', '.join(reason_codes)} "
            f"(border status: {prim['border_status']} — {b_status_meaning}).{thin_phrase}{conflicts_phrase}"
        )
    else:
        summary_text = (
            f"FAIL ({sub_label}): Primary ±10 evaluation failed ({', '.join(reason_codes)}); {or_phrase}; "
            f"border status: {prim['border_status']} ({b_status_meaning}).{thin_phrase}{conflicts_phrase}"
        )

    return Order4Verdict(
        verdict=verdict,
        sub_label=sub_label,
        direction=direction,
        reason_codes=tuple(reason_codes),
        primary_mask=f"pm{PRIMARY_MASK_RADIUS}",
        primary_or_hat=prim["or_hat"],
        primary_or_ci95=prim["or_ci95"],
        or_corrected=or_corr_val,
        or_corrected_ci95_low=prim["or_corrected_ci95_low"],
        or_corrected_ci95_high=prim["or_corrected_ci95_high"],
        primary_p_col1=prim["p_col1"],
        primary_gates_passed=prim_gates,
        border_status=prim["border_status"],
        border_status_meaning=b_status_meaning,
        meets_or_min_1p05=meets_or_min,
        meets_or_min_1p05_uncorrected=meets_or_min_uncorr,
        meets_or_min_1p05_corrected=meets_or_min_corr,
        uncorrected_only_meets_or_min=uncorrected_only_meets,
        or_min_scale_note=OR_MIN_SCALE_NOTE,
        thinned_10kb_col1_consistent=thinned_consistent,
        thinned_10kb_summary=thinned_summary,
        mask_consistency=mask_consistency,
        secondary_endpoint_summary=secondary_summary,
        non_gating_conflicts=conflicts_tuple,
        summary_text=summary_text,
        border_caveat=BORDER_GATE_SHARED_BIAS_CAVEAT,
    )


# ---------------------------------------------------------------------------
# 11. Retired Legacy Entrypoint (`Pass 41 Steer 199`)
# ---------------------------------------------------------------------------
def run_order4_real_dev(*args: Any, **kwargs: Any) -> dict[str, Any]:
    """RETIRED (Pass 41 Steer 199): refuses execution and redirects strictly to `exp_a_order4_runner.py`.

    The legacy pipeline entrypoint accepted lock files without creating the single-shot
    atomic execution receipt or checking full runner-level input/code/environment hashes.
    All Order-4 runs (real or synthetic) MUST execute through `exp_a_order4_runner.py`.
    """
    raise RuntimeError(
        "run_order4_real_dev is RETIRED (Pass 41 Steer 199): it lacks the single-shot "
        "atomic receipt and full tamper-proof lock checks. Execute Order 4 strictly via "
        "investigations/tree_of_life/exp_a_order4_runner.py instead."
    )


__all__ = [
    "PIPELINE_VERSION",
    "DEV_CHROMS_ORDER",
    "DEV_CHROMS",
    "VAL_DEV_CHROMS",
    "VAULT_FINAL_CHROMS",
    "SEALED_CHROMS",
    "PRIMARY_MASK_RADIUS",
    "SENSITIVITY_MASK_RADII",
    "ALL_MASK_RADII",
    "EXPECTED_VALID_STEPS_BY_MASK",
    "PRIMARY_ENDPOINT",
    "SENSITIVITY_ENDPOINTS",
    "ELIGIBILITY_MASK_NAME",
    "INFERENCE_MODE",
    "TARGET_MDE_OR",
    "ALPHA_TWO_SIDED",
    "Z_CRIT_TWO_SIDED",
    "Z_CI95",
    "N_CV_FOLDS",
    "BUFFER_BP",
    "N_ACTIVE_PLANTS",
    "MIN_PLANTS_CONSISTENT",
    "N_LIVE_OFFBAND_RIVALS_1DF",
    "NUISANCE_L2_STABILIZER",
    "MODEL3_L2_POS_GRID",
    "BORDER_GATE_EXPLAINED_FRAC_LIMIT",
    "BORDER_GATE_Q_CLAMP",
    "BORDER_GATE_UNEVEN_QC_GRID",
    "BORDER_GATE_SHARED_BIAS_CAVEAT",
    "BORDER_GATE_FAIL_ARTEFACT_MEANING",
    "OR_MIN_SCALE_NOTE",
    "BORDER_STATUS_VALUES",
    "ORDER4_VERDICT_VALUES",
    "ORDER4_NUISANCE_LEGACY_18_COL_NAMES",
    "ORDER4_NUISANCE_COL_NAMES",
    "OUTER_PM15_DIAG_COL_NAMES",
    "N_ORDER4_NUISANCE_COLS",
    "N_NUIS_COLS",
    "N_LEGACY_NUISANCE_COLS",
    "DEFAULT_NEWTON_MAX_ITER",
    "DEFAULT_NEWTON_GRAD_TOL",
    "DEFAULT_NEWTON_STEP_TOL",
    "DEFAULT_REAL_MIN_N_BOOT",
    "DEFAULT_REAL_MIN_STRATUM_EVENTS",
    "ORDER4_AUTH_LOCK_PATH",
    "Order4ExecutionLockedError",
    "TileChunk",
    "SparseDrawEvents",
    "StackedTileSource",
    "PackedTileSource",
    "NullBatchFitResult",
    "Order4Verdict",
    "enforce_dev_only_guards",
    "verify_order4_authorization",
    "get_order4_frozen_spec",
    "wilson_ci_95",
    "build_order4_projectors",
    "distinct_3mers_in_147bp_fast",
    "distinct_3mers_batch_windows",
    "build_order4_nuisance",
    "build_order4_tile_features",
    "build_buffered_block_folds",
    "compute_sufficient_stats_batch",
    "fit_order4_null_batch",
    "fit_order4_cv_and_scores_batch",
    "evaluate_border_uneven_recovery_grid",
    "classify_border_recovery_from_fits",
    "evaluate_border_recovery_gate",
    "evaluate_order4_gates",
    "extract_border_evidence_arrays",
    "recompute_border_gate_from_evidence_npz",
    "extract_order4_evidence_arrays",
    "recompute_gates_from_evidence_npz",
    "validate_order4_inputs",
    "compute_order4_verdict",
    "run_order4_real_dev",
]
