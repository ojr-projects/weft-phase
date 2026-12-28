"""Experiment A (Maize Mu, GSE279993 + W22 v2) — Frozen Unified Order-4 Analysis Pipeline.

Single frozen mathematical module executed identically by:
  - Order 2 full-DEV-scale blind null calibration,
  - Order 3 full-DEV-scale blind power waterfall, and
  - (post-signoff only, gated by O.J.R.-signed lock file) Order 4 real DEV evaluation.

Satisfies Opus Pass 39 Steers 169–174 and freezes O.J.R.'s 2026-12-28 pre-outcome rulings:
  1. Strict `tol_guard` (`DEV` = `chr1, chr4, chr7, chr10` ONLY; `VAL_DEV`/`VAULT_FINAL`
     hard-refused) + hard Order-4 execution refusal guard (`Order4ExecutionLockedError`).
     ZERO AST `assert` statements; every runtime guard remains active under `python3 -O`.
  2. Primary mask `±10` (`124` interior dinucleotide steps, dropping every step touching
     `[-10, +10]`); calibrated sensitivity masks `±7` (`130` steps), `±8` (`128` steps),
     and `±15` (`114` steps, zero-inspected outer check).
  3. Primary endpoint `bound_B_primary_ts` under exact genome-wide `31-mer` `E4_gw`
     eligibility, `100-kb` block clustering, `mode="panel_restricted"` (`G = 17` active
     plants; 5,000-unit floor exception recorded with `D_min = 10 kb` thinning plus
     `1/m_coord` unique-coord, `singleton_1p1t`, `bound_B_strict`, and `bound_C`
     sensitivities). Pre-detection target MDE `OR_min = 1.05` per within-tile SD,
     two-sided `alpha = 0.025` (no Exp B recycling).
  4. Frozen `18`-column nuisance basis `X_order4` (11 palindromic motif/shoulder positions
     `d = 0..10` + cubic GC + distinct 3-mer complexity + softmask + `imm31` + flank GC
     asymmetry), fitted fresh in every draw via streaming warm-started damped conditional-
     multinomial Newton-Raphson (`< 1e-9` max gradient & `< 1e-9` parity with
     `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`), both
     whole-DEV and strictly inside each 5-fold buffered `100-kb` CV training fold.
  5. Frozen 5-gate decision stack (`Col 1 -> Col 2 -> Col 3 -> Col 4 -> Col 5`):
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
       - Col 5 (`Steer 173 [BLOCKING]`): Border-Recovery Gate fitting identical
         `X_order4 + z_f0` on `left_only`, `right_only`, and `concordant` strata plus
         `100-kb` block-clustered `P(concordant | detected)` logistic slope.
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
# 1. Frozen Pre-Outcome Rulings & Governance Constants (O.J.R., 2026-12-28)
# ---------------------------------------------------------------------------
PIPELINE_VERSION: str = "order4_unified_v1.0_frozen"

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
    "unique_coord_inv_m",
    "singleton_1p1t",
    "bound_B_strict",
    "bound_C",
    "thinned_10kb",
)
ELIGIBILITY_MASK_NAME: str = "E4_gw_exact_31mer"
INFERENCE_MODE: str = "panel_restricted"

TARGET_MDE_OR: float = 1.05
ALPHA_TWO_SIDED: float = 0.025
Z_CRIT_TWO_SIDED: float = float(norm.ppf(1.0 - ALPHA_TWO_SIDED / 2.0))  # 2.2414027276...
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

ORDER4_NUISANCE_COL_NAMES: tuple[str, ...] = (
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
N_ORDER4_NUISANCE_COLS: int = len(ORDER4_NUISANCE_COL_NAMES)  # 18

ORDER4_AUTH_LOCK_PATH: Path = REPO_ROOT / "splits" / "EXP_A_ORDER4_DEV_AUTHORIZED.json"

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
        "nuisance_l2_stabilizer": NUISANCE_L2_STABILIZER,
        "n_live_offband_rivals_1df": N_LIVE_OFFBAND_RIVALS_1DF,
        "nyquist_2bp_1df_status": "structurally_zero_in_is_half_False_even_1df",
        "model3_l2_pos_grid": list(MODEL3_L2_POS_GRID),
        "border_gate_explained_frac_limit": BORDER_GATE_EXPLAINED_FRAC_LIMIT,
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


def build_order4_nuisance(
    tile_data: Mapping[str, Any],
    *,
    include_outer_pm15_comp: bool = False,
) -> np.ndarray:
    """Build the frozen 18-column Order-4 nuisance design matrix `X_order4` (matching Order 2).

    Columns (18 total when `include_outer_pm15_comp=False`):
      - `0..10`: `pal_mat` (`11` palindromic base-position PWM log-odds columns `d = 0..10`,
                 covering the `[-7, +7]` core [`d = 0..7`] + `±8..±10` shoulder [`d = 8..10`])
      - `11..13`: `gc_c`, `gc_c^2`, `gc_c^3` (cubic 147-bp GC composition centered at 0.50)
      - `14`: `d3mer_147` (distinct valid ACGT 3-mers in 147-bp window divided by 64.0)
      - `15`: `soft_147` (softmasked base fraction in 147-bp window)
      - `16`: `imm31` (immediate 31-bp both-flank uniqueness indicator)
      - `17`: `flank_gc_asym` (`|gc_l50 - gc_r50|` across `[-54,-5]` vs `[+5,+54]`)

    Optional diagnostic flag `include_outer_pm15_comp=True` (ONLY for Step-A `E31` stress
    probe — NEVER enabled in primary Order 4) appends 2 local composition columns across the
    `±11..±15` outer band (`outer_pm15_gc_c`, `outer_pm15_ww_ss`), yielding 20 columns.

    Accepts either:
      (a) Packed tile format: `packed_seg` (`uint8 (646,)`), `e4_mask` (`bool (500,)`) or
          `idx_cand` (`int (m,)`), `pwm_pm15` (`(31, 4|5)`), optional `imm31` (`(500,)` or `(m,)`),
          optional `d3mer_147_tile` (`(500,)`).
      (b) Explicit window batch format: `win147_b` (`uint8 (m, 147)`), `win147_s` (`uint8 (m, 147)`),
          `pwm_pm15` (`(31, 4|5)`), optional `imm31` (`(m,)`).
    """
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
        n_cols = N_ORDER4_NUISANCE_COLS + (len(OUTER_PM15_DIAG_COL_NAMES) if include_outer_pm15_comp else 0)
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

        if include_outer_pm15_comp:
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
    n_cols = N_ORDER4_NUISANCE_COLS + (len(OUTER_PM15_DIAG_COL_NAMES) if include_outer_pm15_comp else 0)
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
    if include_outer_pm15_comp:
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
    include_outer_pm15_comp: bool = False,
    include_pos_flank_for_mask: int | None = None,
    d3mer_147_tile: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute exact `X_order4`, masked 1-df projections `Z_by_mask`, and optional Model-3 basis for one tile."""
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
        include_outer_pm15_comp=include_outer_pm15_comp,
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
    ) -> None:
        X_arr = np.asarray(X_all, dtype=np.float64)
        _require(X_arr.ndim == 2 and X_arr.shape[0] > 0, "X_all must be non-empty 2-D", ValueError)
        _require(bool(np.all(np.isfinite(X_arr))), "X_all must be finite", ValueError)
        sz = np.asarray(tile_sizes, dtype=np.int64)
        _require(sz.ndim == 1 and sz.size > 0 and bool(np.all(sz > 0)), "tile_sizes must be positive 1-D", ValueError)
        _require(int(np.sum(sz)) == X_arr.shape[0], "sum(tile_sizes) must equal X_all.shape[0]", ValueError)
        blk = np.asarray(tile_block_idx, dtype=np.int64)
        _require(blk.shape == (sz.size,), "tile_block_idx length must match n_tiles", ValueError)

        self.X_all = np.ascontiguousarray(X_arr, dtype=np.float64)
        self.tile_sizes = sz
        self.tile_offsets = np.zeros(sz.size + 1, dtype=np.int64)
        np.cumsum(sz, out=self.tile_offsets[1:])
        self.tile_block_idx = blk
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
        include_outer_pm15_comp: bool = False,
    ) -> None:
        seq = np.asarray(tile_seq_packed, dtype=np.uint8)
        e4 = np.asarray(tile_e4_mask, dtype=bool)
        _require(seq.ndim == 2 and seq.shape[1] == SEG_LEN, f"tile_seq_packed must be (T, {SEG_LEN})", ValueError)
        _require(e4.shape == (seq.shape[0], TILE_BP), f"tile_e4_mask must be (T, {TILE_BP})", ValueError)
        blk = np.asarray(tile_block_idx, dtype=np.int64)
        _require(blk.shape == (seq.shape[0],), "tile_block_idx length must match n_tiles", ValueError)

        self.tile_seq_packed = seq
        self.tile_e4_mask = e4
        self.pwm_pm15 = _normalize_pwm_pm15(pwm_pm15)
        self.tile_block_idx = blk
        self.proj_info = proj_info
        self.tile_imm31_mask = None if tile_imm31_mask is None else np.asarray(tile_imm31_mask)
        self.d3mer_147_cache = None if d3mer_147_cache is None else np.asarray(d3mer_147_cache, dtype=np.uint8)
        self.include_outer_pm15_comp = bool(include_outer_pm15_comp)
        self.tile_sizes = np.sum(e4, axis=1, dtype=np.int64)
        self._n_nuis = N_ORDER4_NUISANCE_COLS + (len(OUTER_PM15_DIAG_COL_NAMES) if self.include_outer_pm15_comp else 0)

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
    max_iter: int = 40,
    grad_tol: float = 1e-9,
    step_tol: float = 1e-11,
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

            param_tol = min(grad_tol, max(step_tol, 1e-10))
            newly_conv = (g_inf < grad_tol) & (step_inf < param_tol)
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
    grad_tol: float = 1e-9,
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
        grad_tol=grad_tol,
    )
    _require(bool(np.all(full_fit.converged)), f"Whole-DEV null fit failed to converge (max grad={float(np.max(full_fit.grad_max))})")

    fold_fits: list[NullBatchFitResult] = []
    theta_fold = np.zeros((n_draws, n_folds, p), dtype=np.float64)
    fisher_xx_fold = np.zeros((n_draws, n_folds, p, p), dtype=np.float64)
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
            grad_tol=grad_tol,
        )
        _require(bool(np.all(ff.converged)), f"Fold {c} null fit failed to converge (max grad={float(np.max(ff.grad_max))})")
        fold_fits.append(ff)
        theta_fold[:, c, :] = ff.theta
        fisher_xx_fold[:, c, :, :] = ff.fisher_xx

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
# 7. Dedicated Border-Recovery Gate (`Steer 173 [BLOCKING]`)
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
    max_iter: int = 40,
    grad_tol: float = 1e-9,
) -> dict[str, Any]:
    """Fit exact `[X_order4, z_f0]` conditional-multinomial MLE + `100-kb` block influence vector.

    Uses `l2 = [l2_nuisance] * p + [0.0]`, matching `choice_lab.likelihood.fit_conditional_choice(..., family="multinomial")`
    to `< 1e-9`. Returns `beta_f0`, `se_block`, `psi_block` (`(n_blocks,)` block influence
    contribution for paired L-vs-R SE), `n_events`, `n_blocks_active`, and convergence diagnostics.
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
    H_fin = np.eye(p_tot, dtype=np.float64)
    for _it in range(max_iter + 1):
        pen_ll, grad, H = _obj_grad_hess(theta, need_hess=True)
        _require(H is not None, "Missing Hessian")
        grad_max = float(np.max(np.abs(grad)))
        H_fin = H + diag_l2
        step = _equilibrated_spd_solve(H_fin, grad)
        step_inf = float(np.max(np.abs(step)))
        if grad_max < grad_tol and step_inf < min(grad_tol, 1e-9):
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
        for _ls in range(25):
            th_try = theta + alpha * step
            ll_try, _, _ = _obj_grad_hess(th_try, need_hess=False)
            if math.isfinite(ll_try) and ll_try >= pen_ll + 1e-4 * alpha * max(0.0, directional) - ll_tol:
                theta = th_try
                break
            alpha *= 0.5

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
    max_iter: int = 40,
    grad_tol: float = 1e-9,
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
    H_fin = np.eye(p_tot, dtype=np.float64)
    for _it in range(max_iter + 1):
        pen_ll, grad, H = _obj_grad_hess(theta, need_hess=True)
        _require(H is not None, "Missing Hessian in logistic fit")
        grad_max = float(np.max(np.abs(grad)))
        H_fin = H
        step = _equilibrated_spd_solve(H_fin, grad)
        step_inf = float(np.max(np.abs(step)))
        if grad_max < grad_tol and step_inf < min(grad_tol, 1e-9):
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
        for _ls in range(25):
            th_try = theta + alpha * step
            ll_try, _, _ = _obj_grad_hess(th_try, need_hess=False)
            if math.isfinite(ll_try) and ll_try >= pen_ll + 1e-4 * alpha * max(0.0, directional) - ll_tol:
                theta = th_try
                break
            alpha *= 0.5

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
    l2_nuisance: float = NUISANCE_L2_STABILIZER,
    chunk_tiles: int = 300,
) -> dict[str, Any]:
    """Evaluate Steer 173 [BLOCKING] Border-Recovery Gate (Col 5).

    Fits the identical `[X_order4, z_f0]` conditional-multinomial choice model on
    `left_only`, `right_only`, and `concordant` strata plus the within-detected
    `P(concordant | detected)` logistic slope (`100-kb` block-clustered).

    Frozen stop rule — FAILS if either:
      (a) `left_only` or `right_only` disagrees in sign with `concordant`, OR shows
          statistically significant L-vs-R asymmetry (`p_LR <= alpha`, `alpha = 0.025`);
      (b) differential concordance recovery explains `>= 50%` of the concordant log-OR:
          `|beta_conc - 0.5*(beta_L + beta_R)| / max(|beta_conc|, 1e-12) >= 0.50`
          WITH significant `P(concordant | detected)` slope (`p <= alpha`) in the same
          sign as `beta_conc`.
    Catches BOTH symmetric `arm_S` (`beta_L ~ beta_R ~ 0, beta_conc > 0`) AND asymmetric
    1-border artifacts (`beta_L > 0, beta_R <= 0`) while passing true `OR = 1.05` signals.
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
    )

    beta_L = float(fit_L["beta_f0"])
    beta_R = float(fit_R["beta_f0"])
    beta_C = float(fit_C["beta_f0"])

    # Paired 100-kb block-clustered sandwich variance for (beta_L - beta_R)
    act_lr = fit_L["active_block_mask"] | fit_R["active_block_mask"]
    n_act_lr = int(np.sum(act_lr))
    diff_LR = beta_L - beta_R
    if n_act_lr >= 2 and math.isfinite(diff_LR):
        psi_diff = fit_L["psi_block"][act_lr] - fit_R["psi_block"][act_lr]
        psi_diff_c = psi_diff - float(np.mean(psi_diff))
        var_lr = (float(n_act_lr) / float(n_act_lr - 1)) * float(np.dot(psi_diff_c, psi_diff_c))
        se_lr = math.sqrt(max(var_lr, 1e-18))
        z_lr = diff_LR / se_lr
        p_lr = float(2.0 * norm.sf(abs(z_lr)))
    else:
        se_lr = float("nan")
        z_lr = 0.0
        p_lr = 1.0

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

    # Frozen Steer 173 stop rule
    strata_ok = bool(fit_L["converged"] and fit_R["converged"] and fit_C["converged"] and log_fit["converged"])
    sign_C = int(np.sign(beta_C)) if math.isfinite(beta_C) else 0
    sign_L = int(np.sign(beta_L)) if math.isfinite(beta_L) else 0
    sign_R = int(np.sign(beta_R)) if math.isfinite(beta_R) else 0

    fail_a_sign = bool((not strata_ok) or (sign_C != 0 and ((sign_L != sign_C) or (sign_R != sign_C))))
    fail_a_asym = bool(math.isfinite(p_lr) and (p_lr <= alpha))

    mean_LR = 0.5 * (beta_L + beta_R)
    explained_frac = (
        abs(beta_C - mean_LR) / max(abs(beta_C), 1e-12)
        if (math.isfinite(beta_C) and math.isfinite(mean_LR))
        else float("inf")
    )
    delta_cd = float(log_fit["delta_conc_given_det"])
    p_cd = float(log_fit["p_block"])
    same_sign_recov = (sign_C != 0) and (int(np.sign(delta_cd)) == sign_C)
    fail_b_recovery = bool(
        (explained_frac >= explained_frac_limit)
        and (p_cd <= alpha)
        and same_sign_recov
    )

    fail_reasons: list[str] = []
    if not strata_ok:
        fail_reasons.append("stratum_or_logistic_nonconverged")
    if fail_a_sign and strata_ok:
        fail_reasons.append("rule_a_single_border_sign_disagreement")
    if fail_a_asym:
        fail_reasons.append("rule_a_left_vs_right_asymmetry")
    if fail_b_recovery:
        fail_reasons.append("rule_b_concordance_recovery_explains_ge_50pct")

    passes = (not fail_a_sign) and (not fail_a_asym) and (not fail_b_recovery)

    def _safe_or(b: float) -> float:
        return float(math.exp(b * sd_within_f0)) if math.isfinite(b) else float("nan")

    return {
        "passes_border_gate": bool(passes),
        "fail_a_sign": bool(fail_a_sign),
        "fail_a_asym": bool(fail_a_asym),
        "fail_b_recovery": bool(fail_b_recovery),
        "fail_reasons": fail_reasons,
        "alpha": float(alpha),
        "explained_frac_limit": float(explained_frac_limit),
        "explained_frac": float(explained_frac),
        "beta_left_only": beta_L,
        "beta_right_only": beta_R,
        "beta_concordant": beta_C,
        "or_left_only": _safe_or(beta_L),
        "or_right_only": _safe_or(beta_R),
        "or_concordant": _safe_or(beta_C),
        "se_left_only_block": float(fit_L["se_block"]),
        "se_right_only_block": float(fit_R["se_block"]),
        "se_concordant_block": float(fit_C["se_block"]),
        "diff_left_minus_right": float(diff_LR),
        "se_left_minus_right_block": float(se_lr),
        "z_left_minus_right": float(z_lr),
        "p_left_minus_right": float(p_lr),
        "delta_conc_given_det": delta_cd,
        "se_conc_given_det_block": float(log_fit["se_block"]),
        "z_conc_given_det": float(log_fit["z_block"]),
        "p_conc_given_det": p_cd,
        "n_events_by_stratum": {
            "left_only": int(round(fit_L["n_events"])),
            "right_only": int(round(fit_R["n_events"])),
            "concordant": int(round(fit_C["n_events"])),
        },
        "n_blocks_by_stratum": {
            "left_only": int(fit_L["n_blocks_active"]),
            "right_only": int(fit_R["n_blocks_active"]),
            "concordant": int(fit_C["n_blocks_active"]),
            "lr_union": n_act_lr,
        },
        "convergence": {
            "left_only": bool(fit_L["converged"]),
            "right_only": bool(fit_R["converged"]),
            "concordant": bool(fit_C["converged"]),
            "logistic_conc_given_det": bool(log_fit["converged"]),
        },
    }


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
      - Col 5 (`+ Border-Recovery Gate`, `Steer 173 [BLOCKING]`): passes `evaluate_border_recovery_gate`.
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

    col1_raw = np.abs(z_col1) >= z_crit
    sign_match = (np.sign(beta_hat_full) == int(expected_sign)) if expected_sign != 0 else np.ones(n_reps, dtype=bool)

    # --- Col 2 & Col 3: Direct call to `choice_lab.clustered_cv.simultaneous_specificity_test` ---
    # Across the exact 76 live 1-df off-band rivals (`2.0 bp` structurally zero in 1-df!)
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
        # Pass unit_plant_ids if matching block-level array length, otherwise None (panel_restricted)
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

        # Col 4a: {3, 6, 9} bp coding & {15, 30} bp off-band comb + 30/10 bp comb dominance check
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

    # --- Col 5: Border-Recovery Gate (`Steer 173 [BLOCKING]`) ---
    border_evaluated = border_gate_results is not None
    col5_raw: np.ndarray | None = None
    border_diag: dict[str, Any] | None = None
    if border_gate_results is not None:
        if isinstance(border_gate_results, Mapping):
            _require(n_reps == 1, "Single border_gate_results dict requires n_reps == 1", ValueError)
            b_list = [border_gate_results]
        else:
            b_list = list(border_gate_results)
            _require(len(b_list) == n_reps, f"border_gate_results length {len(b_list)} != n_reps {n_reps}", ValueError)
        col5_raw = np.array([bool(b["passes_border_gate"]) for b in b_list], dtype=bool)
        border_diag = {
            "pass_count_marginal": int(np.sum(col5_raw)),
            "fail_a_sign_count": int(sum(1 for b in b_list if b["fail_a_sign"])),
            "fail_a_asym_count": int(sum(1 for b in b_list if b["fail_a_asym"])),
            "fail_b_recovery_count": int(sum(1 for b in b_list if b["fail_b_recovery"])),
            "mean_explained_frac": round(float(np.mean([b["explained_frac"] for b in b_list])), 5),
            "mean_p_left_minus_right": round(float(np.mean([b["p_left_minus_right"] for b in b_list])), 5),
            "mean_p_conc_given_det": round(float(np.mean([b["p_conc_given_det"] for b in b_list])), 5),
            "per_draw": b_list if n_reps == 1 else None,
        }

    # --- Cumulative 5-Gate Waterfall ---
    pass_col1 = col1_raw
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
            "col1_mean_p_block": round(float(np.mean(p_col1)), 6),
            "col1_mean_deff_100kb": round(float(np.mean(deff_col1)), 4),
            "col1_mean_beta_hat": round(float(np.mean(beta_hat_full)), 6),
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
            "col5_border_gate": border_diag,
        },
        "model2_vs_model3": m3_summary,
    }


# ---------------------------------------------------------------------------
# 9. Hard-Locked Real Order-4 DEV Entrypoint (REFUSES Execution Without Lock)
# ---------------------------------------------------------------------------
def run_order4_real_dev(
    tile_source: StackedTileSource | PackedTileSource,
    real_primary_events: SparseDrawEvents,
    left_only_events: SparseDrawEvents,
    right_only_events: SparseDrawEvents,
    concordant_events: SparseDrawEvents,
    cv_info: Mapping[str, Any],
    plant_names: Sequence[str],
    *,
    mask_radii: Sequence[int] = ALL_MASK_RADII,
    lock_path: Path | str = ORDER4_AUTH_LOCK_PATH,
    n_boot_spec: int = 2000,
    chunk_tiles: int = 300,
    seed: int = 20261228,
) -> dict[str, Any]:
    """Frozen post-signoff Order-4 real DEV evaluation — HARD-REFUSED unless O.J.R. lock exists.

    Calls `verify_order4_authorization(lock_path)` as its VERY FIRST STATEMENT (active under
    `python3 -O`) before touching any real outcome array. Executes the exact same frozen
    code path as Order 2 calibration and Order 3 power waterfall.
    """
    auth_info = verify_order4_authorization(lock_path=lock_path)

    grid, proj_info = build_order4_projectors(mask_radii=mask_radii)
    n_blocks = int(np.asarray(cv_info["fold_of_block"]).size)
    results_by_mask: dict[str, Any] = {}

    for mr in mask_radii:
        mr_i = int(mr)
        cv_scores = fit_order4_cv_and_scores_batch(
            tile_source,
            [real_primary_events],
            cv_info,
            grid,
            mask_radius=mr_i,
            n_plants=len(plant_names),
            l2_penalty=NUISANCE_L2_STABILIZER,
            warm_start=None,
            r_batch=1,
            chunk_tiles=chunk_tiles,
            include_model3=True,
            exact_oof_f0=True,
            exact_oof_all_freqs=True,
        )
        border_res = evaluate_border_recovery_gate(
            tile_source,
            left_only_events,
            right_only_events,
            concordant_events,
            n_blocks=n_blocks,
            sd_within_f0=float(cv_scores["sd_within"][grid.f0_index]),
            mask_radius=mr_i,
            f0_idx=int(grid.f0_index),
            alpha=ALPHA_TWO_SIDED,
            l2_nuisance=NUISANCE_L2_STABILIZER,
            chunk_tiles=chunk_tiles,
        )
        gate_res = evaluate_order4_gates(
            cv_scores,
            cv_info,
            grid,
            proj_info,
            plant_names,
            border_gate_results=border_res,
            alpha=ALPHA_TWO_SIDED,
            n_boot_spec=n_boot_spec,
            seed=seed + mr_i * 100,
        )
        results_by_mask[f"pm{mr_i}"] = gate_res

    return {
        "authorization": auth_info,
        "frozen_spec": get_order4_frozen_spec(),
        "primary_mask": f"pm{PRIMARY_MASK_RADIUS}",
        "results_by_mask": results_by_mask,
    }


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
    "N_CV_FOLDS",
    "BUFFER_BP",
    "N_ACTIVE_PLANTS",
    "MIN_PLANTS_CONSISTENT",
    "N_LIVE_OFFBAND_RIVALS_1DF",
    "NUISANCE_L2_STABILIZER",
    "MODEL3_L2_POS_GRID",
    "BORDER_GATE_EXPLAINED_FRAC_LIMIT",
    "ORDER4_NUISANCE_COL_NAMES",
    "OUTER_PM15_DIAG_COL_NAMES",
    "N_ORDER4_NUISANCE_COLS",
    "ORDER4_AUTH_LOCK_PATH",
    "Order4ExecutionLockedError",
    "TileChunk",
    "SparseDrawEvents",
    "StackedTileSource",
    "PackedTileSource",
    "NullBatchFitResult",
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
    "evaluate_border_recovery_gate",
    "evaluate_order4_gates",
    "run_order4_real_dev",
]
