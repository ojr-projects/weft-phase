#!/usr/bin/env python3
"""Export DEV-only 147-bp spatial profiles for all 19 cancer SBS signatures (A1 rank-12 vs A2 HeLa dyads).

STRICT SPLIT GUARD:
- Very first statement in `main()` calls `enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))`.
- Reads ONLY DEV autosomes (`chr1,3,5,7,9,11,13,15,17,19,22`), `hg38_dev_masks.npz`,
  `track1_dev_win147.npz`, and `human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz`.
- Zero VAL_DEV or VAULT_FINAL reads.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from core import DEV_CHROMS
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_gzip_open, guarded_np_load
from investigations.stage_corduroy_final_assets import load_hg38_seqs_for_split
from weft_phase.analysis import _build_kmer_dyad_matrix, _filter_and_thin, _overlay_single
from weft_phase.dsp import BASE_LUT, T_BASE_147, T_STEP_146

K_TWINS_CACHE = REPO_ROOT / "investigations" / "k_twins_power" / "cache"
DEV_DYADS_PATH = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
TEMPLATE_PATH = REPO_ROOT / "weft_phase" / "data" / "mouse_esc_templates_v1.json"
ATLAS_JSON_PATH = REPO_ROOT / "results" / "sandbox_v01_pancancer_atlas.json"
OUT_PATH = REPO_ROOT / "results" / "corduroy_sbs19_spatial_profiles_dev.json"


def _load_dev_dyads(chroms: tuple[str, ...], caller: Path) -> dict[str, np.ndarray]:
    target = set(chroms)
    by_c: dict[str, list[int]] = {c: [] for c in chroms}
    with guarded_gzip_open(DEV_DYADS_PATH, "DEV", mode="rt", caller_path=caller, encoding="ascii", errors="ignore") as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if c not in target:
                continue
            by_c[c].append(int(p[1]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in chroms}


def _detrend_masked(y: np.ndarray, t_coords: np.ndarray, mask_radius: float = 5.0) -> np.ndarray:
    keep = np.abs(t_coords) > mask_radius
    u = t_coords[keep] / 73.0
    X = np.vstack([np.ones_like(u), u, u * u]).T
    beta, _, _, _ = np.linalg.lstsq(X, y[keep], rcond=None)
    u_all = t_coords / 73.0
    X_all = np.vstack([np.ones_like(u_all), u_all, u_all * u_all]).T
    out = y - X_all @ beta
    out[~keep] = np.nan
    return out


def _compute_a1_spatial_profile(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    events_by_c: dict[str, np.ndarray],
    w12_lut: np.ndarray,
    www_lut: np.ndarray,
    chroms: tuple[str, ...],
    k_twins: int = 8,
    thin_bp: int = 200,
    max_events: int = 250_000,
    seed: int = 42,
) -> dict:
    """Compute twin-subtracted 146-step template-projected spatial profiles on DEV."""
    # Filter & greedy-thin strictly within DEV
    thinned: dict[str, np.ndarray] = {}
    for ci, c in enumerate(chroms):
        ev = np.asarray(events_by_c.get(c, np.empty(0, dtype=np.int64)), dtype=np.int64)
        w = win_ok[c]
        ev = np.sort(ev[(ev >= 75) & (ev < w.size - 75)])
        ev = ev[w[ev]]
        ev = corduroy.greedy_thin_rs(ev, thin_bp) if ev.size else ev
        thinned[c] = ev

    # Optional deterministic subsampling only if huge (preserves phase curve while keeping RAM tight)
    n_tot = sum(int(v.size) for v in thinned.values())
    if n_tot > max_events:
        rng = np.random.default_rng(seed)
        keep_prob = float(max_events) / float(n_tot)
        for c in chroms:
            if thinned[c].size:
                m = rng.random(thinned[c].size) < keep_prob
                thinned[c] = thinned[c][m]

    # Match 1:K twins via frozen Rust matcher (band [200, 500], fallback [200, 1500] if K_eff < 4.0)
    matched_band = [200, 500]
    m_res = {}
    n_pairs = 0
    k_sum = 0.0
    for band_hi, allow_fb in ((500, True), (1500, False)):
        m_res = {}
        n_pairs = 0
        k_sum = 0.0
        for ci, c in enumerate(chroms):
            ev = thinned[c]
            if ev.size == 0:
                continue
            arr = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
            kp, _, flat_tw, lens, _ = corduroy.match_local_ktwins_rs(
                ev, arr, win_ok[c], is_half=False, k_twins=k_twins, d_min=200, d_max=band_hi, seed=seed + ci
            )
            if kp.size:
                m_res[c] = (arr, kp, flat_tw, lens)
                n_pairs += int(kp.size)
                k_sum += float(np.sum(lens))
        mean_k = k_sum / max(n_pairs, 1)
        matched_band = [200, band_hi]
        if not allow_fb or mean_k >= 4.0:
            break

    sum_r12 = np.zeros(146, dtype=np.float64)
    sum_ww = np.zeros(146, dtype=np.float64)
    rel_offs = np.arange(-73, 74, dtype=np.int64)

    for c, (arr, kp, flat_tw, lens) in m_res.items():
        for st in range(0, kp.size, 25_000):
            ev_b = kp[st : min(st + 25_000, kp.size)]
            e_seq = arr[ev_b[:, None] + rel_offs[None, :]]
            e_din = e_seq[:, :-1].astype(np.int32) * 4 + e_seq[:, 1:].astype(np.int32)
            sum_r12 += np.sum(w12_lut[e_din], axis=0)
            sum_ww += np.sum(www_lut[e_din], axis=0)

        tw_w = np.repeat(1.0 / lens.astype(np.float64), lens)
        for st in range(0, flat_tw.size, 50_000):
            en = min(st + 50_000, flat_tw.size)
            tw_b = flat_tw[st:en]
            w_b = tw_w[st:en, None]
            t_seq = arr[tw_b[:, None] + rel_offs[None, :]]
            t_din = t_seq[:, :-1].astype(np.int32) * 4 + t_seq[:, 1:].astype(np.int32)
            sum_r12 -= np.sum(w_b * w12_lut[t_din], axis=0)
            sum_ww -= np.sum(w_b * www_lut[t_din], axis=0)

    prof_r12_146 = sum_r12 / max(n_pairs, 1)
    prof_ww_146 = sum_ww / max(n_pairs, 1)
    det_r12_146 = _detrend_masked(prof_r12_146, T_STEP_146, mask_radius=5.0)
    det_ww_146 = _detrend_masked(prof_ww_146, T_STEP_146, mask_radius=5.0)

    # Interpolate unmasked arms [-73..-6] and [+6..+73] cleanly onto integer 147-bp grid [-73..+73]
    r12_147 = np.full(147, np.nan, dtype=np.float64)
    left_src = T_STEP_146 <= -5.5
    right_src = T_STEP_146 >= 5.5
    left_dst = T_BASE_147 <= -6.0
    right_dst = T_BASE_147 >= 6.0
    r12_147[left_dst] = np.interp(T_BASE_147[left_dst], T_STEP_146[left_src], det_r12_146[left_src])
    r12_147[right_dst] = np.interp(T_BASE_147[right_dst], T_STEP_146[right_src], det_r12_146[right_src])

    return {
        "n_pairs_sampled": int(n_pairs),
        "k_eff_mean": round(k_sum / max(n_pairs, 1), 3),
        "control_band_bp": matched_band,
        "a1_rank12_146": [None if not np.isfinite(x) else round(float(x), 6) for x in det_r12_146],
        "a1_wwss_146": [None if not np.isfinite(x) else round(float(x), 6) for x in det_ww_146],
        "a1_rank12_147_interp": [None if not np.isfinite(x) else round(float(x), 6) for x in r12_147],
    }


def main() -> None:
    caller = Path(__file__).resolve()
    enforce_corduroy_split_lock("DEV", caller_path=caller)
    t0 = time.perf_counter()

    chroms = tuple(sorted(DEV_CHROMS["human"]))
    print(f"[export_sbs19_spatial_profiles_dev] DEV split ({len(chroms)} chroms)", flush=True)

    seqs = load_hg38_seqs_for_split("DEV", chroms)
    z_mask = guarded_np_load(K_TWINS_CACHE / "hg38_dev_masks.npz", "DEV", caller_path=caller)
    win_ok = {c: np.asarray(z_mask[f"win_{c}"], dtype=bool) for c in chroms}
    del z_mask

    tmpl = json.loads(TEMPLATE_PATH.read_text(encoding="utf-8"))["templates"]["M5"]
    w12 = np.asarray(tmpl["w12_real"], dtype=np.float64)
    w12 = w12 / np.linalg.norm(w12)
    www = np.asarray(tmpl["w_ww_real"], dtype=np.float64)
    www = www / np.linalg.norm(www)
    # Index 0..15 for valid dinucleotides; index 16..24 (N) mapped to 0.0
    w12_lut = np.zeros(25, dtype=np.float64)
    www_lut = np.zeros(25, dtype=np.float64)
    w12_lut[:16] = w12
    www_lut[:16] = www

    dyads = _load_dev_dyads(chroms, caller)
    dy_t, _, qc_dy = _filter_and_thin(dyads, win_ok, thin_bp=0, is_half=False, seed=42)
    M_ctx, ww_dyad = _build_kmer_dyad_matrix(seqs, dy_t, k_mer=3, is_half=False)
    print(f"  HeLa DEV dyads valid={qc_dy['n_valid_whole147bp']:,}", flush=True)

    atlas = json.loads(ATLAS_JSON_PATH.read_text(encoding="utf-8"))["arms"]
    z_tr1 = guarded_np_load(K_TWINS_CACHE / "track1_dev_win147.npz", "DEV", caller_path=caller)
    arm_names = sorted({k.split("__")[0] for k in z_tr1.files})

    keep_147 = np.abs(T_BASE_147) > 5.0
    arms_out = {}
    vec_a1_list = []

    for arm in arm_names:
        ev_by_c = {c: np.asarray(z_tr1[f"{arm}__{c}__p"], dtype=np.int64) for c in chroms}
        a1_prof = _compute_a1_spatial_profile(
            seqs, win_ok, ev_by_c, w12_lut, www_lut, chroms, k_twins=8, thin_bp=200, max_events=250_000, seed=42
        )

        # Physical A2 overlay (quick n_perm=19, n_boot=19 just to extract exact DEV rel-rate curve)
        ev_t, _, qc_ev = _filter_and_thin(ev_by_c, win_ok, thin_bp=200, is_half=False, seed=47)
        a2_res, r_obs, _, _ = _overlay_single(
            seqs, dy_t, ev_t, M_ctx, k_mer=3, is_half=False, axis_deg=None, n_perm=19, n_boot=19, seed=55
        )
        r_obs_arr = np.asarray(r_obs, dtype=np.float64)
        a1_147_arr = np.asarray([np.nan if v is None else v for v in a1_prof["a1_rank12_147_interp"]], dtype=np.float64)

        valid = keep_147 & np.isfinite(a1_147_arr) & np.isfinite(r_obs_arr)
        pearson_a1_a2 = float(np.corrcoef(a1_147_arr[valid], r_obs_arr[valid] - 1.0)[0, 1])

        a1_r12_meta = atlas.get(arm, {}).get("A1_all_DEV_mapfree", {}).get("rank12", {})
        a2_meta = atlas.get(arm, {}).get("A2_HeLa_chem_shiftm1", {})

        arms_out[arm] = {
            "group": atlas.get(arm, {}).get("group", "Unknown"),
            "n_dev_thinned": qc_ev["n_thinned"],
            "n_a2_in_window": int(a2_res["n_in_window"]),
            "a1_phi_deg": a1_r12_meta.get("phi_pred_rate_deg"),
            "a1_r_nb": a1_r12_meta.get("R_nb"),
            "a2_phi_deg": a2_meta.get("phi_rate_deg", a2_res.get("phi_rate_deg")),
            "a2_r_nb": a2_meta.get("R_nb_S1_mut"),
            "pearson_a1_vs_a2_outer": round(pearson_a1_a2, 4),
            **a1_prof,
            "a2_hela_rel_rate_147": [round(float(x), 6) for x in r_obs_arr],
            "a2_hela_centered_147": [round(float(x - 1.0), 6) for x in r_obs_arr],
        }
        vec = np.nan_to_num(a1_147_arr[keep_147], nan=0.0)
        vec_a1_list.append(vec)
        print(
            f"  {arm:20s} | n_a1={a1_prof['n_pairs_sampled']:7d} n_a2={a2_res['n_in_window']:7d} | r(A1,A2)={pearson_a1_a2:+.3f}",
            flush=True,
        )

    assert arms_out["SBS7a"]["pearson_a1_vs_a2_outer"] > 0.50, arms_out["SBS7a"]["pearson_a1_vs_a2_outer"]
    assert arms_out["SBS17b"]["pearson_a1_vs_a2_outer"] > 0.50, arms_out["SBS17b"]["pearson_a1_vs_a2_outer"]

    # Deterministic hierarchical clustering on standardized outer A1 profiles (preserved identically across both A1 and A2 heatmaps)
    X = np.vstack(vec_a1_list)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    X_norm = X / np.maximum(norms, 1e-8)
    Z = linkage(pdist(X_norm, metric="euclidean"), method="ward")
    order_idx = leaves_list(Z).tolist()
    ordered_arms = [arm_names[i] for i in order_idx]

    payload = {
        "split": "DEV_ONLY (chr1,3,5,7,9,11,13,15,17,19,22)",
        "description": "Paired [-73, +73] bp map-free A1 (1:8 K-twins mouse ESC rank-12 projection) vs physical A2 (GSE296340 -1bp HeLa dyads) spatial matrices across all 19 cancer SBS signatures.",
        "t_step_146": [float(x) for x in T_STEP_146],
        "t_base_147": [int(x) for x in T_BASE_147],
        "ww_dyad_curve_146": [round(float(x), 6) for x in ww_dyad],
        "clustered_row_order": ordered_arms,
        "arms": arms_out,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[COMPLETE] Wrote {OUT_PATH} in {payload['elapsed_sec']:.1f}s | order={ordered_arms}", flush=True)


if __name__ == "__main__":
    main()
