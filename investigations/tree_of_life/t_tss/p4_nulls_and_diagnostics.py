"""EXP T-TSS Stage 1 (P4): Loaders, Stage-1A Routing, M1/M2 Homologous Features & Vectorized Nulls.

Enforces first-line ``SplitGuard`` + ``check_path_allowed``, blinded Stage-1A Zero-Rescue
routing, dyad-local phase ``z_loc = z_abs * exp(+2j*pi*f*x)``, homologous gap-free-to-column
feature projection (``col_to_phys``), M1 vs M2 (147 bp DPSS + disjoint cross-gyre + PSF /
logit-PSF), nested ``B0-B3``, vectorized ``B4`` swaps, 100-kb sign flips, chunked 77-rival
period scan, live ``Placebo-1`` + broken-oracle proof, long-UTR sensitivity, and ``Tier 3``
aggregate routing. Zero AST ``assert`` statements.
"""
from __future__ import annotations

import gzip, json, math
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np
from scipy.stats import chi2

from investigations.tree_of_life.pos_lab.masking_gls import F0_TARGET, stft_profile_multi_hole
from investigations.tree_of_life.t_tss.ceiling_and_gates import (
    check_dev_pseudosplit_coupling, check_practical_effect_floors,
    run_block_signflip_and_swap_nulls, two_way_cluster_se,
)
from investigations.tree_of_life.t_tss.forecast_softmax import (
    build_baseline_design_tensors, build_psf_matrix, decompose_log_score_turn_and_register,
    evaluate_tier3_matched_group_aggregate, fit_baseline_p0, fit_rotational_beta,
    oracle_fail_broken_estimator_b, predict_rotational_p1, project_triad_helmert_rank2,
    score_frame_h_evolutionary_swap,
)
from investigations.tree_of_life.t_tss.guard import REPO_ROOT, SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.pos_lab_bridge import (
    DEFAULT_CANDIDATE_OFFSETS_BP, build_promoter_holes_half_open,
    build_rival_period_grid, extract_promoter_rotational_fields,
)
from investigations.tree_of_life.t_tss.starts_adapter import extract_promoter_sequence

STAGE1_ROOT = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
STAGED_ROOT, RESULTS_DIR = STAGE1_ROOT / "staged", REPO_ROOT / "results" / "t_tss"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
MM10_FA = STAGE1_ROOT / "refs" / "mm10" / "GCF_000001635.26_GRCm38.p6_genomic.fna.gz"
WIN_LO_BP, WIN_HI_BP, CROSS_GYRE_SEP_BP = 20.0, 160.0, 36
CORE_MASK_PROTOCOL = "CORE_MINUS35_PLUS11_ONLY_WITH_R77_CODING_GUARD"


def _safe_float(val: Any, default: float = float("nan")) -> float:
    try:
        x = float(val)
        return x if math.isfinite(x) else default
    except (TypeError, ValueError):
        return default


def load_stage1a_ceilings(results_dir: Path = RESULTS_DIR) -> dict[str, dict[str, Any]]:
    """Read all blinded Stage-1A ceiling JSONs and return a unified arm -> ceiling map."""
    out: dict[str, dict[str, Any]] = {}
    if (p_cal := results_dir / "stage1a_ceiling_calib_anchors.json").is_file():
        anc = json.loads(check_path_allowed(p_cal).read_text(encoding="utf-8")).get("anchors", {})
        for sp_k, pfx in (("spom", "spom"), ("scer_R64", "scer")):
            if sp_k in anc:
                out[f"{pfx}_all"], out[f"{pfx}_sharp"] = anc[sp_k]["stage1a_ceiling"], anc[sp_k]["stage1a_ceiling_sharp_tss_le3bp"]
        if "atha_TAIR10" in anc:
            c_at = {**anc["atha_TAIR10"]["stage1a_ceiling"], "naked_dna_bias_core_142_152": anc["atha_TAIR10"].get("naked_dna_bias_core_142_152"), "naked_dna_bias_mono_120_170": anc["atha_TAIR10"].get("naked_dna_bias_mono_120_170")}
            out["atha_leaf"], out["atha_sharp"] = c_at, anc["atha_TAIR10"]["stage1a_ceiling_sharp_tss_le3bp"]
    if (p_cy := results_dir / "stage1a_ceiling_chlamy_and_yeast.json").is_file():
        d = json.loads(check_path_allowed(p_cy).read_text(encoding="utf-8"))
        out.update({ck: d["crei"][f"ceiling_{ck}"] for ck in ("C01_crei_invivo", "C02_crei_invitro") if f"ceiling_{ck}" in d.get("crei", {})})
        out.update(d.get("yeast", {}).get("ceilings", {}))
    if (p_mh := results_dir / "stage1a_ceiling_mouse_and_human_dev.json").is_file():
        d = json.loads(check_path_allowed(p_mh).read_text(encoding="utf-8"))
        out.update(d.get("ceiling_evaluations", {})); out["_mouse_human_diagnostics"] = d.get("assay_diagnostics", {})
    if (p_wh := results_dir / "stage1a_ceiling_wheat_s1a2.json").is_file():
        out.update({f"wheat_{k}": dict(v) for k, v in json.loads(check_path_allowed(p_wh).read_text(encoding="utf-8")).get("stage1a_ceilings", {}).items() if isinstance(v, Mapping)})
    if (p_mm := results_dir / "stage1a_ceiling_mammals_s1a1.json").is_file():
        d = json.loads(check_path_allowed(p_mm).read_text(encoding="utf-8"))
        for sp in ("mmul", "cfam"):
            out.update({f"{sp}_{ck}": cv for ck, cv in d.get(sp, {}).get("ceilings", {}).items()})
        out.update({f"panu_{ck}": cv for ck, cv in (d.get("step_b_disposition", {}).get("panu_summary") or {}).get("ceilings", {}).items()})
        out["_mammals_step_b"] = d.get("step_b_disposition", {})
    return out


def route_from_ceiling(ceiling: Mapping[str, Any], *, is_chemical_calib: bool = False) -> dict[str, Any]:
    """Enforce deterministic Stage-1A Zero-Rescue routing from blinded ceiling metrics."""
    tier = str(ceiling.get("assigned_tier", "TIER_4_STOP_AT_CEILING"))
    r4a_ok = str(ceiling.get("regime_4a_status", "UNMEASURABLE")) == "ADMISSIBLE"
    bias_ok = bool(ceiling.get("naked_dna_bias_pass", False))
    m_met, c_met = ceiling.get("mono_metrics") or {}, ceiling.get("core_metrics") or {}
    sig_mono, sig_core = _safe_float(m_met.get("sigma_meas_bp"), 8.0), _safe_float(c_met.get("sigma_meas_bp"), _safe_float(m_met.get("sigma_meas_bp"), 8.0))
    allow_4a = bool((tier == "TIER_1A" and r4a_ok) or (tier == "TIER_1B" and r4a_ok and bias_ok) or (is_chemical_calib and _safe_float(m_met.get("r_half_phasor"), 0.0) >= 0.60))
    return {
        "assigned_tier": tier, "allow_individual_4a": allow_4a, "allow_individual_4b": tier in ("TIER_1A", "TIER_1B", "TIER_2"),
        "allow_tier3_aggregate": tier == "TIER_3_AGGREGATE_ONLY", "hard_refuse_discovery": tier == "TIER_4_STOP_AT_CEILING",
        "sigma_meas_mono_bp": sig_mono, "sigma_meas_core_bp": sig_core, "naked_dna_bias_pass": bias_ok,
        "r_half_mean": _safe_float(m_met.get("r_half_mean"), 0.0), "r_half_phasor": _safe_float(m_met.get("r_half_phasor"), 0.0),
        "r_delta_tr": _safe_float(m_met.get("r_delta_tr"), 0.0),
        "a_dw_emp_mono": _safe_float(m_met.get("a_dw_emp"), 0.5), "a_dw_emp_core": _safe_float(c_met.get("a_dw_emp"), _safe_float(m_met.get("a_dw_emp"), 0.5)),
    }


def _stream_fasta_promoter_seqs(fasta_path: Path, species_key: str, chroms: Sequence[str], strands: Sequence[str], tss_pos0: Sequence[int], guard: SplitGuard, *, half_win: int = 550) -> list[str | None]:
    """Stream FASTA/FASTA.gz one DEV chromosome at a time (<250 MiB RAM)."""
    check_path_allowed(fasta_path)
    by_chrom: dict[str, list[tuple[int, int, str]]] = {}
    for i, (ch, st, p0) in enumerate(zip(chroms, strands, tss_pos0)):
        guard.require_dev_chrom(species_key, str(ch))
        by_chrom.setdefault(str(ch), []).append((i, int(p0), str(st)))
    out: list[str | None] = [None] * len(chroms)
    opener, cur_c, chunks = (gzip.open if fasta_path.suffix == ".gz" else open), None, []

    def _flush() -> None:
        if cur_c is None or cur_c not in by_chrom: return
        full_seq = "".join(chunks)
        for row_i, p0, st in by_chrom[cur_c]:
            out[row_i] = extract_promoter_sequence(full_seq, p0, st, half_win=half_win)

    with opener(fasta_path, "rt", encoding="ascii", errors="ignore") as fh:
        for ln in fh:
            if ln.startswith(">"):
                _flush(); chunks.clear()
                hdr = ln[1:].strip().split()[0]
                cur_c = hdr if (guard.is_dev_chrom(species_key, hdr) and hdr in by_chrom) else None
            elif cur_c is not None:
                chunks.append(ln.strip())
        _flush()
    return out


def _window_slice(offs_full: np.ndarray, mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    offs = np.asarray(offs_full, dtype=np.float64)
    mask = (offs >= WIN_LO_BP) & (offs <= WIN_HI_BP)
    return offs[mask], np.asarray(mat[:, mask], dtype=np.float64)


def _make_block_ids(chroms: Sequence[str], tss_pos0: Sequence[int]) -> np.ndarray:
    return np.asarray([f"{c}:{int(p) // 100000}" for c, p in zip(chroms, tss_pos0)], dtype=str)


def load_single_species_cohort(arm_key: str, guard: SplitGuard, *, min_window_reads: float = 1.0, sharp_tss_only: bool = False) -> dict[str, Any] | None:
    """Load any P2 or P3 single-species DEV cohort with strict first-line SplitGuard checks."""
    sp_map: dict[str, tuple[str, Path, str, str]] = {
        "spom_sharp": ("spom", STAGED_ROOT / "calib" / "spom_calib.npz", "chem_dyad_half1", "chem_dyad_half2"),
        "scer_sharp": ("scer_R64", STAGED_ROOT / "calib" / "scer_R64_dev.npz", "chem_dyad_half1", "chem_dyad_half2"),
        "atha_leaf_mono": ("atha_TAIR10", STAGED_ROOT / "calib" / "atha_gse64397_calib.npz", "mono_120_170_half1", "mono_120_170_half2"),
        "atha_leaf_core": ("atha_TAIR10", STAGED_ROOT / "calib" / "atha_gse64397_calib.npz", "core_142_152_half1", "core_142_152_half2"),
        "spar_pe_mono": ("spar", STAGED_ROOT / "chlamy_yeast" / "spar_dev.npz", "pe_mono_h1", "pe_mono_h2"),
        "smik_pe_mono": ("smik", STAGED_ROOT / "chlamy_yeast" / "smik_dev.npz", "pe_mono_h1", "pe_mono_h2"),
        "crei_invivo_mono": ("crei", STAGED_ROOT / "chlamy_yeast" / "crei_dev.npz", "invivo_mono_h1", "invivo_mono_h2"),
        "taes_cs_dev_mono": ("taes_cs", STAGED_ROOT / "wheat_s1a2" / "taes_cs_dev_promoters.npz", "dns_mono_rep1", "dns_mono_rep2"),
        "mmul_cd4_mono": ("mmul", STAGED_ROOT / "mammals_s1a1" / "mmul_cd4_dev.npz", "microc_mono_h1", "microc_mono_h2"),
        "cfam_cd4_mono": ("cfam", STAGED_ROOT / "mammals_s1a1" / "cfam_cd4_dev.npz", "microc_mono_h1", "microc_mono_h2"),
        "panu_cd4_mono": ("panu", STAGED_ROOT / "mammals_s1a1" / "panu_cd4_dev.npz", "microc_mono_h1", "microc_mono_h2"),
        "mmul_cd4_cut73": ("mmul", STAGED_ROOT / "mammals_s1a1" / "mmul_cd4_dev.npz", "microc_cut73_h1", "microc_cut73_h2"),
        "cfam_cd4_cut73": ("cfam", STAGED_ROOT / "mammals_s1a1" / "cfam_cd4_dev.npz", "microc_cut73_h1", "microc_cut73_h2"),
        "panu_cd4_cut73": ("panu", STAGED_ROOT / "mammals_s1a1" / "panu_cd4_dev.npz", "microc_cut73_h1", "microc_cut73_h2"),
    }
    if arm_key in ("hg38_hela_k562", "hg38_hela_epd", "mm10_e14_mnase"):
        return _load_mammalian_calib_anchor(arm_key, guard, min_window_reads=min_window_reads)
    if arm_key not in sp_map:
        raise ValueError(f"Unknown single-species arm_key {arm_key!r}")
    sp_key, npz_p, k1, k2 = sp_map[arm_key]
    check_path_allowed(npz_p)
    if not npz_p.is_file(): return None
    d = np.load(npz_p, allow_pickle=False)
    if k1 not in d.files or k2 not in d.files: return None
    chroms = d["chrom"].astype(str)
    for ch in np.unique(chroms): guard.require_dev_chrom(sp_key, str(ch))
    offs_w, h1 = _window_slice(d["offsets_bp"], d[k1]); _, h2 = _window_slice(d["offsets_bp"], d[k2])
    y_tot = h1 + h2
    seqs_all = d["promoter_seq_strain_masked" if "promoter_seq_strain_masked" in d.files else "promoter_seq"].astype(str)
    keep = (np.sum(y_tot, axis=1) >= float(min_window_reads)) & (np.char.str_len(seqs_all) == 1101)
    if arm_key == "taes_cs_dev_mono" and "u50_unique_frac_200bp" in d.files: keep &= d["u50_unique_frac_200bp"].astype(np.float64) >= 0.80
    if sharp_tss_only and "tss_rep_shift_bp" in d.files:
        sh = d["tss_rep_shift_bp"].astype(np.float64); keep &= np.isfinite(sh) & (np.abs(sh) <= 3.0)
    if "is_cd4_active" in d.files and int(np.sum(d["is_cd4_active"] & keep)) >= 200: keep &= d["is_cd4_active"].astype(bool)
    idx = np.flatnonzero(keep); tss_p, ch_sel = d["tss_pos0"][idx], chroms[idx]
    blocks = d["block_id_100kb"].astype(str)[idx] if "block_id_100kb" in d.files else _make_block_ids(ch_sel, tss_p)
    breadth = d["tss_iqr_bp"][idx].astype(np.float64) if "tss_iqr_bp" in d.files else d["iqr_bp"][idx].astype(np.float64)
    utr5 = d["utr5_len_bp"][idx].astype(np.float64) if "utr5_len_bp" in d.files else np.zeros(idx.size, dtype=np.float64)
    extra: dict[str, Any] = {}
    for ak, nk1, nk2 in (("atha_leaf_core", "naked_core_142_152_half1", "naked_core_142_152_half2"), ("atha_leaf_mono", "naked_mono_120_170_half1", "naked_mono_120_170_half2")):
        if arm_key == ak and nk1 in d.files:
            extra["naked_counts_w"] = (_window_slice(d["offsets_bp"], d[nk1])[1] + _window_slice(d["offsets_bp"], d[nk2])[1])[idx]
    return {"arm_key": arm_key, "species_key": sp_key, "offsets_w": offs_w, "seqs": seqs_all[idx].tolist(), "counts_w": y_tot[idx], "counts_h1_w": h1[idx], "counts_h2_w": h2[idx], "core_holes": [((-35.0, 11.0),)] * int(idx.size), "tss_breadth_bp": breadth, "utr5_len_bp": utr5, "block_ids": blocks, "gene_ids": d["gene_id"].astype(str)[idx], "chroms": ch_sel, "extra": extra}


def _load_mammalian_calib_anchor(arm_key: str, guard: SplitGuard, *, min_window_reads: float) -> dict[str, Any] | None:
    mh_dir = STAGED_ROOT / "mouse_human_dev"
    if arm_key in ("hg38_hela_k562", "hg38_hela_epd"):
        sp_key, fa_p, npz_p = "hg38", HG38_FA, mh_dir / "hg38_hela_chem_dev.npz"
        tss_p = mh_dir / ("hg38_k562_tss_dev.json" if arm_key == "hg38_hela_k562" else "hg38_epdnew_tss_dev.json")
        k1, k2 = ("k562_anchor_half1", "k562_anchor_half2") if arm_key == "hg38_hela_k562" else ("epd_anchor_half1", "epd_anchor_half2")
    else:
        sp_key, fa_p, npz_p, tss_p, k1, k2 = "mm10", MM10_FA, mh_dir / "mm10_e14_calib_dev.npz", mh_dir / "mm10_e14_tss_dev.json", "mnase_half1", "mnase_half2"
    for p in (npz_p, tss_p, fa_p):
        check_path_allowed(p)
        if not p.is_file(): return None
    d, calls = np.load(npz_p, allow_pickle=False), json.loads(tss_p.read_text(encoding="utf-8"))["calls"]
    chroms, strands, tpos = [str(c["chrom"]) for c in calls], [str(c["strand"]) for c in calls], [int(c["tss_pos0"]) for c in calls]
    offs_w, h1 = _window_slice(d["offsets_bp"], d[k1]); _, h2 = _window_slice(d["offsets_bp"], d[k2]); y_tot = h1 + h2
    raw_seqs = _stream_fasta_promoter_seqs(fa_p, sp_key, chroms, strands, tpos, guard, half_win=550)
    idx = np.flatnonzero(np.asarray([(s is not None and len(s) == 1101) for s in raw_seqs], dtype=bool) & (np.sum(y_tot, axis=1) >= float(min_window_reads)))
    ch_sel, tp_sel = np.asarray([chroms[i] for i in idx], dtype=str), [tpos[i] for i in idx]
    return {"arm_key": arm_key, "species_key": sp_key, "offsets_w": offs_w, "seqs": [str(raw_seqs[i]) for i in idx], "counts_w": y_tot[idx], "counts_h1_w": h1[idx], "counts_h2_w": h2[idx], "core_holes": [((-35.0, 11.0),)] * int(idx.size), "tss_breadth_bp": np.asarray([float(calls[i].get("iqr_bp", 0.0)) for i in idx], dtype=np.float64), "utr5_len_bp": np.asarray([float(calls[i].get("utr5_len_bp", 0.0)) for i in idx], dtype=np.float64), "block_ids": _make_block_ids(ch_sel, tp_sel), "gene_ids": np.asarray([str(calls[i]["gene_id"]) for i in idx], dtype=str), "chroms": ch_sel, "extra": {}}


def load_frame_h_pair_cohort(pair_key: str, guard: SplitGuard, *, track: str = "mono", stratum: str = "all", min_reads_each: float = 15.0) -> dict[str, Any] | None:
    """Load a Frame-H evolutionary pair cohort from yeast or mammal staged NPZ."""
    yeast_cfg = {"PAIR_YEA_02_PE": ("spar", "smik", "pe_mono", "pe_core"), "PAIR_YEA_02_SE": ("spar", "smik", "se22", "se22"), "PAIR_YEA_03_SKUD_SUVA": ("skud", "suva", "se23", "se23"), "PAIR_YEA_04_SPAR_SUVA": ("spar", "suva", "se22", "se22"), "PAIR_YEA_01_SCER_SPAR_HYBRID": ("scer_R64", "spar", "f1_hyb", "f1_nak")}
    mam_cfg = {"PAIR_MET_01_MMUL_PANU_CD4": ("mmul", "panu"), "PAIR_MET_03_MMUL_CFAM_CD4": ("mmul", "cfam")}
    if pair_key in yeast_cfg:
        npz_p, (sp_a, sp_b, k_mono, k_alt) = STAGED_ROOT / "chlamy_yeast" / "frame_h_yeast_pairs_dev.npz", yeast_cfg[pair_key]
        hk = k_mono if track == "mono" else k_alt
    elif pair_key in mam_cfg:
        npz_p, (sp_a, sp_b), hk = STAGED_ROOT / "mammals_s1a1" / "frame_h_mammal_pairs_dev.npz", mam_cfg[pair_key], track
    else:
        raise ValueError(f"Unknown pair_key {pair_key!r}")
    check_path_allowed(npz_p)
    if not npz_p.is_file(): return None
    d, pfx = np.load(npz_p, allow_pickle=False), f"{pair_key}__"
    if f"{pfx}seq_a" not in d.files or f"{pfx}hist_a_{hk}" not in d.files or f"{pfx}hist_b_{hk}" not in d.files: return None
    for ch in np.unique(d[f"{pfx}chrom_a"].astype(str)): guard.require_dev_chrom(sp_a, str(ch))
    for ch in np.unique(d[f"{pfx}chrom_b"].astype(str)): guard.require_dev_chrom(sp_b, str(ch))
    offs_w, ya = _window_slice(d[f"{pfx}offsets_bp"], d[f"{pfx}hist_a_{hk}"]); _, yb = _window_slice(d[f"{pfx}offsets_bp"], d[f"{pfx}hist_b_{hk}"])
    sa, sb, dtss = d[f"{pfx}seq_a"].astype(str), d[f"{pfx}seq_b"].astype(str), d[f"{pfx}delta_tss_bp"].astype(np.float64)
    keep = (np.sum(ya, axis=1) >= float(min_reads_each)) & (np.sum(yb, axis=1) >= float(min_reads_each)) & (np.char.str_len(sa) == 1101) & (np.char.str_len(sb) == 1101) & (np.abs(dtss) <= 30.0)
    if stratum == "constitutive" and f"{pfx}constitutive_scer_dev" in d.files: keep &= d[f"{pfx}constitutive_scer_dev"] == 1
    elif stratum == "h1": keep &= d[f"{pfx}is_h1_stable_tss"].astype(bool)
    elif stratum == "constitutive_h1" and f"{pfx}constitutive_scer_dev" in d.files: keep &= (d[f"{pfx}constitutive_scer_dev"] == 1) & d[f"{pfx}is_h1_stable_tss"].astype(bool)
    elif stratum == "s_indel_small": keep &= (d[f"{pfx}max_indel_lag_20_160"] <= 2) if f"{pfx}max_indel_lag_20_160" in d.files else d[f"{pfx}is_s_indel_small"].astype(bool)
    idx = np.flatnonzero(keep)
    c_ta, c_tb = d[f"{pfx}c_tss_a_rel"][idx].astype(np.float64), d[f"{pfx}c_tss_b_rel"][idx].astype(np.float64)
    return {
        "pair_key": pair_key, "track": track, "stratum": stratum, "species_a": sp_a, "species_b": sp_b,
        "offsets_w": offs_w, "seq_a": sa[idx].tolist(), "seq_b": sb[idx].tolist(), "y_a": ya[idx], "y_b": yb[idx],
        "c_tss_a": c_ta, "c_tss_b": c_tb, "delta_tss_bp": dtss[idx],
        "col_to_phys_a_w20_160": d[f"{pfx}col_to_phys_a_w20_160"][idx] if f"{pfx}col_to_phys_a_w20_160" in d.files else None,
        "col_to_phys_b_w20_160": d[f"{pfx}col_to_phys_b_w20_160"][idx] if f"{pfx}col_to_phys_b_w20_160" in d.files else None,
        "max_indel_lag_20_160": d[f"{pfx}max_indel_lag_20_160"][idx] if f"{pfx}max_indel_lag_20_160" in d.files else None,
        "union_core_holes": [build_promoter_holes_half_open(tss_rel_offsets_bp=(float(a), float(b))) for a, b in zip(c_ta, c_tb)],
        "block_ids": d[f"{pfx}block_id_100kb"].astype(str)[idx], "orthogroup_ids": d[f"{pfx}orthogroup_id"].astype(str)[idx],
    }


def load_wheat_triad_cohort(guard: SplitGuard, *, min_reads_each: float = 15.0) -> dict[str, Any] | None:
    """Auto-load P3 hexaploid wheat Frame-H A:B:D triads when staged (u50 >= 0.80)."""
    npz_p = STAGED_ROOT / "wheat_s1a2" / "taes_cs_abd_triads_dev.npz"
    check_path_allowed(npz_p)
    if not npz_p.is_file(): return None
    d = np.load(npz_p, allow_pickle=False)
    for k in ("chrom_a", "chrom_b", "chrom_d"):
        for ch in np.unique(d[k].astype(str)): guard.require_dev_chrom("taes_cs", str(ch))
    offs_w, ya = _window_slice(d["offsets_bp"], d["mono_all_a"]); _, yb = _window_slice(d["offsets_bp"], d["mono_all_b"]); _, yd = _window_slice(d["offsets_bp"], d["mono_all_d"])
    sa, sb, sd = d["seq_a"].astype(str), d["seq_b"].astype(str), d["seq_d"].astype(str)
    keep = (np.sum(ya, axis=1) >= min_reads_each) & (np.sum(yb, axis=1) >= min_reads_each) & (np.sum(yd, axis=1) >= min_reads_each) & (np.char.str_len(sa) == 1101) & (np.char.str_len(sb) == 1101) & (np.char.str_len(sd) == 1101)
    if "u50_min_triad" in d.files: keep &= d["u50_min_triad"].astype(np.float64) >= 0.80
    idx = np.flatnonzero(keep); ca, cb, cd = d["c_tss_a"][idx].astype(np.float64), d["c_tss_b"][idx].astype(np.float64), d["c_tss_d"][idx].astype(np.float64)
    return {"offsets_w": offs_w, "seq_a": sa[idx].tolist(), "seq_b": sb[idx].tolist(), "seq_d": sd[idx].tolist(), "y_a": ya[idx], "y_b": yb[idx], "y_d": yd[idx], "c_tss_a": ca, "c_tss_b": cb, "c_tss_d": cd, "is_s_indel_small": d["is_s_indel_small"].astype(bool)[idx] if "is_s_indel_small" in d.files else None, "union_core_holes": [build_promoter_holes_half_open(tss_rel_offsets_bp=(float(a), float(b), float(c))) for a, b, c in zip(ca, cb, cd)], "block_ids": d["block_id_100kb"].astype(str)[idx], "triad_ids": d["triad_id"].astype(str)[idx]}


def _sigma_from_adw(a_dw_emp: float) -> float:
    return (10.3 / (math.sqrt(2.0) * math.pi)) * math.sqrt(max(0.0, -math.log(float(np.clip(a_dw_emp, 0.02, 0.98)))))


def resolve_psf_kernel(offsets_w: np.ndarray, *, model_variant: str, regime: str, sigma_meas_bp: float, a_dw_emp: float | None = None, is_chemical_calib: bool = False) -> np.ndarray | None:
    """Resolve Theorem 2.1 Gaussian PSF kernel for M1 (fixed) vs M2 (blinded Stage-1A exact)."""
    sig_m = _safe_float(sigma_meas_bp, 6.0)
    if model_variant == "m1":
        sig_d = 1.5 if regime == "4A" else 0.0
    elif model_variant == "m2":
        if regime == "4A":
            sig_d = float(np.clip(min(sig_m, _sigma_from_adw(a_dw_emp)) if (is_chemical_calib and a_dw_emp is not None and math.isfinite(a_dw_emp)) else sig_m, 0.8, 12.0))
        else:
            sig_d = float(np.clip(0.5 * sig_m, 1.0, 6.0))
    else:
        raise ValueError(f"Unknown model_variant {model_variant!r}")
    return None if sig_d <= 0.0 else build_psf_matrix(offsets_w, sig_d)


def _apply_logit_psf(offs_w: np.ndarray, rot_f: np.ndarray, *, model_variant: str, regime: str, sigma_meas_bp: float, fit_beta: bool = False) -> tuple[np.ndarray, bool]:
    """Unified 4A/4B model path (Steer 245): never apply fit_beta-asymmetric extra logit blur."""
    _ = (offs_w, model_variant, regime, sigma_meas_bp, fit_beta)
    return rot_f, False


def _kl_rows(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Row-wise KL(p || q) in nats/promoter for model-implied best-case ceilings (Steer 246)."""
    return np.sum(p * (np.log(np.maximum(p, 1e-300)) - np.log(np.maximum(q, 1e-300))), axis=1)


def _fast_p1_obs(p0_norm: np.ndarray, tlog: np.ndarray, vm: np.ndarray, psf: np.ndarray | None) -> np.ndarray:
    """Vectorized B4 permutation softmax + PSF observation map (matches predict_rotational_p1 to 1e-14)."""
    tm = np.where(vm, tlog, -1e300)
    tilt = np.where(vm, np.exp(np.clip(tm - np.max(tm, axis=1, keepdims=True), -700.0, 0.0)), 0.0)
    p1 = p0_norm * tilt
    p1 /= np.maximum(np.sum(p1, axis=1, keepdims=True), 1e-300)
    if psf is None:
        return p1
    obs = p1 @ psf.T
    return obs / np.maximum(np.sum(obs, axis=1, keepdims=True), 1e-300)


def _norm_p0_masked(p0_lat: np.ndarray, vm: np.ndarray) -> np.ndarray:
    p = np.where(vm, np.maximum(p0_lat, 0.0), 0.0)
    return p / np.maximum(np.sum(p, axis=1, keepdims=True), 1e-300)


def _tier3_perm_p(pred_dmu: np.ndarray, ym_a: np.ndarray, ym_b: np.ndarray, obs_did: float, g_sz: int, n_perm: int, seed: int) -> float:
    rng = np.random.default_rng(seed)
    nulls = np.array([evaluate_tier3_matched_group_aggregate(pred_dmu[rng.permutation(pred_dmu.size)], ym_a, ym_b, group_size=g_sz)["diff_in_diff_bp"] for _ in range(n_perm)], dtype=np.float64)
    return float((1 + np.sum(nulls >= obs_did)) / (n_perm + 1))


def build_rotational_features(seqs: Sequence[str], per_event_holes: Sequence[Sequence[tuple[float, float]]] | None, *, model_variant: str = "m1", regime: str = "4B", offsets_bp: np.ndarray | None = None, half_win: int = 550, feature_scales: Sequence[float] | None = None) -> dict[str, Any]:
    """Extract M1 (KM-8 Hann +-40 + z_loc) or M2 (+147bp DPSS core, disjoint cross-gyre & z_loc)."""
    offs = DEFAULT_CANDIDATE_OFFSETS_BP.copy() if offsets_bp is None else np.asarray(offsets_bp, dtype=np.float64)
    base = extract_promoter_rotational_fields(seqs, per_event_holes=per_event_holes, candidate_offsets_bp=offs, half_win=half_win, stft_half_w=40.0, taper="hann", mode="km8")
    q40, vm = base["q_incoh"], base["valid_mask"].copy()
    rez_use, imz_use = np.nan_to_num(base["re_z_loc"], 0.0), np.nan_to_num(base["im_z_loc"], 0.0)
    cols, names = [q40], ["q_incoh_hann40"]
    if model_variant == "m2":
        core147 = extract_promoter_rotational_fields(seqs, per_event_holes=per_event_holes, candidate_offsets_bp=offs, half_win=half_win, stft_half_w=73.0, taper="dpss", nw=1.0, mode="km8")
        rez_use, imz_use = np.nan_to_num(core147["re_z_loc"], 0.0), np.nan_to_num(core147["im_z_loc"], 0.0)
        ext_offs = np.arange(float(offs[0]) - CROSS_GYRE_SEP_BP, float(offs[-1]) + CROSS_GYRE_SEP_BP + 1.0, 1.0, dtype=np.float64)
        st_x = stft_profile_multi_hole(seqs, half_win=half_win, per_event_holes=per_event_holes, channel="WW-SS", freqs=[F0_TARGET], offsets=ext_offs, stft_half_w=34.0, taper="dpss", nw=1.0, return_per_event=True, compute_composition=False)
        z_x, d2 = np.nan_to_num(st_x.z_per_event[:, :, 0], 0.0), 2 * CROSS_GYRE_SEP_BP
        cols.extend([np.where(np.isfinite(core147["q_incoh"]), core147["q_incoh"], 0.0), np.real(z_x[:, :-d2] * np.conj(z_x[:, d2:]))])
        names.extend(["q_core147_dpss", "s_cross147_gyre"])
    if regime == "4A":
        cols.extend([rez_use, imz_use]); names.extend(["re_z_loc_10p3", "im_z_loc_10p3"])
    raw = np.stack([np.where(np.isfinite(c), c, 0.0) for c in cols], axis=-1)
    scales = [max(float(np.std(raw[:, :, j][vm])), 1e-6) for j in range(raw.shape[2])] if feature_scales is None else [float(s) for s in feature_scales]
    q40_m = np.nansum(q40, axis=0) / np.maximum(np.sum(np.isfinite(q40), axis=0), 1)
    gc_m = np.nansum(base["gc_local"], axis=1) / np.maximum(np.sum(np.isfinite(base["gc_local"]), axis=1), 1)
    return {"rot_features": raw / np.asarray(scales, dtype=np.float64)[None, None, :], "feature_names": names, "feature_scales": scales, "valid_mask": vm, "q_incoh_mean": q40_m, "re_z_mean": np.mean(rez_use, axis=0), "gc_mean_prom": gc_m, "coding_sentinel": base["coding_sentinel"]}


def build_homologous_rotational_features(seqs: Sequence[str], per_event_holes: Sequence[Sequence[tuple[float, float]]] | None, col_to_phys_w: np.ndarray | None, *, model_variant: str = "m1", regime: str = "4B", offsets_w: np.ndarray, feature_scales: Sequence[float] | None = None) -> dict[str, Any]:
    """Extract features on gap-free physical DNA, then project onto homologous columns u (0.0 bp drift)."""
    if col_to_phys_w is None:
        return build_rotational_features(seqs, per_event_holes, model_variant=model_variant, regime=regime, offsets_bp=offsets_w, feature_scales=feature_scales)
    c2p = np.asarray(col_to_phys_w, dtype=np.int32); vc = c2p != -32768
    if not bool(np.any(vc)):
        return build_rotational_features(seqs, per_event_holes, model_variant=model_variant, regime=regime, offsets_bp=offsets_w, feature_scales=feature_scales)
    p_lo, p_hi = min(int(offsets_w[0]), max(-80, int(np.min(c2p[vc])))), max(int(offsets_w[-1]), min(280, int(np.max(c2p[vc]))))
    p_grid = np.arange(p_lo, p_hi + 1, dtype=np.float64)
    rf = build_rotational_features(seqs, per_event_holes, model_variant=model_variant, regime=regime, offsets_bp=p_grid, feature_scales=feature_scales)
    in_rng, idx, rows = vc & (c2p >= p_lo) & (c2p <= p_hi), np.clip(c2p - p_lo, 0, p_grid.size - 1), np.arange(c2p.shape[0])[:, None]
    return {**rf, "rot_features": np.where(in_rng[:, :, None], rf["rot_features"][rows, idx, :], 0.0), "valid_mask": rf["valid_mask"][rows, idx] & in_rng}


def scan_rival_periods_local(seqs: Sequence[str], *, per_event_holes: Sequence[Sequence[tuple[float, float]]] | None, offsets_w: np.ndarray, physical_counts: np.ndarray, p0_probs: np.ndarray, psf_kernel: np.ndarray | None, block_ids: np.ndarray, model_variant: str = "m2", n_rivals: int = 77, chunk_size: int = 1000) -> dict[str, Any]:
    """Chunked (<400 MiB RAM) dyad-local 77-rival period specificity scan using z_loc."""
    grid = build_rival_period_grid(n_rivals=n_rivals); freqs, n_f = grid["freqs"], int(grid["freqs"].size)
    y_sum = np.sum(physical_counts, axis=1, keepdims=True)
    ok_ev = (y_sum[:, 0] > 0.0) & np.all(np.isfinite(p0_probs), axis=1) & (np.sum(p0_probs, axis=1) > 0.0)
    resid = np.where(y_sum > 0.0, physical_counts / np.maximum(y_sum, 1e-30), 0.0) - p0_probs / np.maximum(np.sum(p0_probs, axis=1, keepdims=True), 1e-30)
    hw, tp = (73.0, "dpss") if model_variant == "m2" else (40.0, "hann")
    rot_f, n_ev = np.exp(+2j * np.pi * offsets_w[None, :, None] * freqs[None, None, :]), len(seqs)
    u_all = np.zeros((n_ev, n_f, 2), dtype=np.float64)
    for lo in range(0, n_ev, chunk_size):
        hi = min(n_ev, lo + chunk_size)
        st = stft_profile_multi_hole(seqs[lo:hi], half_win=550, per_event_holes=None if per_event_holes is None else per_event_holes[lo:hi], channel="WW-SS", freqs=freqs, offsets=offsets_w, stft_half_w=hw, taper=tp, nw=1.0, return_per_event=True, compute_composition=False)
        z_loc = np.nan_to_num(st.z_per_event, 0.0) * rot_f; rx, ix = z_loc.real, z_loc.imag
        if psf_kernel is not None: rx, ix = np.einsum("uv,nvf->nuf", psf_kernel, rx), np.einsum("uv,nvf->nuf", psf_kernel, ix)
        u_all[lo:hi, :, 0], u_all[lo:hi, :, 1] = np.einsum("ng,ngf->nf", resid[lo:hi], rx), np.einsum("ng,ngf->nf", resid[lo:hi], ix)
    u_ok = u_all[ok_ev]; uniq_b, inv_b = np.unique(block_ids[ok_ev], return_inverse=True); n_cl = int(uniq_b.size)
    u_cl = np.zeros((n_cl, n_f, 2), dtype=np.float64); np.add.at(u_cl, inv_b, u_ok)
    u_bar, u_prom = np.mean(u_cl, axis=0), np.sum(u_cl, axis=0) / float(max(1, int(np.sum(ok_ev))))
    cov_m = np.einsum("nfi,nfj->fij", u_cl - u_bar[None, :, :], u_cl - u_bar[None, :, :]) / float(max(1, n_cl * (n_cl - 1)))
    sc, pv, dg, is_nyq = np.zeros(n_f), np.ones(n_f), np.zeros(n_f), np.abs(freqs - 0.5) < 1e-9
    for fi in range(n_f):
        cm = 0.5 * (cov_m[fi] + cov_m[fi].T); eigs, vecs = np.linalg.eigh(cm)
        if float(eigs[-1]) <= 1e-24: continue
        if is_nyq[fi]:
            im = int(np.argmax(np.diag(cm))); sc[fi] = float(u_bar[fi, im] ** 2) / max(float(cm[im, im]), 1e-24); pv[fi] = float(chi2.sf(sc[fi], 1))
        else:
            keep = eigs > 1e-10 * float(eigs[-1]); proj = vecs[:, keep].T @ u_bar[fi]; sc[fi] = float(np.sum((proj * proj) / eigs[keep])); pv[fi] = float(chi2.sf(sc[fi], int(np.sum(keep))))
        dg[fi] = 0.5 * float(np.dot(u_prom[fi], u_prom[fi]))
    f0_i, r_idx, c_idx = int(grid["f0_index"]), np.flatnonzero(grid["rival_mask"]), np.flatnonzero(grid["coding_harmonic_mask"])
    br_i, bc_i = int(r_idx[int(np.argmax(sc[r_idx]))]), (int(c_idx[int(np.argmax(sc[c_idx]))]) if c_idx.size > 0 else -1)
    f0_st, br_st = float(sc[f0_i]), float(sc[br_i])
    return {"summary": {"n_rivals": int(r_idx.size), "f0_rank_of_all": int(1 + np.sum(sc > f0_st)), "f0_score_stat": round(f0_st, 4), "f0_p_value": float(pv[f0_i]), "best_rival_period_bp": round(float(grid["periods_bp"][br_i]), 3), "best_rival_score_stat": round(br_st, 4), "f0_beats_all_rivals": bool(f0_st > br_st), "best_coding_harmonic_period_bp": float(grid["periods_bp"][bc_i]) if bc_i >= 0 else float("nan"), "best_coding_harmonic_score_stat": round(float(sc[bc_i]), 4) if bc_i >= 0 else float("nan"), "coding_harmonic_flag": bool(bc_i >= 0 and float(sc[bc_i]) >= max(f0_st, 1e-12))}, "periods_bp": grid["periods_bp"], "delta_g_approx": dg, "score_stats": sc}


def fit_nested_baselines(seqs: Sequence[str], per_event_holes: Sequence[Sequence[tuple[float, float]]] | None, counts_w: np.ndarray, offsets_w: np.ndarray, *, tss_offsets_bp: np.ndarray | None = None, tss_breadth_bp: np.ndarray | None = None, utr5_len_bp: np.ndarray | None = None, psf_kernel: np.ndarray | None = None, valid_mask: np.ndarray | None = None) -> dict[str, Any]:
    """Fit nested rotational-free B0 -> B0+B1 -> B0+B1+B2 -> B0+B1+B2+B3 baselines."""
    des = build_baseline_design_tensors(seqs, per_event_holes=per_event_holes, candidate_offsets_bp=offsets_w, tss_offsets_bp=tss_offsets_bp, tss_breadth_bp=tss_breadth_bp, utr5_len_bp=utr5_len_bp, include_periodic_dnacycp2_comparator=True)
    fits = {k: fit_baseline_p0(des[k], counts_w, psf_kernel=psf_kernel, valid_mask=valid_mask) for k in ("B0_only", "B0_B1", "B0_B1_B2", "B0_B1_B2_B3")}
    fit_per = fit_baseline_p0(np.concatenate([des["B0_B1_B2_B3"], des["B3_periodic_comparator"]], axis=-1), counts_w, psf_kernel=psf_kernel, valid_mask=valid_mask)
    return {"b3_fit": fits["B0_B1_B2_B3"], "nested_ce_nats": {k: round(float(v["mean_cross_entropy_nats"]), 6) for k, v in fits.items()}, "b3_plus_periodic_comp_ce_nats": round(float(fit_per["mean_cross_entropy_nats"]), 6), "b3_periodic_comp_gain_nats": round(float(fits["B0_B1_B2_B3"]["mean_cross_entropy_nats"] - fit_per["mean_cross_entropy_nats"]), 6)}


def _block_cv_gain(p0_lat: np.ndarray, rot_f: np.ndarray, counts_w: np.ndarray, block_ids: np.ndarray, *, psf_kernel: np.ndarray | None, valid_mask: np.ndarray | None, nonneg_env: bool) -> float:
    uniq = np.unique(block_ids)
    if uniq.size < 5: return float("nan")
    fold_of = {str(b): i % 5 for i, b in enumerate(uniq)}
    f_arr = np.asarray([fold_of[str(b)] for b in block_ids], dtype=np.int32)
    y_norm, g_oof = counts_w / np.maximum(np.sum(counts_w, axis=1, keepdims=True), 1e-30), np.full(counts_w.shape[0], np.nan)
    for k in range(5):
        tr, te = f_arr != k, f_arr == k
        if int(np.sum(tr)) < 10 or int(np.sum(te)) < 2: continue
        vm_tr, vm_te = (None, None) if valid_mask is None else (valid_mask[tr], valid_mask[te])
        fit_k = fit_rotational_beta(p0_lat[tr], rot_f[tr], counts_w[tr], psf_kernel=psf_kernel, valid_mask=vm_tr, nonneg_env=nonneg_env)
        _, p0_te = predict_rotational_p1(p0_lat[te], rot_f[te], np.zeros_like(fit_k["beta"]), psf_kernel=psf_kernel, valid_mask=vm_te)
        _, p1_te = predict_rotational_p1(p0_lat[te], rot_f[te], fit_k["beta"], psf_kernel=psf_kernel, valid_mask=vm_te)
        g_oof[te] = np.sum(y_norm[te] * (np.log(np.maximum(p1_te, 1e-300)) - np.log(np.maximum(p0_te, 1e-300))), axis=1)
    return float(np.nanmean(g_oof))


def _run_placebo1_and_oracle(offs_w: np.ndarray, ya: np.ndarray, p0a: np.ndarray, p0b: np.ndarray, rfa: np.ndarray, beta: np.ndarray, psf_a: np.ndarray | None, vm: np.ndarray) -> dict[str, Any]:
    plac = score_frame_h_evolutionary_swap(offsets_bp=offs_w, y_counts_a=ya, y_counts_b=ya, p0_lat_a=p0a, p0_lat_b=p0b, rot_features_a=rfa, rot_features_b=rfa, beta=beta, psf_kernel_a=psf_a, psf_kernel_b=psf_a, valid_mask=vm)
    z0 = np.zeros_like(beta)
    p1a_pl, p1b_pl = predict_rotational_p1(p0a, rfa, beta, psf_kernel=psf_a, valid_mask=vm)[1], predict_rotational_p1(p0b, rfa, beta, psf_kernel=psf_a, valid_mask=vm)[1]
    p0a_pl, p0b_pl = predict_rotational_p1(p0a, rfa, z0, psf_kernel=psf_a, valid_mask=vm)[1], predict_rotational_p1(p0b, rfa, z0, psf_kernel=psf_a, valid_mask=vm)[1]
    brk = oracle_fail_broken_estimator_b(offsets_bp=offs_w, y_counts_a=ya, y_counts_b=ya, p0_obs_a=p0a_pl, p0_obs_b=p0b_pl, p1_obs_a=p1a_pl, p1_obs_b=p1b_pl)
    pl_dg, pl_dm = float(np.nanmax(np.abs(plac["delta_g_evo"]))), float(np.nanmax(np.abs(plac["delta_mu_swap_rot"])))
    return {"max_abs_delta_g_evo": pl_dg, "max_abs_delta_mu_swap_rot": pl_dm, "exact_zero_passed": bool(pl_dg == 0.0 and pl_dm == 0.0), "oracle_broken_b_pearson_r": round(float(brk["pearson_r"]), 4), "oracle_broken_b_t_stat": round(float(brk["t_stat"]), 3)}


def evaluate_single_species_arm(cohort: Mapping[str, Any], *, model_variant: str = "m1", regime: str = "4B", sigma_meas_bp: float = 6.0, a_dw_emp: float | None = None, is_chemical_calib: bool = False, beta_frozen: Sequence[float] | None = None, feature_scales: Sequence[float] | None = None, n_perm: int = 30, seed: int = 42, fit_beta: bool = False, nonneg_env: bool = True, run_rival_scan: bool = True) -> dict[str, Any]:
    """Evaluate a single-species cohort (Obj 1 calibration or Obj 2 zero-shot transfer)."""
    offs_w, counts_w, seqs, holes, blocks = cohort["offsets_w"], cohort["counts_w"], cohort["seqs"], cohort["core_holes"], cohort["block_ids"]
    rf = build_rotational_features(seqs, holes, model_variant=model_variant, regime=regime, offsets_bp=offs_w, feature_scales=feature_scales)
    rot_f, use_lp = _apply_logit_psf(offs_w, rf["rot_features"], model_variant=model_variant, regime=regime, sigma_meas_bp=sigma_meas_bp, fit_beta=fit_beta)
    vm = rf["valid_mask"]
    psf = resolve_psf_kernel(offs_w, model_variant=model_variant, regime="4B" if use_lp else regime, sigma_meas_bp=sigma_meas_bp, a_dw_emp=a_dw_emp, is_chemical_calib=is_chemical_calib)
    base_res = fit_nested_baselines(seqs, holes, counts_w, offs_w, tss_breadth_bp=cohort["tss_breadth_bp"], utr5_len_bp=cohort["utr5_len_bp"], psf_kernel=psf, valid_mask=vm)
    p0_lat, p0_obs, oof_g = base_res["b3_fit"]["p0_lat"], base_res["b3_fit"]["p0_obs"], float("nan")
    if fit_beta:
        beta = fit_rotational_beta(p0_lat, rot_f, counts_w, psf_kernel=psf, valid_mask=vm, nonneg_env=nonneg_env)["beta"]
        oof_g = _block_cv_gain(p0_lat, rot_f, counts_w, blocks, psf_kernel=psf, valid_mask=vm, nonneg_env=nonneg_env)
    elif beta_frozen is not None:
        beta = np.asarray(beta_frozen, dtype=np.float64)
    else:
        raise ValueError("Specify either fit_beta=True or beta_frozen")
    dec = decompose_log_score_turn_and_register(counts_w, p0_lat, rot_f, beta, psf_kernel=psf, valid_mask=vm, offsets_bp=offs_w)
    g_vec = dec["g_total"]; fin = np.isfinite(g_vec)
    y_norm = counts_w[fin] / np.maximum(np.sum(counts_w[fin], axis=1, keepdims=True), 1e-30)
    lp0_f, p0_n, vm_f = np.log(np.maximum(dec["p0_obs"][fin], 1e-300)), _norm_p0_masked(p0_lat[fin], vm[fin]), vm[fin]
    tlog = np.einsum("ngr,r->ng", np.where(vm_f[:, :, None], rot_f[fin], 0.0), beta)
    se_res = two_way_cluster_se(g_vec[fin], blocks[fin], np.zeros(int(np.sum(fin)), dtype=np.int32))
    uniq_b, inv_b = np.unique(blocks[fin], return_inverse=True); b_cnt, null_bmat = np.maximum(np.bincount(inv_b, minlength=uniq_b.size), 1), []

    def _b4_swap_score(perm_idx: np.ndarray) -> float:
        gv = np.sum(y_norm * (np.log(np.maximum(_fast_p1_obs(p0_n, tlog[perm_idx], vm_f, psf), 1e-300)) - lp0_f), axis=1)
        null_bmat.append(np.bincount(inv_b, weights=gv, minlength=uniq_b.size) / b_cnt)
        return float(np.mean(gv))

    nulls = run_block_signflip_and_swap_nulls(g_vec[fin], blocks[fin], n_perm=n_perm, seed=seed, gc_covariate=rf["gc_mean_prom"][fin], breadth_covariate=cohort["tss_breadth_bp"][fin], swap_score_fn=_b4_swap_score, observed_swap_stat=float(np.mean(g_vec[fin])))
    coupling = check_dev_pseudosplit_coupling(np.vstack(null_bmat), n_splits=20, seed=seed) if (len(null_bmat) >= 10 and uniq_b.size >= 8) else None
    rival_full = scan_rival_periods_local(seqs, per_event_holes=holes, offsets_w=offs_w, physical_counts=counts_w, p0_probs=p0_obs, psf_kernel=psf, block_ids=blocks, model_variant=model_variant, n_rivals=77) if run_rival_scan else None
    lu_m = fin & (cohort["utr5_len_bp"] > 234.0)
    if int(np.sum(lu_m)) >= 30:
        se_lu = two_way_cluster_se(g_vec[lu_m], blocks[lu_m], np.zeros(int(np.sum(lu_m)), dtype=np.int32))
        long_utr = {"utr5_min_bp_exclusive": 234.0, "n_long_utr": int(np.sum(lu_m)), "mean_g_nats": round(float(np.mean(g_vec[lu_m])), 6), "t_stat": round(float(se_lu["t_stat"]), 3), "p_one_sided": float(se_lu["p_one_sided"])}
    else:
        long_utr = {"utr5_min_bp_exclusive": 234.0, "n_long_utr": int(np.sum(lu_m)), "status": "INSUFFICIENT_N"}
    best_case_block: dict[str, Any] = {}
    if (not fit_beta) and beta_frozen is not None:
        best_kl = float(np.mean(_kl_rows(dec["p1_obs"][fin], dec["p0_obs"][fin])))
        se_2w = float(se_res["se_2way"])
        best_case_block = {
            "best_case_gain_if_model_true_nats": round(best_kl, 6),
            "floor_over_best_case_ratio": round(0.005 / best_kl, 2) if best_kl > 1e-12 else None,
            "best_case_in_se_units": round(best_kl / se_2w, 3) if (math.isfinite(se_2w) and se_2w > 1e-12) else None,
        }
    mu_y, mu0, mu1 = y_norm @ offs_w, dec["p0_obs"][fin] @ offs_w, dec["p1_obs"][fin] @ offs_w
    return {
        "arm_key": cohort["arm_key"], "species_key": cohort["species_key"], "model_variant": model_variant, "regime": regime,
        "core_mask_protocol": CORE_MASK_PROTOCOL, "use_logit_psf": bool(use_lp), "long_utr_sensitivity": long_utr,
        "n_promoters": int(np.sum(fin)), "n_blocks_100kb": int(uniq_b.size), "beta": [float(x) for x in beta],
        "feature_names": rf["feature_names"], "feature_scales": [float(x) for x in rf["feature_scales"]],
        "nested_baselines": {k: v for k, v in base_res.items() if k != "b3_fit"},
        "mean_g_nats": round(float(dec["mean_g"]), 6), "mean_g_turn_nats": round(float(dec["mean_g_turn"]), 6), "mean_g_reg_nats": round(float(dec["mean_g_reg"]), 6),
        "block_cv5_oof_g_nats": round(oof_g, 6) if math.isfinite(oof_g) else None, "max_telescoping_error": float(dec["max_telescoping_error"]),
        "mae_reduction_bp": round(float(np.mean(np.abs(mu_y - mu0) - np.abs(mu_y - mu1))), 5),
        "cluster_se": {k: se_res[k] for k in ("mean", "se_2way", "t_stat", "p_one_sided", "ci95_low", "ci95_high", "g_og", "kish_n_eff_og")},
        "nulls": nulls, "pseudosplit_coupling": coupling, "rival_77_scan": None if rival_full is None else rival_full["summary"],
        "practical_floor_obj2": check_practical_effect_floors(objective="obj2", g_bar_nats=float(np.mean(g_vec[fin]))),
        **best_case_block,
        "_plot_payload": {"offsets_bp": offs_w, "phys_mean": np.mean(y_norm, axis=0), "p0_mean": np.mean(dec["p0_obs"][fin], axis=0), "p1_mean": np.mean(dec["p1_obs"][fin], axis=0), "q_incoh_mean": rf["q_incoh_mean"], "re_z_mean": rf["re_z_mean"], "rival_periods_bp": None if rival_full is None else rival_full["periods_bp"], "rival_gains_nats": None if rival_full is None else rival_full["score_stats"]},
    }


def evaluate_frame_h_pair_arm(pair_data: Mapping[str, Any], *, beta_frozen: Sequence[float], feature_scales: Sequence[float], model_variant: str, regime: str, sigma_meas_a: float, sigma_meas_b: float, tier_routing: Mapping[str, Any], n_perm: int = 30, seed: int = 42) -> dict[str, Any]:
    """Evaluate Objective 4 Frame-H swap with homologous feature projection, logit-PSF & vectorized B4."""
    if tier_routing["hard_refuse_discovery"]:
        return {"pair_key": pair_data["pair_key"], "stratum": pair_data["stratum"], "discovery_refused_by_stage1a_ceiling": True, "tier_routing": dict(tier_routing)}
    offs_w, ya, yb = pair_data["offsets_w"], pair_data["y_a"], pair_data["y_b"]
    holes, blocks, ogs = pair_data["union_core_holes"], pair_data["block_ids"], pair_data["orthogroup_ids"]
    c2p_a, c2p_b = pair_data.get("col_to_phys_a_w20_160"), pair_data.get("col_to_phys_b_w20_160")
    rf_a = build_homologous_rotational_features(pair_data["seq_a"], holes, c2p_a, model_variant=model_variant, regime=regime, offsets_w=offs_w, feature_scales=feature_scales)
    rf_b = build_homologous_rotational_features(pair_data["seq_b"], holes, c2p_b, model_variant=model_variant, regime=regime, offsets_w=offs_w, feature_scales=feature_scales)
    rfa, lp_a = _apply_logit_psf(offs_w, rf_a["rot_features"], model_variant=model_variant, regime=regime, sigma_meas_bp=sigma_meas_a)
    rfb, lp_b = _apply_logit_psf(offs_w, rf_b["rot_features"], model_variant=model_variant, regime=regime, sigma_meas_bp=sigma_meas_b)
    psf_a = resolve_psf_kernel(offs_w, model_variant=model_variant, regime="4B" if lp_a else regime, sigma_meas_bp=sigma_meas_a)
    psf_b = resolve_psf_kernel(offs_w, model_variant=model_variant, regime="4B" if lp_b else regime, sigma_meas_bp=sigma_meas_b)
    vm = rf_a["valid_mask"] & rf_b["valid_mask"]; ya_m, yb_m = np.where(vm, ya, 0.0), np.where(vm, yb, 0.0)
    p0a = fit_nested_baselines(pair_data["seq_a"], holes, ya_m, offs_w, tss_offsets_bp=pair_data["c_tss_a"], psf_kernel=psf_a, valid_mask=vm)["b3_fit"]["p0_lat"]
    p0b = fit_nested_baselines(pair_data["seq_b"], holes, yb_m, offs_w, tss_offsets_bp=pair_data["c_tss_b"], psf_kernel=psf_b, valid_mask=vm)["b3_fit"]["p0_lat"]
    beta = np.asarray(beta_frozen, dtype=np.float64)
    placebo1_check = _run_placebo1_and_oracle(offs_w, ya_m, p0a, p0b, rfa, beta, psf_a, vm)
    sw = score_frame_h_evolutionary_swap(offsets_bp=offs_w, y_counts_a=ya_m, y_counts_b=yb_m, p0_lat_a=p0a, p0_lat_b=p0b, rot_features_a=rfa, rot_features_b=rfb, beta=beta, psf_kernel_a=psf_a, psf_kernel_b=psf_b, valid_mask=vm)
    dg = sw["delta_g_evo"]; fin = np.isfinite(dg)
    ym_a, ym_b = np.where(fin, (ya_m / np.maximum(np.sum(ya_m, axis=1, keepdims=True), 1e-30)) @ offs_w, np.nan), np.where(fin, (yb_m / np.maximum(np.sum(yb_m, axis=1, keepdims=True), 1e-30)) @ offs_w, np.nan)
    g_sz = min(250, max(20, int(sw["n_valid_pairs"]) // 4))
    t3_res = evaluate_tier3_matched_group_aggregate(sw["delta_mu_swap_rot"], ym_a, ym_b, group_size=g_sz, block_ids=blocks, match_covariates=np.column_stack([rf_a["gc_mean_prom"], pair_data["delta_tss_bp"]]))
    out: dict[str, Any] = {
        "pair_key": pair_data["pair_key"], "track": pair_data["track"], "stratum": pair_data["stratum"], "model_variant": model_variant, "regime": regime,
        "n_pairs": int(sw["n_valid_pairs"]), "feature_projection_mode": "homologous_col_to_phys" if (c2p_a is not None and c2p_b is not None) else "rigid_shift_physical_dna",
        "use_logit_psf": bool(lp_a or lp_b), "tier_routing": dict(tier_routing), "placebo1_and_oracle": placebo1_check, "tier3_matched_group": t3_res,
        "_plot_payload": {"offsets_bp": offs_w, "ya": ya_m[fin], "yb": yb_m[fin], "pred_dmu": sw["delta_mu_swap_rot"][fin]},
    }
    if tier_routing["allow_tier3_aggregate"] and not tier_routing["allow_individual_4b"]:
        out["tier3_b4_perm_p_one_sided"] = _tier3_perm_p(sw["delta_mu_swap_rot"], ym_a, ym_b, t3_res["diff_in_diff_bp"], g_sz, n_perm, seed)
        out["per_promoter_suppressed_by_tier3_routing"] = True
        return out
    se_dg, vm_f = two_way_cluster_se(dg[fin], blocks[fin], np.zeros(int(np.sum(fin)), dtype=np.int32)), vm[fin]
    yna_f, ynb_f = ya_m[fin] / np.maximum(np.sum(ya_m[fin], axis=1, keepdims=True), 1e-30), yb_m[fin] / np.maximum(np.sum(yb_m[fin], axis=1, keepdims=True), 1e-30)
    p0a_n, p0b_n = _norm_p0_masked(p0a[fin], vm_f), _norm_p0_masked(p0b[fin], vm_f)
    tla, tlb = np.einsum("ngr,r->ng", np.where(vm_f[:, :, None], rfa[fin], 0.0), beta), np.einsum("ngr,r->ng", np.where(vm_f[:, :, None], rfb[fin], 0.0), beta)

    def _pair_b4_swap(pi: np.ndarray) -> float:
        la, lab = np.log(np.maximum(_fast_p1_obs(p0a_n, tla[pi], vm_f, psf_a), 1e-300)), np.log(np.maximum(_fast_p1_obs(p0a_n, tlb[pi], vm_f, psf_a), 1e-300))
        lb, lba = np.log(np.maximum(_fast_p1_obs(p0b_n, tlb[pi], vm_f, psf_b), 1e-300)), np.log(np.maximum(_fast_p1_obs(p0b_n, tla[pi], vm_f, psf_b), 1e-300))
        return float(np.mean(0.5 * (np.sum(yna_f * (la - lab), axis=1) + np.sum(ynb_f * (lb - lba), axis=1))))

    nulls = run_block_signflip_and_swap_nulls(dg[fin], blocks[fin], n_perm=n_perm, seed=seed, gc_covariate=rf_a["gc_mean_prom"][fin], breadth_covariate=np.abs(pair_data["delta_tss_bp"][fin]), swap_score_fn=_pair_b4_swap, observed_swap_stat=float(np.mean(dg[fin])))
    best_kl = float(np.nanmean(0.5 * (_kl_rows(sw["p1_a"][fin], sw["p1_a_from_b"][fin]) + _kl_rows(sw["p1_b"][fin], sw["p1_b_from_a"][fin]))))
    se_pair = float(se_dg["se_2way"])
    out.update({
        "mean_delta_g_evo": round(float(sw["mean_delta_g_evo"]), 6), "mean_delta_g_turn_evo": round(float(sw["mean_delta_g_turn_evo"]), 6), "mean_delta_g_reg_evo": round(float(sw["mean_delta_g_reg_evo"]), 6),
        "pearson_r_bprime": round(float(sw["pearson_r_bprime"]), 5), "slope_bprime": round(float(sw["slope_bprime"]), 5), "t_stat_bprime": round(float(sw["t_stat_bprime"]), 4), "mae_reduction_bp": round(float(sw["mean_mae_reduction_bp"]), 5),
        "cluster_se_delta_g": {k: se_dg[k] for k in ("mean", "se_2way", "t_stat", "p_one_sided", "ci95_low", "ci95_high", "g_og")},
        "nulls": nulls, "practical_floor_obj4": check_practical_effect_floors(objective="obj4", delta_g_evo_nats=float(sw["mean_delta_g_evo"]), r_obs=float(sw["pearson_r_bprime"])),
        "best_case_gain_if_model_true_nats": round(best_kl, 6),
        "floor_over_best_case_ratio": round(0.003 / best_kl, 2) if best_kl > 1e-12 else None,
        "best_case_in_se_units": round(best_kl / se_pair, 3) if (math.isfinite(se_pair) and se_pair > 1e-12) else None,
        "_raw_delta_g": dg[fin], "_raw_ogs": ogs[fin], "_raw_blocks": blocks[fin],
    })
    return out


def evaluate_wheat_triad_arm(triad_data: Mapping[str, Any], *, beta_frozen: Sequence[float], feature_scales: Sequence[float], model_variant: str, sigma_meas_bp: float, tier_routing: Mapping[str, Any] | None = None, n_perm: int = 30, seed: int = 42) -> dict[str, Any]:
    """Evaluate rank-2 Helmert wheat A:B:D triads with Tier-2/3 routing, Placebo-1 & vectorized B4."""
    rt = dict(tier_routing) if tier_routing is not None else {"assigned_tier": "TIER_2", "allow_individual_4b": True, "allow_tier3_aggregate": False, "hard_refuse_discovery": False}
    if rt.get("hard_refuse_discovery", False):
        return {"pair_key": "P_C01_wheat_ABD_triads", "discovery_refused_by_stage1a_ceiling": True, "tier_routing": rt}
    offs_w, holes, blocks, tids = triad_data["offsets_w"], triad_data["union_core_holes"], triad_data["block_ids"], triad_data["triad_ids"]
    psf, beta = resolve_psf_kernel(offs_w, model_variant=model_variant, regime="4B", sigma_meas_bp=sigma_meas_bp), np.asarray(beta_frozen, dtype=np.float64)
    rfs = {s: build_rotational_features(triad_data[f"seq_{s}"], holes, model_variant=model_variant, regime="4B", offsets_bp=offs_w, feature_scales=feature_scales) for s in ("a", "b", "d")}
    vm = rfs["a"]["valid_mask"] & rfs["b"]["valid_mask"] & rfs["d"]["valid_mask"]
    ys = {s: np.where(vm, triad_data[f"y_{s}"], 0.0) for s in ("a", "b", "d")}
    p0s = {s: fit_nested_baselines(triad_data[f"seq_{s}"], holes, ys[s], offs_w, tss_offsets_bp=triad_data[f"c_tss_{s}"], psf_kernel=psf, valid_mask=vm)["b3_fit"]["p0_lat"] for s in ("a", "b", "d")}
    placebo1_check = _run_placebo1_and_oracle(offs_w, ys["a"], p0s["a"], p0s["d"], rfs["a"]["rot_features"], beta, psf, vm)
    sw_ad = score_frame_h_evolutionary_swap(offsets_bp=offs_w, y_counts_a=ys["a"], y_counts_b=ys["d"], p0_lat_a=p0s["a"], p0_lat_b=p0s["d"], rot_features_a=rfs["a"]["rot_features"], rot_features_b=rfs["d"]["rot_features"], beta=beta, psf_kernel_a=psf, psf_kernel_b=psf, valid_mask=vm)
    sw_ab = score_frame_h_evolutionary_swap(offsets_bp=offs_w, y_counts_a=ys["a"], y_counts_b=ys["b"], p0_lat_a=p0s["a"], p0_lat_b=p0s["b"], rot_features_a=rfs["a"]["rot_features"], rot_features_b=rfs["b"]["rot_features"], beta=beta, psf_kernel_a=psf, psf_kernel_b=psf, valid_mask=vm)
    sw_bd = score_frame_h_evolutionary_swap(offsets_bp=offs_w, y_counts_a=ys["b"], y_counts_b=ys["d"], p0_lat_a=p0s["b"], p0_lat_b=p0s["d"], rot_features_a=rfs["b"]["rot_features"], rot_features_b=rfs["d"]["rot_features"], beta=beta, psf_kernel_a=psf, psf_kernel_b=psf, valid_mask=vm)
    dg_triad = (sw_ad["delta_g_evo"] + sw_ab["delta_g_evo"] + sw_bd["delta_g_evo"]) / 3.0; fin = np.isfinite(dg_triad)
    mu_obs = {s: np.where(fin, (ys[s] / np.maximum(np.sum(ys[s], axis=1, keepdims=True), 1e-30)) @ offs_w, np.nan) for s in ("a", "b", "d")}
    g_sz = min(250, max(20, int(sw_ad["n_valid_pairs"]) // 4))
    t3_res = evaluate_tier3_matched_group_aggregate(sw_ad["delta_mu_swap_rot"], mu_obs["a"], mu_obs["d"], group_size=g_sz, block_ids=blocks, match_covariates=np.column_stack([rfs["a"]["gc_mean_prom"], triad_data["c_tss_d"] - triad_data["c_tss_a"]]))
    out: dict[str, Any] = {"pair_key": "P_C01_wheat_ABD_triads", "rank": 2, "scope": "panel_restricted_rank2_helmert", "n_triads": int(np.sum(fin)), "tier_routing": rt, "placebo1_and_oracle": placebo1_check, "tier3_matched_group": t3_res, "_plot_payload": {"offsets_bp": offs_w, "ya": ys["a"][fin], "yb": ys["d"][fin], "pred_dmu": sw_ad["delta_mu_swap_rot"][fin]}}
    if rt.get("allow_tier3_aggregate", False) and not rt.get("allow_individual_4b", False):
        out["tier3_b4_perm_p_one_sided"] = _tier3_perm_p(sw_ad["delta_mu_swap_rot"], mu_obs["a"], mu_obs["d"], t3_res["diff_in_diff_bp"], g_sz, n_perm, seed)
        out["per_promoter_suppressed_by_tier3_routing"] = True
        return out
    h_obs = project_triad_helmert_rank2(mu_obs["a"], mu_obs["b"], mu_obs["d"])
    pred_u1, pred_u2 = sw_ad["delta_mu_swap_rot"] / math.sqrt(2.0), (sw_ab["delta_mu_swap_rot"] - sw_bd["delta_mu_swap_rot"]) / math.sqrt(6.0)
    f1, f2 = np.isfinite(pred_u1) & np.isfinite(h_obs["u1"]), np.isfinite(pred_u2) & np.isfinite(h_obs["u2"])
    r_u1 = float(np.corrcoef(pred_u1[f1], h_obs["u1"][f1])[0, 1]) if int(np.sum(f1)) >= 3 else 0.0
    r_u2 = float(np.corrcoef(pred_u2[f2], h_obs["u2"][f2])[0, 1]) if int(np.sum(f2)) >= 3 else 0.0
    se_tr, vm_f = two_way_cluster_se(dg_triad[fin], blocks[fin], np.zeros(int(np.sum(fin)), dtype=np.int32)), vm[fin]
    yn = {s: ys[s][fin] / np.maximum(np.sum(ys[s][fin], axis=1, keepdims=True), 1e-30) for s in ("a", "b", "d")}
    p0n = {s: _norm_p0_masked(p0s[s][fin], vm_f) for s in ("a", "b", "d")}
    tl = {s: np.einsum("ngr,r->ng", np.where(vm_f[:, :, None], rfs[s]["rot_features"][fin], 0.0), beta) for s in ("a", "b", "d")}

    def _triad_b4_swap(pi: np.ndarray) -> float:
        tot = np.zeros(int(np.sum(fin)), dtype=np.float64)
        for s1, s2 in (("a", "d"), ("a", "b"), ("b", "d")):
            l1, l12 = np.log(np.maximum(_fast_p1_obs(p0n[s1], tl[s1][pi], vm_f, psf), 1e-300)), np.log(np.maximum(_fast_p1_obs(p0n[s1], tl[s2][pi], vm_f, psf), 1e-300))
            l2, l21 = np.log(np.maximum(_fast_p1_obs(p0n[s2], tl[s2][pi], vm_f, psf), 1e-300)), np.log(np.maximum(_fast_p1_obs(p0n[s2], tl[s1][pi], vm_f, psf), 1e-300))
            tot += 0.5 * (np.sum(yn[s1] * (l1 - l12), axis=1) + np.sum(yn[s2] * (l2 - l21), axis=1))
        return float(np.mean(tot / 3.0))

    ind_sm = triad_data.get("is_s_indel_small")
    sm_dg = round(float(np.nanmean(dg_triad[fin & ind_sm])), 6) if (ind_sm is not None and int(np.sum(fin & ind_sm)) >= 20) else None
    out.update({"mean_delta_g_evo_triad": round(float(np.nanmean(dg_triad)), 6), "s_indel_small_mean_delta_g_evo": sm_dg, "helmert_u1_pearson_r": round(r_u1, 5), "helmert_u2_pearson_r": round(r_u2, 5), "cluster_se_delta_g": {k: se_tr[k] for k in ("mean", "se_2way", "t_stat", "p_one_sided", "ci95_low", "ci95_high", "g_og")}, "nulls": run_block_signflip_and_swap_nulls(dg_triad[fin], blocks[fin], n_perm=n_perm, seed=seed, gc_covariate=rfs["a"]["gc_mean_prom"][fin], breadth_covariate=np.abs(triad_data["c_tss_d"][fin] - triad_data["c_tss_a"][fin]), swap_score_fn=_triad_b4_swap, observed_swap_stat=float(np.mean(dg_triad[fin]))), "practical_floor_obj4": check_practical_effect_floors(objective="obj4", delta_g_evo_nats=float(np.nanmean(dg_triad)), r_obs=r_u1), "_raw_delta_g": dg_triad[fin], "_raw_ogs": tids[fin], "_raw_blocks": blocks[fin]})
    return out


__all__ = ["CORE_MASK_PROTOCOL", "build_homologous_rotational_features", "build_rotational_features", "evaluate_frame_h_pair_arm", "evaluate_single_species_arm", "evaluate_wheat_triad_arm", "fit_nested_baselines", "load_frame_h_pair_cohort", "load_single_species_cohort", "load_stage1a_ceilings", "load_wheat_triad_cohort", "resolve_psf_kernel", "route_from_ceiling", "scan_rival_periods_local"]
