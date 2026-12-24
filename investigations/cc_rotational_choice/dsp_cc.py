"""Standalone DSP, Strand-Oriented 148-bp Matching, and Two-Way Clustered Inference
for Astra Gates G1-G2 (`investigations/cc_rotational_choice/`).

Strictly imports frozen `weft_phase.dsp` without modifying `weft_phase/`, `rust/`,
`splits/`, or `manuscript/`. Enforces human DEV-only chromosome exclusion on every
entry point (`AGENTS.md` Section 2 Rules 4 & 6).
"""
from __future__ import annotations

import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse, stats

from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    wrap_deg,
)

# Locked human DEV autosomes (`splits/human_chrom_splits.tsv`, 11 odd autosomes)
DEV_CHROMS: tuple[str, ...] = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
DEV_CHROMS_SET: frozenset[str] = frozenset(DEV_CHROMS)
VAL_DEV_CHROMS_SET: frozenset[str] = frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"})
VAULT_FINAL_CHROMS_SET: frozenset[str] = frozenset({"chr2", "chr8", "chr10", "chr16", "chr20"})

# Motif IDs
MOTIF_ACCA = 0
MOTIF_GCCA = 1
MOTIF_ACCG = 2
MOTIF_NAMES: dict[int, str] = {MOTIF_ACCA: "ACCA", MOTIF_GCCA: "GCCA", MOTIF_ACCG: "ACCG"}
# Encoded 4-mers on pyrimidine strand (0=A, 1=C, 2=G, 3=T)
MOTIF_4MER_CODE: dict[int, np.ndarray] = {
    MOTIF_ACCA: np.array([0, 1, 1, 0], dtype=np.uint8),  # ACCA
    MOTIF_GCCA: np.array([2, 1, 1, 0], dtype=np.uint8),  # GCCA
    MOTIF_ACCG: np.array([0, 1, 1, 2], dtype=np.uint8),  # ACCG (Oracle-Fail #2)
}

# Precompute reverse-complement lookup for {0:A, 1:C, 2:G, 3:T, 4:N}
RC_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
WIN_OFFS_148 = np.arange(-73, 75, dtype=np.int64)  # length 148: [p0-73 : p0+75]

# Fixed 64 3-mer lut isn't needed; distinct 3-mer count uses bitmask over 64 codes.
# Continuous dense diagnostic period grid across unsampled ON/SB gaps (`Steer 88`)
DENSE_PERIODS: np.ndarray = np.linspace(7.0, 16.0, 181, dtype=np.float64)
DENSE_FREQS: np.ndarray = 1.0 / DENSE_PERIODS

# Assert coordinate invariant with frozen weft_phase.dsp
assert T_STEP_147_HALF.size == 147 and float(T_STEP_147_HALF[73]) == 0.0, (
    "T_STEP_147_HALF must place central CC step (73, 74) at t = 0.0"
)


def norm_chrom(chrom: str) -> str:
    c = chrom.strip()
    if c.startswith("chr"):
        return c
    return "chr" + c


def assert_dev_only(chrom: str) -> str:
    """Hard guard rejecting any chromosome outside the 11 locked human DEV autosomes."""
    c = norm_chrom(chrom)
    if c in VAULT_FINAL_CHROMS_SET:
        raise RuntimeError(f"VAULT_FINAL ACCESS BLOCKED: {c}")
    if c in VAL_DEV_CHROMS_SET:
        raise RuntimeError(f"VAL_DEV ACCESS BLOCKED: {c}")
    if c not in DEV_CHROMS_SET:
        raise RuntimeError(f"NON-DEV CHROMOSOME BLOCKED: {c}")
    return c


def _open_text(path: str | Path):
    p = str(path)
    if p.endswith((".gz", ".bgz")):
        return gzip.open(p, "rt", encoding="ascii", errors="ignore")
    return open(p, "rt", encoding="ascii", errors="ignore")


def load_fasta_encoded(fasta_path: str | Path, chroms: set[str] | frozenset[str] = DEV_CHROMS_SET) -> dict[str, np.ndarray]:
    """Load FASTA into `{chrom: uint8[L]}` strictly for allowed DEV chromosomes."""
    for c in chroms:
        assert_dev_only(c)
    out: dict[str, np.ndarray] = {}
    cur: str | None = None
    buf: list[str] = []
    with _open_text(fasta_path) as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if cur is not None:
                    out[cur] = BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()
                raw_c = norm_chrom(line[1:].strip().split()[0])
                # VAULT_FINAL exclusion guard on first check
                if raw_c in chroms:
                    cur = raw_c
                    buf = []
                else:
                    cur = None
                    buf = []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        out[cur] = BASE_LUT[np.frombuffer("".join(buf).upper().encode("ascii", errors="replace"), dtype=np.uint8)].copy()
    missing = set(chroms) - set(out.keys())
    if missing:
        raise ValueError(f"Missing chromosomes in {fasta_path}: {sorted(missing)}")
    return out


def build_win148_mask_single_chrom(
    chrom: str,
    seq_b: np.ndarray,
    umap_bed: str | Path,
    rmsk_txt: str | Path,
    trf_txt: str | Path,
) -> np.ndarray:
    """Memory-light single-chromosome `win148_ok[p0]` builder (`Steer 85` < 12 GB RAM)."""
    assert_dev_only(chrom)
    c_target = norm_chrom(chrom)
    L = seq_b.size
    bm = np.zeros(L, dtype=bool)
    with _open_text(umap_bed) as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t", 5)
            if len(parts) < 3 or norm_chrom(parts[0]) != c_target:
                continue
            if len(parts) >= 5 and parts[4].strip() not in ("1", "1.0", ""):
                continue
            st = max(0, int(parts[1]))
            en = min(L, int(parts[2]))
            if en > st:
                bm[st:en] = True
    bm &= (seq_b < 4)
    with _open_text(rmsk_txt) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 8)
            if len(parts) < 8 or norm_chrom(parts[5]) != c_target:
                continue
            st = max(0, int(parts[6]))
            en = min(L, int(parts[7]))
            if en > st:
                bm[st:en] = False
    with _open_text(trf_txt) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t", 4)
            if len(parts) < 4 or norm_chrom(parts[1]) != c_target:
                continue
            st = max(0, int(parts[2]))
            en = min(L, int(parts[3]))
            if en > st:
                bm[st:en] = False
    cs = np.concatenate([[0], np.cumsum(bm, dtype=np.int32)])
    w = np.zeros(L, dtype=bool)
    if L > 160:
        p_idx = np.arange(80, L - 80, dtype=np.int64)
        w[p_idx] = (cs[p_idx + 75] - cs[p_idx - 73]) == 148
    return w


def build_win148_masks(
    seq_b_by_c: dict[str, np.ndarray],
    umap_bed: str | Path,
    rmsk_txt: str | Path,
    trf_txt: str | Path,
) -> dict[str, np.ndarray]:
    """Build per-chrom boolean `win148_ok[p0]` where ALL 148 bases [p0-73 : p0+75] satisfy:
    umap k50 == 1.0, non-RepeatMasker, non-TRF, and A/C/G/T (zero N).
    """
    for c in seq_b_by_c:
        assert_dev_only(c)

    base_ok: dict[str, np.ndarray] = {c: np.zeros(arr.size, dtype=bool) for c, arr in seq_b_by_c.items()}

    # 1. Include umap k50 == 1.0 (BED cols 0, 1, 2; col 4 == "1")
    with _open_text(umap_bed) as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            c = norm_chrom(parts[0])
            if c not in base_ok:
                continue
            if len(parts) >= 5 and parts[4].strip() not in ("1", "1.0", ""):
                continue
            st = max(0, int(parts[1]))
            en = min(base_ok[c].size, int(parts[2]))
            if en > st:
                base_ok[c][st:en] = True

    # Intersect with A/C/G/T
    for c, arr in seq_b_by_c.items():
        base_ok[c] &= (arr < 4)

    # 2. Exclude RepeatMasker (UCSC rmsk cols 5, 6, 7)
    with _open_text(rmsk_txt) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t")
            if len(parts) < 8:
                continue
            c = norm_chrom(parts[5])
            if c not in base_ok:
                continue
            st = max(0, int(parts[6]))
            en = min(base_ok[c].size, int(parts[7]))
            if en > st:
                base_ok[c][st:en] = False

    # 3. Exclude TRF simple repeats (UCSC simpleRepeat cols 1, 2, 3)
    with _open_text(trf_txt) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            c = norm_chrom(parts[1])
            if c not in base_ok:
                continue
            st = max(0, int(parts[2]))
            en = min(base_ok[c].size, int(parts[3]))
            if en > st:
                base_ok[c][st:en] = False

    # Require ALL 148 bases in [p0-73 : p0+75] to be valid
    win148_ok: dict[str, np.ndarray] = {}
    for c, bm in base_ok.items():
        L = bm.size
        cs = np.concatenate([[0], np.cumsum(bm, dtype=np.int32)])
        w = np.zeros(L, dtype=bool)
        if L > 160:
            p_idx = np.arange(80, L - 80, dtype=np.int64)
            w[p_idx] = (cs[p_idx + 75] - cs[p_idx - 73]) == 148
        win148_ok[c] = w
    return win148_ok


def extract_oriented_148(
    seq_b: np.ndarray,
    anchors_p0: np.ndarray,
    strands: np.ndarray,
) -> np.ndarray:
    """Extract strand-oriented 148-bp slices (N, 148) with [5'-R, C1, C2, 3'-A/G] at [72:76].

    anchors_p0: 0-based '+'-strand coordinate of left C (on '+') or left G (on '-').
    strands: 0 for '+' (ACCA/GCCA/ACCG), 1 for '-' (TGGT/TGGC/CGGT).
    """
    if anchors_p0.size == 0:
        return np.empty((0, 148), dtype=np.uint8)
    idx = anchors_p0[:, None] + WIN_OFFS_148[None, :]
    wins = seq_b[idx].copy()
    is_neg = (strands == 1)
    if np.any(is_neg):
        wins[is_neg] = RC_LUT[wins[is_neg, ::-1]]
    return wins


def assert_oriented_motifs(wins: np.ndarray, motifs: np.ndarray) -> None:
    """Hard invariant asserting slice positions [72:76] match pyrimidine-strand motif."""
    if wins.shape[0] == 0:
        return
    center4 = wins[:, 72:76]
    for m_id, target in MOTIF_4MER_CODE.items():
        sel = (motifs == m_id)
        if np.any(sel):
            ok = np.all(center4[sel] == target[None, :], axis=1)
            if not np.all(ok):
                bad = int(np.sum(~ok))
                raise AssertionError(
                    f"Strand/motif orientation mismatch for {MOTIF_NAMES[m_id]}: {bad} bad windows"
                )


def build_chrom_motif_index(
    seq_b: np.ndarray,
    win148_ok: np.ndarray,
) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Index all `win148_ok` anchors p0 carrying ACCA/TGGT (0), GCCA/TGGC (1), ACCG/CGGT (2).

    Returns `{motif_id: (sorted_positions_int64, strands_uint8)}` where strand 0='+', 1='-'.
    """
    L = seq_b.size
    valid_p = np.nonzero(win148_ok)[0]
    valid_p = valid_p[(valid_p >= 80) & (valid_p < L - 80)]
    if valid_p.size == 0:
        return {m: (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.uint8)) for m in MOTIF_NAMES}

    b_m1 = seq_b[valid_p - 1]
    b_0 = seq_b[valid_p]
    b_p1 = seq_b[valid_p + 1]
    b_p2 = seq_b[valid_p + 2]

    out: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    # Motif 0: ACCA (+) = 0,1,1,0 | TGGT (-) = 3,2,2,3
    p_acca_pos = (b_m1 == 0) & (b_0 == 1) & (b_p1 == 1) & (b_p2 == 0)
    p_acca_neg = (b_m1 == 3) & (b_0 == 2) & (b_p1 == 2) & (b_p2 == 3)
    m_acca = p_acca_pos | p_acca_neg
    out[MOTIF_ACCA] = (valid_p[m_acca], np.where(p_acca_neg[m_acca], 1, 0).astype(np.uint8))

    # Motif 1: GCCA (+) = 2,1,1,0 | TGGC (-) = 3,2,2,1
    p_gcca_pos = (b_m1 == 2) & (b_0 == 1) & (b_p1 == 1) & (b_p2 == 0)
    p_gcca_neg = (b_m1 == 3) & (b_0 == 2) & (b_p1 == 2) & (b_p2 == 1)
    m_gcca = p_gcca_pos | p_gcca_neg
    out[MOTIF_GCCA] = (valid_p[m_gcca], np.where(p_gcca_neg[m_gcca], 1, 0).astype(np.uint8))

    # Motif 2: ACCG (+) = 0,1,1,2 | CGGT (-) = 1,2,2,3
    p_accg_pos = (b_m1 == 0) & (b_0 == 1) & (b_p1 == 1) & (b_p2 == 2)
    p_accg_neg = (b_m1 == 1) & (b_0 == 2) & (b_p1 == 2) & (b_p2 == 3)
    m_accg = p_accg_pos | p_accg_neg
    out[MOTIF_ACCG] = (valid_p[m_accg], np.where(p_accg_neg[m_accg], 1, 0).astype(np.uint8))

    return out


def sample_local_twins(
    ev_pos: np.ndarray,
    ev_strands: np.ndarray,
    idx_pos: np.ndarray,
    idx_strands: np.ndarray,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 1500,
    same_strand_only: bool = False,
    seed: int = 42,
) -> tuple[list[np.ndarray], list[np.ndarray], np.ndarray]:
    """Sample up to `k_twins` local 4-mer matched twins in `±[d_min, d_max]` without replacement."""
    rng = np.random.default_rng(seed)
    n = ev_pos.size
    if n == 0 or idx_pos.size == 0:
        return (
            [np.empty(0, dtype=np.int64) for _ in range(n)],
            [np.empty(0, dtype=np.uint8) for _ in range(n)],
            np.zeros(n, dtype=np.int32),
        )

    # Vectorized searchsorted bounds for left & right bands
    l_lo = np.searchsorted(idx_pos, ev_pos - d_max, side="left")
    l_hi = np.searchsorted(idx_pos, ev_pos - d_min, side="right")
    r_lo = np.searchsorted(idx_pos, ev_pos + d_min, side="left")
    r_hi = np.searchsorted(idx_pos, ev_pos + d_max, side="right")

    tw_pos_out: list[np.ndarray] = []
    tw_str_out: list[np.ndarray] = []
    keff = np.zeros(n, dtype=np.int32)

    for i in range(n):
        c_p = np.concatenate([idx_pos[l_lo[i]:l_hi[i]], idx_pos[r_lo[i]:r_hi[i]]])
        c_s = np.concatenate([idx_strands[l_lo[i]:l_hi[i]], idx_strands[r_lo[i]:r_hi[i]]])
        if same_strand_only and c_p.size:
            keep = (c_s == ev_strands[i])
            c_p = c_p[keep]
            c_s = c_s[keep]
        if c_p.size > k_twins:
            sel = rng.choice(c_p.size, size=k_twins, replace=False)
            c_p = c_p[sel]
            c_s = c_s[sel]
        tw_pos_out.append(c_p)
        tw_str_out.append(c_s)
        keff[i] = int(c_p.size)

    return tw_pos_out, tw_str_out, keff


def project_events_with_twins(
    seq_b_by_c: dict[str, np.ndarray],
    motif_idx_by_c: dict[str, dict[int, tuple[np.ndarray, np.ndarray]]],
    chroms_arr: np.ndarray,
    chrom_names: list[str],
    p0_arr: np.ndarray,
    strand_arr: np.ndarray,
    motif_arr: np.ndarray,
    mask_radius: int = 6,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 1500,
    same_strand_only: bool = False,
    seed: int = 42,
    verify_orient: bool = True,
    batch_size: int = 8192,
) -> dict[str, np.ndarray]:
    """Compute strand-oriented twin-subtracted masked-GLS projections across all 63 freqs.

    Uses frozen `weft_phase.dsp.build_masked_gls_matrix` + `proj_gls_batch` with exact
    conjugation convention matching `weft_phase/analysis.py` (`tmpl["w12"].conj()`).
    """
    n_tot = p0_arr.size
    F = ALL_FREQS.size
    tmpls = load_mouse_templates()
    if mask_radius not in tmpls:
        raise ValueError(f"Unsupported mask_radius={mask_radius}; expected {sorted(tmpls.keys())}")
    tmpl = tmpls[mask_radius]
    P_m = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=float(mask_radius), taper="dpss")
    w_conj_list = [tmpl["w12"].conj(), tmpl["w_ww"].conj()]

    d_r12 = np.full((n_tot, F), np.nan, dtype=np.complex128)
    d_ww = np.full((n_tot, F), np.nan, dtype=np.complex128)
    z_ev_r12 = np.full((n_tot, F), np.nan, dtype=np.complex128)
    z_ev_ww = np.full((n_tot, F), np.nan, dtype=np.complex128)
    keff_all = np.zeros(n_tot, dtype=np.int32)
    raw_keff_all = np.zeros(n_tot, dtype=np.int32)

    for ci, cname in enumerate(chrom_names):
        assert_dev_only(cname)
        c_mask = (chroms_arr == ci)
        if not np.any(c_mask):
            continue
        seq_b = seq_b_by_c[cname]
        m_idx_c = motif_idx_by_c[cname]

        for m_id in sorted(np.unique(motif_arr[c_mask]).tolist()):
            sub_idx = np.nonzero(c_mask & (motif_arr == m_id))[0]
            sub_p0 = p0_arr[sub_idx]
            sub_str = strand_arr[sub_idx]
            idx_p, idx_s = m_idx_c[m_id]

            tw_p_list, tw_s_list, ke = sample_local_twins(
                sub_p0, sub_str, idx_p, idx_s,
                k_twins=k_twins, d_min=d_min, d_max=d_max,
                same_strand_only=same_strand_only,
                seed=seed + ci * 100 + m_id,
            )
            raw_keff_all[sub_idx] = ke
            matched_local = np.nonzero(ke >= 1)[0]
            if matched_local.size == 0:
                continue

            for st in range(0, matched_local.size, batch_size):
                blk = matched_local[st : st + batch_size]
                g_idx = sub_idx[blk]
                bp0 = sub_p0[blk]
                bstr = sub_str[blk]

                w_ev = extract_oriented_148(seq_b, bp0, bstr)
                if verify_orient:
                    assert_oriented_motifs(w_ev, np.full(bp0.size, m_id, dtype=np.uint8))
                ze_r12, ze_ww = proj_gls_batch(w_ev, P_m, w_conj_list)

                # Flatten unique (twin_pos, twin_strand) for fast batched projection
                lens = np.array([tw_p_list[j].size for j in blk], dtype=np.int64)
                flat_p = np.concatenate([tw_p_list[j] for j in blk])
                flat_s = np.concatenate([tw_s_list[j] for j in blk])
                # Encode unique key = (pos << 1) | strand
                keys = (flat_p << 1) | flat_s.astype(np.int64)
                u_keys, inv = np.unique(keys, return_inverse=True)
                u_p = u_keys >> 1
                u_s = (u_keys & 1).astype(np.uint8)

                w_tw = extract_oriented_148(seq_b, u_p, u_s)
                if verify_orient:
                    assert_oriented_motifs(w_tw, np.full(u_p.size, m_id, dtype=np.uint8))
                zt_u_r12, zt_u_ww = proj_gls_batch(w_tw, P_m, w_conj_list)

                ends = np.cumsum(lens)
                starts = np.empty_like(ends)
                starts[0] = 0
                starts[1:] = ends[:-1]

                zt_r12_flat = zt_u_r12[inv]
                csum = np.zeros((flat_p.size + 1, F), dtype=np.complex128)
                np.cumsum(zt_r12_flat, axis=0, out=csum[1:])
                zc_r12 = (csum[ends] - csum[starts]) / lens[:, None]

                zt_ww_flat = zt_u_ww[inv]
                csum[:] = 0.0
                np.cumsum(zt_ww_flat, axis=0, out=csum[1:])
                zc_ww = (csum[ends] - csum[starts]) / lens[:, None]

                z_ev_r12[g_idx] = ze_r12
                z_ev_ww[g_idx] = ze_ww
                d_r12[g_idx] = ze_r12 - zc_r12
                d_ww[g_idx] = ze_ww - zc_ww
                keff_all[g_idx] = lens.astype(np.int32)

    kept = keff_all >= 1
    return {
        "d_r12": d_r12,
        "d_ww": d_ww,
        "z_ev_r12": z_ev_r12,
        "z_ev_ww": z_ev_ww,
        "k_eff": keff_all,
        "raw_k_eff": raw_keff_all,
        "kept": kept,
    }


def compute_raw_comp4(wins_148: np.ndarray) -> np.ndarray:
    """Raw unstandardized 4-feature window composition (`GC_frac`, `G_count`, `A_count`, `distinct_3mer_count`).

    Saved raw so CV folds standardize and cube strictly inside each training fold (`Steer 90`).
    """
    n = wins_148.shape[0]
    if n == 0:
        return np.empty((0, 4), dtype=np.float64)
    gc_frac = np.mean((wins_148 == 1) | (wins_148 == 2), axis=1).astype(np.float64)
    g_cnt = np.sum(wins_148 == 2, axis=1).astype(np.float64)
    a_cnt = np.sum(wins_148 == 0, axis=1).astype(np.float64)
    b0, b1, b2 = wins_148[:, :-2], wins_148[:, 1:-1], wins_148[:, 2:]
    valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
    k3 = (b0.astype(np.int32) << 4) | (b1.astype(np.int32) << 2) | b2.astype(np.int32)
    distinct3 = np.zeros(n, dtype=np.float64)
    for st in range(0, n, 16384):
        en = min(st + 16384, n)
        kb = k3[st:en]
        vb = valid[st:en]
        seen = np.zeros((en - st, 64), dtype=bool)
        for j in range(kb.shape[1]):
            vj = vb[:, j]
            if np.any(vj):
                seen[np.nonzero(vj)[0], kb[vj, j]] = True
        distinct3[st:en] = seen.sum(axis=1)
    return np.column_stack([gc_frac, g_cnt, a_cnt, distinct3])


def compute_composition_features(wins_148: np.ndarray) -> np.ndarray:
    """Compute standardized 12-feature cubic window composition baseline (`META_PLAN.md` 3.7 Rule 7)."""
    base = compute_raw_comp4(wins_148)
    if base.shape[0] == 0:
        return np.empty((0, 12), dtype=np.float64)
    mu = base.mean(axis=0, keepdims=True)
    sd = np.where(base.std(axis=0, keepdims=True) > 1e-12, base.std(axis=0, keepdims=True), 1.0)
    z = (base - mu) / sd
    return np.hstack([z, z ** 2, z ** 3])


def compute_simple_dinuc_periodicity(wins_148: np.ndarray) -> np.ndarray:
    """Trivial unmasked 10.3-bp WW/SS simple dinucleotide Fourier projection (2 real cols: Re, Im)."""
    n = wins_148.shape[0]
    if n == 0:
        return np.empty((0, 2), dtype=np.float64)
    b0, b1 = wins_148[:, :-1], wins_148[:, 1:]
    is_ww = ((b0 == 0) | (b0 == 3)) & ((b1 == 0) | (b1 == 3))
    is_ss = ((b0 == 1) | (b0 == 2)) & ((b1 == 1) | (b1 == 2))
    sig = is_ss.astype(np.float64) - is_ww.astype(np.float64)
    sig -= sig.mean(axis=1, keepdims=True)
    basis = np.exp(-2j * np.pi * F0 * T_STEP_147_HALF)
    z = sig @ basis
    return np.column_stack([z.real, z.imag])


def build_covariate_design(
    sixmer_id: np.ndarray,
    tx_strand: np.ndarray,
    comp12: np.ndarray,
    cohort_id: np.ndarray | None = None,
) -> np.ndarray:
    """Outcome-blind covariate design matrix (intercept + 6-mer + tx_strand + comp12 + optional cohort)."""
    n = sixmer_id.size
    cols: list[np.ndarray] = [np.ones((n, 1), dtype=np.float64)]
    u6 = np.unique(sixmer_id)
    if u6.size > 1:
        oh6 = np.zeros((n, u6.size - 1), dtype=np.float64)
        for j, val in enumerate(u6[1:]):
            oh6[sixmer_id == val, j] = 1.0
        cols.append(oh6)
    utx = np.unique(tx_strand)
    if utx.size > 1:
        oht = np.zeros((n, utx.size - 1), dtype=np.float64)
        for j, val in enumerate(utx[1:]):
            oht[tx_strand == val, j] = 1.0
        cols.append(oht)
    if cohort_id is not None:
        uc = np.unique(cohort_id)
        if uc.size > 1:
            ohc = np.zeros((n, uc.size - 1), dtype=np.float64)
            for j, val in enumerate(uc[1:]):
                ohc[cohort_id == val, j] = 1.0
            cols.append(ohc)
    cols.append(comp12)
    return np.hstack(cols)


def residualize_matrix(X_target: np.ndarray, X_cov: np.ndarray) -> np.ndarray:
    """Outcome-blind OLS residualization of columns of `X_target` on `X_cov`."""
    beta, *_ = np.linalg.lstsq(X_cov, X_target, rcond=None)
    return X_target - X_cov @ beta


def residualize_within_strata(
    X_target: np.ndarray,
    X_cov: np.ndarray,
    donor_id: np.ndarray,
    motif_id: np.ndarray,
) -> np.ndarray:
    """Exact Frisch-Waugh-Lovell within-`(donor, motif)` nuisance residualization (`Steer 90`).

    Demeans BOTH `X_target` and `X_cov` within `(donor, motif)` strata before OLS so
    orthogonality holds identically after stratum demeaning inside `mh_twoway_hotelling`.
    """
    s_key = donor_id.astype(np.int64) * 10 + motif_id.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    cnt_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)[:, None]

    def _demean(mat: np.ndarray) -> np.ndarray:
        sums = np.zeros((u_s.size, mat.shape[1]), dtype=np.float64)
        np.add.at(sums, s_inv, mat)
        return mat - (sums / cnt_s)[s_inv]

    Xt_c = _demean(np.asarray(X_target, dtype=np.float64))
    Xc_c = _demean(np.asarray(X_cov, dtype=np.float64))
    beta, *_ = np.linalg.lstsq(Xc_c, Xt_c, rcond=None)
    return Xt_c - Xc_c @ beta


def project_events_dense_single_chrom(
    seq_b: np.ndarray,
    motif_idx_c: dict[int, tuple[np.ndarray, np.ndarray]],
    p0_c: np.ndarray,
    strand_c: np.ndarray,
    motif_c: np.ndarray,
    P_dense: np.ndarray,
    w_conj: np.ndarray,
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 1500,
    seed: int = 42,
    batch_size: int = 1024,
    tw_chunk_size: int = 4096,
) -> tuple[np.ndarray, np.ndarray]:
    """Twin-subtracted projection across dense continuous `DENSE_FREQS` for one chromosome (`Steer 88`).

    Uses bounded `batch_size` and `tw_chunk_size` so `proj_gls_batch` never materializes a
    multi-GB `(N_tw, 16, 181)` tensor (`Steer 85` <12 GB RSS compliance).
    """
    n = p0_c.size
    F = P_dense.shape[1]
    out = np.full((n, F), np.nan, dtype=np.complex128)
    ke_all = np.zeros(n, dtype=np.int32)
    for m_id in sorted(np.unique(motif_c).tolist()):
        sub_idx = np.nonzero(motif_c == m_id)[0]
        ip, is_ = motif_idx_c[m_id]
        tw_p, tw_s, ke = sample_local_twins(
            p0_c[sub_idx], strand_c[sub_idx], ip, is_,
            k_twins=k_twins, d_min=d_min, d_max=d_max, seed=seed + m_id,
        )
        ke_all[sub_idx] = ke
        matched = np.nonzero(ke >= 1)[0]
        for st in range(0, matched.size, batch_size):
            blk = matched[st : st + batch_size]
            g_idx = sub_idx[blk]
            w_ev = extract_oriented_148(seq_b, p0_c[g_idx], strand_c[g_idx])
            assert_oriented_motifs(w_ev, np.full(g_idx.size, m_id, dtype=np.uint8))
            ze = proj_gls_batch(w_ev, P_dense, [w_conj])[0]
            lens = np.array([tw_p[j].size for j in blk], dtype=np.int64)
            fp = np.concatenate([tw_p[j] for j in blk])
            fs = np.concatenate([tw_s[j] for j in blk])
            keys = (fp << 1) | fs.astype(np.int64)
            uk, inv = np.unique(keys, return_inverse=True)
            zt_u = np.empty((uk.size, F), dtype=np.complex128)
            for ts in range(0, uk.size, tw_chunk_size):
                te = min(ts + tw_chunk_size, uk.size)
                w_tw = extract_oriented_148(seq_b, uk[ts:te] >> 1, (uk[ts:te] & 1).astype(np.uint8))
                assert_oriented_motifs(w_tw, np.full(te - ts, m_id, dtype=np.uint8))
                zt_u[ts:te] = proj_gls_batch(w_tw, P_dense, [w_conj])[0]
            ends = np.cumsum(lens)
            starts = np.empty_like(ends)
            starts[0] = 0
            starts[1:] = ends[:-1]
            csum = np.zeros((fp.size + 1, F), dtype=np.complex128)
            np.cumsum(zt_u[inv], axis=0, out=csum[1:])
            out[g_idx] = ze - (csum[ends] - csum[starts]) / lens[:, None]
    return out, ke_all


def _prep_strata(donor_id: np.ndarray, motif_id: np.ndarray, y: np.ndarray) -> dict:
    """Encode `(donor, motif)` strata, filtering single-outcome strata cleanly."""
    s_key = donor_id.astype(np.int64) * 10 + motif_id.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=y.astype(np.float64), minlength=u_s.size)
    n1_s = n_s - n2_s
    info_s = (n1_s > 0.0) & (n2_s > 0.0)
    keep_ev = info_s[s_inv]
    return {
        "n_strata_total": int(u_s.size),
        "n_strata_kept": int(np.sum(info_s)),
        "keep_ev": keep_ev,
        "w_s_all": np.where(n_s > 0.0, (n1_s * n2_s) / np.maximum(n_s, 1.0), 0.0),
    }


def _compute_donor_cap_weights(donor_id: np.ndarray, motif_id: np.ndarray, y: np.ndarray, cap_frac: float | None) -> np.ndarray:
    """Compute per-event weight multiplier enforcing optional cap on any donor's share of sum(w_s)."""
    n = y.size
    if cap_frac is None:
        return np.ones(n, dtype=np.float64)
    if cap_frac * np.unique(donor_id).size <= 1.0:
        raise ValueError(f"donor_weight_cap={cap_frac} infeasible for {np.unique(donor_id).size} donors")
    s_key = donor_id.astype(np.int64) * 10 + motif_id.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = np.bincount(s_inv, minlength=u_s.size).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=y.astype(np.float64), minlength=u_s.size)
    n1_s = n_s - n2_s
    w_s = np.where(n_s > 0.0, (n1_s * n2_s) / np.maximum(n_s, 1.0), 0.0)
    s_donor = u_s // 10
    u_d, d_inv_s = np.unique(s_donor, return_inverse=True)
    w_d = np.bincount(d_inv_s, weights=w_s, minlength=u_d.size)
    # Fixed-point iterative cap so capped donors are exactly cap_frac of post-cap total weight
    scale_d = np.ones(u_d.size, dtype=np.float64)
    for _ in range(25):
        eff = w_d * scale_d
        tot = float(np.sum(eff))
        if tot <= 0.0:
            break
        cap_val = cap_frac * tot
        over = eff > cap_val
        if not np.any(over):
            break
        scale_d[over] = cap_val / w_d[over]
    d_map = {int(d): float(sc) for d, sc in zip(u_d.tolist(), scale_d.tolist())}
    return np.array([d_map[int(d)] for d in donor_id.tolist()], dtype=np.float64)


def _cgm_cov_2d(u_res: np.ndarray, g_inv: np.ndarray, b_inv: np.ndarray, gb_inv: np.ndarray, n_g: int, n_b: int, n_gb: int) -> tuple[np.ndarray, bool]:
    """Cameron-Gelbach-Miller two-way cluster-robust covariance for 2D score residuals."""
    def _sum_outer(idx: np.ndarray, m: int) -> np.ndarray:
        s0 = np.bincount(idx, weights=u_res[:, 0], minlength=m)
        s1 = np.bincount(idx, weights=u_res[:, 1], minlength=m)
        return np.array([
            [float(np.dot(s0, s0)), float(np.dot(s0, s1))],
            [float(np.dot(s0, s1)), float(np.dot(s1, s1))],
        ], dtype=np.float64)

    V = _sum_outer(g_inv, n_g) + _sum_outer(b_inv, n_b) - _sum_outer(gb_inv, n_gb)
    V = 0.5 * (V + V.T)
    eigvals, eigvecs = np.linalg.eigh(V)
    pd_fixed = False
    if np.min(eigvals) <= 1e-12 * max(float(np.max(eigvals)), 1.0):
        # Standard CGM finite-sample PSD projection (Cameron, Gelbach & Miller 2011)
        eigvals = np.maximum(eigvals, 1e-10 * max(float(np.max(eigvals)), 1.0))
        V = (eigvecs * eigvals) @ eigvecs.T
        pd_fixed = True
    return V, pd_fixed


def mh_twoway_hotelling(
    x2: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    motif_id: np.ndarray,
    block_id: np.ndarray,
    donor_weight_cap: float | None = None,
    n_perm: int = 1000,
    perm_mode: str = "within_stratum",
    seed: int = 42,
) -> dict:
    """Exact Mantel-Haenszel 2-component score test with CGM two-way (donor + 10 kb block) covariance.

    `perm_mode`:
      - "within_stratum": permutes binary outcome Y strictly within each (donor, motif) stratum.
      - "within_donor_motif_block": permutes Y labels at the (donor, motif, block) cluster level
        inside each (donor, motif) stratum by rotating block-level Y assignments (sensitivity).
    """
    y_f = y.astype(np.float64)
    st = _prep_strata(donor_id, motif_id, y_f)
    keep = st["keep_ev"]
    if int(np.sum(keep)) < 10:
        return {"ok": False, "n_events_informative": int(np.sum(keep))}

    xk = x2[keep]
    yk = y_f[keep]
    dk = donor_id[keep]
    mk = motif_id[keep]
    bk = block_id[keep]

    ev_scale = _compute_donor_cap_weights(dk, mk, yk, donor_weight_cap)

    s_key = dk.astype(np.int64) * 10 + mk.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = u_s.size
    cnt_s = np.bincount(s_inv, minlength=n_s).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=yk, minlength=n_s)
    n1_s = cnt_s - n2_s
    ybar_s = n2_s / cnt_s
    w_s = (n1_s * n2_s) / cnt_s

    # Stratum-level weighted scale
    s_scale = np.bincount(s_inv, weights=ev_scale, minlength=n_s) / cnt_s
    sum_w = float(np.sum(w_s * s_scale))

    xsum0 = np.bincount(s_inv, weights=xk[:, 0], minlength=n_s)
    xsum1 = np.bincount(s_inv, weights=xk[:, 1], minlength=n_s)
    xbar = np.column_stack([xsum0 / cnt_s, xsum1 / cnt_s])
    xc = xk - xbar[s_inv]

    # Pre-index CGM groups
    u_g, g_inv = np.unique(dk, return_inverse=True)
    u_b, b_inv = np.unique(bk, return_inverse=True)
    gb_key = g_inv.astype(np.int64) * (u_b.size + 1) + b_inv.astype(np.int64)
    u_gb, gb_inv = np.unique(gb_key, return_inverse=True)
    n_g, n_b, n_gb = u_g.size, u_b.size, u_gb.size

    def _eval_stat(y_vec: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, bool]:
        u_res = ((y_vec - ybar_s[s_inv]) * ev_scale)[:, None] * xc
        U = u_res.sum(axis=0)
        V, pd_fix = _cgm_cov_2d(u_res, g_inv, b_inv, gb_inv, n_g, n_b, n_gb)
        t2 = float(U @ np.linalg.solve(V, U))
        return U, V, t2, pd_fix

    U_obs, V_obs, t2_obs, pd_fix_obs = _eval_stat(yk)
    delta_hat = U_obs / sum_w
    amp = float(np.linalg.norm(delta_hat))
    phi_deg = wrap_deg(float(np.degrees(np.arctan2(delta_hat[1], delta_hat[0]))))
    p_asymp = float(stats.chi2.sf(t2_obs, df=2))

    # Fast exact within-(donor, motif) permutation test recomputing full CGM Sigma_U
    p_perm = None
    perm_t2_ge = 0
    perm_pd_fixed = 0
    if n_perm > 0:
        rng = np.random.default_rng(seed)
        stratum_rows = [np.nonzero(s_inv == j)[0] for j in range(n_s)]
        if perm_mode == "within_donor_motif_block":
            # Exact block-level permutation strictly within equal-size block buckets
            # (or sign-flip of block-centered residual if sizes vary). For general
            # unequal block sizes, we apply a Wild-Rademacher cluster flip on the
            # (donor, motif, block) score sums centered at zero under the null,
            # preserving arbitrary within-block correlation without distorting block lengths.
            sb_groups = []
            for j, rows in enumerate(stratum_rows):
                ub_j, inv_j = np.unique(b_inv[rows], return_inverse=True)
                sb_groups.append((rows, ub_j.size, [np.nonzero(inv_j == k)[0] for k in range(ub_j.size)]))
        perm_ge = 0
        # Build sparse group sum operators for ultra-fast CGM across perms
        ev_idx = np.arange(yk.size)
        G_mat = sparse.csr_matrix((np.ones(yk.size), (g_inv, ev_idx)), shape=(n_g, yk.size))
        B_mat = sparse.csr_matrix((np.ones(yk.size), (b_inv, ev_idx)), shape=(n_b, yk.size))
        GB_mat = sparse.csr_matrix((np.ones(yk.size), (gb_inv, ev_idx)), shape=(n_gb, yk.size))
        xc0 = xc[:, 0] * ev_scale
        xc1 = xc[:, 1] * ev_scale
        yb_ev = ybar_s[s_inv]

        for _ in range(n_perm):
            if perm_mode == "within_stratum":
                yp = yk.copy()
                for rows in stratum_rows:
                    yp[rows] = rng.permutation(yp[rows])
                r = yp - yb_ev
            elif perm_mode == "within_donor_motif_block":
                # Cluster-level Rademacher sign-flip on (stratum, block) score residuals:
                # preserves exact unequal-size block correlation structure under H0.
                r = yk - yb_ev
                for rows, nb_j, blks in sb_groups:
                    signs = rng.choice([-1.0, 1.0], size=nb_j)
                    for k, loc in enumerate(blks):
                        r[rows[loc]] *= signs[k]
            else:
                raise ValueError(f"Unknown perm_mode={perm_mode}")
            u0 = r * xc0
            u1 = r * xc1
            U0 = float(u0.sum())
            U1 = float(u1.sum())
            U_p = np.array([U0, U1], dtype=np.float64)

            g0, g1 = G_mat @ u0, G_mat @ u1
            b0, b1 = B_mat @ u0, B_mat @ u1
            gb0, gb1 = GB_mat @ u0, GB_mat @ u1
            v00 = float(g0 @ g0 + b0 @ b0 - gb0 @ gb0)
            v01 = float(g0 @ g1 + b0 @ b1 - gb0 @ gb1)
            v11 = float(g1 @ g1 + b1 @ b1 - gb1 @ gb1)
            Vp = np.array([[v00, v01], [v01, v11]], dtype=np.float64)
            ev, evec = np.linalg.eigh(Vp)
            mx = max(float(ev[1]), 1.0)
            if ev[0] <= 1e-12 * mx:
                ev = np.maximum(ev, 1e-10 * mx)
                Vp = (evec * ev) @ evec.T
                perm_pd_fixed += 1
            t2_p = float(U_p @ np.linalg.solve(Vp, U_p))
            if t2_p >= t2_obs - 1e-12:
                perm_ge += 1
        perm_t2_ge = int(perm_ge)
        p_perm = float((perm_ge + 1) / (n_perm + 1))

    # Informational weight retention
    kish_d_raw = float((np.bincount(g_inv).sum() ** 2) / np.sum(np.bincount(g_inv) ** 2))
    s_d_inv = np.searchsorted(u_g, u_s // 10)
    w_by_d = np.bincount(s_d_inv, weights=w_s * s_scale, minlength=n_g)
    kish_d_weight = float((w_by_d.sum() ** 2) / np.sum(w_by_d ** 2))

    return {
        "ok": True,
        "n_events_total": int(y.size),
        "n_events_informative": int(yk.size),
        "n_strata_total": st["n_strata_total"],
        "n_strata_kept": st["n_strata_kept"],
        "n_donors": int(n_g),
        "n_blocks": int(n_b),
        "kish_donors_count": round(kish_d_raw, 2),
        "kish_donors_weight": round(kish_d_weight, 2),
        "max_donor_weight_frac": round(float(np.max(w_by_d) / np.sum(w_by_d)), 4),
        "sum_w": round(sum_w, 2),
        "U": [round(float(U_obs[0]), 4), round(float(U_obs[1]), 4)],
        "delta_hat": [round(float(delta_hat[0]), 6), round(float(delta_hat[1]), 6)],
        "amp": round(amp, 6),
        "phi_deg": round(phi_deg, 2),
        "sigma_U": [[round(float(V_obs[0, 0]), 4), round(float(V_obs[0, 1]), 4)],
                    [round(float(V_obs[1, 0]), 4), round(float(V_obs[1, 1]), 4)]],
        "t2_obs": round(t2_obs, 4),
        "p_asymp_chi2_2df": p_asymp,
        "p_perm": p_perm,
        "perm_t2_ge": perm_t2_ge,
        "n_perm": int(n_perm),
        "perm_mode": perm_mode,
        "cgm_pd_fixed_obs": bool(pd_fix_obs),
        "cgm_pd_fixed_perm_count": int(perm_pd_fixed),
    }


def spectrum_63freq_contrast(
    d_spec: np.ndarray,
    y: np.ndarray,
    donor_id: np.ndarray,
    motif_id: np.ndarray,
    n_boot: int = 500,
    seed: int = 42,
) -> dict:
    """Precision-weighted 63-freq contrast spectrum Δ(f) and Pillar-1 R_nb / Δ_nb with donor-bootstrap CI."""
    y_f = y.astype(np.float64)
    st = _prep_strata(donor_id, motif_id, y_f)
    keep = st["keep_ev"]
    dk = donor_id[keep]
    mk = motif_id[keep]
    yk = y_f[keep]
    sp = d_spec[keep]

    s_key = dk.astype(np.int64) * 10 + mk.astype(np.int64)
    u_s, s_inv = np.unique(s_key, return_inverse=True)
    n_s = u_s.size
    cnt_s = np.bincount(s_inv, minlength=n_s).astype(np.float64)
    n2_s = np.bincount(s_inv, weights=yk, minlength=n_s)
    n1_s = cnt_s - n2_s
    ybar_s = n2_s / cnt_s
    w_s = (n1_s * n2_s) / cnt_s
    s_donor = u_s // 10

    # Stratum score contributions U_s(f) = sum_{i in s} (y_i - ybar_s) * d_i(f)
    # Note: y_i - ybar_s sums to 0 within stratum, so centering d_i is automatic!
    F = sp.shape[1]
    u_d, d_inv_s = np.unique(s_donor, return_inverse=True)
    n_d = u_d.size

    # Direct event residual weighted sums aggregated to donor
    ev_d = np.searchsorted(u_d, dk)
    res_y = yk - ybar_s[s_inv]
    u_dr = np.zeros((n_d, F), dtype=np.float64)
    u_di = np.zeros((n_d, F), dtype=np.float64)
    np.add.at(u_dr, ev_d, res_y[:, None] * sp.real)
    np.add.at(u_di, ev_d, res_y[:, None] * sp.imag)
    u_dc = u_dr + 1j * u_di
    w_d = np.bincount(d_inv_s, weights=w_s, minlength=n_d)

    delta_f = u_dc.sum(axis=0) / max(float(w_d.sum()), 1e-12)
    pwr = np.abs(delta_f) ** 2
    r_nb, d_nb = narrowband_metrics(pwr[:N_ON], pwr[N_ON:])
    phi_f0 = wrap_deg(float(np.degrees(np.arctan2(delta_f[F0_IDX].imag, delta_f[F0_IDX].real))))
    peak_on_idx = int(np.argmax(pwr[:N_ON]))
    peak_period_bp = float(1.0 / ALL_FREQS[peak_on_idx])

    # Donor-level bootstrap CIs
    rng = np.random.default_rng(seed)
    boot_rnb = np.empty(n_boot, dtype=np.float64)
    boot_dnb = np.empty(n_boot, dtype=np.float64)
    boot_phi = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        w_mult = rng.multinomial(n_d, np.full(n_d, 1.0 / n_d)).astype(np.float64)
        denom = float(w_mult @ w_d)
        df_b = (w_mult @ u_dc) / max(denom, 1e-12)
        pw_b = np.abs(df_b) ** 2
        boot_rnb[b], boot_dnb[b] = narrowband_metrics(pw_b[:N_ON], pw_b[N_ON:])
        boot_phi[b] = wrap_deg(float(np.degrees(np.arctan2(df_b[F0_IDX].imag, df_b[F0_IDX].real))))

    phi_ci, phi_se, phi_width = circular_phase_ci_deg(phi_f0, boot_phi)
    return {
        "r_nb": round(float(r_nb), 4),
        "r_nb_ci95": [round(float(np.percentile(boot_rnb, 2.5)), 4), round(float(np.percentile(boot_rnb, 97.5)), 4)],
        "delta_nb": float(d_nb),
        "delta_nb_ci95": [float(np.percentile(boot_dnb, 2.5)), float(np.percentile(boot_dnb, 97.5))],
        "amp_f0": round(float(np.abs(delta_f[F0_IDX])), 6),
        "phi_f0_deg": round(phi_f0, 2),
        "phi_f0_ci95": phi_ci,
        "phi_f0_se_deg": phi_se,
        "phi_f0_width_deg": phi_width,
        "peak_on_period_bp": round(peak_period_bp, 3),
        "freqs_inv_bp": [float(x) for x in ALL_FREQS],
        "power_63": [float(x) for x in pwr],
        "delta_real_63": [float(x) for x in delta_f.real],
        "delta_imag_63": [float(x) for x in delta_f.imag],
    }


def total_event_phasing_63freq(
    d_spec: np.ndarray,
    donor_id: np.ndarray,
) -> dict:
    """Positive control: ordinary total-event phasing (mean twin-subtracted d(f) across donors)."""
    u_d, d_inv = np.unique(donor_id, return_inverse=True)
    n_d = u_d.size
    F = d_spec.shape[1]
    cnt_d = np.bincount(d_inv, minlength=n_d).astype(np.float64)
    # Event-weighted mean
    mean_f = d_spec.mean(axis=0)
    pwr = np.abs(mean_f) ** 2
    r_nb, d_nb = narrowband_metrics(pwr[:N_ON], pwr[N_ON:])
    phi_f0 = wrap_deg(float(np.degrees(np.arctan2(mean_f[F0_IDX].imag, mean_f[F0_IDX].real))))
    # Donor Rademacher sign-flip p-value at F0
    s_dr = np.zeros((n_d, F), dtype=np.float64)
    s_di = np.zeros((n_d, F), dtype=np.float64)
    np.add.at(s_dr, d_inv, d_spec.real)
    np.add.at(s_di, d_inv, d_spec.imag)
    s_dc = s_dr + 1j * s_di
    rng = np.random.default_rng(123)
    obs_amp = float(np.abs(mean_f[F0_IDX]))
    ge = 0
    s_f0 = s_dc[:, F0_IDX]
    tot_n = float(d_spec.shape[0])
    for _ in range(1000):
        sgn = rng.choice([-1.0, 1.0], size=n_d)
        if abs((sgn @ s_f0) / tot_n) >= obs_amp - 1e-12:
            ge += 1
    return {
        "n_events": int(d_spec.shape[0]),
        "n_donors": int(n_d),
        "amp_f0": round(obs_amp, 6),
        "phi_f0_deg": round(phi_f0, 2),
        "r_nb": round(float(r_nb), 4),
        "delta_nb": float(d_nb),
        "p_rademacher_f0": float((ge + 1) / 1001.0),
        "power_63": [float(x) for x in pwr],
        "mean_real_63": [float(x) for x in mean_f.real],
        "mean_imag_63": [float(x) for x in mean_f.imag],
    }


def compute_spatial_acf(
    values: np.ndarray,
    chroms_arr: np.ndarray,
    pos_arr: np.ndarray,
    lags_bp: tuple[int, ...] = (40, 100, 200, 500, 1000, 2000, 5000),
    bin_half: int = 25,
) -> dict[str, dict]:
    """Empirical spatial autocorrelation across unique-coordinate events (no same-pos self-pairs)."""
    v = np.asarray(values, dtype=np.float64)
    mu = float(np.mean(v))
    sd = float(np.std(v))
    if sd <= 1e-12:
        return {str(l): {"n_pairs": 0, "r": 0.0} for l in lags_bp}
    vz = (v - mu) / sd

    out: dict[str, dict] = {}
    chrom_sorted = []
    for ci in np.unique(chroms_arr):
        idx = np.nonzero(chroms_arr == ci)[0]
        ord_i = np.argsort(pos_arr[idx])
        p_s = pos_arr[idx[ord_i]]
        v_s = vz[idx[ord_i]]
        chrom_sorted.append((p_s, v_s))

    for lag in lags_bp:
        lo_d = max(1, lag - bin_half)
        hi_d = lag + bin_half
        n_pairs = 0
        s_prod = 0.0
        s_x = 0.0
        s_y = 0.0
        s_x2 = 0.0
        s_y2 = 0.0
        for p_s, v_s in chrom_sorted:
            if p_s.size < 2:
                continue
            # Subsample evenly if ultra-dense (>50k) to keep runtime <2s
            if p_s.size > 50000:
                step = max(1, p_s.size // 50000)
                p_q, v_q = p_s[::step], v_s[::step]
            else:
                p_q, v_q = p_s, v_s
            l_idx = np.searchsorted(p_s, p_q + lo_d, side="left")
            r_idx = np.searchsorted(p_s, p_q + hi_d, side="right")
            cnts = r_idx - l_idx
            has = np.nonzero(cnts > 0)[0]
            if has.size == 0:
                continue
            # Prefix sum for O(N) vectorized lag aggregation
            cs_v = np.concatenate([[0.0], np.cumsum(v_s)])
            cs_v2 = np.concatenate([[0.0], np.cumsum(v_s * v_s)])
            li, ri = l_idx[has], r_idx[has]
            c_h = cnts[has].astype(np.float64)
            sy_h = cs_v[ri] - cs_v[li]
            sy2_h = cs_v2[ri] - cs_v2[li]
            vx_h = v_q[has]
            n_pairs += int(c_h.sum())
            s_prod += float(np.sum(vx_h * sy_h))
            s_x += float(np.sum(c_h * vx_h))
            s_y += float(np.sum(sy_h))
            s_x2 += float(np.sum(c_h * vx_h * vx_h))
            s_y2 += float(np.sum(sy2_h))
        if n_pairs >= 10:
            cov = s_prod / n_pairs - (s_x / n_pairs) * (s_y / n_pairs)
            vx = max(s_x2 / n_pairs - (s_x / n_pairs) ** 2, 1e-12)
            vy = max(s_y2 / n_pairs - (s_y / n_pairs) ** 2, 1e-12)
            r = float(cov / np.sqrt(vx * vy))
        else:
            r = float("nan")
        out[str(lag)] = {"n_pairs": int(n_pairs), "r": round(r, 5) if np.isfinite(r) else None}
    return out
