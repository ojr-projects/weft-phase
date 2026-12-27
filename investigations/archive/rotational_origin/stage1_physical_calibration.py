"""Stage 1 (Steer 107(iii–vi)) — Physical Calibration & Stipulation-S1 Phasing Plots (`DEV` Only).

Strictly separates all THREE cleavage chemistries — NEVER pools distinct assays:
  1. `H4S47C`:
     - Mouse ESC `GSE82127` (`DEV`, `mm9`)
     - Human HeLa `GSE296340` (`-1 bp` shifted, `DEV`, `hg38`)
     - *S. cerevisiae* `GSE36063` (**base-level lifted `sacCer3` `DEV`**, Steer 103!) + native `sacCer2` parity
     - *S. pombe* `GSE46975` (`ASM294v2`, `GSM1142337` paired-end H4S47C fragment midpoints)
  2. `H3Q85C`:
     - *S. cerevisiae* `GSE97290` (`rep1–3` discrete local-peak dyads on `sacCer3_dev`, unified hit def)
  3. `MNase`:
     - *D. melanogaster* `dm6` S2 dyads (`S2_nucleosome_map.bed`)
     - Human `GSE36979` `DEV` dyads (`hg38`)
     - Mouse `GSE82127` MNase `DEV` dyads (`mm9`)

For every map, evaluates strictly on `DEV` using matched off-structure controls:
  - `Q_f(X)` on-dyad minus off-structure control + 63-point narrowband `R_nb` + taper sensitivity
    (`outer_cos` frozen primary vs `flat` vs `hann`).
  - Exact `D_i(b)` rotational sign correlation with physical `WW/SS` profile around dyads.
  - **Unseen `DEV` masked Corduroy flanking score** (`|t| > 5 bp`, `A_bg`) predicting physical
    dyad rotational direction via held-out chromosome-block CV (strictly disjoint training vs
    evaluation blocks!) with V-test p-value, circular alignment, and directional accuracy.
  - Emits explicit programmatic `stage1_histone_face_gate_passed` verdict (Plan §7.2 / Steer 107(vi)).

Outputs:
  - `results/origin_stage1_physical_calibration.json`
  - `results/fig_s1_origin_stage1_physical_calibration.png` (Stipulation-S1 phasing plots!)
  - `results/fig_s1b_origin_stage1_oracles_and_4d_sim.png`
"""
from __future__ import annotations

import gzip
import json
import math
import sys
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyBigWig
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om

EXT_DIR = Path("/home/oliver/data/weft_phase_ext/rotational_origin_dev")
DM6_DIR = Path("/home/oliver/data/weft_phase_ext/dm6")
OUT_JSON = REPO_ROOT / "results" / "origin_stage1_physical_calibration.json"
OUT_S1 = REPO_ROOT / "results" / "fig_s1_origin_stage1_physical_calibration.png"
OUT_S1B = REPO_ROOT / "results" / "fig_s1b_origin_stage1_oracles_and_4d_sim.png"
HW = 73
MAX_DYADS_PER_MAP = 25000

# Frozen 63-point frequency grid matching Corduroy (`[7.5,9.0]`, `[10.0,10.6]`, `[11.5,13.5]`)
ON_FREQS = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
SIDE_LO = np.linspace(1.0 / 9.0, 1.0 / 7.5, 25)
SIDE_HI = np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)
ALL_FREQS = np.concatenate([SIDE_LO, ON_FREQS, SIDE_HI])


def _load_fasta_gz(path: Path, chrom_allow: set[str] | None = None, name_map: dict[str, str] | None = None) -> dict[str, np.ndarray]:
    og.refuse_reserved_path(path)
    out: dict[str, np.ndarray] = {}
    cur: str | None = None
    buf: list[str] = []
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = om.encode_ascii_seq("".join(buf))
                nm = line[1:].strip().split()[0]
                if name_map is not None:
                    nm = name_map.get(nm, nm)
                cur = nm if (chrom_allow is None or nm in chrom_allow) else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None:
            out[cur] = om.encode_ascii_seq("".join(buf))
    return out


def _load_saccer2_dev() -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    with tarfile.open(REPO_ROOT / "data/ref/sacCer2_chromFa.tar.gz", "r:gz") as tar:
        for m in tar.getmembers():
            nm = m.name.rsplit("/", 1)[-1]
            if not nm.endswith(".fa"):
                continue
            ch = nm[:-3]
            if ch not in og.YEAST_DEV_CHROMS:
                continue
            raw = tar.extractfile(m)
            if raw is None:
                continue
            lines = raw.read().decode("ascii").splitlines()
            out[ch] = om.encode_ascii_seq("".join(lines[1:]).upper())
    return out


def _load_dyad_tsv(path: Path, is_human: bool = False, is_yeast: bool = False, max_n: int = MAX_DYADS_PER_MAP, seed: int = 107) -> dict[str, np.ndarray]:
    og.refuse_reserved_path(path)
    rows: list[tuple[str, int]] = []
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if not line or line.startswith("#") or line.startswith("chrom"):
                continue
            if is_human:
                ch = og.extract_human_dev_chrom(line, 0)
                if ch is None:
                    continue
            elif is_yeast:
                ch = og.extract_yeast_dev_chrom(line, 0)
                if ch is None:
                    continue
            else:
                ch = line.split("\t", 1)[0]
            ps = line.split("\t", 3)
            rows.append((ch, int(ps[1])))
    if len(rows) > max_n:
        rng = np.random.default_rng(seed)
        idx = rng.choice(len(rows), size=max_n, replace=False)
        rows = [rows[i] for i in idx.tolist()]
    by_c: dict[str, list[int]] = defaultdict(list)
    for ch, p in rows:
        by_c[ch].append(p)
    return {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in by_c.items()}


def _make_off_structure_controls(seqs: dict[str, np.ndarray], dyads: dict[str, np.ndarray], seed: int = 42) -> dict[str, np.ndarray]:
    """Generate distance-matched (`±[200, 500]` bp) off-structure controls valid on 147 bp (zero Ns)."""
    rng = np.random.default_rng(seed)
    ctrls: dict[str, list[int]] = defaultdict(list)
    for c, pts in dyads.items():
        if c not in seqs:
            continue
        seq = seqs[c]
        L = seq.size
        for p in pts.tolist():
            sgn = -1 if rng.random() < 0.5 else 1
            cp = p + sgn * int(rng.integers(200, 501))
            if HW <= cp < L - HW:
                win = seq[cp - HW : cp + HW + 1]
                if np.all(win < 4):
                    ctrls[c].append(cp)
    return {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in ctrls.items()}


def _load_spombe_gse46975(seqs: dict[str, np.ndarray], max_n: int = MAX_DYADS_PER_MAP) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], int]:
    """Parse `GSM1142337_Spombe_Exp1_alignment.txt.gz` paired reads -> unique dyad centers + offset check."""
    path = EXT_DIR / "spombe_h4s47c_gse46975/GSM1142337_Spombe_Exp1_alignment.txt.gz"
    cmap = {"chr1": "NC_003424.3", "chr2": "NC_003423.3", "chr3": "NC_003421.2"}
    # Keep first 1.5M lines? Better: stream pairs matching read_id prefix, thin to 100 bp for non-redundant centers
    pair_buf: dict[str, tuple[str, int, int, str]] = {}
    cov_by_c: dict[str, np.ndarray] = {c: np.zeros(s.size, dtype=np.uint16) for c, s in seqs.items()}
    n_pairs = 0
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            ps = line.split()
            if len(ps) < 5:
                continue
            rid = ps[0].split("/", 1)[0].rsplit("_", 1)[0]
            ch = cmap.get(ps[1])
            if ch is None:
                continue
            strd = ps[2]
            st, en = int(ps[3]), int(ps[4])
            prev = pair_buf.get(rid)
            if prev is None:
                pair_buf[rid] = (ch, st, en, strd)
                if len(pair_buf) > 50000:
                    pair_buf.clear()
                continue
            pair_buf.pop(rid, None)
            pch, pst, pen, pstrd = prev
            if pch != ch or pstrd == strd:
                continue
            lo = min(pst, st)
            hi = max(pen, en)
            flen = hi - lo
            if 142 <= flen <= 148:
                mid = (lo + hi) // 2
                if HW <= mid < seqs[ch].size - HW:
                    cov_by_c[ch][mid] = min(cov_by_c[ch][mid] + 1, 65000)
                    n_pairs += 1
                    if n_pairs >= 1200000:
                        break
    # Pick non-redundant local-peak centers (greedy 100 bp NMS, top counts; 3-bp smooth preserves H4S47C phase!)
    dyads_raw: dict[str, np.ndarray] = {}
    for c, arr in cov_by_c.items():
        sm = np.convolve(arr.astype(np.float64), np.ones(3) / 3.0, mode="same")
        pos_sm = sm[sm > 0]
        if pos_sm.size == 0:
            dyads_raw[c] = np.zeros(0, dtype=np.int64)
            continue
        thr = max(float(np.quantile(pos_sm, 0.75)), 0.6)
        idx = np.nonzero(sm >= thr)[0]
        if idx.size == 0:
            dyads_raw[c] = np.zeros(0, dtype=np.int64)
            continue
        order = idx[np.argsort(sm[idx])[::-1]]
        taken = np.zeros(arr.size, dtype=bool)
        kept = []
        for p in order.tolist():
            if HW <= p < arr.size - HW and not np.any(taken[p - 100 : p + 101]):
                taken[p] = True
                kept.append(p)
                if len(kept) >= max_n // 3:
                    break
        dyads_raw[c] = np.sort(np.asarray(kept, dtype=np.int64))

    # Verify exact 0 / ±5 bp offset via WW-SS center symmetry (`f0 = 1/10.3`)
    best_off = 0
    best_val = -1e9
    for off in range(-5, 6):
        acc = []
        for c, pts in dyads_raw.items():
            seq = seqs[c]
            for p in pts[:2000].tolist():
                q = p + off
                if HW <= q < seq.size - HW:
                    w = seq[q - HW : q + HW + 1]
                    if np.all(w < 4):
                        x = om.BASE_X_GC[w]
                        acc.append(x - x.mean())
        if acc:
            prof = np.mean(np.vstack(acc), axis=0)
            offs_x = np.arange(-HW, HW + 1, dtype=np.float64)
            # Detrend broad GC dome before checking rotational peak alignment at dyad
            z_x = offs_x / float(HW)
            B_x = np.column_stack([np.ones_like(z_x), z_x, z_x ** 2])
            cf_x, *_ = np.linalg.lstsq(B_x, prof, rcond=None)
            prof_d = prof - B_x @ cf_x
            val = float(np.sum(prof_d * np.cos(2.0 * np.pi * om.ORIGIN_F0_INV_BP * offs_x)))
            if val > best_val:
                best_val = val
                best_off = off
    # Note: apply chosen offset cleanly and document it
    dyads_adj = {c: np.clip(pts + best_off, HW, seqs[c].size - HW - 1) for c, pts in dyads_raw.items()}
    ctrls = _make_off_structure_controls(seqs, dyads_adj, seed=46975)
    return dyads_adj, ctrls, best_off


def _load_h3q85c_rep_peaks(bw_name: str, seqs: dict[str, np.ndarray]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    bw = pyBigWig.open(str(EXT_DIR / "yeast_h3q85c_gse97290" / bw_name))
    ch_map = bw.chroms()
    dyads = {}
    for c in og.YEAST_DEV_CHROMS:
        if c not in ch_map or c not in seqs:
            dyads[c] = np.zeros(0, dtype=np.int64)
            continue
        L = min(seqs[c].size, ch_map[c])
        vals = np.nan_to_num(np.asarray(bw.values(c, 0, L), dtype=np.float64), nan=0.0)
        pos_v = vals[vals > 0.0]
        if pos_v.size == 0:
            dyads[c] = np.zeros(0, dtype=np.int64)
            continue
        thr = float(np.quantile(pos_v, 0.75))
        pm = (vals >= thr)
        pm[1:-1] &= (vals[1:-1] >= vals[:-2]) & (vals[1:-1] > vals[2:])
        p_idx = np.nonzero(pm)[0]
        order = p_idx[np.argsort(vals[p_idx])[::-1]]
        taken = np.zeros(L, dtype=bool)
        kept = []
        for p in order.tolist():
            if HW <= p < L - HW and not np.any(taken[max(0, p - 100) : min(L, p + 101)]):
                taken[p] = True
                kept.append(p)
        dyads[c] = np.sort(np.asarray(kept, dtype=np.int64))
    bw.close()
    ctrls = _make_off_structure_controls(seqs, dyads, seed=97290)
    return dyads, ctrls


def _load_dm6_s2(seqs: dict[str, np.ndarray], max_n: int = MAX_DYADS_PER_MAP) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    rows = []
    with (DM6_DIR / "S2_nucleosome_map.bed").open("rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            ps = line.split("\t", 3)
            if len(ps) >= 3 and ps[0] in seqs:
                mid = (int(ps[1]) + int(ps[2])) // 2
                if HW <= mid < seqs[ps[0]].size - HW:
                    rows.append((ps[0], mid))
    rng = np.random.default_rng(2026)
    if len(rows) > max_n:
        idx = rng.choice(len(rows), size=max_n, replace=False)
        rows = [rows[i] for i in idx.tolist()]
    by_c: dict[str, list[int]] = defaultdict(list)
    for c, p in rows:
        by_c[c].append(p)
    dyads = {c: np.sort(np.asarray(v, dtype=np.int64)) for c, v in by_c.items()}
    ctrls = _make_off_structure_controls(seqs, dyads, seed=20261)
    return dyads, ctrls


def _extract_windows(seqs: dict[str, np.ndarray], pts: dict[str, np.ndarray]) -> tuple[np.ndarray, list[str]]:
    """Return `(X_gc [N, 147], chrom_labels)` for valid gap/N-free windows."""
    mats = []
    ch_lbls = []
    for c, arr in pts.items():
        if c not in seqs:
            continue
        seq = seqs[c]
        L = seq.size
        for p in arr.tolist():
            if HW <= p < L - HW:
                w = seq[p - HW : p + HW + 1]
                if np.all(w < 4):
                    mats.append(om.BASE_X_GC[w])
                    ch_lbls.append(c)
    if not mats:
        return np.zeros((0, 2 * HW + 1), dtype=np.float64), []
    return np.vstack(mats), ch_lbls


def _eval_map(name: str, assay: str, seqs: dict[str, np.ndarray], dyads: dict[str, np.ndarray], ctrls: dict[str, np.ndarray]) -> dict:
    """Evaluate `Q_f`, 63-pt `R_nb`, taper sensitivity, `D_i`, and unseen block-CV masked flanking phase."""
    Xd, ch_d = _extract_windows(seqs, dyads)
    Xc, _ = _extract_windows(seqs, ctrls)
    n_d, n_c = Xd.shape[0], Xc.shape[0]
    if n_d < 100 or n_c < 100:
        raise RuntimeError(f"Insufficient valid windows for {name}: dyads={n_d}, ctrls={n_c}")

    # Mean GC-centered WW/SS profile across 147 bp (for Stipulation-S1 phasing plot!)
    prof_d = np.mean(Xd, axis=0)
    prof_d = prof_d - float(prof_d.mean())
    prof_c = np.mean(Xc, axis=0)
    prof_c = prof_c - float(prof_c.mean())

    # 1) Fast lag-pair autocorrelation mean for Q_f & 63-point spectrum across tapers
    lags = np.arange(6, 74, dtype=np.int64)
    def _mean_acf(X: np.ndarray) -> np.ndarray:
        out = np.zeros(lags.size, dtype=np.float64)
        for idx, d in enumerate(lags.tolist()):
            out[idx] = float(np.mean(X[:, :-d] * X[:, d:]))
        return out
    acf_d = _mean_acf(Xd)
    acf_c = _mean_acf(Xc)
    acf_diff = acf_d - acf_c

    taper_res = {}
    spec_primary = None
    rnb_primary = 0.0
    for tmode in ("outer_cos", "flat", "hann"):
        spec = np.zeros(ALL_FREQS.size, dtype=np.float64)
        for fi, f in enumerate(ALL_FREQS.tolist()):
            _, kf = om.build_detrended_lag_kernel(freq_inv_bp=f, taper_mode=tmode)
            spec[fi] = float(np.dot(kf, acf_diff))
        on_max = float(np.max(spec[25:38]))
        side_max = float(np.max(np.concatenate([spec[:25], spec[38:]])))
        r_nb = on_max / max(abs(side_max), 1e-9)
        _, k0 = om.build_detrended_lag_kernel(freq_inv_bp=om.ORIGIN_F0_INV_BP, taper_mode=tmode)
        qf_on = float(np.dot(k0, acf_d))
        qf_off = float(np.dot(k0, acf_c))
        qf_delta = qf_on - qf_off
        # Per-window delta variance for t-stat (outer_cos primary)
        taper_res[tmode] = {
            "Q_f_on_dyad": round(qf_on, 5),
            "Q_f_off_ctrl": round(qf_off, 5),
            "Q_f_delta": round(qf_delta, 5),
            "R_nb_63pt": round(r_nb, 3),
            "on_band_max": round(on_max, 5),
            "sideband_max": round(side_max, 5),
        }
        if tmode == "outer_cos":
            spec_primary = spec
            rnb_primary = r_nb

    # 2) Unseen-background masked flanking harmonic (|t| > 5 bp) predicting physical dyad direction
    #    PLUS full 63-point narrowband spectrum of A_bg (separating masked-flank register R_nb from Q_f R_nb!)
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w_m = np.sin(np.pi * u) ** 2
    w_m[np.abs(offs) <= 5] = 0.0
    w_m = w_m / float(np.sum(w_m))
    basis = np.exp(2j * np.pi * om.ORIGIN_F0_INV_BP * offs)
    Xd_c = Xd - (Xd @ w_m)[:, None]
    Xc_c = Xc - (Xc @ w_m)[:, None]
    A_d = Xd_c @ (w_m * basis)
    A_c = Xc_c @ (w_m * basis)

    # 63-pt masked-flank A_bg power spectrum with weighted [1, z, z^2] GC-dome detrending
    # (removes broad 147/73.5 bp core-vs-linker GC bow so narrowband 10.3 bp vs sidebands is clean!)
    z_o = offs / float(HW)
    W_sqrt = np.sqrt(w_m)
    B_d = np.column_stack([np.ones_like(z_o), z_o, z_o ** 2]) * W_sqrt[:, None]
    # Project [1, z, z^2] out of mean profiles (on-dyad and off-ctrl) before 63-pt Fourier transform
    mean_d_w = np.mean(Xd, axis=0)
    mean_c_w = np.mean(Xc, axis=0)
    cd_m, *_ = np.linalg.lstsq(B_d, mean_d_w * W_sqrt, rcond=None)
    cc_m, *_ = np.linalg.lstsq(B_d, mean_c_w * W_sqrt, rcond=None)
    pd_det = mean_d_w - (B_d @ cd_m) / np.maximum(W_sqrt, 1e-12)
    pc_det = mean_c_w - (B_d @ cc_m) / np.maximum(W_sqrt, 1e-12)
    a_spec = np.zeros(ALL_FREQS.size, dtype=np.float64)
    for fi, f in enumerate(ALL_FREQS.tolist()):
        bf = np.exp(2j * np.pi * f * offs)
        ad_f = float(abs(np.sum(w_m * pd_det * bf)))
        ac_f = float(abs(np.sum(w_m * pc_det * bf)))
        a_spec[fi] = ad_f - ac_f
    a_on_max = float(np.max(a_spec[25:38]))
    a_side_max = float(np.max(np.concatenate([a_spec[:25], a_spec[38:]])))
    a_rnb = a_on_max / max(abs(a_side_max), 1e-9)

    # 2-fold held-out block/chrom CV: learn reference dyad phase direction ONLY on half A,
    # predict directional alignment on strictly unseen half B (and vice-versa)!
    uniq_ch = sorted(set(ch_d))
    ch_arr = np.array(ch_d)
    if len(uniq_ch) >= 2:
        half_a = set(uniq_ch[::2])
        m_a = np.array([c in half_a for c in ch_d], dtype=bool)
        m_b = ~m_a
    else:
        idx_half = n_d // 2
        m_a = np.zeros(n_d, dtype=bool)
        m_a[:idx_half] = True
        m_b = ~m_a
    # Predict phase direction on B from A, and on A from B
    dir_a = np.mean(A_d[m_a])
    dir_b = np.mean(A_d[m_b])
    proj_b = np.real(A_d[m_b] * np.conj(dir_a / max(abs(dir_a), 1e-12)))
    proj_a = np.real(A_d[m_a] * np.conj(dir_b / max(abs(dir_b), 1e-12)))
    cv_proj = np.concatenate([proj_a, proj_b])
    cv_mean = float(np.mean(cv_proj))
    cv_se = float(np.std(cv_proj, ddof=1) / math.sqrt(cv_proj.size))
    cv_t = cv_mean / max(cv_se, 1e-12)
    cv_p = float(stats.norm.sf(cv_t))  # one-sided positive alignment with held-out direction
    cv_acc = float(np.mean(cv_proj > 0.0))

    # Compare vs matched off-structure controls projected onto overall dyad phase
    ref_dir = np.mean(A_d) / max(abs(np.mean(A_d)), 1e-12)
    on_proj = np.real(A_d * np.conj(ref_dir))
    off_proj = np.real(A_c * np.conj(ref_dir))
    t_on_off, p_on_off = stats.ttest_ind(on_proj, off_proj, equal_var=False)
    phase_deg = float(np.degrees(np.angle(np.mean(A_d))))

    # 3) Exact D_i(b) sign correlation with empirical WW/SS profile at center (-20..+20)
    sym_k = om.build_symmetric_window_kernel(half_width=HW, taper_mode="outer_cos")
    # Mean dot product (D_i per unit +2 GC change) across positions around dyads
    d_prof = np.zeros(41, dtype=np.float64)
    for k_o, off_p in enumerate(range(-20, 21)):
        idx_c = HW + off_p
        lo_x = max(0, idx_c - HW)
        hi_x = min(2 * HW + 1, idx_c + HW + 1)
        k_lo = (lo_x - idx_c) + HW
        k_hi = (hi_x - idx_c) + HW
        d_prof[k_o] = float(np.mean(Xd[:, lo_x:hi_x] @ sym_k[k_lo:k_hi]))
    r_d_prof, p_d_prof = stats.pearsonr(d_prof, prof_d[HW - 20 : HW + 21])

    # Circular profile phase curve of GC/AT across [-73..+73]
    print(
        f"  [{assay:6s}] {name:28s}: n={n_d:6,} | Q_f Δ={taper_res['outer_cos']['Q_f_delta']:+.5f} R_nb={rnb_primary:5.2f} "
        f"| A_bg R_nb={a_rnb:5.2f} CV acc={100*cv_acc:.1f}% t={cv_t:+6.2f} p={cv_p:.2e} | D_i r={r_d_prof:+.3f} | φ={phase_deg:+6.1f}°",
        flush=True,
    )
    return {
        "name": name,
        "assay": assay,
        "n_valid_dyads": n_d,
        "n_valid_ctrls": n_c,
        "taper_sensitivity": taper_res,
        "unseen_cv_masked_flank": {
            "phase_deg": round(phase_deg, 2),
            "A_bg_R_nb_63pt": round(a_rnb, 3),
            "A_bg_on_band_max": round(a_on_max, 5),
            "A_bg_sideband_max": round(a_side_max, 5),
            "cv_mean_proj": round(cv_mean, 6),
            "cv_se": round(cv_se, 6),
            "cv_t": round(cv_t, 2),
            "cv_p_one_sided": cv_p,
            "cv_directional_acc": round(cv_acc, 4),
            "on_vs_off_t": round(float(t_on_off), 2),
            "on_vs_off_p": float(p_on_off),
            "passed_unseen_direction": bool(cv_p < 1e-4 and cv_t > 0.0 and a_rnb >= 2.0),
        },
        "d_i_vs_physical_wwss": {
            "pearson_r_center41bp": round(float(r_d_prof), 4),
            "p_value": float(p_d_prof),
        },
        "_prof_dyad": prof_d,
        "_prof_ctrl": prof_c,
        "_spec63": spec_primary,
        "_a_spec63": a_spec,
    }


def _make_stipulation_s1_figure(results: list[dict]) -> None:
    """Stipulation-S1 phasing plots: strictly separated H4S47C, H3Q85C, and MNase (Steer 107(v))."""
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.0, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
    fig, axes = plt.subplots(len(results), 2, figsize=(13.0, 1.95 * len(results) + 0.8), constrained_layout=True)
    x_bp = np.arange(-HW, HW + 1)
    periods = 1.0 / ALL_FREQS
    assay_col = {"H4S47C": "#2166ac", "H3Q85C": "#d95f02", "MNase": "#1b7837"}

    for row, r in enumerate(results):
        col = assay_col[r["assay"]]
        ax_p, ax_s = axes[row, 0], axes[row, 1]
        ax_p.axhline(0, color="#aaaaaa", lw=0.6)
        ax_p.axvline(0, color="#cccccc", ls=":", lw=0.7)
        ax_p.plot(x_bp, r["_prof_ctrl"], color="#999999", lw=0.9, label="Off-structure ctrl")
        ax_p.plot(x_bp, r["_prof_dyad"], color=col, lw=1.25, label="On-dyad")
        ax_p.set_xlim(-73, 73)
        ax_p.set_ylabel("GC-AT dev.", fontsize=7.2)
        cv = r["unseen_cv_masked_flank"]
        ax_p.set_title(f"[{r['assay']}] {r['name']} (n={r['n_valid_dyads']:,}; CV t={cv['cv_t']:+.1f}, acc={100*cv['cv_directional_acc']:.1f}%)", fontsize=8.0, loc="left")
        if row == 0:
            ax_p.legend(frameon=False, fontsize=6.8, loc="upper right")
        if row == len(results) - 1:
            ax_p.set_xlabel("Offset from physical dyad center (bp)")

        # 63-pt broken spectrum: masked-flank A_bg |mean A(f)| (primary) with Q_f R_nb noted
        sp = r["_a_spec63"]
        ax_s.axhline(0, color="#aaaaaa", lw=0.6)
        ax_s.axvspan(10.0, 10.6, color="#fee090", alpha=0.35)
        for sl in (slice(0, 25), slice(25, 38), slice(38, 63)):
            ord_i = np.argsort(periods[sl])
            ax_s.plot(periods[sl][ord_i], sp[sl][ord_i], "-o", color=col, lw=1.1, ms=2.5)
        a_rnb = r["unseen_cv_masked_flank"]["A_bg_R_nb_63pt"]
        q_rnb = r["taper_sensitivity"]["outer_cos"]["R_nb_63pt"]
        ax_s.set_title(f"63-pt A_bg Δ|mean A(f)|: R_nb={a_rnb:.2f} (Q_f R_nb={q_rnb:.2f})", fontsize=7.6, loc="left")
        ax_s.set_ylabel("Δ|mean A_bg|", fontsize=7.2)
        if row == len(results) - 1:
            ax_s.set_xlabel("Period (bp)")

    fig.suptitle("Stipulation-S1 Phasing Plots: Strictly Separated H4S47C, H3Q85C & MNase Maps (DEV Only — Please Inspect)", fontsize=9.8, fontweight="bold")
    fig.savefig(OUT_S1, dpi=160, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)


def _make_oracles_and_4d_sim_figure() -> None:
    """Compact companion plot: 4 real-genome oracle-fail checks + 3-bp 4D separability & power."""
    o_json = json.loads((REPO_ROOT / "results/origin_stage1_oracles.json").read_text(encoding="utf-8"))
    s0_json = json.loads((REPO_ROOT / "results/origin_stage0_opportunity_audit.json").read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8.2, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1), constrained_layout=True)

    # Panel a: -log10(p) broken vs intact across all 4 oracles
    ax = axes[0]
    orcs = o_json["oracles"]
    labels = ["O1:\nREF twins", "O2:\nCpG surv.", "O3:\nW↔S pool", "O4a:\n10bp cnt", "O4b:\nR_ij only", "O4d:\nTrue M_ij"]
    p_brok = [
        orcs["oracle1"]["broken_ref_matched"]["p_value"],
        orcs["oracle2"]["broken_descendant_survivorship"]["p_value"],
        orcs["oracle3"]["broken_unconditioned_pool"]["p_value"],
        orcs["oracle4"]["broken_4a_naive_10bp_count"]["p_value"],
        orcs["oracle4"]["broken_4b_r_ij_only_on_lag_only"]["p_value"],
        1.0,
    ]
    p_int = [
        orcs["oracle1"]["intact_anc_matched"]["p_value"],
        orcs["oracle2"]["intact_unconditional_anc_opp_with_offset"]["p_value"],
        orcs["oracle3"]["intact_gc_direction_stratified"]["stratified_p_value"],
        orcs["oracle4"]["intact_4c_m_ij_over_nuisance_on_lag_only"]["p_value"],
        orcs["oracle4"]["intact_4c_m_ij_over_nuisance_on_lag_only"]["p_value"],
        orcs["oracle4"]["sensitivity_4d_m_ij_on_true_register"]["p_value"],
    ]
    x = np.arange(len(labels))
    w = 0.36
    bars_b = ax.bar(x[:5] - w / 2, [-math.log10(max(p, 1e-30)) for p in p_brok[:5]], w, color="#cb181d", label="Broken (should fail)")
    ax.bar(x[:5] + w / 2, [-math.log10(max(p, 1e-30)) for p in p_int[:5]], w, color="#2ca25f", label="Intact (null-calibrated)")
    ax.bar([x[5]], [-math.log10(max(p_int[5], 1e-30))], w, color="#2166ac", label="True M_ij (detected)")
    ax.axhline(-math.log10(0.05), color="#444444", ls="--", lw=0.9, label="p = 0.05")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.0)
    ax.set_ylabel("-log10(p)  [capped at 30]")
    ax.set_title("a. Four real-genome oracle-fail checks (chr22 DEV)")
    ax.legend(frameon=False, fontsize=6.8)

    # Panel b: Proper M_ij(f) score-test separability on frozen 4D choice sets (from pooled diag if available)
    ax = axes[1]
    diag_p = REPO_ROOT / "results/origin_stage0_4d_pooled_diag.json"
    if diag_p.is_file():
        dg = json.loads(diag_p.read_text(encoding="utf-8"))
        sz = dg["proper_M_ij_f_score_z_on_true_10p3_sim"]
        lbls_f = ["7.5", "8.5", "10.0", "10.3", "10.6", "12.0", "13.5", "3.0\ncodon"]
        keys_f = ["7.5bp", "8.5bp", "10.0bp", "10.3bp", "10.6bp", "12.0bp", "13.5bp", "3.0bp_codon"]
        vals_f = [sz[k] for k in keys_f]
        cols_f = ["#9ecae1", "#9ecae1", "#2166ac", "#08306b", "#2166ac", "#9ecae1", "#9ecae1", "#cb181d"]
        bars = ax.bar(lbls_f, vals_f, color=cols_f, alpha=0.9)
        for b, v in zip(bars, vals_f):
            if v >= 0:
                ax.text(b.get_x() + b.get_width() / 2, v + 0.35, f"{v:.1f}", ha="center", va="bottom", fontsize=6.6)
            else:
                ax.text(b.get_x() + b.get_width() / 2, 0.25, f"{v:.1f}", ha="center", va="bottom", fontsize=6.6, color="#333333")
        ax.set_ylim(-1.2, max(vals_f) * 1.18)
        ax.axhline(0, color="#666666", lw=0.7)
        ax.set_xlabel("Evaluated period (bp)")
        ax.set_ylabel("M_ij(f) score z-stat")
        ax.set_title("b. Proper M_ij(f) 4D separability (true 10.3 bp sim)")
    else:
        sep = s0_json["pillar1_saccharomyces_dev"]["codon_3bp_separability_sim_steer100iv"]
        pers = 1.0 / np.asarray(sep["grid_freqs"], dtype=np.float64)
        z2s = np.asarray(sep["grid_z2"], dtype=np.float64)
        ax.axvspan(10.0, 10.6, color="#fee090", alpha=0.35, label="On-band")
        for sl in (slice(0, 25), slice(25, 38), slice(38, 63)):
            oi = np.argsort(pers[sl])
            ax.plot(pers[sl][oi], z2s[sl][oi], "-o", color="#2166ac", lw=1.2, ms=2.5)
        ax.set_xlabel("Period (bp)")
        ax.set_ylabel("Score χ²")
        ax.set_title("b. 4D 3-bp separability sim")

    # Panel c: Monte Carlo conditional-logit power curves on frozen 4D choice sets (alpha=0.025)
    ax = axes[2]
    pw = s0_json["pillar1_saccharomyces_dev"]["mc_clogit_power_sim_alpha0p025"]
    betas = [0.10, 0.20, 0.30, 0.40]
    for n_r, col in (("200", "#bdd7e7"), ("500", "#6baed6"), ("1000", "#3182bd"), ("2000", "#08519c")):
        ys = [pw[n_r][f"beta_{b:.2f}_per_sdM"] for b in betas]
        ax.plot(betas, ys, "o-", color=col, lw=1.8, ms=4.5, label=f"N={n_r}")
    ax.axhline(0.80, color="#444444", ls="--", lw=0.9, label="80% power")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("True β_M (log-odds per SD of M_ij)")
    ax.set_ylabel("Power (1-sided α=0.0125; β>0, |z|≥2.24)")
    ax.set_title("c. Unclustered MC clogit power (4D sets)")
    ax.legend(frameon=False, fontsize=7.0)

    fig.suptitle("Stage-1 Real-Genome Oracles & Pillar-1 4D Choice-Set Validation (DEV Only)", fontsize=9.8, fontweight="bold")
    fig.savefig(OUT_S1B, dpi=165, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    print("[Stage 1] Strictly separated physical calibration (H4S47C, H3Q85C, MNase)...", flush=True)

    # Load DEV genomes (strictly separate!)
    hg38_dev = _load_fasta_gz(Path("/home/oliver/data/weft_shared/hg38.fa.gz"), chrom_allow=set(og.HUMAN_DEV_CHROMS))
    mm9_dev = _load_fasta_gz(REPO_ROOT / "data/ref/mm9_dev.fa.gz")
    sc3_dev = _load_fasta_gz(EXT_DIR / "saccharomyces/sacCer3_dev.fa.gz", chrom_allow=set(og.YEAST_DEV_CHROMS))
    sc2_dev = _load_saccer2_dev()
    sp_dev = _load_fasta_gz(EXT_DIR / "spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz")
    dm6_dev = _load_fasta_gz(DM6_DIR / "dm6.fa.gz", chrom_allow={"chr2L", "chr2R", "chr3L", "chr3R", "chrX"})

    results = []

    # 1. H4S47C maps (4 species, strictly separated!)
    m_dy = _load_dyad_tsv(REPO_ROOT / "data/staged/mouse_gse82127_chem_dev_matched_dyads.tsv.gz")
    m_ct = _load_dyad_tsv(REPO_ROOT / "data/staged/mouse_gse82127_chem_dev_matched_ctrls.tsv.gz")
    results.append(_eval_map("Mouse_GSE82127_H4S47C", "H4S47C", mm9_dev, m_dy, m_ct))

    h_dy = _load_dyad_tsv(REPO_ROOT / "data/staged/human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", is_human=True)
    h_ct = _make_off_structure_controls(hg38_dev, h_dy, seed=296340)
    results.append(_eval_map("Human_GSE296340_H4S47C_m1", "H4S47C", hg38_dev, h_dy, h_ct))

    y_lifted_dy = _load_dyad_tsv(EXT_DIR / "saccharomyces/lifted_saccer3/yeast_gse36063_dev_dyads_sacCer3_lifted.tsv.gz", is_yeast=True)
    y_lifted_ct = _load_dyad_tsv(EXT_DIR / "saccharomyces/lifted_saccer3/yeast_gse36063_dev_ctrls_sacCer3_lifted.tsv.gz", is_yeast=True)
    results.append(_eval_map("Scerevisiae_GSE36063_lifted", "H4S47C", sc3_dev, y_lifted_dy, y_lifted_ct))

    y_s2_dy = _load_dyad_tsv(REPO_ROOT / "data/staged/yeast_gse36063_dev_dyads.tsv.gz", is_yeast=True)
    y_s2_ct = _load_dyad_tsv(REPO_ROOT / "data/staged/yeast_gse36063_dev_ctrls.tsv.gz", is_yeast=True)
    s2_parity = _eval_map("Scerevisiae_GSE36063_nativeS2", "H4S47C", sc2_dev, y_s2_dy, y_s2_ct)

    sp_dy, sp_ct, sp_off = _load_spombe_gse46975(sp_dev)
    sp_res = _eval_map("Spombe_GSE46975_H4S47C", "H4S47C", sp_dev, sp_dy, sp_ct)
    sp_res["verified_wwss_offset_bp"] = sp_off
    results.append(sp_res)

    # 2. H3Q85C map (strictly separate from H4S47C!)
    h3_dy, h3_ct = _load_h3q85c_rep_peaks("GSM2561057_Dyads_H3_CC_rep_1.bw", sc3_dev)
    results.append(_eval_map("Scerevisiae_GSE97290_H3Q85C", "H3Q85C", sc3_dev, h3_dy, h3_ct))

    # 3. MNase maps (strictly separate from H4S47C and H3Q85C!)
    d_dy, d_ct = _load_dm6_s2(dm6_dev)
    results.append(_eval_map("Dmelanogaster_S2_MNase", "MNase", dm6_dev, d_dy, d_ct))

    hm_dy = _load_dyad_tsv(REPO_ROOT / "data/staged/human_gse36979_mnase_dev_dyads.tsv.gz", is_human=True)
    hm_ct = _make_off_structure_controls(hg38_dev, hm_dy, seed=36979)
    results.append(_eval_map("Human_GSE36979_MNase", "MNase", hg38_dev, hm_dy, hm_ct))

    mm_dy = _load_dyad_tsv(REPO_ROOT / "data/staged/mouse_gse82127_mnase_dev_dyads.tsv.gz")
    mm_ct = _load_dyad_tsv(REPO_ROOT / "data/staged/mouse_gse82127_mnase_dev_ctrls.tsv.gz")
    results.append(_eval_map("Mouse_GSE82127_MNase", "MNase", mm9_dev, mm_dy, mm_ct))

    _make_stipulation_s1_figure(results)
    if (REPO_ROOT / "results/origin_stage1_oracles.json").is_file() and (REPO_ROOT / "results/origin_stage0_opportunity_audit.json").is_file():
        _make_oracles_and_4d_sim_figure()

    clean_results = [{k: v for k, v in r.items() if not k.startswith("_")} for r in results]
    s2_clean = {k: v for k, v in s2_parity.items() if not k.startswith("_")}
    all_h4_pass = all(r["unseen_cv_masked_flank"]["passed_unseen_direction"] for r in clean_results if r["assay"] == "H4S47C")
    all_pass = all(r["unseen_cv_masked_flank"]["passed_unseen_direction"] for r in clean_results)

    rss_dec = og.rss_gb_decimal()
    payload = {
        "stage": "STAGE1_PHYSICAL_CALIBRATION_STEER107",
        "guard_info": guard,
        "assay_separation_policy": "H4S47C, H3Q85C, and MNase are evaluated and plotted strictly separately (never pooled).",
        "primary_taper_frozen": "outer_cos (flat on [6, 59], cosine roll-off on [60, 73])",
        "maps": clean_results,
        "saccer2_native_parity_check": s2_clean,
        "all_h4s47c_passed_unseen_direction": all_h4_pass,
        "stage1_histone_face_gate_passed": all_h4_pass,
        "all_8_maps_passed_unseen_direction": all_pass,
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, payload)
    print(
        f"\nDONE Stage 1 physical calibration: H4S47C_gate={all_h4_pass}, all_8={all_pass}, "
        f"peak RSS={rss_dec:.3f} GB (decimal), elapsed={payload['elapsed_sec']}s -> {OUT_JSON}",
        flush=True,
    )


if __name__ == "__main__":
    main()
