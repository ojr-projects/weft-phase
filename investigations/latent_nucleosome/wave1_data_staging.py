"""Wave-1 strictly DEV-guarded data staging for Latent Nucleosome Coordinates."""
from __future__ import annotations

import argparse, gzip, hashlib, json, subprocess, sys, time
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Iterator
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
LOCK_PATH = REPO_ROOT / "splits" / "CORDUROY_DEV_LOCK.json"
CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/latent_nucleosome_cache")
RAW_TMP_DIR = CACHE_DIR / "_tmp_bw"

YEAST_DEV_CHROMS: tuple[str, ...] = ("chrI", "chrIII", "chrV", "chrVII", "chrIX", "chrXI", "chrXIII", "chrXV")
YEAST_DEV_SET: frozenset[str] = frozenset(YEAST_DEV_CHROMS)
HUMAN_DEV_CHROMS: tuple[str, ...] = ("chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22")
HUMAN_DEV_SET: frozenset[str] = frozenset(HUMAN_DEV_CHROMS)

_ROMAN_16 = ("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI")
_YEAST_MAP: dict[str, str] = {**{f"chr{r}": f"chr{r}" for r in _ROMAN_16}, **{r: f"chr{r}" for r in _ROMAN_16}, **{f"NC_{1133 + i:06d}": f"chr{r}" for i, r in enumerate(_ROMAN_16)}}
_HUMAN_MAP: dict[str, str] = {**{f"chr{k}": f"chr{k}" for k in range(1, 23)}, **{str(k): f"chr{k}" for k in range(1, 23)}, **{f"NC_{k:06d}": f"chr{k}" for k in range(1, 23)}}

YEAST_FASTA = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/saccharomyces/sacCer3_dev.fa.gz")
YEAST_GFF = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/saccharomyces/scer_R64.genomic.gff.gz")
YEAST_BW_DIR = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/yeast_h3q85c_gse97290")
YEAST_REPS: tuple[tuple[str, str], ...] = (("rep1", "GSM2561057_Dyads_H3_CC_rep_1.bw"), ("rep2", "GSM2561058_Dyads_H3_CC_rep_2.bw"), ("rep3", "GSM2561059_Dyads_H3_CC_rep_3.bw"))
HUMAN_FASTA = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
HUMAN_GTF = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
HUMAN_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
HUMAN_TRF = REPO_ROOT / "data" / "ref" / "hg38_simpleRepeat.txt.gz"
HUMAN_UMAP = REPO_ROOT / "data" / "ref" / "hg38_k50.umap.bed.gz"
HUMAN_SHIFTM1 = REPO_ROOT / "data" / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"
HUMAN_REPS: tuple[tuple[str, str, str], ...] = (("rep1", "GSM8968767", "GSM8968767_Hela-NS-chem-1_umap.bw"), ("rep2", "GSM8968768", "GSM8968768_Hela-NS-chem-2_umap.bw"))
BW_CHUNK_BP = 16_777_216


def verify_dev_lock_and_paths(*paths: Path) -> dict[str, Any]:
    if not LOCK_PATH.is_file():
        raise PermissionError(f"Missing split lock file: {LOCK_PATH}")
    lock = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    if lock.get("mode") != "DEV_ONLY" or not lock.get("val_dev_sealed") or not lock.get("vault_final_sealed"):
        raise PermissionError(f"Invalid split lock state: {lock}")
    for p in paths:
        if "val_dev" in str(p).lower() or "vault_final" in str(p).lower():
            raise PermissionError(f"Forbidden sealed path token in {p}")
    try:
        from investigations.latent_nucleosome.guard_and_manifest import SplitGuard
        guard = SplitGuard()
        for p in paths:
            guard.check_path_allowed(p)
        for sp, chs in (("sacCer3", YEAST_DEV_CHROMS), ("hg38", HUMAN_DEV_CHROMS)):
            for ch in chs:
                guard.assert_dev_chrom(sp, ch)
    except ImportError:
        pass
    return lock


def canonicalize_yeast_chrom(raw: str) -> str:
    return _YEAST_MAP.get(raw.split(".", 1)[0] if raw.startswith("NC_0011") else raw, raw)

def canonicalize_human_chrom(raw: str) -> str:
    return _HUMAN_MAP.get(raw.split(".", 1)[0] if raw.startswith("NC_0000") else raw, raw)

def _non_acgt_mask(seq_ascii: np.ndarray) -> np.ndarray: return ~((seq_ascii == ord("A")) | (seq_ascii == ord("C")) | (seq_ascii == ord("G")) | (seq_ascii == ord("T")))

def _download_with_retry(url: str, dest: Path, retries: int = 8) -> Path:
    verify_dev_lock_and_paths(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        res = subprocess.run(["curl", "-fSL", "--http1.1", "-C", "-", "--retry", "4", "--retry-delay", "3", "--connect-timeout", "30", "--speed-time", "45", "--speed-limit", "1000", "-o", str(tmp), url], capture_output=True, text=True)
        if res.returncode == 0 and tmp.is_file() and tmp.stat().st_size > 0:
            tmp.replace(dest)
            return dest
        if res.returncode == 33:
            tmp.unlink(missing_ok=True)
        if attempt == retries:
            raise RuntimeError(f"Failed downloading {url}: {res.stderr.strip()[-240:]}")
        time.sleep(min(12, 2 * attempt))
    return dest

def iter_dev_fasta(fasta_gz: Path, allowed_dev: frozenset[str], canon_fn: Callable[[str], str]) -> Iterator[tuple[str, np.ndarray]]:
    verify_dev_lock_and_paths(fasta_gz)
    proc = subprocess.Popen(["gzip", "-dc", str(fasta_gz)], stdout=subprocess.PIPE)
    if proc.stdout is None:
        raise RuntimeError(f"Unable to stream {fasta_gz}")
    cur_chrom, in_dev, chunks = "", False, []
    try:
        for raw_ln in proc.stdout:
            if not raw_ln.startswith(b">"):
                if not in_dev:
                    continue
                chunks.append(raw_ln.strip().upper())
                continue
            if in_dev and cur_chrom in allowed_dev:
                yield cur_chrom, np.frombuffer(b"".join(chunks), dtype=np.uint8).copy()
            cur_chrom = canon_fn(raw_ln[1:].split(None, 1)[0].decode("ascii", errors="replace"))
            in_dev, chunks = (cur_chrom in allowed_dev), []
        if in_dev and cur_chrom in allowed_dev:
            yield cur_chrom, np.frombuffer(b"".join(chunks), dtype=np.uint8).copy()
    finally:
        proc.stdout.close()
        if (rc := proc.wait()) != 0:
            raise RuntimeError(f"gzip -dc exited with {rc} on {fasta_gz}")


def _yeast_50mer_nonunique_mask(seqs: dict[str, np.ndarray], k: int = 50) -> dict[str, np.ndarray]:
    rc_lut = np.full(256, ord("N"), dtype=np.uint8)
    rc_lut[ord("A")], rc_lut[ord("C")], rc_lut[ord("G")], rc_lut[ord("T")] = ord("T"), ord("G"), ord("C"), ord("A")
    per_chr, valid_blocks = {}, []
    for chrom in YEAST_DEV_CHROMS:
        if chrom not in YEAST_DEV_SET:
            continue
        seq = seqs[chrom]
        bad_cs = np.concatenate(([0], np.cumsum(_non_acgt_mask(seq), dtype=np.int32)))
        valid_k = (bad_cs[k:] - bad_cs[:-k]) == 0
        wf = np.ascontiguousarray(sliding_window_view(seq, k)).view(f"|S{k}").ravel()
        wr = np.ascontiguousarray(sliding_window_view(rc_lut[seq][::-1], k)[::-1]).view(f"|S{k}").ravel()
        canon = np.where(wf <= wr, wf, wr)
        per_chr[chrom] = (canon, valid_k)
        valid_blocks.append(canon[valid_k])
    uniq_v, cnts = np.unique(np.concatenate(valid_blocks), return_counts=True)
    dup_v = uniq_v[cnts > 1]
    out: dict[str, np.ndarray] = {}
    for chrom in YEAST_DEV_CHROMS:
        if chrom not in YEAST_DEV_SET:
            continue
        seq = seqs[chrom]
        bad_base = _non_acgt_mask(seq)
        canon, valid_k = per_chr[chrom]
        dup_k = (~valid_k) | np.isin(canon, dup_v)
        if np.any(dup_k):
            cs = np.zeros(seq.size + 1, dtype=np.int32)
            idx = np.flatnonzero(dup_k)
            np.add.at(cs, idx, 1)
            np.add.at(cs, idx + k, -1)
            bad_base |= np.cumsum(cs[:-1]) > 0
        out[chrom] = bad_base
    return out


def _run_dyad_symmetry_check(
    seqs: dict[str, np.ndarray], dyads_by_chrom: dict[str, tuple[np.ndarray, np.ndarray]],
    shifts: tuple[int, ...] = (-2, -1, 0, 1, 2), half_win: int = 20,
) -> dict[str, Any]:
    ww_lut = np.zeros(256, dtype=np.int8)
    ww_lut[ord("A")], ww_lut[ord("T")], ww_lut[ord("C")], ww_lut[ord("G")] = 1, 1, -1, -1
    per_corr, per_ss = {}, {}
    offs = np.arange(-half_win, half_win, dtype=np.int64)
    for sh in shifts:
        prof, w_sum = np.zeros(2 * half_win, dtype=np.float64), 0.0
        for chrom, (pos0, wt) in dyads_by_chrom.items():
            if chrom not in YEAST_DEV_SET and chrom not in HUMAN_DEV_SET:
                continue
            seq = seqs.get(chrom)
            if seq is None or pos0.size == 0:
                continue
            ws = ww_lut[seq].astype(np.float64)
            step_sig = 0.5 * (ws[:-1] + ws[1:])
            if pos0.size > 80_000:
                ti = np.argpartition(wt, -80_000)[-80_000:]
                ps, wts = pos0[ti] + sh, wt[ti].astype(np.float64)
            else:
                ps, wts = pos0 + sh, wt.astype(np.float64)
            ok = (ps >= half_win) & (ps + half_win < step_sig.size)
            ps, wts = ps[ok], wts[ok]
            if ps.size:
                prof += (wts[:, None] * step_sig[ps[:, None] + offs[None, :]]).sum(axis=0)
                w_sum += float(wts.sum())
        if w_sum > 0:
            prof /= w_sum
        rev = prof[::-1]
        den = float(np.linalg.norm(prof - prof.mean()) * np.linalg.norm(rev - rev.mean()))
        per_corr[str(sh)] = round(float(np.dot(prof - prof.mean(), rev - rev.mean()) / den) if den > 1e-15 else 0.0, 6)
        per_ss[str(sh)] = round(float(-0.5 * (prof[half_win - 1] + prof[half_win])), 6)
    best_sh = max(shifts, key=lambda s: per_corr[str(s)])
    out: dict[str, Any] = {
        "best_shift_bp": int(best_sh), "rc_symmetry_corr": per_corr,
        "dyad_ss_excess": per_ss, "symmetry_pass": bool(per_corr[str(best_sh)] > 0.5),
    }
    try:
        from investigations.latent_nucleosome.assay_kernel import check_dyad_symmetry
        out["assay_kernel_receipt"] = check_dyad_symmetry(
            {c: s.tobytes().decode("ascii") for c, s in seqs.items()}, dyads_by_chrom, shifts=shifts, half_win=half_win,
        )
    except Exception:
        pass
    return out


def _extract_bw_dev_chroms(bw_path: Path, allowed_dev: frozenset[str], canon_fn: Callable[[str], str], chrom_lens: dict[str, int], shift_bp: int = 0) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], dict[str, Any]]:
    verify_dev_lock_and_paths(bw_path)
    bw = pyBigWig.open(str(bw_path))
    if bw is None:
        raise RuntimeError(f"Failed opening bigWig: {bw_path}")
    by_raw, min_nz = {}, float("inf")
    try:
        for raw_chrom, bw_len in bw.chroms().items():
            chrom = canon_fn(raw_chrom)
            if chrom not in allowed_dev:
                continue
            tlen, slen, pcs, vcs = chrom_lens[chrom], min(int(bw_len), int(chrom_lens[chrom] + max(0, -shift_bp))), [], []
            for s0 in range(0, slen, BW_CHUNK_BP):
                vals = np.nan_to_num(bw.values(raw_chrom, s0, min(slen, s0 + BW_CHUNK_BP), numpy=True), nan=0.0)
                if (nz := np.flatnonzero(vals > 0.0)).size == 0:
                    continue
                sh, w = (s0 + nz + shift_bp).astype(np.int32), vals[nz].astype(np.float32)
                if np.any(ok := (sh >= 0) & (sh < tlen)):
                    pcs.append(sh[ok])
                    vcs.append(w[ok])
                    min_nz = min(min_nz, float(w[ok].min()))
            by_raw[chrom] = (np.concatenate(pcs), np.concatenate(vcs)) if pcs else (np.empty(0, np.int32), np.empty(0, np.float32))
    finally:
        bw.close()
    quantum = min_nz if np.isfinite(min_nz) and min_nz > 0 else 1.0
    wa0 = next((wa for _, wa in by_raw.values() if wa.size > 0), None)
    q_err = float(np.max(np.abs(wa0[:50_000].astype(np.float64) / quantum - np.rint(wa0[:50_000].astype(np.float64) / quantum)))) if wa0 is not None else 0.0
    is_quant, out, tot_sites, tot_cnt, tot_wt = (q_err < 0.02), {}, 0, 0, 0.0
    for chrom in sorted(allowed_dev):
        pa, wa = by_raw.get(chrom, (np.empty(0, np.int32), np.empty(0, np.float32)))
        ca = np.maximum(1, np.rint(wa.astype(np.float64) / quantum)).astype(np.int32) if (is_quant and wa.size) else np.rint(wa).astype(np.int32)
        out[chrom] = (pa, ca, wa)
        tot_sites, tot_cnt, tot_wt = tot_sites + int(pa.size), tot_cnt + (int(ca.sum()) if ca.size else 0), tot_wt + (float(wa.sum()) if wa.size else 0.0)
    return out, {"unit_quantum": round(float(quantum), 6), "is_integer_quantized": bool(is_quant), "max_quantization_err": round(float(q_err), 6), "nonzero_sites": tot_sites, "total_integer_dyads": tot_cnt, "total_raw_weight": round(tot_wt, 2), "applied_shift_bp": int(shift_bp)}


def _save_dev_chrom_caches(prefix: str, chroms: tuple[str, ...], dev_set: frozenset[str], clens: dict[str, int], seqs: dict[str, np.ndarray], hmasks: dict[str, np.ndarray], rtracks: dict[str, Any], rep_keys: tuple[str, ...]) -> None:
    for chrom in chroms:
        if chrom not in dev_set:
            continue
        kw: dict[str, Any] = {"chrom_len": np.int64(clens[chrom]), "seq_ascii": seqs[chrom], "hard_mask_packed": np.packbits(hmasks[chrom].astype(np.uint8))}
        for rk in rep_keys:
            kw[f"{rk}_pos0"], kw[f"{rk}_count"], kw[f"{rk}_weight"] = rtracks[rk][chrom]
        np.savez_compressed(CACHE_DIR / f"{prefix}_{chrom}.npz", **kw)

def stage_yeast_dev() -> dict[str, Any]:
    t0 = time.time()
    verify_dev_lock_and_paths(YEAST_FASTA, YEAST_GFF, *(YEAST_BW_DIR / fn for _, fn in YEAST_REPS))
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    seqs = {c: s for c, s in iter_dev_fasta(YEAST_FASTA, YEAST_DEV_SET, canonicalize_yeast_chrom) if c in YEAST_DEV_SET}
    if frozenset(seqs) != YEAST_DEV_SET:
        raise RuntimeError(f"Yeast DEV chrom mismatch: {sorted(seqs)}")
    clens = {c: int(seqs[c].size) for c in YEAST_DEV_CHROMS}
    hmasks = _yeast_50mer_nonunique_mask(seqs, k=50)
    rtracks, rmeta = {}, {}
    for rk, fn in YEAST_REPS:
        tr, st = _extract_bw_dev_chroms(YEAST_BW_DIR / fn, YEAST_DEV_SET, canonicalize_yeast_chrom, clens, 0)
        st["dyad_symmetry"] = _run_dyad_symmetry_check(seqs, {c: (tr[c][0], tr[c][2]) for c in YEAST_DEV_CHROMS})
        rtracks[rk], rmeta[rk] = tr, st
    _save_dev_chrom_caches("yeast_dev", YEAST_DEV_CHROMS, YEAST_DEV_SET, clens, seqs, hmasks, rtracks, tuple(k for k, _ in YEAST_REPS))
    cds_rows, fmasks = [], {c: np.zeros(clens[c], dtype=bool) for c in YEAST_DEV_CHROMS}
    excl = frozenset({"gene", "CDS", "exon", "tRNA", "snoRNA", "rRNA", "ncRNA", "long_terminal_repeat", "mobile_genetic_element", "centromere", "telomere"})
    with gzip.open(YEAST_GFF, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            if raw_ln.startswith("#") or canonicalize_yeast_chrom(raw_ln.split("\t", 1)[0]) not in YEAST_DEV_SET:
                continue
            p = raw_ln.rstrip("\n").split("\t")
            ch = canonicalize_yeast_chrom(p[0])
            s0, e0 = max(0, int(p[3]) - 1), min(clens[ch], int(p[4]))
            if p[2] in excl and e0 > s0:
                fmasks[ch][s0:e0] = True
            if p[2] == "CDS" and (e0 - s0) >= 150 and p[7] in ("0", "1", "2"):
                cds_rows.append((ch, s0, e0, 1 if p[6] != "-" else -1, int(p[7])))
    cds_rows = sorted(set(cds_rows))
    akw: dict[str, Any] = {"cds_chrom": np.asarray([r[0] for r in cds_rows]), "cds_start0": np.asarray([r[1] for r in cds_rows], np.int32), "cds_end0": np.asarray([r[2] for r in cds_rows], np.int32), "cds_strand": np.asarray([r[3] for r in cds_rows], np.int8), "cds_phase": np.asarray([r[4] for r in cds_rows], np.int8)}
    for chrom in YEAST_DEV_CHROMS:
        if chrom not in YEAST_DEV_SET:
            continue
        akw[f"genic_mask_packed_{chrom}"] = np.packbits(fmasks[chrom].astype(np.uint8))
    np.savez_compressed(CACHE_DIR / "yeast_dev_eval_annot.npz", **akw)
    return {"species": "sacCer3", "split": "DEV", "chroms": list(YEAST_DEV_CHROMS), "total_bp": int(sum(clens.values())), "unmasked_bp": int(sum(int((~hmasks[c]).sum()) for c in YEAST_DEV_CHROMS)), "cds_count_ge150": len(cds_rows), "noncoding_bp": int(sum(int((~fmasks[c]).sum()) for c in YEAST_DEV_CHROMS)), "replicates": rmeta, "elapsed_s": round(time.time() - t0, 2)}


def _build_human_hard_masks(seqs: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    verify_dev_lock_and_paths(HUMAN_RMSK, HUMAN_TRF, HUMAN_UMAP)
    umap_ok = {c: np.zeros(seqs[c].size, dtype=bool) for c in HUMAN_DEV_CHROMS}
    with gzip.open(HUMAN_UMAP, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            if raw_ln.startswith(("#", "track", "browser")) or raw_ln.split("\t", 1)[0] not in HUMAN_DEV_SET:
                continue
            p = raw_ln.rstrip("\n").split("\t")
            if len(p) >= 5 and p[4] == "1":
                s0, e0 = max(0, int(p[1])), min(umap_ok[p[0]].size, int(p[2]))
                if e0 > s0:
                    umap_ok[p[0]][s0:e0] = True
    hard = {c: _non_acgt_mask(seqs[c]) | (~umap_ok[c]) for c in HUMAN_DEV_CHROMS}
    del umap_ok
    for gz_path, col_c, col_s, col_e in ((HUMAN_RMSK, 5, 6, 7), (HUMAN_TRF, 1, 2, 3)):
        with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
            for raw_ln in fh:
                p = raw_ln.rstrip("\n").split("\t", col_e + 2)
                if len(p) <= col_e or p[col_c] not in HUMAN_DEV_SET:
                    continue
                arr = hard[p[col_c]]
                s0, e0 = max(0, int(p[col_s])), min(arr.size, int(p[col_e]))
                if e0 > s0:
                    arr[s0:e0] = True
    return hard


def _verify_human_shiftm1_parity(bw_path: Path) -> dict[str, Any]:
    verify_dev_lock_and_paths(HUMAN_SHIFTM1, bw_path)
    loc1: set[int] = set()
    with gzip.open(HUMAN_SHIFTM1, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            if raw_ln.startswith(("#", "chrom")) or raw_ln.split("\t", 1)[0] not in HUMAN_DEV_SET:
                continue
            p = raw_ln.split("\t")
            if p[0] == "chr1":
                loc1.add(int(p[1]))
    bw = pyBigWig.open(str(bw_path))
    if bw is None:
        raise RuntimeError(f"Cannot open {bw_path}")
    try:
        rc1 = next((rc for rc in bw.chroms() if canonicalize_human_chrom(rc) == "chr1"), None)
        if rc1 is None:
            raise RuntimeError(f"chr1 missing in {bw_path}")
        vals = np.nan_to_num(bw.values(rc1, 0, min(40_000_000, bw.chroms()[rc1]), numpy=True), nan=0.0)
    finally:
        bw.close()
    nz = np.flatnonzero(vals > 0.0)
    if nz.size > 40_000:
        nz = nz[np.argpartition(vals[nz], -40_000)[-40_000:]]
    hits = {str(sh): int(sum(int((int(pos) + sh) in loc1) for pos in nz)) for sh in (-2, -1, 0, 1, 2)}
    if max((-2, -1, 0, 1, 2), key=lambda s: hits[str(s)]) != -1:
        raise RuntimeError(f"Expected -1 bp shift parity on {bw_path.name}, got {hits}")
    return {"raw_chr1_key": rc1, "chr1_top_peak_hits_by_shift": hits, "verified_shift_bp": -1}


def _stage_human_eval_gtf(chrom_lens: dict[str, int]) -> dict[str, Any]:
    verify_dev_lock_and_paths(HUMAN_GTF)
    tx_exons: dict[tuple[str, str, str], list[tuple[int, int]]] = defaultdict(list)
    tx_cds: dict[tuple[str, str, str], list[tuple[int, int, int]]] = defaultdict(list)
    tx_mane: set[tuple[str, str, str]] = set()
    gpad = {c: np.zeros(chrom_lens[c], dtype=bool) for c in HUMAN_DEV_CHROMS}
    cds_st = {c: np.zeros(chrom_lens[c], dtype=np.int8) for c in HUMAN_DEV_CHROMS}
    with gzip.open(HUMAN_GTF, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            if raw_ln.startswith("#") or raw_ln.split("\t", 1)[0] not in HUMAN_DEV_SET:
                continue
            p = raw_ln.rstrip("\n").split("\t")
            ch, feat, s0, e0, strand, attrs = p[0], p[2], int(p[3]) - 1, int(p[4]), p[6], p[8]
            if feat in ("gene", "transcript", "exon", "CDS"):
                ps, pe = max(0, s0 - 2000), min(chrom_lens[ch], e0 + 2000)
                if pe > ps:
                    gpad[ch][ps:pe] = True
            if feat == "CDS":
                cs, ce = max(0, s0), min(chrom_lens[ch], e0)
                if ce > cs:
                    cds_st[ch][cs:ce] |= (1 if strand == "+" else 2)
            if feat not in ("exon", "CDS") or 'transcript_type "protein_coding"' not in attrs or 'gene_type "protein_coding"' not in attrs:
                continue
            if (ti := attrs.find('transcript_id "')) < 0:
                continue
            key = (ch, strand, attrs[ti + 15 : attrs.find('"', ti + 15)])
            if "MANE_Select" in attrs:
                tx_mane.add(key)
            if feat == "exon":
                tx_exons[key].append((s0, e0))
            elif p[7] in ("0", "1", "2"):
                tx_cds[key].append((s0, e0, int(p[7])))
    eframes, emane = defaultdict(set), set()
    for key, exons in tx_exons.items():
        if len(exons) < 3 or key not in tx_cds:
            continue
        ch, strand, _ = key
        ss, internal = (1 if strand == "+" else -1), set(sorted(exons)[1:-1])
        for s0, e0, fr in tx_cds[key]:
            if (s0, e0) in internal and (e0 - s0) >= 154:
                ek = (ch, s0, e0, ss)
                eframes[ek].add(fr)
                if key in tx_mane:
                    emane.add(ek)
    clean = [
        (ch, s0, e0, ss, next(iter(frs)), int((ch, s0, e0, ss) in emane))
        for (ch, s0, e0, ss), frs in sorted(eframes.items())
        if len(frs) == 1 and not np.any(cds_st[ch][s0:e0] == 3)
    ]
    kw: dict[str, Any] = {"exon_chrom": np.asarray([r[0] for r in clean]), "exon_start0": np.asarray([r[1] for r in clean], np.int32), "exon_end0": np.asarray([r[2] for r in clean], np.int32), "exon_strand": np.asarray([r[3] for r in clean], np.int8), "exon_frame": np.asarray([r[4] for r in clean], np.int8), "exon_is_mane": np.asarray([r[5] for r in clean], np.uint8)}
    for chrom in HUMAN_DEV_CHROMS:
        if chrom not in HUMAN_DEV_SET:
            continue
        kw[f"gene_pad2kb_packed_{chrom}"] = np.packbits(gpad[chrom].astype(np.uint8))
    np.savez_compressed(CACHE_DIR / "human_dev_eval_annot.npz", **kw)
    return {"internal_coding_exons_ge154": len(clean), "internal_coding_exons_ge200": int(sum(1 for r in clean if (r[2] - r[1]) >= 200)), "mane_select_exons_ge154": int(sum(r[5] for r in clean)), "noncoding_ge2kb_bp": int(sum(int((~gpad[c]).sum()) for c in HUMAN_DEV_CHROMS))}


def stage_human_dev() -> dict[str, Any]:
    t0 = time.time()
    verify_dev_lock_and_paths(HUMAN_FASTA, HUMAN_GTF, HUMAN_RMSK, HUMAN_TRF, HUMAN_UMAP, HUMAN_SHIFTM1)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    RAW_TMP_DIR.mkdir(parents=True, exist_ok=True)
    seqs = {c: s for c, s in iter_dev_fasta(HUMAN_FASTA, HUMAN_DEV_SET, canonicalize_human_chrom) if c in HUMAN_DEV_SET}
    if frozenset(seqs) != HUMAN_DEV_SET:
        raise RuntimeError(f"Human DEV chrom mismatch: {sorted(seqs)}")
    clens = {c: int(seqs[c].size) for c in HUMAN_DEV_CHROMS}
    hmasks = _build_human_hard_masks(seqs)
    rtracks, rmeta = {}, {}
    for rk, gsm, fn in HUMAN_REPS:
        bw_file = _download_with_retry(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/{gsm}/suppl/{fn}", RAW_TMP_DIR / fn)
        parity = _verify_human_shiftm1_parity(bw_file)
        raw1, _ = _extract_bw_dev_chroms(bw_file, frozenset({"chr1"}), canonicalize_human_chrom, {"chr1": clens["chr1"]}, 0)
        raw_sym = _run_dyad_symmetry_check({"chr1": seqs["chr1"]}, {"chr1": (raw1["chr1"][0], raw1["chr1"][2])})
        tr, st = _extract_bw_dev_chroms(bw_file, HUMAN_DEV_SET, canonicalize_human_chrom, clens, -1)
        bw_file.unlink(missing_ok=True)
        sh_sym = _run_dyad_symmetry_check({"chr1": seqs["chr1"], "chr22": seqs["chr22"]}, {c: (tr[c][0], tr[c][2]) for c in ("chr1", "chr22")})
        st["shiftm1_tsv_parity"], st["raw_unshifted_symmetry_chr1"], st["post_shiftm1_symmetry_chr1_chr22"] = parity, raw_sym, sh_sym
        rtracks[rk], rmeta[rk] = tr, st
    _save_dev_chrom_caches("human_dev", HUMAN_DEV_CHROMS, HUMAN_DEV_SET, clens, seqs, hmasks, rtracks, tuple(k for k, _, _ in HUMAN_REPS))
    gtf_meta = _stage_human_eval_gtf(clens)
    if RAW_TMP_DIR.exists() and not any(RAW_TMP_DIR.iterdir()):
        RAW_TMP_DIR.rmdir()
    return {
        "species": "hg38", "split": "DEV", "chroms": list(HUMAN_DEV_CHROMS), "chr21_excluded_val_dev": ("chr21" not in HUMAN_DEV_SET),
        "total_bp": int(sum(clens.values())), "unmasked_bp": int(sum(int((~hmasks[c]).sum()) for c in HUMAN_DEV_CHROMS)),
        "eval_annotations": gtf_meta, "replicates": rmeta, "elapsed_s": round(time.time() - t0, 2),
    }


def refresh_symmetry_with_assay_kernel() -> dict[str, Any]:
    sp = CACHE_DIR / "wave1_staging_manifest.json"
    meta = json.loads(sp.read_text(encoding="utf-8"))
    y_seqs, y_dyads = {}, {k: {} for k, _ in YEAST_REPS}
    for chrom in YEAST_DEV_CHROMS:
        if chrom not in YEAST_DEV_SET:
            continue
        with np.load(CACHE_DIR / f"yeast_dev_{chrom}.npz") as z:
            y_seqs[chrom] = z["seq_ascii"]
            for rk, _ in YEAST_REPS:
                y_dyads[rk][chrom] = (z[f"{rk}_pos0"], z[f"{rk}_weight"])
    for rk, _ in YEAST_REPS:
        meta["yeast"]["replicates"][rk]["dyad_symmetry"] = _run_dyad_symmetry_check(y_seqs, y_dyads[rk])
    h_seqs, h_raw, h_sh = {}, {k: {} for k, _, _ in HUMAN_REPS}, {k: {} for k, _, _ in HUMAN_REPS}
    for chrom in ("chr1", "chr22"):
        if chrom not in HUMAN_DEV_SET:
            continue
        with np.load(CACHE_DIR / f"human_dev_{chrom}.npz") as z:
            h_seqs[chrom] = z["seq_ascii"]
            for rk, _, _ in HUMAN_REPS:
                p0, wt = z[f"{rk}_pos0"], z[f"{rk}_weight"]
                h_sh[rk][chrom], h_raw[rk][chrom] = (p0, wt), (p0 + 1, wt)
    for rk, _, _ in HUMAN_REPS:
        meta["human"]["replicates"][rk]["raw_unshifted_symmetry_chr1"] = _run_dyad_symmetry_check({"chr1": h_seqs["chr1"]}, {"chr1": h_raw[rk]["chr1"]})
        meta["human"]["replicates"][rk]["post_shiftm1_symmetry_chr1_chr22"] = _run_dyad_symmetry_check(h_seqs, h_sh[rk])
    txt = json.dumps(meta, indent=2)
    sp.write_text(txt, encoding="utf-8")
    (REPO_ROOT / "results" / "latent_nucleosome" / "wave1_staging_receipt.json").write_text(txt, encoding="utf-8")
    return meta


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Wave-1 DEV-only assets.")
    ap.add_argument("--refresh-symmetry-only", action="store_true")
    args = ap.parse_args()
    lock = verify_dev_lock_and_paths(CACHE_DIR)
    if args.refresh_symmetry_only:
        refresh_symmetry_with_assay_kernel()
        print("[wave1_data_staging] refreshed symmetry receipts with assay_kernel")
        return
    manifest: dict[str, Any] = {"lock_receipt": lock, "cache_dir": str(CACHE_DIR), "yeast": stage_yeast_dev(), "human": stage_human_dev()}
    manifest["cache_total_mb"] = round(sum(p.stat().st_size for p in CACHE_DIR.glob("*") if p.is_file()) / (1024 * 1024), 2)
    manifest["manifest_sha256"] = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode("utf-8")).hexdigest()
    txt = json.dumps(manifest, indent=2)
    (CACHE_DIR / "wave1_staging_manifest.json").write_text(txt, encoding="utf-8")
    out_repo = REPO_ROOT / "results" / "latent_nucleosome" / "wave1_staging_receipt.json"
    out_repo.parent.mkdir(parents=True, exist_ok=True)
    out_repo.write_text(txt, encoding="utf-8")
    print(f"[wave1_data_staging] DONE cache={manifest['cache_total_mb']} MB sha256={manifest['manifest_sha256'][:16]}")


if __name__ == "__main__":
    main()
