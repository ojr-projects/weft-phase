#!/usr/bin/env python3
"""Verify 100% DEV Staging Parity for Unified `stage_corduroy_final_assets.py`.

Re-stages all 7 DEV asset families from raw sources into temporary scratch (leaving all
committed/cached DEV files untouched) and verifies exact array-for-array / decompressed-SHA256
parity against the canonical DEV reference caches.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from investigations.stage_corduroy_final_assets import (
    DATA_DIR,
    K_TWINS_CACHE,
    STAGE2B_CACHE,
    STAGED_DIR,
    FastChainLiftOverAnySplit,
    _load_gencode_tss_tes_any_split,
    load_hg19_seqs_for_split,
    load_hg38_seqs_for_split,
    split_chroms_tuple,
    stage_hg38_masks_for_split,
    stage_mnase_for_split,
    stage_pfv_for_split,
    stage_proseq_gse144786_for_split,
    stage_proseq_gse89230_for_split,
    stage_sbs17b_for_split,
    stage_uv_for_split,
)

RES_DIR = REPO_ROOT / "investigations" / "structural_decomposition" / "results"
OUT_JSON = RES_DIR / "verify_final_stage_dev_parity.json"


def _gunzip_sha256(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    n_lines = 0
    with gzip.open(path, "rb") as fh:
        for line in fh:
            h.update(line)
            n_lines += 1
    return n_lines, h.hexdigest()


def _compare_npz(cand_p: Path, ref_p: Path, keys: list[str] | None = None) -> dict:
    zc = np.load(cand_p)
    zr = np.load(ref_p)
    use_keys = sorted(zc.files) if keys is None else keys
    n_ok = 0
    bad = []
    for k in use_keys:
        if k not in zc.files or k not in zr.files or not np.array_equal(zc[k], zr[k]):
            bad.append(k)
        else:
            n_ok += 1
    return {"exact": len(bad) == 0, "n_checked": len(use_keys), "n_equal": n_ok, "mismatched_keys": bad[:10]}


def _compare_proseq_canonical(cand_p: Path, ref_p: Path, chroms: tuple[str, ...]) -> dict:
    """Compare PRO-seq `(pos, strand)` pairs canonically sorted by `lexsort((strand, pos))`.

    Handles unstable `np.argsort(pos)` tie-ordering when opposite strands share identical hg38 coordinates.
    """
    zc = np.load(cand_p)
    zr = np.load(ref_p)
    prefixes = sorted({k.rsplit("__", 2)[0] for k in zc.files if k.endswith("__p")})
    n_pairs = 0
    n_exact_raw = 0
    n_exact_canon = 0
    bad_canon = []
    for pref in prefixes:
        for c in chroms:
            kp, ks = f"{pref}__{c}__p", f"{pref}__{c}__s"
            n_pairs += 1
            pc, sc = zc[kp], zc[ks]
            pr, sr = zr[kp], zr[ks]
            if np.array_equal(pc, pr) and np.array_equal(sc, sr):
                n_exact_raw += 1
                n_exact_canon += 1
                continue
            oc = np.lexsort((sc, pc)) if pc.size else np.empty(0, dtype=np.int64)
            or_ = np.lexsort((sr, pr)) if pr.size else np.empty(0, dtype=np.int64)
            if np.array_equal(pc[oc], pr[or_]) and np.array_equal(sc[oc], sr[or_]):
                n_exact_canon += 1
            else:
                bad_canon.append(pref + "__" + c)
    return {
        "exact": len(bad_canon) == 0,
        "n_pairs": n_pairs,
        "n_exact_raw": n_exact_raw,
        "n_exact_canonical": n_exact_canon,
        "mismatched_pairs": bad_canon[:10],
    }


def main() -> None:
    enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))
    t0 = time.time()
    caller = Path(__file__)
    chroms = split_chroms_tuple("DEV")
    checks = {}

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        hg38_seqs = load_hg38_seqs_for_split("DEV", chroms)
        hg19_seqs = load_hg19_seqs_for_split("DEV", chroms)
        fast_lo = FastChainLiftOverAnySplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", chroms, "DEV")
        tx_tuple = _load_gencode_tss_tes_any_split("DEV", chroms)

        # 1. hg38 masks
        c_mask = stage_hg38_masks_for_split("DEV", chroms, hg38_seqs, caller, out_dir=tmp)
        checks["hg38_masks"] = _compare_npz(c_mask, K_TWINS_CACHE / "hg38_dev_masks.npz")
        zm = np.load(c_mask)
        win147_ok = {c: zm[f"win_{c}"] for c in chroms}
        win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in chroms}

        # 2. SBS17b
        c_s17 = stage_sbs17b_for_split("DEV", chroms, hg38_seqs, win147_ok, caller, fast_lo=fast_lo, hg19_seqs=hg19_seqs, out_dir=tmp)
        s17_keys = [f"SBS17b__{c}__p" for c in chroms] + [f"SBS17b__{c}__d" for c in chroms]
        checks["sbs17b"] = _compare_npz(c_s17, K_TWINS_CACHE / "track1_dev_win147.npz", keys=s17_keys)

        # 3. PFV WT & Naked
        for arm in ("PFV_Cellular_WT_hg38", "PFV_InVitro_NakedDNA_hg38"):
            cp = stage_pfv_for_split(arm, "DEV", chroms, hg38_seqs, win147_ok, caller, out_dir=tmp)
            checks[arm] = _compare_npz(cp, K_TWINS_CACHE / f"track2_{arm}_dev.npz")

        # 4. UV CPD Cell & Naked
        for arm in ("UV_CPD_Cellular_GSE119249", "UV_CPD_NakedDNA_GSE119249"):
            cu = stage_uv_for_split(arm, "DEV", chroms, hg38_seqs, win147_ok, caller, fast_lo=fast_lo, out_dir=tmp)
            checks[arm] = _compare_npz(cu, K_TWINS_CACHE / f"track4_{arm}_dev.npz")

        # 5. GSE36979 MNase
        c_mn = stage_mnase_for_split("DEV", chroms, hg38_seqs, win147_ok, out_dir=tmp)
        r_mn = STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz"
        nl_c, sh_c = _gunzip_sha256(c_mn)
        nl_r, sh_r = _gunzip_sha256(r_mn)
        checks["gse36979_mnase"] = {
            "exact": (nl_c == nl_r) and (sh_c == sh_r),
            "n_lines_cand": nl_c,
            "n_lines_ref": nl_r,
            "sha256_cand": sh_c,
            "sha256_ref": sh_r,
        }

        # 6. GSE89230 PRO-seq
        c_p89 = stage_proseq_gse89230_for_split("DEV", chroms, hg38_seqs, win501, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, out_dir=tmp)
        checks["proseq_gse89230"] = _compare_npz(c_p89, STAGE2B_CACHE / "proseq_gse89230_dev.npz")

        # 7. GSE144786 DLD-1 PRO-seq (>=2 reads)
        c_p144 = stage_proseq_gse144786_for_split("DEV", chroms, hg38_seqs, win501, caller, fast_lo=fast_lo, tx_tuple=tx_tuple, out_dir=tmp)
        checks["proseq_gse144786_ge2"] = _compare_proseq_canonical(c_p144, STAGE2B_CACHE / "proseq_gse144786_dev.npz", chroms)

    all_pass = all(v["exact"] for v in checks.values())
    out = {"all_exact_parity": all_pass, "elapsed_sec": time.time() - t0, "checks": checks}
    RES_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    for k, v in checks.items():
        print(f"  [PARITY] {k}: exact={v['exact']} ({v})", flush=True)
    print(f"[COMPLETE] all_exact_parity={all_pass} in {out['elapsed_sec']:.1f}s -> {OUT_JSON}", flush=True)
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
