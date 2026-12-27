"""Stage 1 (first task, Steer 103) — Base-level `sacCer2 -> sacCer3` liftover of `GSE36063`.

Strictly `DEV`-only (8 chromosomes in `splits/yeast_chrom_splits.tsv`).
  - Aligns local `data/ref/sacCer2_chromFa.tar.gz` (8 DEV chroms ONLY) to `sacCer3_dev.fa.gz`
    via `minimap2 -x asm5 -c --eqx --secondary=no -t 4`.
  - Lifts ALL four staged `GSE36063` `DEV` tables (dyads + controls) base-by-base.
  - Requires an IDENTICAL 147 bp sequence (`[pos-73, pos+73]`) in both builds; drops & logs
    unmapped, ambiguous, and sequence-mismatched loci explicitly.
  - Verifies `GSE97290` `H3Q85C` rep1–3 bigWig chromosome lengths against `sacCer3_dev`.

Outputs:
  - `/home/oliver/data/weft_phase_ext/rotational_origin_dev/saccharomyces/lifted_saccer3/*.tsv.gz`
  - `results/origin_stage1_yeast_liftover.json`
"""
from __future__ import annotations

import gzip
import json
import re
import subprocess
import sys
import tarfile
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og

EXT_DIR = Path("/home/oliver/data/weft_phase_ext/rotational_origin_dev")
SACCER2_TAR = REPO_ROOT / "data/ref/sacCer2_chromFa.tar.gz"
SACCER3_DEV_FA = EXT_DIR / "saccharomyces/sacCer3_dev.fa.gz"
LIFT_OUT_DIR = EXT_DIR / "saccharomyces/lifted_saccer3"
OUT_JSON = REPO_ROOT / "results/origin_stage1_yeast_liftover.json"
MINIMAP2 = "/home/oliver/micromamba/envs/chimera/bin/minimap2"
HW = 73

GSE36063_TABLES = (
    "yeast_gse36063_dev_dyads.tsv.gz",
    "yeast_gse36063_dev_ctrls.tsv.gz",
    "yeast_gse36063_dev_matched_dyads.tsv.gz",
    "yeast_gse36063_dev_matched_ctrls.tsv.gz",
)

_CIGAR_RE = re.compile(r"(\d+)([=XIDM])")


def _load_saccer3_dev(path: Path) -> dict[str, str]:
    og.refuse_reserved_path(path)
    out: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                nm = og.norm_yeast_chrom(line[1:].strip().split()[0])
                cur = nm if nm in og.YEAST_DEV_CHROMS else None
                buf = []
            elif cur is not None:
                buf.append(line.strip().upper())
        if cur is not None:
            out[cur] = "".join(buf)
    return out


def _build_base_maps(s3_seqs: dict[str, str]) -> tuple[dict[str, str], dict[str, np.ndarray]]:
    """Return `(s2_seqs, offset_map)` where `sacCer3_pos0 = sacCer2_pos0 + offset_map[c][sacCer2_pos0]`."""
    s2_seqs: dict[str, str] = {}
    offsets = {}
    unmapped_sentinel = 10 ** 9
    with tempfile.TemporaryDirectory() as td:
        sc2_fa = Path(td) / "sacCer2_dev.fa"
        with tarfile.open(SACCER2_TAR, "r:gz") as tar, sc2_fa.open("w", encoding="ascii") as out_fh:
            for member in tar.getmembers():
                nm = member.name.rsplit("/", 1)[-1]
                if not nm.endswith(".fa"):
                    continue
                chrom = nm[:-3]
                if chrom not in og.YEAST_DEV_CHROMS:
                    continue
                raw = tar.extractfile(member)
                if raw is None:
                    continue
                txt = raw.read().decode("ascii")
                out_fh.write(txt)
                lines = txt.splitlines()
                s2_seqs[chrom] = "".join(lines[1:]).upper()
        for c in og.YEAST_DEV_CHROMS:
            if c not in s2_seqs:
                raise RuntimeError(f"Missing DEV chrom {c} in {SACCER2_TAR}")
            offsets[c] = np.full(len(s2_seqs[c]), unmapped_sentinel, dtype=np.int64)
        res = subprocess.run(
            [MINIMAP2, "-x", "asm5", "-c", "--eqx", "--secondary=no", "-t", "4", str(SACCER3_DEV_FA), str(sc2_fa)],
            capture_output=True, text=True, check=True,
        )
        cov = {c: np.zeros(len(s2_seqs[c]), dtype=np.uint8) for c in og.YEAST_DEV_CHROMS}
        for line in res.stdout.splitlines():
            if not line:
                continue
            cols = line.split("\t")
            qname, rname, strand = cols[0], cols[5], cols[4]
            if qname != rname or qname not in og.YEAST_DEV_CHROMS or strand != "+":
                continue
            if int(cols[10]) < 20000:
                continue
            qpos, rpos = int(cols[2]), int(cols[7])
            cg_tag = next((x[5:] for x in cols[12:] if x.startswith("cg:Z:")), None)
            if cg_tag is None:
                continue
            o = offsets[qname]
            cv = cov[qname]
            for n_s, op in _CIGAR_RE.findall(cg_tag):
                n = int(n_s)
                if op in ("=", "X", "M"):
                    o[qpos : qpos + n] = rpos - qpos
                    cv[qpos : qpos + n] = np.minimum(cv[qpos : qpos + n] + 1, 250)
                    qpos += n
                    rpos += n
                elif op == "I":
                    qpos += n
                else:
                    rpos += n
        for c in og.YEAST_DEV_CHROMS:
            offsets[c][cov[c] != 1] = unmapped_sentinel
    return s2_seqs, offsets


def _lift_table(
    src_gz: Path,
    dst_gz: Path,
    s2_seqs: dict[str, str],
    s3_seqs: dict[str, str],
    offsets: dict[str, np.ndarray],
) -> dict:
    og.refuse_reserved_path(src_gz)
    og.refuse_reserved_path(dst_gz)
    dst_gz.parent.mkdir(parents=True, exist_ok=True)
    unmapped_sentinel = 10 ** 9
    totals = Counter()
    per_chrom: dict[str, dict] = {c: Counter() for c in og.YEAST_DEV_CHROMS}
    offset_hists: dict[str, Counter] = {c: Counter() for c in og.YEAST_DEV_CHROMS}

    with gzip.open(src_gz, "rt", encoding="ascii") as inp, gzip.open(dst_gz, "wt", encoding="ascii") as out:
        out.write("chrom\tpos0_sacCer3\tpos0_sacCer2\tdelta_bp\tscore\n")
        for line in inp:
            s = line.strip()
            if not s or s.startswith("chrom") or s.startswith("#"):
                continue
            ch = og.extract_yeast_dev_chrom(s, 0)
            if ch is None:
                totals["non_dev_skipped"] += 1
                continue
            parts = s.split("\t")
            p2 = int(parts[1])
            sc = parts[2] if len(parts) > 2 else "0.0"
            totals["input_dev"] += 1
            per_chrom[ch]["input"] += 1
            o_arr = offsets[ch]
            if p2 < HW or p2 + HW + 1 > len(s2_seqs[ch]):
                totals["dropped_edge_s2"] += 1
                per_chrom[ch]["dropped_edge"] += 1
                continue
            delta = int(o_arr[p2])
            if delta >= unmapped_sentinel // 2:
                totals["dropped_unmapped_or_multihit"] += 1
                per_chrom[ch]["dropped_unmapped"] += 1
                continue
            p3 = p2 + delta
            if p3 < HW or p3 + HW + 1 > len(s3_seqs[ch]):
                totals["dropped_edge_s3"] += 1
                per_chrom[ch]["dropped_edge"] += 1
                continue
            if delta != 0:
                totals["moved_nonzero"] += 1
                per_chrom[ch]["moved_nonzero"] += 1
            if abs(delta) >= 2:
                totals["moved_ge_2bp"] += 1
                per_chrom[ch]["moved_ge_2bp"] += 1
            # MANDATORY Steer 103 check: identical 147 bp sequence in both builds!
            w2 = s2_seqs[ch][p2 - HW : p2 + HW + 1]
            w3 = s3_seqs[ch][p3 - HW : p3 + HW + 1]
            if w2 != w3:
                totals["dropped_seq147_mismatch"] += 1
                per_chrom[ch]["dropped_seq147_mismatch"] += 1
                continue
            totals["kept_identical_147bp"] += 1
            per_chrom[ch]["kept"] += 1
            offset_hists[ch][delta] += 1
            out.write(f"{ch}\t{p3}\t{p2}\t{delta}\t{sc}\n")

    return {
        "source": str(src_gz),
        "lifted_path": str(dst_gz),
        "lifted_sha256": og.sha256_file(dst_gz),
        "totals": dict(totals),
        "per_chrom": {
            c: {
                **dict(per_chrom[c]),
                "top_offsets": [[int(k), int(v)] for k, v in offset_hists[c].most_common(5)],
                "offset_range": (
                    [int(min(offset_hists[c])), int(max(offset_hists[c]))]
                    if offset_hists[c] else None
                ),
            }
            for c in og.YEAST_DEV_CHROMS
        },
    }


def _check_gse97290_lengths(s3_seqs: dict[str, str]) -> dict:
    h3_dir = EXT_DIR / "yeast_h3q85c_gse97290"
    out = {}
    for fn in ("GSM2561057_Dyads_H3_CC_rep_1.bw", "GSM2561058_Dyads_H3_CC_rep_2.bw", "GSM2561059_Dyads_H3_CC_rep_3.bw"):
        bw = pyBigWig.open(str(h3_dir / fn))
        chr_map = bw.chroms()
        bw.close()
        checks = {}
        all_ok = True
        for c in og.YEAST_DEV_CHROMS:
            bw_len = chr_map.get(c)
            s3_len = len(s3_seqs[c])
            ok = (bw_len == s3_len)
            all_ok = all_ok and ok
            checks[c] = {"bw_len": bw_len, "sacCer3_len": s3_len, "exact_match": ok}
        out[fn] = {"all_8_dev_exact_match": all_ok, "chroms": checks}
    return out


def main() -> None:
    t0 = time.time()
    guard_info = og.enforce_origin_dev_lock()
    print("[Steer 103] Building base-level sacCer2 -> sacCer3 DEV liftover maps...", flush=True)
    s3_seqs = _load_saccer3_dev(SACCER3_DEV_FA)
    s2_seqs, offsets = _build_base_maps(s3_seqs)

    tables_out = {}
    for fn in GSE36063_TABLES:
        src = REPO_ROOT / "data/staged" / fn
        dst = LIFT_OUT_DIR / fn.replace(".tsv.gz", "_sacCer3_lifted.tsv.gz")
        info = _lift_table(src, dst, s2_seqs, s3_seqs, offsets)
        t = info["totals"]
        print(
            f"  {fn}: in={t.get('input_dev', 0):,} moved={t.get('moved_nonzero', 0):,} "
            f"moved>=2bp={t.get('moved_ge_2bp', 0):,} seq_drop={t.get('dropped_seq147_mismatch', 0):,} "
            f"unmap={t.get('dropped_unmapped_or_multihit', 0):,} kept={t.get('kept_identical_147bp', 0):,}",
            flush=True,
        )
        tables_out[fn] = info

    print("[Steer 103] Verifying GSE97290 H3Q85C rep1-3 bigWig lengths vs sacCer3 DEV...", flush=True)
    gse97290_check = _check_gse97290_lengths(s3_seqs)
    for fn, v in gse97290_check.items():
        print(f"  {fn}: all_8_dev_exact_match={v['all_8_dev_exact_match']}", flush=True)

    rss_dec = og.rss_gb_decimal()
    out = {
        "stage": "STAGE1_YEAST_LIFTOVER_STEER103",
        "guard_info": guard_info,
        "gse36063_lifted_tables": tables_out,
        "gse97290_saccer3_length_check": gse97290_check,
        "policy": "Equal chromosome length is never proof of coordinate identity; lifted dyads & controls require exact 147 bp sequence match.",
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE liftover in {out['elapsed_sec']}s, peak RSS = {rss_dec:.3f} GB (decimal) -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
