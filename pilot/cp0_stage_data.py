#!/usr/bin/env python3
"""CP0 G0.3: Stage Stage-1 references, masks, and experimental tracks locally (<= 15 GB ceiling).

Supports --tier small (<= 40 MB files for G0.2 nulls, masks, yeast, mouse unique dyads)
and --tier large (multi-hundred-MB / GB human/mouse tracks) or --tier all.
Uses resumable .part -> atomic rename downloads and records exact sizes & transfer speeds
in results/cp0_downloads.json. Does NOT compute any CP1/G1 statistics.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import subprocess
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_downloads.json"

SMALL_DOWNLOADS = [
    ("hg19ToHg38_chain", "ref/hg19ToHg38.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"),
    ("hg18ToHg38_chain", "ref/hg18ToHg38.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz"),
    ("mfervidus_fna", "ref/mfervidus.fna.gz", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/166/095/GCF_000166095.1_ASM16609v1/GCF_000166095.1_ASM16609v1_genomic.fna.gz"),
    ("ecoli_k12_fna", "ref/ecoli_k12.fna.gz", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"),
    ("sacCer2_simpleRepeat", "ref/sacCer2_simpleRepeat.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer2/database/simpleRepeat.txt.gz"),
    ("sacCer2_chromFa", "ref/sacCer2_chromFa.tar.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer2/bigZips/chromFa.tar.gz"),
    ("gse36063_brogaard_unique", "tracks/GSE36063_brogaard_unique.txt", "https://pmc.ncbi.nlm.nih.gov/articles/instance/3786739/bin/NIHMS370046-supplement-5.txt"),
    ("hg38_umap_k50", "ref/hg38_k50.umap.bed.gz", "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz"),
    ("mm9_umap_k50", "ref/mm9_k50.umap.bed.gz", "https://bismap.hoffmanlab.org/raw/mm9/k50.umap.bed.gz"),
    ("hg38_simpleRepeat", "ref/hg38_simpleRepeat.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/simpleRepeat.txt.gz"),
    ("mm9_simpleRepeat", "ref/mm9_simpleRepeat.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/simpleRepeat.txt.gz"),
    ("gse82127_chem_unique", "tracks/GSM2183909_unique.map_95pc.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183909/suppl/GSM2183909_unique.map_95pc.txt.gz"),
]

LARGE_DOWNLOADS = [
    ("gse296340_ns_rep1_umap", "tracks/GSM8968767_Hela-NS-chem-1_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968767/suppl/GSM8968767_Hela-NS-chem-1_umap.bw"),
    ("gse296340_ns_rep2_umap", "tracks/GSM8968768_Hela-NS-chem-2_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968768/suppl/GSM8968768_Hela-NS-chem-2_umap.bw"),
    ("gse296340_m_rep1_umap", "tracks/GSM8968769_Hela-M-chem-1_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968769/suppl/GSM8968769_Hela-M-chem-1_umap.bw"),
    ("gse296340_m_rep2_umap", "tracks/GSM8968770_Hela-M-chem-2_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968770/suppl/GSM8968770_Hela-M-chem-2_umap.bw"),
    ("gse36979_mnase_147", "tracks/GSE36979_mnase_mids_combined_147.wig.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36979/suppl/GSE36979_mnase_mids_combined_147.wig.gz"),
    ("mm9_fa_gz", "ref/mm9.fa.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/mm9.fa.gz"),
    ("mm9_chromOut_rmsk", "ref/mm9_chromOut.tar.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/chromOut.tar.gz"),
    ("gse82127_chem_ncpscore", "tracks/GSM2183909_Chemical_NCPscore.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183909/suppl/GSM2183909_Chemical_NCPscore.txt.gz"),
    ("gse82127_mnase_h4_score", "tracks/GSM2183910_MNase-H4_centerScore.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183910/suppl/GSM2183910_MNase-H4_centerScore.txt.gz"),
]


def download_one(item: tuple[str, str, str]) -> dict:
    key, rel, url = item
    dest = DATA_DIR / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        sz = dest.stat().st_size
        return {"key": key, "path": str(dest), "url": url, "status": "CACHED", "bytes": sz, "mb": round(sz / 1e6, 2), "sec": 0.0, "mb_per_s": None}

    part = dest.with_suffix(dest.suffix + ".part")
    pre_bytes = part.stat().st_size if part.exists() else 0
    t0 = time.time()
    cmd = ["curl", "-4", "-fSL", "-C", "-", "--retry", "4", "--retry-delay", "3", "-A", "Mozilla/5.0 weft-phase-cp0", "-o", str(part), url]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = max(time.time() - t0, 1e-3)
    if proc.returncode != 0 or not part.exists() or part.stat().st_size == 0:
        return {"key": key, "path": str(dest), "url": url, "status": f"FAILED (rc={proc.returncode}): {proc.stderr.strip()[:200]}", "bytes": 0, "mb": 0.0, "sec": round(dt, 2), "mb_per_s": 0.0}

    part.rename(dest)
    sz = dest.stat().st_size
    delta_mb = max(sz - pre_bytes, 0) / 1e6
    return {"key": key, "path": str(dest), "url": url, "status": "OK", "bytes": sz, "mb": round(sz / 1e6, 2), "sec": round(dt, 2), "mb_per_s": round(delta_mb / dt, 3)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", choices=["small", "large", "all"], default="small")
    args = ap.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    sym_dir = DATA_DIR / "shared"
    sym_dir.mkdir(parents=True, exist_ok=True)
    for name, target in [
        ("hg38.fa.gz", "/home/oliver/data/weft_shared/hg38.fa.gz"),
        ("hg38_rmsk.txt.gz", "/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz"),
        ("hg19_rmsk.txt.gz", "/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz"),
        ("pcawg", "/home/oliver/code/WEFT/data/pcawg"),
        ("nonpcawg", "/home/oliver/code/WEFT/data/nonpcawg"),
    ]:
        link = sym_dir / name
        if not link.exists() and Path(target).exists():
            link.symlink_to(target)

    items = SMALL_DOWNLOADS if args.tier == "small" else (LARGE_DOWNLOADS if args.tier == "large" else SMALL_DOWNLOADS + LARGE_DOWNLOADS)
    existing = {}
    if OUT_JSON.exists():
        try:
            for r in json.loads(OUT_JSON.read_text()).get("items", []):
                existing[r["key"]] = r
        except Exception:
            pass

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        for res in ex.map(download_one, items):
            print(f"[{res['status']:6s}] {res['key']:26s}  {res['mb']:8.2f} MB  ({res['sec']}s, {res['mb_per_s']} MB/s)", flush=True)
            existing[res["key"]] = res

    all_res = list(existing.values())
    total_bytes = sum(r["bytes"] for r in all_res)
    report = {
        "tier_last_run": args.tier,
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / 1e9, 3),
        "within_15gb_ceiling": total_bytes <= 15_000_000_000,
        "failed": [r["key"] for r in all_res if r["status"] not in ("OK", "CACHED")],
        "items": all_res,
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nTotal staged so far: {report['total_gb']} GB (<= 15 GB: {report['within_15gb_ceiling']}); failed: {report['failed']}", flush=True)


if __name__ == "__main__":
    main()
