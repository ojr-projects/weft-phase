#!/usr/bin/env python3
"""CP0 G0.3 Part 1: Local cache, environment, and live download URL/size verification.

Reads zero mutation/dyad coordinate splits (pure metadata/filesystem/HTTP HEAD & GEO index check).
Writes results/cp0_inventory.json.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = REPO_ROOT / "results" / "cp0_inventory.json"


def run_cmd(cmd: list[str]) -> str:
    try:
        return subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True, timeout=15).strip()
    except Exception as exc:
        return f"ERROR: {exc}"


def list_dir_sizes(root: Path, max_depth: int = 2) -> list[dict]:
    items = []
    if not root.exists():
        return items
    for dirpath, dirnames, filenames in os.walk(root):
        rel = Path(dirpath).relative_to(root)
        depth = 0 if str(rel) == "." else len(rel.parts)
        if depth > max_depth:
            dirnames[:] = []
            continue
        for fn in sorted(filenames):
            fp = Path(dirpath) / fn
            try:
                sz = fp.stat().st_size
            except OSError:
                sz = -1
            items.append({"path": str(fp), "bytes": sz, "mb": round(sz / 1e6, 2) if sz >= 0 else None})
    return items


def http_head(url: str, timeout: int = 20) -> dict:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "weft-phase-cp0/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "url": url,
                "status": resp.status,
                "bytes": int(cl) if cl and cl.isdigit() else None,
                "mb": round(int(cl) / 1e6, 2) if cl and cl.isdigit() else None,
            }
    except Exception as exc:
        return {"url": url, "status": f"ERROR: {exc}", "bytes": None, "mb": None}


def fetch_text(url: str, timeout: int = 25, max_bytes: int = 400_000) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "weft-phase-cp0/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read(max_bytes).decode("utf-8", errors="replace")


def inspect_geo_series(gse: str) -> dict:
    prefix = gse[:-3] + "nnn"
    suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    soft_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=quick"
    info: dict = {"gse": gse, "suppl_url": suppl_url, "suppl_files": [], "meta": {}}
    try:
        html = fetch_text(suppl_url)
        for line in html.splitlines():
            m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2})\s+([0-9.]+[KMG]?|-)', line)
            if m and not m.group(1).startswith("/") and "Parent" not in m.group(2):
                info["suppl_files"].append({"name": m.group(1), "date": m.group(3), "size_str": m.group(4)})
    except Exception as exc:
        info["suppl_error"] = str(exc)

    try:
        txt = fetch_text(soft_url, max_bytes=120_000)
        keep_keys = (
            "!Series_title",
            "!Series_summary",
            "!Series_overall_design",
            "!Series_status",
            "!Series_submission_date",
            "!Series_supplementary_file",
            "!Series_relation",
            "!Series_sample_id",
        )
        for line in txt.splitlines():
            for k in keep_keys:
                if line.startswith(k + " = "):
                    val = line.split(" = ", 1)[1].strip()
                    info["meta"].setdefault(k.lstrip("!"), []).append(val)
    except Exception as exc:
        info["soft_error"] = str(exc)
    return info


def main() -> None:
    report: dict = {
        "disk_df_root": run_cmd(["df", "-h", "/"]),
        "mem_free": run_cmd(["free", "-h"]),
        "python_envs": {},
        "bio_tools": {},
        "local_caches": {},
        "geo_series": {},
        "reference_urls": {},
    }

    for env in ["bench", "chimera", "tools", "spliceai"]:
        py = Path(f"/home/oliver/micromamba/envs/{env}/bin/python")
        if py.exists():
            code = (
                "import json; mods=['numpy','scipy','pandas','matplotlib','sklearn','pyBigWig','pysam','pyfaidx']; "
                "out={}; "
                "\nfor m in mods:\n"
                " try: mod=__import__(m); out[m]=getattr(mod,'__version__','ok')\n"
                " except Exception: out[m]=None\n"
                "print(json.dumps(out))"
            )
            res = run_cmd([str(py), "-c", code])
            try:
                report["python_envs"][env] = json.loads(res)
            except Exception:
                report["python_envs"][env] = res

    for tool in ["liftOver", "bedtools", "samtools", "bigWigToBedGraph", "trf", "tabix", "bgzip", "curl", "wget"]:
        found = shutil.which(tool)
        if not found:
            hits = list(Path("/home/oliver/micromamba/envs").glob(f"*/bin/{tool}"))
            found = str(hits[0]) if hits else None
        report["bio_tools"][tool] = found

    for label, p in [
        ("weft_shared", Path("/home/oliver/data/weft_shared")),
        ("weft_data", Path("/home/oliver/code/WEFT/data")),
        ("chip_downloads", Path("/home/oliver/data/chip/_downloads")),
    ]:
        report["local_caches"][label] = list_dir_sizes(p, max_depth=2)

    for gse in ["GSE36063", "GSE82127", "GSE296340", "GSE36979"]:
        report["geo_series"][gse] = inspect_geo_series(gse)

    ref_urls = {
        "hg19ToHg38_chain": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
        "hg38_umap_k50": "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz",
        "hg38_umap_k50_bw": "https://bismap.hoffmanlab.org/raw/hg38/k50.Unique.Mappability.bb",
        "hg38_simpleRepeat_trf": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/simpleRepeat.txt.gz",
        "mm10_fa_gz": "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.fa.gz",
        "mm9_fa_gz": "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/mm9.fa.gz",
        "mm10_simpleRepeat_trf": "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/simpleRepeat.txt.gz",
        "mm9_simpleRepeat_trf": "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/simpleRepeat.txt.gz",
        "mm10_rmsk": "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz",
        "mm9_rmsk": "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/rmsk.txt.gz",
        "mm10_umap_k50_bed": "https://bismap.hoffmanlab.org/raw/mm10/k50.umap.bed.gz",
        "sacCer3_fa_gz": "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/sacCer3.fa.gz",
        "sacCer3_simpleRepeat_trf": "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/database/simpleRepeat.txt.gz",
        "ecoli_k12_fna_gz": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz",
        "mfervidus_fna_gz": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/166/095/GCF_000166095.1_ASM16609v1/GCF_000166095.1_ASM16609v1_genomic.fna.gz",
    }
    for k, url in ref_urls.items():
        report["reference_urls"][k] = http_head(url)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    print("\n=== PYTHON ENVS ===")
    for k, v in report["python_envs"].items():
        print(f"  {k}: {v}")
    print("\n=== BIO TOOLS ===")
    for k, v in report["bio_tools"].items():
        print(f"  {k}: {v}")
    print("\n=== GEO SERIES SUPPL ===")
    for gse, info in report["geo_series"].items():
        title = info.get("meta", {}).get("Series_title", ["?"])[0]
        print(f"  {gse}: {title}")
        for f in info.get("suppl_files", []):
            print(f"    {f['name']}  ({f['size_str']})")
    print("\n=== REFERENCE URLS ===")
    for k, v in report["reference_urls"].items():
        print(f"  {k:26s}: status={v['status']}  mb={v['mb']}")


if __name__ == "__main__":
    main()
