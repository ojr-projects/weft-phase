"""Stage 0b — Download & Verify `DEV`-Only Reference Panels for `rotational_origin` (~1.9 GB total).

Strict guards (`origin_guard.py`):
  - Passes EVERY URL and destination path through `og.refuse_reserved_path(...)`
    (hard-blocks `Conringia planisiliqua`, `VAL_DEV`, `VAULT_FINAL`, `chr18`, `chr20`).
  - Verifies 1-to-1 `sacCer2 -> sacCer3` chromosome crosswalk against `splits/yeast_chrom_splits.tsv`
    and writes a `DEV`-ONLY 8-chromosome `sacCer3_dev.fa.gz` (`chrI,III,V,VII,IX,XI,XIII,XV`).
  - Downloads `GSE75071` methylomes (`allc`) & `fpkm` expression strictly for retained species
    (`A. thaliana`, `A. lyrata`, `C. rubella`, `B. rapa`) + `DEV` loss (`E. salsugineum`).
  - Downloads `GSE97290` `H3Q85C` chemical-cleavage dyad bigWigs (`rep1-3`, kept separate from `H4S47C`).
  - Downloads open `CEPH` phased 3-generation DNMs (`quinlan-lab/ceph-dnm-manuscript`).
  - Records exact byte sizes and SHA256s in `results/origin_stage0_staging_manifest.json`.
"""
from __future__ import annotations

import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og

EXT_OUT = Path("/home/oliver/data/weft_phase_ext/rotational_origin_dev")
MANIFEST_OUT = REPO_ROOT / "results" / "origin_stage0_staging_manifest.json"
MAX_TOTAL_BYTES = 5 * 1024 * 1024 * 1024  # 5 GB hard cap (<< 15 GB local ceiling)

# Exact verified NCBI FTP bases (from Stage-0 API probe)
SACCHAROMYCES_ASSEMBLIES = {
    "scer_R64": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/", "GCF_000146045.2_R64", True),
    "spar": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/079/055/GCF_002079055.1_ASM207905v1/", "GCF_002079055.1_ASM207905v1", True),
    "smik": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/241/705/GCF_947241705.1_Smik-IFO1815/", "GCF_947241705.1_Smik-IFO1815", True),
    "sjur": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/900/290/405/GCA_900290405.1_SacJureiUoM1/", "GCA_900290405.1_SacJureiUoM1", True),
    "skud": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/243/775/GCF_947243775.1_Skud-IFO1802/", "GCF_947243775.1_Skud-IFO1802", True),
    "suva": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/947/243/795/GCA_947243795.1_Suva-ZP964/", "GCA_947243795.1_Suva-ZP964", True),
}

# Brassicaceae DEV transition ONLY (NO Conringia planisiliqua!)
BRASSICACEAE_ASSEMBLIES = {
    "atha": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1/", "GCF_000001735.4_TAIR10.1", True),
    "alyr": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/004/255/GCF_000004255.2_v.1.0/", "GCF_000004255.2_v.1.0", True),
    "crub": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/375/325/GCF_000375325.1_Caprub1_0/", "GCF_000375325.1_Caprub1_0", True),
    "brap": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/309/985/GCF_000309985.3_CAAS_Brap_v3.01/", "GCF_000309985.3_CAAS_Brap_v3.01", True),
    "esal": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/478/725/GCF_000478725.1_Eutsalg1_0/", "GCF_000478725.1_Eutsalg1_0", True),
    "sparv": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/218/505/GCA_000218505.1_Eutrema_parvulum_v01/", "GCA_000218505.1_Eutrema_parvulum_v01", False),
    "bole": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/695/525/GCF_000695525.1_BOL/", "GCF_000695525.1_BOL", True),
}

def _gsm_url(fn: str) -> str:
    gsm = fn.split("_", 1)[0]
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fn}"


SPOMBE_ASSEMBLY = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/945/GCF_000002945.1_ASM294v2/",
    "GCF_000002945.1_ASM294v2",
)
GSE46975_SPOMBE_FILES = {
    "GSM1142337_Spombe_Exp1_alignment.txt.gz": _gsm_url("GSM1142337_Spombe_Exp1_alignment.txt.gz"),
}


GSE97290_H3Q85C_FILES = {
    fn: _gsm_url(fn)
    for fn in (
        "GSM2561057_Dyads_H3_CC_rep_1.bw",
        "GSM2561058_Dyads_H3_CC_rep_2.bw",
        "GSM2561059_Dyads_H3_CC_rep_3.bw",
    )
}

# Chodavarapu 2010 GSM543295 was checked and RETIRED for genome-wide TAIR10 (internal indels shift
# cut-edge +5 bp by 5 Mb -> TAIR7/8). Retained strictly for the verified 0-bp-drift chr4 [0..1 Mb] aux check:
GSE21673_TAIR8_AUX_FILES = {
    "GSM543295_ArabidopsisMNase1.txt.gz": _gsm_url("GSM543295_ArabidopsisMNase1.txt.gz"),
}
# Native TAIR10 A. thaliana MNase-seq (GSE141705 pooled high-digestion nucleosomes, 10-bp binned occupancy only):
GSE141705_ATHA_MNASE_FILES = {
    "GSE141705_MNase_HD_pooled.bed.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141705/suppl/GSE141705_MNase_HD_pooled.bed.gz",
    "GSE141705_MNase_HD_pooled.bigwig": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141705/suppl/GSE141705_MNase_HD_pooled.bigwig",
}

# Bewick 2016 (GSE75071) allc methylomes & fpkm tables (E. salsugineum DEV loss + retained outgroups/sister)
GSE75071_FILES = {
    fn: _gsm_url(fn)
    for fn in (
        "GSM1942114_E_salsugineum_shandong_allc_total.tsv.gz",
        "GSM1942115_B_rapa_allc_total.tsv.gz",
        "GSM1942116_B_oleracea_allc_total.tsv.gz",
        "GSM1942117_A_thaliana_allc_total.tsv.gz",
        "GSM1942118_A_lyrata_allc_total.tsv.gz",
        "GSM1942119_C_rubella_allc_total.tsv.gz",
        "GSM1942123_E_salsugineum_shandong_fpkm.tsv.gz",
        "GSM1942125_A_lyrata_fpkm.tsv.gz",
        "GSM1942126_C_rubella_fpkm.tsv.gz",
        "GSM1942134_A_thaliana_Col_0_fpkm_rep1.tsv.gz",
    )
}

CEPH_FILES = {
    "third_gen.dnms.txt": "https://raw.githubusercontent.com/quinlan-lab/ceph-dnm-manuscript/master/data/third_gen.dnms.txt",
    "second_gen.dnms.txt": "https://raw.githubusercontent.com/quinlan-lab/ceph-dnm-manuscript/master/data/second_gen.dnms.txt",
    "gonosomal.dnms.txt": "https://raw.githubusercontent.com/quinlan-lab/ceph-dnm-manuscript/master/data/gonosomal.dnms.txt",
    "post-pgcs.dnms.txt": "https://raw.githubusercontent.com/quinlan-lab/ceph-dnm-manuscript/master/data/post-pgcs.dnms.txt",
}


def _resolve_brap_base() -> tuple[str, str]:
    import re
    base = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/309/985/"
    req = urllib.request.Request(base, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=15) as r:
        html = r.read().decode("utf-8", errors="ignore")
    dirs = sorted(re.findall(r'href="(GCF_000309985\.3[^"/]+)/"', html))
    if not dirs:
        raise RuntimeError(f"Could not find GCF_000309985.3 directory under {base}")
    d = dirs[-1]
    return base + d + "/", d


def _download(url: str, dest: Path, running_bytes: int) -> tuple[int, str, bool]:
    og.refuse_reserved_path(url)
    og.refuse_reserved_path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        sz = dest.stat().st_size
        return sz, og.sha256_file(dest), True
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    written = 0
    with urllib.request.urlopen(req, timeout=120) as resp, tmp.open("wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            written += len(chunk)
            if running_bytes + written > MAX_TOTAL_BYTES:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"REFUSED: Total download exceeds {MAX_TOTAL_BYTES} byte cap.")
            out.write(chunk)
    tmp.replace(dest)
    return written, og.sha256_file(dest), False


def _build_saccer3_dev_fasta(full_gz: Path, out_dev_gz: Path) -> dict:
    """Verify exact 1-to-1 sacCer2->sacCer3 lengths & write DEV-only 8-chrom FASTA."""
    expected_lengths: dict[str, int] = {}
    for line in og.YEAST_SPLITS_TSV.read_text(encoding="utf-8").splitlines()[1:]:
        if not line.strip():
            continue
        cols = line.split("\t")
        expected_lengths[cols[2].strip()] = int(cols[3].strip())

    crosswalk = {}
    kept_dev = []
    cur_acc: str | None = None
    cur_chr: str | None = None
    cur_buf: list[str] = []

    def _flush(out_fh) -> None:
        if cur_acc is None or cur_chr is None:
            return
        seq = "".join(cur_buf)
        exp_len = expected_lengths[cur_chr]
        delta_bp = len(seq) - exp_len
        pct_diff = abs(delta_bp) / max(float(exp_len), 1.0)
        is_dev = cur_chr in og.YEAST_DEV_CHROMS
        crosswalk[cur_chr] = {
            "sacCer3_refseq": cur_acc,
            "sacCer2_length_bp": exp_len,
            "sacCer3_length_bp": len(seq),
            "delta_bp": delta_bp,
            "exact_length_match": (delta_bp == 0),
            "within_1pct": (pct_diff < 0.01),
            "split": "DEV" if is_dev else ("VAL_DEV" if cur_chr in og.YEAST_VAL_DEV_SET else "VAULT_FINAL"),
        }
        if pct_diff >= 0.01:
            raise RuntimeError(f"sacCer2/sacCer3 unexpected >1% mismatch on {cur_chr}: {len(seq)} vs {exp_len}")
        if is_dev:
            kept_dev.append(cur_chr)
            out_fh.write(f">{cur_chr}\n")
            for i in range(0, len(seq), 80):
                out_fh.write(seq[i : i + 80] + "\n")

    with gzip.open(full_gz, "rt", encoding="ascii") as inp, gzip.open(out_dev_gz, "wt", encoding="ascii") as out_fh:
        for line in inp:
            if line.startswith(">"):
                _flush(out_fh)
                tok = line[1:].strip().split()[0]
                mapped = og.SACCER3_REFSEQ_TO_CHR.get(tok)
                cur_acc = tok if mapped is not None else None
                cur_chr = mapped
                cur_buf = []
            elif cur_chr is not None:
                cur_buf.append(line.strip())
        _flush(out_fh)

    if tuple(kept_dev) != og.YEAST_DEV_CHROMS:
        raise RuntimeError(f"Unexpected DEV chroms written: {kept_dev}")
    return {
        "crosswalk_all_16": crosswalk,
        "dev_fasta_path": str(out_dev_gz),
        "dev_fasta_sha256": og.sha256_file(out_dev_gz),
        "dev_chroms_written": kept_dev,
        "all_16_exact_length_match": all(v["exact_length_match"] for v in crosswalk.values()),
    }


def main() -> None:
    t0 = time.time()
    guard_info = og.enforce_origin_dev_lock()
    EXT_OUT.mkdir(parents=True, exist_ok=True)

    # Resolve exact B. rapa directory name dynamically
    brap_url, brap_stem = _resolve_brap_base()
    BRASSICACEAE_ASSEMBLIES["brap"] = (brap_url, brap_stem, True)

    records: list[dict] = []
    total_bytes = 0

    def _fetch(group: str, key: str, url: str, dest: Path) -> Path:
        nonlocal total_bytes
        sz, sha, cached = _download(url, dest, total_bytes)
        total_bytes += sz
        tag = "CACHED" if cached else "FETCHED"
        print(f"  [{tag:7s}] {group}/{key}: {sz / (1024*1024):6.2f} MB", flush=True)
        records.append({
            "group": group, "key": key, "url": url,
            "path": str(dest), "size_bytes": sz, "sha256": sha, "cached": cached,
        })
        return dest

    print("[1/5] Saccharomyces assemblies + GFFs (Pillar 1 DEV)...", flush=True)
    for sp, (base, stem, has_gff) in SACCHAROMYCES_ASSEMBLIES.items():
        _fetch("saccharomyces", f"{sp}_fna", f"{base}{stem}_genomic.fna.gz", EXT_OUT / "saccharomyces" / f"{sp}.genomic.fna.gz")
        if has_gff:
            _fetch("saccharomyces", f"{sp}_gff", f"{base}{stem}_genomic.gff.gz", EXT_OUT / "saccharomyces" / f"{sp}.genomic.gff.gz")

    print("[2/5] Verifying 1-to-1 sacCer2 -> sacCer3 crosswalk & building DEV-only FASTA...", flush=True)
    crosswalk_info = _build_saccer3_dev_fasta(
        EXT_OUT / "saccharomyces" / "scer_R64.genomic.fna.gz",
        EXT_OUT / "saccharomyces" / "sacCer3_dev.fa.gz",
    )
    print(f"  sacCer2/sacCer3 exact 16/16 length match: {crosswalk_info['all_16_exact_length_match']}", flush=True)

    print("[3/5] GSE97290 H3Q85C dyad bigWigs (separate from H4S47C)...", flush=True)
    for fn, url in GSE97290_H3Q85C_FILES.items():
        _fetch("yeast_h3q85c_gse97290", fn, url, EXT_OUT / "yeast_h3q85c_gse97290" / fn)

    print("[4/5] Brassicaceae DEV assemblies + GFFs + assembly_reports + GSE75071 methylomes/FPKM (NO Conringia!)...", flush=True)
    for sp, (base, stem, has_gff) in BRASSICACEAE_ASSEMBLIES.items():
        _fetch("brassicaceae_dev", f"{sp}_fna", f"{base}{stem}_genomic.fna.gz", EXT_OUT / "brassicaceae_dev" / f"{sp}.genomic.fna.gz")
        if has_gff:
            _fetch("brassicaceae_dev", f"{sp}_gff", f"{base}{stem}_genomic.gff.gz", EXT_OUT / "brassicaceae_dev" / f"{sp}.genomic.gff.gz")
        if sp in ("esal", "alyr", "crub", "brap", "bole"):
            _fetch("brassicaceae_dev", f"{sp}_assembly_report", f"{base}{stem}_assembly_report.txt", EXT_OUT / "brassicaceae_dev" / f"{sp}.assembly_report.txt")
    for fn, url in GSE75071_FILES.items():
        _fetch("gse75071_gbm", fn, url, EXT_OUT / "brassicaceae_dev" / "gse75071" / fn)
    for fn, url in GSE21673_TAIR8_AUX_FILES.items():
        _fetch("chodavarapu2010_TAIR8_chr4_0_1Mb_aux_only", fn, url, EXT_OUT / "brassicaceae_dev" / "chodavarapu2010" / fn)
    for fn, url in GSE141705_ATHA_MNASE_FILES.items():
        _fetch("gse141705_atha_mnase", fn, url, EXT_OUT / "brassicaceae_dev" / "gse141705" / fn)

    print("[4b/5] S. pombe ASM294v2 + GSE46975 H4S47C (cross-species physical calibration ONLY)...", flush=True)
    sp_base, sp_stem = SPOMBE_ASSEMBLY
    _fetch("spombe_h4s47c_gse46975", "spombe_fna", f"{sp_base}{sp_stem}_genomic.fna.gz", EXT_OUT / "spombe_h4s47c_gse46975" / "spombe_ASM294v2.genomic.fna.gz")
    _fetch("spombe_h4s47c_gse46975", "spombe_assembly_report", f"{sp_base}{sp_stem}_assembly_report.txt", EXT_OUT / "spombe_h4s47c_gse46975" / "spombe_ASM294v2.assembly_report.txt")
    for fn, url in GSE46975_SPOMBE_FILES.items():
        _fetch("spombe_h4s47c_gse46975", fn, url, EXT_OUT / "spombe_h4s47c_gse46975" / fn)

    print("[5/5] Open CEPH 3-generation phased DNMs...", flush=True)
    for fn, url in CEPH_FILES.items():
        _fetch("ceph_dnms", fn, url, EXT_OUT / "ceph_dnms" / fn)

    manifest = {
        "stage": "STAGE0_STAGING_MANIFEST",
        "guard_info": guard_info,
        "reserved_pillar2_holdout_downloaded": False,
        "conringia_guard_verified": True,
        "ext_root": str(EXT_OUT),
        "n_files": len(records),
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / (1024 ** 3), 3),
        "saccer2_to_saccer3_crosswalk": crosswalk_info,
        "files": records,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(MANIFEST_OUT, manifest)
    print(f"\nDONE: {len(records)} files, {manifest['total_gb']:.3f} GB in {manifest['elapsed_sec']}s -> {MANIFEST_OUT}", flush=True)


if __name__ == "__main__":
    main()
