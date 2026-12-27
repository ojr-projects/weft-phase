"""Stage-0 metadata, provenance, live-URL, and schema audit for Tree-of-Life Ledger tracks (A, B, C).

Strictly ZERO biological outcomes, ZERO sequence lookups, ZERO phase/dyad scoring, and ZERO `assert`s.
Stages only the 3 small (~56 MB total) GSE279993 processed CSVs to inspect their schemas and sample
mappings; verifies sizes and transfer speeds for larger references via HEAD / 1-MB range probes.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

OUT_JSON = REPO_ROOT / "results" / "tol_stage0_provenance_audit.json"
EXT_ROOT = Path("/home/oliver/data/weft_phase_ext")
CAL_REFS_DIR = EXT_ROOT / "tol_calibration_refs"
STAGE0_MAIZE_DIR = EXT_ROOT / "tol_stage0" / "maize_mu"

UA = "Mozilla/5.0 (X11; Linux x86_64) weft-phase-stage0/1.0"


def _http_get_bytes(url: str, timeout: int = 30, max_bytes: int | None = None) -> tuple[bytes, dict[str, str], float]:
    headers = {"User-Agent": UA}
    if max_bytes is not None:
        headers["Range"] = f"bytes=0-{max_bytes - 1}"
    req = urllib.request.Request(url, headers=headers)
    t0 = time.monotonic()
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read() if max_bytes is None else resp.read(max_bytes)
        hdrs = {k.lower(): v for k, v in resp.headers.items()}
    dt = max(time.monotonic() - t0, 1e-6)
    return data, hdrs, dt


def _http_head(url: str, timeout: int = 20) -> dict[str, Any]:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "url": url,
                "ok": True,
                "status": resp.status,
                "content_length_bytes": int(cl) if cl and cl.isdigit() else None,
            }
    except Exception as exc:
        return {"url": url, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def _probe_speed(url: str, probe_bytes: int = 1_048_576, timeout: int = 25) -> dict[str, Any]:
    try:
        data, hdrs, dt = _http_get_bytes(url, timeout=timeout, max_bytes=probe_bytes)
        cr = hdrs.get("content-range", "")
        total_bytes = None
        m = re.search(r"/(\d+)$", cr)
        if m:
            total_bytes = int(m.group(1))
        elif hdrs.get("content-length", "").isdigit():
            total_bytes = int(hdrs["content-length"])
        return {
            "url": url,
            "ok": True,
            "bytes_probed": len(data),
            "elapsed_sec": round(dt, 3),
            "mb_per_sec": round((len(data) / 1e6) / dt, 3),
            "total_bytes": total_bytes,
            "total_mb": round(total_bytes / 1e6, 2) if total_bytes is not None else None,
        }
    except Exception as exc:
        return {"url": url, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def _download_with_sha256(url: str, dest: Path, timeout: int = 120) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        digest = tg.sha256_file(dest)
        return {
            "url": url,
            "path": str(dest),
            "reused": True,
            "bytes": dest.stat().st_size,
            "sha256": digest,
        }
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    t0 = time.monotonic()
    h = hashlib.sha256()
    n_bytes = 0
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=timeout) as resp, tmp.open("wb") as fh:
        while True:
            chunk = resp.read(1 << 19)
            if not chunk:
                break
            fh.write(chunk)
            h.update(chunk)
            n_bytes += len(chunk)
    dt = max(time.monotonic() - t0, 1e-6)
    tmp.replace(dest)
    return {
        "url": url,
        "path": str(dest),
        "reused": False,
        "bytes": n_bytes,
        "elapsed_sec": round(dt, 3),
        "mb_per_sec": round((n_bytes / 1e6) / dt, 3),
        "sha256": h.hexdigest(),
    }


def _parse_gse279993_soft() -> dict[str, Any]:
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279993&targ=gsm&form=text&view=brief"
    raw, _, dt = _http_get_bytes(url, timeout=45)
    text = raw.decode("utf-8", errors="replace")
    samples: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if cur is not None:
                samples.append(cur)
            cur = {"gsm": line.split("=", 1)[1].strip(), "characteristics": []}
        elif cur is not None:
            if line.startswith("!Sample_title = "):
                cur["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_source_name_ch1 = "):
                cur["source"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                cur["characteristics"].append(line.split("=", 1)[1].strip())
    if cur is not None:
        samples.append(cur)

    # Parse structured plant/tissue/genotype from characteristics and title
    tissue_counts: Counter[str] = Counter()
    genotype_counts: Counter[str] = Counter()
    plant_tissues: dict[str, set[str]] = defaultdict(set)
    plant_genotypes: dict[str, set[str]] = defaultdict(set)
    for s in samples:
        kv = {}
        for ch in s["characteristics"]:
            if ":" in ch:
                k, v = ch.split(":", 1)
                kv[k.strip().lower()] = v.strip()
        tissue = kv.get("tissue") or s.get("source") or "UNKNOWN"
        genotype = kv.get("genotype") or "UNKNOWN"
        title = s.get("title", "")
        m_plant = re.search(r"plant\s+([A-Za-z0-9\-_]+)", title, re.IGNORECASE)
        plant_id = m_plant.group(1) if m_plant else kv.get("plant", "UNPARSED")
        s["tissue"] = tissue
        s["genotype"] = genotype
        s["plant_id"] = plant_id
        tissue_counts[tissue] += 1
        genotype_counts[genotype] += 1
        plant_tissues[plant_id].add(tissue)
        plant_genotypes[plant_id].add(genotype)

    plants_summary = {
        pid: {"genotypes": sorted(plant_genotypes[pid]), "tissues": sorted(plant_tissues[pid]), "n_tissues": len(plant_tissues[pid])}
        for pid in sorted(plant_tissues)
    }
    return {
        "soft_url": url,
        "fetch_elapsed_sec": round(dt, 3),
        "n_gsms": len(samples),
        "n_distinct_plants": len(plants_summary),
        "tissue_counts": dict(sorted(tissue_counts.items())),
        "genotype_counts": dict(sorted(genotype_counts.items())),
        "plants": plants_summary,
        "samples": samples,
    }


def _inspect_csv_gz_schema(path: Path) -> dict[str, Any]:
    """Schema-only inspection: headers, row count, distinct chrom names, sample columns, first 3 row shapes.

    Does NOT compute insertion enrichment, flanking sequences, or any biological phase metric.
    """
    n_rows = 0
    header: list[str] = []
    sample_rows: list[list[str]] = []
    chrom_values: Counter[str] = Counter()
    strand_values: Counter[str] = Counter()
    chrom_idx = None
    strand_idx = None

    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh)
        for row in reader:
            if not header:
                header = row
                for i, col in enumerate(header):
                    cl = col.strip().lower()
                    if chrom_idx is None and cl in ("chr", "chrom", "chromosome", "seqname", "seqnames"):
                        chrom_idx = i
                    if strand_idx is None and cl in ("strand", "ori", "orientation"):
                        strand_idx = i
                continue
            n_rows += 1
            if len(sample_rows) < 3:
                sample_rows.append(row[:12])
            if chrom_idx is not None and chrom_idx < len(row):
                chrom_values[row[chrom_idx]] += 1
            if strand_idx is not None and strand_idx < len(row):
                strand_values[row[strand_idx]] += 1

    # Summarize column categories without printing full huge sample lists blindly
    n_cols = len(header)
    return {
        "file": path.name,
        "n_data_rows": n_rows,
        "n_cols": n_cols,
        "first_25_cols": header[:25],
        "last_10_cols": header[-10:] if n_cols > 25 else [],
        "all_cols": header if n_cols <= 100 else header[:25] + ["..."] + header[-10:],
        "chrom_col_detected": header[chrom_idx] if chrom_idx is not None else None,
        "n_distinct_chroms": len(chrom_values),
        "top_15_chrom_counts": dict(chrom_values.most_common(15)),
        "strand_col_detected": header[strand_idx] if strand_idx is not None else None,
        "strand_counts": dict(sorted(strand_values.items())) if strand_values else {},
        "example_first_3_rows_first_12_cols": sample_rows,
    }


def _audit_exp_a_maize_mu() -> dict[str, Any]:
    soft = _parse_gse279993_soft()
    csv_urls = [
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279993/suppl/GSE279993_MuSeq2_data_for_maize_tissues.csv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279993/suppl/GSE279993_MuSeq2_data_for_maize_tissues_Left_Border.csv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279993/suppl/GSE279993_MuSeq2_data_for_maize_tissues_Right_Border.csv.gz",
    ]
    staged = []
    schemas = {}
    for u in csv_urls:
        dest = STAGE0_MAIZE_DIR / u.split("/")[-1]
        dl = _download_with_sha256(u, dest, timeout=180)
        staged.append(dl)
        schemas[dest.name] = _inspect_csv_gz_schema(dest)

    # Probe W22 v2 FASTA & check NCBI directory for GFF3
    w22_dir_url = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/644/905/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0/"
    w22_files = []
    try:
        raw, _, _ = _http_get_bytes(w22_dir_url, timeout=25)
        html = raw.decode("utf-8", errors="replace")
        w22_files = sorted(set(re.findall(r'href="(GCA_001644905\.2_[^"]+)"', html)))
    except Exception as exc:
        w22_files = [f"ERROR: {type(exc).__name__}: {exc}"]

    w22_fna_url = w22_dir_url + "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"
    w22_fna_probe = _probe_speed(w22_fna_url)

    # Check Gramene pan-maize W22 annotation directory
    gramene_url = "https://ftp.gramene.org/nam/release-3/"
    gramene_probe: dict[str, Any] = {"url": gramene_url}
    try:
        raw, _, _ = _http_get_bytes(gramene_url, timeout=20)
        html = raw.decode("utf-8", errors="replace")
        hits = sorted(set(re.findall(r'href="([^"]*[Ww]22[^"]*)"', html)))
        gramene_probe["ok"] = True
        gramene_probe["w22_hits"] = hits[:20]
    except Exception as exc:
        gramene_probe["ok"] = False
        gramene_probe["error"] = f"{type(exc).__name__}: {exc}"

    return {
        "prior_exposure": "NONE (0% prior exposure in weft-phase)",
        "geo_soft": soft,
        "staged_processed_csvs": staged,
        "csv_schemas_no_outcomes": schemas,
        "w22_v2_ncbi_dir_files": w22_files,
        "w22_v2_fna_probe": w22_fna_probe,
        "w22_v2_has_ncbi_gff": any("gff" in f.lower() for f in w22_files),
        "gramene_w22_probe": gramene_probe,
        "maizegdb_note": "download.maizegdb.org/Zm-W22-REFERENCE-NRGENE-2.0/ returned 403/timeout on scripted HTTP during Stage-0 probe; NCBI FTP GCA_001644905.2 FASTA is live.",
    }


def _ena_runs(project: str) -> dict[str, Any]:
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={project}"
        "&result=read_run&fields=run_accession,sample_alias,sample_title,library_strategy,fastq_bytes"
    )
    try:
        raw, _, dt = _http_get_bytes(url, timeout=25)
        lines = [ln for ln in raw.decode("utf-8", errors="replace").splitlines() if ln.strip()]
        if not lines:
            return {"project": project, "ok": True, "n_runs": 0, "runs": []}
        hdr = lines[0].split("\t")
        runs = []
        bytes_by_strat: Counter[str] = Counter()
        count_by_strat: Counter[str] = Counter()
        for ln in lines[1:]:
            parts = ln.split("\t")
            row = dict(zip(hdr, parts))
            fb = sum(int(x) for x in row.get("fastq_bytes", "").split(";") if x.isdigit())
            row["total_fastq_bytes"] = fb
            row["total_fastq_gb_dec"] = round(fb / 1e9, 3)
            strat = row.get("library_strategy", "UNKNOWN")
            bytes_by_strat[strat] += fb
            count_by_strat[strat] += 1
            runs.append(row)
        total_bytes = sum(bytes_by_strat.values())
        return {
            "project": project,
            "ok": True,
            "elapsed_sec": round(dt, 3),
            "n_runs": len(runs),
            "counts_by_strategy": dict(sorted(count_by_strat.items())),
            "gb_dec_by_strategy": {k: round(v / 1e9, 3) for k, v in sorted(bytes_by_strat.items())},
            "total_gb_dec": round(total_bytes / 1e9, 3),
            "exceeds_15gb_local_scratch": (total_bytes / 1e9) > 15.0,
            "runs": runs,
        }
    except Exception as exc:
        return {"project": project, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def _gh_contents(repo: str, path: str = "") -> dict[str, Any]:
    url = f"https://api.github.com/repos/{repo}/contents/{path}".rstrip("/")
    try:
        raw, _, _ = _http_get_bytes(url, timeout=20)
        items = json.loads(raw.decode("utf-8"))
        return {
            "repo": repo,
            "path": path,
            "ok": True,
            "items": [
                {"name": it["name"], "type": it["type"], "size_bytes": it.get("size", 0)}
                for it in items
            ],
        }
    except Exception as exc:
        return {"repo": repo, "path": path, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def _audit_exp_b_paramecium() -> dict[str, Any]:
    # Zenodo 4836464 (comparative 9-species Paramecium IES catalogue)
    zen: dict[str, Any] = {"record_id": 4836464}
    try:
        raw, _, _ = _http_get_bytes("https://zenodo.org/api/records/4836464", timeout=25)
        zd = json.loads(raw.decode("utf-8"))
        zen["ok"] = True
        zen["title"] = zd.get("metadata", {}).get("title")
        zen["doi"] = zd.get("doi")
        zen["files"] = []
        for f in zd.get("files", []):
            f_url = f.get("links", {}).get("self")
            zen["files"].append({
                "key": f["key"],
                "size_mb": round(f["size"] / 1e6, 2),
                "checksum": f.get("checksum"),
                "url": f_url,
                "probe": _probe_speed(f_url) if f_url else None,
            })
    except Exception as exc:
        zen["ok"] = False
        zen["error"] = f"{type(exc).__name__}: {exc}"

    ena_64685 = _ena_runs("PRJEB64685")
    ena_21344 = _ena_runs("PRJEB21344")
    icop_gh = _gh_contents("Swart-lab/ICOP_code")
    ies_nuc_gh = _gh_contents("Swart-lab/IES_nuc_density")

    # Edmond API probe (expected 403 on scripted client)
    edmond_probe: dict[str, Any] = {"doi": "10.17617/3.ZBOLU8"}
    try:
        raw, _, _ = _http_get_bytes(
            "https://edmond.mpg.de/api/datasets/:persistentId/?persistentId=doi:10.17617/3.ZBOLU8",
            timeout=20,
        )
        ed = json.loads(raw.decode("utf-8"))
        edmond_probe["ok"] = True
        edmond_probe["n_files"] = len(ed.get("data", {}).get("latestVersion", {}).get("files", []))
    except Exception as exc:
        edmond_probe["ok"] = False
        edmond_probe["error"] = f"{type(exc).__name__}: {exc}"

    # Verify PRJEB21344 study title via ENA study endpoint to confirm it really is Singh 2022 vs older data
    study_meta = {}
    for proj in ("PRJEB64685", "PRJEB21344"):
        u = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={proj}&result=study&fields=study_accession,study_title,study_alias,center_name,first_public"
        try:
            raw, _, _ = _http_get_bytes(u, timeout=20)
            lines = [ln for ln in raw.decode("utf-8", errors="replace").splitlines() if ln.strip()]
            study_meta[proj] = dict(zip(lines[0].split("\t"), lines[1].split("\t"))) if len(lines) > 1 else {}
        except Exception as exc:
            study_meta[proj] = {"error": f"{type(exc).__name__}: {exc}"}

    return {
        "prior_exposure": "NONE (0% prior exposure in weft-phase)",
        "zenodo_4836464": zen,
        "ena_study_metadata": study_meta,
        "ena_prjeb64685": ena_64685,
        "ena_prjeb21344": ena_21344,
        "github_swart_icop_code": icop_gh,
        "github_swart_ies_nuc_density": ies_nuc_gh,
        "edmond_10_17617_3_ZBOLU8_probe": edmond_probe,
        "pmc_references": {
            "singh_2022_embo": "PMC9670198 (DOI 10.15252/embj.2022111839)",
            "singh_2025_genome_res": "PMC11789628 (DOI 10.1101/gr.278402.123)",
        },
    }


def _audit_cal_c() -> dict[str, Any]:
    files_inv = []
    total_bytes = 0
    if CAL_REFS_DIR.is_dir():
        for fp in sorted(CAL_REFS_DIR.rglob("*")):
            if fp.is_file():
                sz = fp.stat().st_size
                total_bytes += sz
                files_inv.append({
                    "relpath": str(fp.relative_to(CAL_REFS_DIR)),
                    "bytes": sz,
                    "mb": round(sz / 1e6, 2),
                    "sha256": tg.sha256_file(fp),
                })

    # Parse scer_R64.genomic.gff.gz strictly for tRNA annotation structure (zero dyad/phase reads!)
    gff_path = CAL_REFS_DIR / "saccharomyces" / "scer_R64.genomic.gff.gz"
    trna_stats: dict[str, Any] = {"gff_exists": gff_path.is_file()}
    if gff_path.is_file():
        by_chrom: Counter[str] = Counter()
        by_strand: Counter[str] = Counter()
        feature_types: Counter[str] = Counter()
        trna_lengths: list[int] = []
        trna_parents_with_intron: set[str] = set()
        trna_gene_ids: set[str] = set()
        exon_counts_by_trna: Counter[str] = Counter()

        with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if not ln or ln.startswith("#"):
                    continue
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                seqid, _, ftype, start_s, end_s, _, strand, _, attrs = parts
                feature_types[ftype] += 1
                if ftype == "tRNA":
                    by_chrom[seqid] += 1
                    by_strand[strand] += 1
                    trna_lengths.append(int(end_s) - int(start_s) + 1)
                    m = re.search(r"ID=([^;]+)", attrs)
                    if m:
                        trna_gene_ids.add(m.group(1))
                elif ftype == "exon" and "trna" in attrs.lower():
                    m = re.search(r"Parent=([^;]+)", attrs)
                    if m:
                        exon_counts_by_trna[m.group(1)] += 1
                elif ftype == "intron" and "trna" in attrs.lower():
                    m = re.search(r"Parent=([^;]+)", attrs)
                    if m:
                        trna_parents_with_intron.add(m.group(1))

        trna_stats.update({
            "n_tRNA_features": sum(by_chrom.values()),
            "n_nuclear_tRNA_excl_MT": sum(v for k, v in by_chrom.items() if "MT" not in k and k != "NC_001224.1"),
            "tRNA_by_chrom": dict(sorted(by_chrom.items())),
            "tRNA_by_strand": dict(sorted(by_strand.items())),
            "min_len_bp": min(trna_lengths) if trna_lengths else None,
            "max_len_bp": max(trna_lengths) if trna_lengths else None,
            "n_tRNAs_with_multiple_exons": sum(1 for v in exon_counts_by_trna.values() if v > 1),
            "n_explicit_tRNA_introns": len(trna_parents_with_intron),
            "has_precursor_feature_type": any("pre" in k.lower() or "transcript" in k.lower() for k in feature_types),
            "note": "Annotation structure audit only; zero dyad or phase values read. Verify precursor vs mature tRNA 5'/3' definitions before C1 calibration.",
        })

    # C2 introners repo check
    introners_gh = _gh_contents("lgozasht/Introner-elements")

    return {
        "c1_local_calibration_refs": {
            "base_dir": str(CAL_REFS_DIR),
            "n_files": len(files_inv),
            "total_gb_dec": round(total_bytes / 1e9, 3),
            "files": files_inv,
        },
        "c1_scer_r64_trna_structure": trna_stats,
        "c2_github_lgozasht_introners": introners_gh,
    }


def main() -> int:
    # First-line lock & frozen binary checks (zero asserts, active under python -O)
    locks = tg.enforce_tol_locks()
    so_sha = tg.check_frozen_corduroy_so()

    report: dict[str, Any] = {
        "audit_version": "TOL_STAGE0_PROVENANCE_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "ledger_source": "docs/tree_of_life_ideas/FINAL_EXPERIMENTS_LEDGER.md",
        "locks_verified": {
            "legacy_mode": locks["legacy"]["mode"],
            "legacy_val_dev_sealed": locks["legacy"]["val_dev_sealed"],
            "legacy_vault_final_sealed": locks["legacy"]["vault_final_sealed"],
            "tol_mode": locks["tol"]["mode"],
            "frozen_corduroy_so_sha256": so_sha,
        },
        "biological_outcomes_read": False,
        "phase_calculations_run": False,
        "prior_exposure_inventory": {
            "exposed_in_prior_tracks": [
                "hg38 (human somatic/germline/cfDNA/PRO-seq/XR-seq/eG4; legacy VAL_DEV & VAULT_FINAL spent)",
                "mm10 (mouse chemical dyad template DEV calibration)",
                "sacCer2/sacCer3 (S. cerevisiae Brogaard GSE36063 & Chereji GSE97290 dyads; calibration only)",
                "spombe ASM294v2 (S. pombe GSE46975 dyads; calibration only)",
                "dm6 (D. melanogaster UV/S2 calibration + archived P1 fly feasibility; no real tip outcome read)",
                "ce11 (C. elegans Track 5 UV calibration)",
                "Brassicaceae atha/alyr/bole (archived P2 retained feasibility Outcome C; esal/Conringia never read)",
            ],
            "fresh_unexposed_tol_targets": [
                "GSE279993 / Zm-W22-REFERENCE-NRGENE-2.0 (Exp A: Maize Mu)",
                "Paramecium tetraurelia & 9-species IES/ISWI1/ICOP (Exp B)",
                "lgozasht/Introner-elements (Cal C2)",
            ],
        },
    }

    print("[1/3] Auditing Experiment A (Maize Mu GSE279993 + W22 v2)...")
    report["exp_a_maize_mu"] = _audit_exp_a_maize_mu()

    print("[2/3] Auditing Experiment B (Paramecium IES + ISWI1/ICOP)...")
    report["exp_b_paramecium_ies"] = _audit_exp_b_paramecium()

    print("[3/3] Auditing Shared Calibration C (C1 tRNAs + C2 introners)...")
    report["cal_c_shared"] = _audit_cal_c()

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_JSON} ({OUT_JSON.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
