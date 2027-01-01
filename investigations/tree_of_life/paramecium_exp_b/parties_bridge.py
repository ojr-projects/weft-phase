"""ParTIES reference staging, streaming ENA fetch, and DEV-guarded execution bridge.

Zero AST `assert` statements anywhere in this module (`python3 -O` safe).
Security rule: never embed or log EC2 hostnames, IPs, .pem paths, AWS account IDs,
or private S3 bucket names.
"""
from __future__ import annotations

import gzip, hashlib, json, os, re, shlex, shutil, subprocess, time, urllib.error, urllib.request
from pathlib import Path
from typing import Any, Callable, Mapping

from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    EXPECTED_DEV_COUNT, EXPECTED_TOTAL_COUNT, assert_dev_scaffold_only, filter_gff3_to_dev_only,
    normalize_scaffold_name, sha256_file, verify_table_dev_only,
    verify_zero_vault_in_bam_header_or_reads, write_dev_bed_from_fasta_index,
)

PARAMECIUMDB_MAC_51_FA_URL = "https://paramecium.i2bc.paris-saclay.fr/download/Paramecium/tetraurelia/51/sequences/ptetraurelia_mac_51.fa"
SWART_IES_MAC_WITH_IES_GFF3_URL = "https://raw.githubusercontent.com/Swart-lab/IES_nuc_density/master/data/internal_eliminated_sequence_MAC_with_IES.gff3"
EXPECTED_IES_GFF3_SHA256 = "05607f487e38ee5fbadb1e43b6cf9193ffc2f9b57fe6eb940c984afd10d737ee"
EXPECTED_TOTAL_IESS, EXPECTED_DEV_IESS, EXPECTED_VAULT_IESS = 44928, 33987, 10941

_ENA_CORE_SUBDIRS: dict[str, str] = {
    "ERR2010816": "ERR201/006", "ERR2010819": "ERR201/009", "ERR2010817": "ERR201/007", "ERR2010820": "ERR201/000",
    "ERR12053504": "ERR120/004", "ERR12053505": "ERR120/005", "ERR12053506": "ERR120/006", "ERR12053507": "ERR120/007",
}
VERIFIED_CORE_ENA_FASTQ_URLS: dict[str, list[str]] = {
    acc: [f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{sub}/{acc}/{acc}_{m}.fastq.gz" for m in (1, 2)]
    for acc, sub in _ENA_CORE_SUBDIRS.items()
}

_SCAF_NUM_RE = re.compile(r"^scaffold(?:51)?_(\d+)$")
_HEADER_SCAF_RE = re.compile(r"\bscaffold(?:51)?_(\d+)\b")
_ENA_ACC_RE = re.compile(r"^([EDS]RR)(\d+)$")


def _to_scaffold51_name(raw_seq_name: str) -> str:
    s = raw_seq_name.strip().removesuffix("_with_IES")
    m = _SCAF_NUM_RE.match(s)
    if not m:
        raise ValueError(f"Unrecognized Paramecium scaffold name: {raw_seq_name!r}")
    return f"scaffold51_{int(m.group(1))}"


def parse_ncbi_assembly_report(report_path: Path | str) -> dict[str, str]:
    """Build accession/name -> `scaffold51_<N>` lookup map from NCBI assembly report."""
    p = Path(report_path)
    if not p.is_file():
        raise FileNotFoundError(f"NCBI assembly report not found: {p}")
    mapping: dict[str, str] = {}
    for raw_line in p.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or len(cols := line.split("\t")) < 7:
            continue
        target = _to_scaffold51_name(cols[0])
        for key in (cols[0].strip(), target, cols[4].strip(), cols[6].strip()):
            if key and key.lower() != "na":
                mapping[key] = mapping[key.split(".", 1)[0]] = target
    if not mapping:
        raise ValueError(f"No scaffold entries parsed from assembly report: {p}")
    return mapping


def _open_text_maybe_gz(path: Path) -> Any:
    with path.open("rb") as fb:
        is_gz = fb.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8") if is_gz else path.open("r", encoding="utf-8")


def normalize_fasta_to_scaffold51(
    src_fna: Path | str, dst_fa: Path | str, accession_map: Mapping[str, str],
    *, expected_scaffolds: int = EXPECTED_TOTAL_COUNT,
) -> dict[str, Any]:
    """Normalize NCBI `CT...`/`CAAB...`/`NW_...` or strain-51 FASTA headers to `>scaffold51_<N>`."""
    src_p, dst_p = Path(src_fna), Path(dst_fa)
    if not src_p.is_file():
        raise FileNotFoundError(f"Source FASTA not found: {src_p}")
    dst_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = dst_p.with_name(dst_p.name + ".tmp")
    seen: set[str] = set()
    total_bp = 0
    try:
        with _open_text_maybe_gz(src_p) as fin, tmp_p.open("w", encoding="utf-8") as fout:
            for raw_line in fin:
                if raw_line.startswith(">"):
                    hdr = raw_line[1:].strip()
                    tok = (hdr.split() or [""])[0]
                    mapped = accession_map.get(tok) or accession_map.get(tok.split(".", 1)[0])
                    if mapped is None:
                        m_hdr = _HEADER_SCAF_RE.search(hdr)
                        mapped = f"scaffold51_{int(m_hdr.group(1))}" if m_hdr else None
                    if mapped is None or mapped in seen:
                        raise ValueError(f"Unmapped or duplicate FASTA header token: {tok!r} -> {mapped!r}")
                    seen.add(mapped)
                    fout.write(f">{mapped}\n")
                else:
                    seq_line = raw_line.strip()
                    if seq_line:
                        total_bp += len(seq_line)
                        fout.write(seq_line + "\n")
        if expected_scaffolds > 0 and len(seen) != expected_scaffolds:
            raise ValueError(f"Normalized FASTA scaffold count mismatch: got {len(seen)}, expected {expected_scaffolds}.")
        os.replace(tmp_p, dst_p)
    except Exception:
        tmp_p.unlink(missing_ok=True)
        raise
    return {"src_fna": str(src_p), "dst_fa": str(dst_p), "n_scaffolds": len(seen), "total_bp": total_bp, "dst_sha256": sha256_file(dst_p)}


def derive_mac_ies_gff3_from_germline_gff3(
    germline_gff3: Path | str, dst_mac_gff3: Path | str, *, expected_total_iess: int = 0,
) -> dict[str, Any]:
    """Reconstruct exact MAC-coordinate IES GFF3 from MAC+IES GFF3 for `parties Insert`."""
    src_p, dst_p = Path(germline_gff3), Path(dst_mac_gff3)
    if not src_p.is_file():
        raise FileNotFoundError(f"Germline IES GFF3 not found: {src_p}")
    dst_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = dst_p.with_name(dst_p.name + ".tmp")
    by_scaf: dict[str, list[tuple[int, int, str, str, str, str, str, str]]] = {}
    with src_p.open("r", encoding="utf-8") as fin:
        for raw_line in fin:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                raise ValueError(f"Malformed GFF3 record: {line!r}")
            by_scaf.setdefault(_to_scaffold51_name(cols[0]), []).append(
                (int(cols[3]), int(cols[4]), cols[1], cols[2], cols[5], cols[6], cols[7], cols[8])
            )
    total_written = 0
    try:
        with tmp_p.open("w", encoding="utf-8") as fout:
            fout.write("##gff-version 3\n")
            for mac_scaf in sorted(by_scaf):
                cum_len = 0
                for start, end, src_c, ftype, score, strand, phase, attrs in sorted(by_scaf[mac_scaf], key=lambda r: r[0]):
                    ies_len = end - start + 1
                    attr_map = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
                    if len(attr_map.get("sequence", "")) != ies_len:
                        raise ValueError(f"IES length mismatch on {mac_scaf}: coords={ies_len}")
                    mac_pos = start - cum_len
                    if mac_pos < 1:
                        raise ValueError(f"Non-positive MAC position {mac_pos} on {mac_scaf}")
                    fout.write(f"{mac_scaf}\t{src_c}\t{ftype}\t{mac_pos}\t{mac_pos}\t{score}\t{strand}\t{phase}\t{attrs}\n")
                    cum_len += ies_len
                    total_written += 1
        if expected_total_iess > 0 and total_written != expected_total_iess:
            raise ValueError(f"MAC IES GFF3 count mismatch: wrote {total_written}, expected {expected_total_iess}")
        os.replace(tmp_p, dst_p)
    except Exception:
        tmp_p.unlink(missing_ok=True)
        raise
    return {"src_germline_gff3": str(src_p), "dst_mac_gff3": str(dst_p), "n_scaffolds_with_ies": len(by_scaf), "n_ies_written": total_written, "dst_sha256": sha256_file(dst_p)}


def normalize_ena_url(url_or_ftp: str) -> str:
    """Convert ENA `fastq_ftp` host/path to HTTPS URL (preserving http/https/file URLs)."""
    s = url_or_ftp.strip()
    if not s:
        raise ValueError("Empty FASTQ URL.")
    if s.startswith(("https://", "http://", "file://")):
        return s
    return "https://" + (s[6:] if s.startswith("ftp://") else s.lstrip("/"))


def build_deterministic_ena_fastq_urls(run_accession: str) -> list[str]:
    """Return deterministic paired-end HTTPS `ftp.sra.ebi.ac.uk` ENA FASTQ URLs."""
    if run_accession in VERIFIED_CORE_ENA_FASTQ_URLS:
        return list(VERIFIED_CORE_ENA_FASTQ_URLS[run_accession])
    m = _ENA_ACC_RE.match(run_accession)
    if not m:
        raise ValueError(f"Cannot infer ENA FASTQ URL for accession: {run_accession!r}")
    subdir = f"00{m.group(2)[-1]}" if len(m.group(2)) >= 7 else ""
    base = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run_accession[:6]}/{subdir}/{run_accession}" if subdir else f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run_accession[:6]}/{run_accession}"
    return [f"{base}/{run_accession}_1.fastq.gz", f"{base}/{run_accession}_2.fastq.gz"]


def resolve_ena_fastq_urls(
    run_accession: str, *, allow_live_api: bool = True, expected_md5s: list[str] | None = None,
) -> list[str]:
    """Return paired-end HTTPS ENA FASTQ URLs (4-try live API with deterministic fallback)."""
    if not allow_live_api:
        return build_deterministic_ena_fastq_urls(run_accession)
    api_url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run_accession}&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=json"
    req = urllib.request.Request(api_url, headers={"User-Agent": "weft-phase-expb"})
    raw_body: bytes | None = None
    for attempt in range(1, 5):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw_body = resp.read()
            break
        except (OSError, TimeoutError, urllib.error.URLError):
            if attempt < 4:
                time.sleep(5 * attempt)
    if raw_body is None:
        return build_deterministic_ena_fastq_urls(run_accession)
    rows = json.loads(raw_body.decode("utf-8"))
    if not rows or not (rows[0].get("fastq_ftp") or "").strip():
        raise RuntimeError(f"ENA filereport missing fastq_ftp for {run_accession}")
    urls = [normalize_ena_url(tok) for tok in rows[0]["fastq_ftp"].split(";") if tok.strip()]
    if expected_md5s is not None:
        api_md5s = [m.strip().lower() for m in (rows[0].get("fastq_md5") or "").split(";") if m.strip()]
        if api_md5s != [m.strip().lower() for m in expected_md5s]:
            raise ValueError(f"ENA live fastq_md5 mismatch for {run_accession}: api={api_md5s}")
    return urls


def _hash_file_sha256_md5(path: Path, chunk_bytes: int = 4 * 1024 * 1024) -> tuple[int, str, str]:
    h_sha, h_md5, total = hashlib.sha256(), hashlib.md5(), 0
    with path.open("rb") as fh:
        while chunk := fh.read(chunk_bytes):
            h_sha.update(chunk)
            h_md5.update(chunk)
            total += len(chunk)
    return total, h_sha.hexdigest(), h_md5.hexdigest()


def stream_fetch_with_hashes(
    url: str, dst_path: Path | str, *, expected_md5: str | None = None,
    expected_sha256: str | None = None, retries: int = 8, max_attempts: int = 6,
) -> dict[str, Any]:
    """Resumable IPv4 `curl -C -` fetch into `.part`, verifying full SHA256+MD5 before rename."""
    if max_attempts < 1:
        raise ValueError(f"max_attempts must be >= 1, got {max_attempts}")
    dst_p = Path(dst_path)
    dst_p.parent.mkdir(parents=True, exist_ok=True)
    part_p, norm_url = dst_p.with_name(dst_p.name + ".part"), normalize_ena_url(url)
    exp_md5 = expected_md5.strip().lower() if expected_md5 is not None else None
    exp_sha = expected_sha256.strip().lower() if expected_sha256 is not None else None

    if dst_p.is_file() and exp_md5 is not None:
        t0 = time.monotonic()
        size_bytes, actual_sha256, actual_md5 = _hash_file_sha256_md5(dst_p)
        elapsed = max(time.monotonic() - t0, 1e-6)
        if actual_md5 == exp_md5 and (exp_sha is None or actual_sha256 == exp_sha):
            return {
                "url": norm_url, "dst_path": str(dst_p), "bytes": size_bytes, "elapsed_sec": round(elapsed, 3),
                "ingress_mb_per_sec": round((size_bytes / 1_000_000.0) / elapsed, 3),
                "md5": actual_md5, "sha256": actual_sha256, "md5_verified": True, "attempts": 0, "reused_existing": True,
            }
    dst_p.unlink(missing_ok=True)

    cur_url, last_err, t_start = norm_url, None, time.monotonic()
    for attempt in range(1, max_attempts + 1):
        cmd = ["curl", "-4", "-fSL", "--http1.1", "-C", "-", "--retry", str(int(retries)), "--retry-all-errors",
               "--retry-delay", "5", "--connect-timeout", "30", "--speed-limit", "10240", "--speed-time", "90", "-o", str(part_p), cur_url]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", check=False)
        if proc.returncode == 0:
            if not part_p.is_file():
                raise RuntimeError(f"Missing downloaded output for {cur_url}: {part_p}")
            size_bytes, actual_sha256, actual_md5 = _hash_file_sha256_md5(part_p)
            if exp_md5 is not None and actual_md5 != exp_md5:
                part_p.unlink(missing_ok=True)
                raise RuntimeError(f"MD5 mismatch for {dst_p.name}: expected {exp_md5}, got {actual_md5}")
            if exp_sha is not None and actual_sha256 != exp_sha:
                part_p.unlink(missing_ok=True)
                raise RuntimeError(f"SHA256 mismatch for {dst_p.name}: expected {exp_sha}, got {actual_sha256}")
            elapsed = max(time.monotonic() - t_start, 1e-6)
            os.replace(part_p, dst_p)
            return {"url": cur_url, "dst_path": str(dst_p), "bytes": size_bytes, "elapsed_sec": round(elapsed, 3),
                    "ingress_mb_per_sec": round((size_bytes / 1_000_000.0) / elapsed, 3), "md5": actual_md5,
                    "sha256": actual_sha256, "md5_verified": exp_md5 is not None, "attempts": attempt, "reused_existing": False}
        last_err = RuntimeError(f"Resumable curl failed (rc={proc.returncode}) for {cur_url}: {proc.stderr.strip()}")
        if proc.returncode == 33 or (proc.returncode == 22 and "416" in proc.stderr):
            part_p.unlink(missing_ok=True)
        if attempt >= 2 and proc.returncode in (7, 56) and cur_url.startswith("https://ftp.sra.ebi.ac.uk/"):
            cur_url = "http://" + cur_url[8:]
        if attempt < max_attempts:
            time.sleep(5 * attempt)
    raise last_err if last_err is not None else RuntimeError(f"Resumable curl failed for {cur_url}")


def _run_checked(cmd: list[str]) -> str:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nSTDERR: {proc.stderr.strip()}")
    return proc.stdout


def _write_seq_list_from_bed(bed_path: Path, dst_list: Path, lock: Mapping[str, Any]) -> int:
    scaffolds = [ln.split("\t")[0] for ln in bed_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for contig in scaffolds:
        assert_dev_scaffold_only(contig, lock)
    dst_list.write_text("\n".join(scaffolds) + "\n", encoding="utf-8")
    return len(scaffolds)


def _load_fasta_sequences(fasta_path: Path) -> dict[str, str]:
    seqs, cur_name, chunks = {}, None, []
    with _open_text_maybe_gz(fasta_path) as fin:
        for raw_line in fin:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_name is not None:
                    seqs[cur_name] = "".join(chunks)
                tok = (line[1:].strip().split() or [""])[0]
                if not tok or tok in seqs:
                    raise ValueError(f"Invalid or duplicate FASTA header {tok!r} in {fasta_path}")
                cur_name, chunks = tok, []
            else:
                chunks.append(line.upper())
        if cur_name is not None:
            seqs[cur_name] = "".join(chunks)
    return seqs


def verify_mac_ies_junction_parity(
    mac_fasta: Path | str, mac_ies_gff3: Path | str, min_exact_frac: float = 0.999,
) -> dict[str, Any]:
    """Verify exact 32-bp `junction_seq` parity at `pos-16:pos+16` for every MAC IES."""
    fa_p, gff_p = Path(mac_fasta), Path(mac_ies_gff3)
    if not fa_p.is_file() or not gff_p.is_file():
        raise FileNotFoundError(f"Missing MAC FASTA or MAC IES GFF3: fa={fa_p}, gff3={gff_p}")
    if not (0.0 < float(min_exact_frac) <= 1.0):
        raise ValueError(f"min_exact_frac must be in (0, 1], got {min_exact_frac!r}")
    seqs, total, exact, mismatch, out_of_bounds = _load_fasta_sequences(fa_p), 0, 0, 0, 0
    oob_samples, mis_samples = [], []
    with gff_p.open("r", encoding="utf-8") as fin:
        for raw_line in fin:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                raise ValueError(f"Malformed MAC IES GFF3 record: {line!r}")
            scaf, pos = cols[0], int(cols[3])
            jseq = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv).get("junction_seq", "").strip().upper()
            if len(jseq) != 32:
                raise ValueError(f"Expected 32-bp junction_seq on {scaf}:{pos}, got len={len(jseq)}")
            total += 1
            seq = seqs.get(scaf)
            if seq is None or pos - 16 < 0 or pos + 16 > len(seq):
                out_of_bounds += 1
                oob_samples += [f"{scaf}:{pos}(len={len(seq) if seq is not None else 'MISSING'})"] if len(oob_samples) < 5 else []
            elif seq[pos - 16 : pos + 16] == jseq:
                exact += 1
            else:
                mismatch += 1
                mis_samples += [f"{scaf}:{pos}"] if len(mis_samples) < 5 else []
    if total == 0:
        raise RuntimeError(f"No IES records found in {gff_p}")
    exact_frac = exact / float(total)
    stats: dict[str, Any] = {
        "mac_fasta": str(fa_p), "mac_ies_gff3": str(gff_p), "total": total, "exact": exact,
        "mismatch": mismatch, "out_of_bounds": out_of_bounds, "exact_frac": round(exact_frac, 6),
        "min_exact_frac": float(min_exact_frac), "passed": out_of_bounds == 0 and exact_frac >= float(min_exact_frac),
    }
    if not stats["passed"]:
        raise RuntimeError(
            f"MAC/IES junction_seq parity gate FAILED: exact={exact}/{total} ({exact_frac:.4%}), "
            f"mismatch={mismatch}, out_of_bounds={out_of_bounds}, min_exact_frac={min_exact_frac:.4%} "
            f"(strain mismatch e.g. d4-2 GCA_000165425.1 vs strain-51 ptetraurelia_mac_51.fa; "
            f"oob={oob_samples}, mismatch={mis_samples})."
        )
    return stats


def stage_paramecium_references(
    ref_dir: Path | str, lock: Mapping[str, Any], *, threads: int = 8, parties_threads: int = 4,
    mac_fasta_override: Path | str | None = None,
    parties_bin: str = "parties", samtools_bin: str = "samtools", bowtie2_build_bin: str = "bowtie2-build",
) -> dict[str, Any]:
    """Stage full 697-scaffold strain-51 MAC & MAC+IES indices plus locked DEV-only masks."""
    ref_p = Path(ref_dir)
    ref_p.mkdir(parents=True, exist_ok=True)
    override_p = Path(mac_fasta_override) if mac_fasta_override is not None else None
    if override_p is not None and not override_p.is_file():
        raise FileNotFoundError(f"mac_fasta_override not found: {override_p}")
    override_sha = sha256_file(override_p) if override_p is not None else None
    manifest_p = ref_p / "reference_manifest.json"
    req_keys = ("mac_fasta", "mac_with_ies_fasta", "dev_ies_mac_gff3", "dev_ies_mac_with_ies_gff3",
                "dev_mac_bed", "dev_mac_with_ies_bed", "dev_mac_seq_list", "dev_mac_with_ies_seq_list")
    if manifest_p.is_file():
        cached = json.loads(manifest_p.read_text(encoding="utf-8"))
        jp = cached.get("junction_parity") or {}
        if (cached.get("lock_manifest_sha256") == lock["manifest_sha256"] and jp.get("passed") is True and jp.get("out_of_bounds") == 0
                and (override_sha is None or cached.get("mac_fasta_source_sha256") == override_sha)
                and Path(cached["bt2_indices"]["mac"] + ".1.bt2").is_file() and Path(cached["bt2_indices"]["mac_with_ies"] + ".1.bt2").is_file()
                and all(Path(cached["files"][k]).is_file() for k in req_keys)):
            return cached

    raw_mic_gff3 = ref_p / "internal_eliminated_sequence_MAC_with_IES.gff3"
    if not raw_mic_gff3.is_file():
        stream_fetch_with_hashes(SWART_IES_MAC_WITH_IES_GFF3_URL, raw_mic_gff3, expected_sha256=EXPECTED_IES_GFF3_SHA256)
    if override_p is not None:
        raw_mac_fa, mac_source = override_p, str(override_p)
    else:
        raw_mac_fa, mac_source = ref_p / "ptetraurelia_mac_51.source.fa", PARAMECIUMDB_MAC_51_FA_URL
        if not raw_mac_fa.is_file():
            stream_fetch_with_hashes(PARAMECIUMDB_MAC_51_FA_URL, raw_mac_fa)
    raw_mac_sha = override_sha if override_sha is not None else sha256_file(raw_mac_fa)

    mac_fa, mac_ies_gff3 = ref_p / "ptetraurelia_mac_51.fa", ref_p / "internal_eliminated_sequence_MAC.gff3"
    norm_stats = normalize_fasta_to_scaffold51(raw_mac_fa, mac_fa, {}, expected_scaffolds=EXPECTED_TOTAL_COUNT)
    derive_stats = derive_mac_ies_gff3_from_germline_gff3(raw_mic_gff3, mac_ies_gff3, expected_total_iess=EXPECTED_TOTAL_IESS)
    # Mandatory pre-Insert / pre-bowtie2 junction parity gate (blocks d4-2 vs strain-51 mismatches).
    parity_stats = verify_mac_ies_junction_parity(mac_fa, mac_ies_gff3)

    insert_dir = ref_p / "parties_insert"
    _run_checked([
        parties_bin, "Insert", "-genome", str(mac_fa), "-ies", str(mac_ies_gff3),
        "-out_dir", str(insert_dir), "-suffix", "_with_IES", "-threads", str(parties_threads), "-force",
    ])
    insert_fa = insert_dir / "Insert" / "Insert.fa"
    if not insert_fa.is_file() or not (insert_dir / "Insert" / "Insert.gff3").is_file():
        raise RuntimeError(f"ParTIES Insert missing outputs in {insert_dir / 'Insert'}")
    mac_with_ies_fa = ref_p / "ptetraurelia_mac_51_with_ies.fa"
    shutil.copy2(insert_fa, mac_with_ies_fa)
    for fa in (mac_fa, mac_with_ies_fa):
        _run_checked([samtools_bin, "faidx", str(fa)])
    fai_canon = {normalize_scaffold_name(ln.split("\t")[0]) for ln in Path(f"{mac_fa}.fai").read_text(encoding="utf-8").splitlines() if ln.strip()}
    if fai_canon != (lock["dev_scaffold_set"] | lock["vault_final_scaffold_set"]):
        raise RuntimeError("Scaffold set mismatch between ptetraurelia_mac_51.fa.fai and PARAMECIUM_EXPB_LOCK.json")
    mac_bt2, mic_bt2 = ref_p / "ptetraurelia_mac_51", ref_p / "ptetraurelia_mac_51_with_ies"
    for fa, idx in ((mac_fa, mac_bt2), (mac_with_ies_fa, mic_bt2)):
        _run_checked([bowtie2_build_bin, "--threads", str(threads), str(fa), str(idx)])
    dev_ies_mac, dev_ies_mic = ref_p / "dev_ies_mac.gff3", ref_p / "dev_ies_mac_with_ies.gff3"
    gff_mac, gff_mic = filter_gff3_to_dev_only(mac_ies_gff3, dev_ies_mac, lock), filter_gff3_to_dev_only(raw_mic_gff3, dev_ies_mic, lock)
    if gff_mac["dev_records"] != EXPECTED_DEV_IESS or gff_mic["dev_records"] != EXPECTED_DEV_IESS or gff_mic["vault_dropped"] != EXPECTED_VAULT_IESS:
        raise RuntimeError(f"DEV IES filter mismatch: mac={gff_mac}, mic={gff_mic}")
    dev_mac_bed, dev_mic_bed = ref_p / "dev_scaffolds_mac.bed", ref_p / "dev_scaffolds_mac_with_ies.bed"
    bed_mac = write_dev_bed_from_fasta_index(f"{mac_fa}.fai", dev_mac_bed, lock, require_all_dev_scaffolds=True)
    bed_mic = write_dev_bed_from_fasta_index(f"{mac_with_ies_fa}.fai", dev_mic_bed, lock, require_all_dev_scaffolds=True)
    dev_mac_list, dev_mic_list = ref_p / "dev_scaffolds_mac.list", ref_p / "dev_scaffolds_mac_with_ies.list"
    if _write_seq_list_from_bed(dev_mac_bed, dev_mac_list, lock) != EXPECTED_DEV_COUNT or _write_seq_list_from_bed(dev_mic_bed, dev_mic_list, lock) != EXPECTED_DEV_COUNT:
        raise RuntimeError("DEV sequence list count mismatch.")
    files_map = {
        "mac_fasta": str(mac_fa), "mac_fai": f"{mac_fa}.fai", "mac_with_ies_fasta": str(mac_with_ies_fa),
        "mac_with_ies_fai": f"{mac_with_ies_fa}.fai", "full_ies_mac_gff3": str(mac_ies_gff3),
        "full_ies_mac_with_ies_gff3": str(raw_mic_gff3), "dev_ies_mac_gff3": str(dev_ies_mac),
        "dev_ies_mac_with_ies_gff3": str(dev_ies_mic), "dev_mac_bed": str(dev_mac_bed),
        "dev_mac_with_ies_bed": str(dev_mic_bed), "dev_mac_seq_list": str(dev_mac_list),
        "dev_mac_with_ies_seq_list": str(dev_mic_list),
    }
    manifest: dict[str, Any] = {
        "schema_version": "PARAMECIUM_EXPB_REF_MANIFEST_v1", "lock_manifest_sha256": lock["manifest_sha256"],
        "mac_fasta_source": mac_source, "mac_fasta_source_sha256": raw_mac_sha, "junction_parity": parity_stats,
        "n_scaffolds_full": norm_stats["n_scaffolds"], "n_scaffolds_dev": bed_mac["dev_scaffolds_written"],
        "n_ies_full": derive_stats["n_ies_written"], "n_ies_dev": gff_mic["dev_records"],
        "n_ies_vault_dropped": gff_mic["vault_dropped"], "dev_mac_bp": bed_mac["dev_bp_written"],
        "dev_mac_with_ies_bp": bed_mic["dev_bp_written"], "bt2_indices": {"mac": str(mac_bt2), "mac_with_ies": str(mic_bt2)},
        "files": files_map, "sha256": {k: sha256_file(v) for k, v in files_map.items()},
    }
    manifest_p.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def parse_flagstat_text(text: str) -> dict[str, Any]:
    """Parse `samtools flagstat` text into total, mapped, and properly-paired stats."""
    total = mapped = properly_paired = 0
    for line in text.splitlines():
        s = line.strip()
        if "in total" in s:
            total = int(s.split()[0])
        elif "properly paired" in s:
            properly_paired = int(s.split()[0])
        elif "mapped (" in s and "primary mapped" not in s and "mate" not in s:
            mapped = int(s.split()[0])
    return {
        "total_reads": total, "mapped_reads": mapped,
        "mapped_rate": round(mapped / total, 6) if total > 0 else 0.0,
        "properly_paired_reads": properly_paired,
        "properly_paired_rate": round(properly_paired / total, 6) if total > 0 else 0.0,
    }


def align_and_filter_to_dev_bam(
    r1_fastq_gz: Path | str, r2_fastq_gz: Path | str, bt2_index: str, dev_bed: Path | str,
    out_dev_bam: Path | str, lock: Mapping[str, Any], *, threads: int = 16, sort_tmp_prefix: Path | str,
    bowtie2_bin: str = "bowtie2", samtools_bin: str = "samtools",
    cmd_runner: Callable[[list[str]], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Align paired .fastq.gz directly to BAM (no .sam), filter to DEV BED, verify 0 VAULT reads."""
    out_p = Path(out_dev_bam)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    full_bam = out_p.with_name(out_p.stem + ".full_tmp.bam")
    sort_t = max(1, min(4, int(threads) // 4))
    bt2_t = max(1, int(threads) - sort_t)
    pipe_cmd = (
        f"set -euo pipefail; {shlex.quote(bowtie2_bin)} --threads {bt2_t} --quiet --local "
        f"-x {shlex.quote(bt2_index)} -1 {shlex.quote(str(r1_fastq_gz))} -2 {shlex.quote(str(r2_fastq_gz))} -X 1000 "
        f"| {shlex.quote(samtools_bin)} view -@ {sort_t} -u - "
        f"| {shlex.quote(samtools_bin)} sort -@ {sort_t} -m 512M -T {shlex.quote(str(sort_tmp_prefix))} -o {shlex.quote(str(full_bam))} -"
    )
    t0 = time.monotonic()
    try:
        align_metrics = cmd_runner(["bash", "-c", pipe_cmd]) if cmd_runner else {"out": _run_checked(["bash", "-c", pipe_cmd])}
        flagstat_txt = _run_checked([samtools_bin, "flagstat", "-@", str(threads), str(full_bam)])
        _run_checked([samtools_bin, "view", "-@", str(threads), "-b", "-L", str(dev_bed), "-o", str(out_p), str(full_bam)])
        _run_checked([samtools_bin, "index", "-@", str(threads), str(out_p)])
    finally:
        full_bam.unlink(missing_ok=True)
        for leftover in Path(sort_tmp_prefix).parent.glob(Path(sort_tmp_prefix).name + "*"):
            if leftover.is_file():
                leftover.unlink(missing_ok=True)
    return {
        "dev_bam": str(out_p), "elapsed_sec": round(time.monotonic() - t0, 3),
        "flagstat": parse_flagstat_text(flagstat_txt), "flagstat_raw": flagstat_txt,
        "bam_guard": verify_zero_vault_in_bam_header_or_reads(out_p, lock, samtools_bin=samtools_bin),
        "align_metrics": align_metrics,
    }


def compute_dev_flanking_coverage(
    dev_mic_bam: Path | str, dev_ies_mic_gff3: Path | str, mic_fai: Path | str,
    dst_tsv_gz: Path | str, lock: Mapping[str, Any], *, flank_bp: int = 150, samtools_bin: str = "samtools",
) -> dict[str, Any]:
    """Compute per-IES DEV callable flanking depth via `samtools bedcov` and verify DEV-only."""
    verify_zero_vault_in_bam_header_or_reads(dev_mic_bam, lock, samtools_bin=samtools_bin)
    contig_lens = {p[0]: int(p[1]) for ln in Path(mic_fai).read_text(encoding="utf-8").splitlines() if len(p := ln.strip().split("\t")) >= 2}
    dst_p = Path(dst_tsv_gz)
    dst_p.parent.mkdir(parents=True, exist_ok=True)
    bed_tmp, ies_meta = dst_p.with_name(dst_p.name + ".flanks.bed"), []
    try:
        with Path(dev_ies_mic_gff3).open("r", encoding="utf-8") as fin, bed_tmp.open("w", encoding="utf-8") as fb:
            for raw_line in fin:
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                # FIRST-LINE PARSER GUARD: refuse any non-DEV scaffold immediately.
                assert_dev_scaffold_only(cols[0], lock)
                scaf, clen = cols[0], contig_lens[cols[0]]
                s0, e0 = max(0, int(cols[3]) - 1), min(clen, int(cols[4]))
                ies_id = next((kv[3:] for kv in cols[8].split(";") if kv.startswith("ID=")), "")
                if s0 > max(0, s0 - flank_bp):
                    fb.write(f"{scaf}\t{max(0, s0 - flank_bp)}\t{s0}\t{ies_id}\tL\n")
                if min(clen, e0 + flank_bp) > e0:
                    fb.write(f"{scaf}\t{e0}\t{min(clen, e0 + flank_bp)}\t{ies_id}\tR\n")
                ies_meta.append((ies_id, scaf))
        depths: dict[str, dict[str, float]] = {}
        for line in _run_checked([samtools_bin, "bedcov", str(bed_tmp), str(dev_mic_bam)]).splitlines():
            parts = line.strip().split("\t")
            if len(parts) >= 6:
                depths.setdefault(parts[3], {})[parts[4]] = int(parts[5]) / float(max(1, int(parts[2]) - int(parts[1])))
        callable_ge10 = 0
        with gzip.open(dst_p, "wt", encoding="utf-8") as fout:
            fout.write("ies_id\tscaffold\tleft_flank_depth\tright_flank_depth\tmean_flank_depth\tcallable_ge_10x\n")
            for ies_id, scaf in ies_meta:
                d = depths.get(ies_id, {})
                ld, rd = d.get("L", 0.0), d.get("R", 0.0)
                md = 0.5 * (ld + rd)
                is_call = int(md >= 10.0)
                callable_ge10 += is_call
                fout.write(f"{ies_id}\t{scaf}\t{ld:.3f}\t{rd:.3f}\t{md:.3f}\t{is_call}\n")
    finally:
        bed_tmp.unlink(missing_ok=True)
    guard_res = verify_table_dev_only(dst_p, "scaffold", lock, ies_id_col="ies_id")
    return {"dst_tsv_gz": str(dst_p), "n_dev_ies": len(ies_meta), "callable_ge_10x": callable_ge10, "sha256": sha256_file(dst_p), "table_guard": guard_res}


def _gzip_file(src: Path, dst_gz: Path) -> str:
    dst_gz.parent.mkdir(parents=True, exist_ok=True)
    with src.open("rb") as fin, gzip.open(dst_gz, "wb", compresslevel=6) as fout:
        shutil.copyfileobj(fin, fout, length=1 << 20)
    return sha256_file(dst_gz)


def build_parties_cli_commands(
    ref_manifest: Mapping[str, Any], dev_mac_bam: Path | str, dev_mic_bam: Path | str,
    miret_out_dir: Path | str, milord_out_dir: Path | str, *, threads: int = 4, parties_bin: str = "parties",
) -> dict[str, list[str]]:
    """Build exact verified ParTIES MIRET and MILORD commands restricted to DEV scaffolds."""
    files = ref_manifest["files"]
    return {
        "miret": [
            parties_bin, "MIRET", "-genome", files["mac_fasta"], "-germline_genome", files["mac_with_ies_fasta"],
            "-bam", str(dev_mac_bam), "-germline_bam", str(dev_mic_bam),
            "-ies", files["dev_ies_mac_gff3"], "-germline_ies", files["dev_ies_mac_with_ies_gff3"],
            "-list_of_seq", files["dev_mac_seq_list"], "-score_method", "IES", "-tab",
            "-out_dir", str(miret_out_dir), "-threads", str(threads), "-force",
        ],
        "milord": [
            parties_bin, "MILORD", "-genome", files["mac_with_ies_fasta"], "-bam", str(dev_mic_bam),
            "-list_of_seq", files["dev_mac_with_ies_seq_list"],
            "-out_dir", str(milord_out_dir), "-threads", str(threads), "-force",
        ],
    }


def run_single_library_parties_pipeline(
    run_accession: str, run_meta: Mapping[str, Any], ref_manifest: Mapping[str, Any], lock: Mapping[str, Any],
    *, scratch_dir: Path | str, out_dir: Path | str, threads: int = 16, parties_threads: int = 4,
    parties_bin: str = "parties", bowtie2_bin: str = "bowtie2", samtools_bin: str = "samtools",
    cmd_runner: Callable[[list[str]], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Stream-and-discard execution for 1 WGS library with pre-calling DEV-only guard."""
    run_scratch, run_out = Path(scratch_dir) / run_accession, Path(out_dir) / run_accession
    if run_scratch.exists():
        shutil.rmtree(run_scratch)
    run_scratch.mkdir(parents=True, exist_ok=True)
    run_out.mkdir(parents=True, exist_ok=True)
    expected_md5s = list(run_meta.get("fastq_md5") or [])
    if len(expected_md5s) != 2:
        raise ValueError(f"Expected 2 paired-end fastq_md5 values for {run_accession}, got {expected_md5s!r}")

    try:
        urls = resolve_ena_fastq_urls(run_accession, allow_live_api=True, expected_md5s=expected_md5s)
        if len(urls) != 2:
            raise ValueError(f"Expected 2 paired-end FASTQ URLs for {run_accession}, got {len(urls)}")
        r1_p, r2_p = run_scratch / f"{run_accession}_1.fastq.gz", run_scratch / f"{run_accession}_2.fastq.gz"
        f1 = stream_fetch_with_hashes(urls[0], r1_p, expected_md5=expected_md5s[0])
        f2 = stream_fetch_with_hashes(urls[1], r2_p, expected_md5=expected_md5s[1])

        dev_mac_bam = run_scratch / f"{run_accession}.mac.dev.bam"
        dev_mic_bam = run_scratch / f"{run_accession}.mac_with_ies.dev.bam"
        mac_aln = align_and_filter_to_dev_bam(
            r1_p, r2_p, ref_manifest["bt2_indices"]["mac"], ref_manifest["files"]["dev_mac_bed"],
            dev_mac_bam, lock, threads=threads, sort_tmp_prefix=run_scratch / "sort_mac",
            bowtie2_bin=bowtie2_bin, samtools_bin=samtools_bin, cmd_runner=cmd_runner,
        )
        mic_aln = align_and_filter_to_dev_bam(
            r1_p, r2_p, ref_manifest["bt2_indices"]["mac_with_ies"], ref_manifest["files"]["dev_mac_with_ies_bed"],
            dev_mic_bam, lock, threads=threads, sort_tmp_prefix=run_scratch / "sort_mic",
            bowtie2_bin=bowtie2_bin, samtools_bin=samtools_bin, cmd_runner=cmd_runner,
        )
        for fq in (r1_p, r2_p):
            fq.unlink(missing_ok=True)
        for bam in (dev_mac_bam, dev_mic_bam):
            verify_zero_vault_in_bam_header_or_reads(bam, lock, samtools_bin=samtools_bin)
        miret_dir, milord_dir = run_scratch / "miret_work", run_scratch / "milord_work"
        cmds = build_parties_cli_commands(
            ref_manifest, dev_mac_bam, dev_mic_bam, miret_dir, milord_dir, threads=parties_threads, parties_bin=parties_bin
        )
        miret_metrics = cmd_runner(cmds["miret"]) if cmd_runner else {"rc": 0, "out": _run_checked(cmds["miret"])}
        milord_metrics = cmd_runner(cmds["milord"]) if cmd_runner else {"rc": 0, "out": _run_checked(cmds["milord"])}
        miret_tab, miret_gff3 = miret_dir / "MIRET" / "MIRET.tab", miret_dir / "MIRET" / "MIRET.gff3"
        milord_gff3, milord_stats = milord_dir / "MILORD" / "MILORD.gff3", milord_dir / "MILORD" / "MILORD.stats"
        for req_out in (miret_tab, miret_gff3, milord_gff3, milord_stats):
            if not req_out.is_file():
                raise RuntimeError(f"Expected ParTIES output missing: {req_out}")
        miret_tab_g = verify_table_dev_only(miret_tab, "SEQ_ID", lock, ies_id_col="ID")
        miret_gff_g = verify_table_dev_only(miret_gff3, 0, lock, ies_id_col=8, has_header=False)
        milord_gff_g = verify_table_dev_only(milord_gff3, 0, lock, has_header=False)
        milord_stats_g = verify_table_dev_only(milord_stats, 0, lock, has_header=False)
        if miret_tab_g["rows_checked"] != EXPECTED_DEV_IESS:
            raise RuntimeError(f"MIRET DEV IES count mismatch: got {miret_tab_g['rows_checked']}, expected {EXPECTED_DEV_IESS}")
        flank_cov = compute_dev_flanking_coverage(
            dev_mic_bam, ref_manifest["files"]["dev_ies_mac_with_ies_gff3"], ref_manifest["files"]["mac_with_ies_fai"],
            run_out / f"{run_accession}.dev_flank_coverage.tsv.gz", lock, samtools_bin=samtools_bin,
        )
        fs_mac_p, fs_mic_p = run_out / f"{run_accession}.mac.flagstat.txt", run_out / f"{run_accession}.mac_with_ies.flagstat.txt"
        fs_mac_p.write_text(mac_aln["flagstat_raw"], encoding="utf-8")
        fs_mic_p.write_text(mic_aln["flagstat_raw"], encoding="utf-8")

        outputs_sha = {
            f"{run_accession}.MIRET.tab.gz": _gzip_file(miret_tab, run_out / f"{run_accession}.MIRET.tab.gz"),
            f"{run_accession}.MIRET.gff3.gz": _gzip_file(miret_gff3, run_out / f"{run_accession}.MIRET.gff3.gz"),
            f"{run_accession}.MILORD.gff3.gz": _gzip_file(milord_gff3, run_out / f"{run_accession}.MILORD.gff3.gz"),
            f"{run_accession}.MILORD.stats.gz": _gzip_file(milord_stats, run_out / f"{run_accession}.MILORD.stats.gz"),
            f"{run_accession}.dev_flank_coverage.tsv.gz": flank_cov["sha256"],
            fs_mac_p.name: sha256_file(fs_mac_p), fs_mic_p.name: sha256_file(fs_mic_p),
        }
        out_bytes = sum((run_out / fn).stat().st_size for fn in outputs_sha)
        return {
            "run_accession": run_accession, "fastq_fetch": [f1, f2],
            "mac_alignment": {k: v for k, v in mac_aln.items() if k != "flagstat_raw"},
            "mac_with_ies_alignment": {k: v for k, v in mic_aln.items() if k != "flagstat_raw"},
            "miret_ies_count": miret_tab_g["rows_checked"], "miret_vault_ies_count": 0,
            "milord_alt_junction_count": milord_gff_g["rows_checked"], "milord_vault_junction_count": 0,
            "dev_flank_coverage": flank_cov, "stage_metrics": {"miret": miret_metrics, "milord": milord_metrics},
            "output_files_sha256": outputs_sha, "output_total_mb": round(out_bytes / 1_000_000.0, 3),
            "output_under_50mb": out_bytes < 50_000_000,
            "guards": {"miret_tab": miret_tab_g, "miret_gff3": miret_gff_g, "milord_gff3": milord_gff_g, "milord_stats": milord_stats_g},
        }
    finally:
        if run_scratch.exists():
            shutil.rmtree(run_scratch)
