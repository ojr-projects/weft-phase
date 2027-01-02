"""Blinded Stage-1 DEV-only IES nuisance covariate table builder for Paramecium Exp B.

STRICT ORDER-1 BLINDING & VAULT SEAL:
- ZERO 10.3 bp sequence scoring and ZERO biological outcome (MIRET/MILORD/ISWI/ICOP) access.
- Line-1 `exp_b_guard` enforcement in every parser loop (`0` VAULT_FINAL rows read/emitted).
- Zero AST `assert` statements (`python3 -O` safe); missing annotations preserved as `NA`.
"""
from __future__ import annotations

import argparse, base64, bisect, collections, datetime as dt, gzip, hashlib, json, math, os, statistics, tarfile, urllib.request
from pathlib import Path
from typing import Any, Mapping

from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    DEFAULT_LOCK_PATH, DEFAULT_SIZING_JSON_PATH, EXPECTED_DEV_COUNT, REPO_ROOT,
    assert_dev_scaffold_only, extract_scaffold_from_ies_id, is_dev_scaffold,
    load_paramecium_lock, sha256_file, verify_table_dev_only,
)

DEFAULT_SHARED_ROOT = Path("/home/oliver/data/weft_shared/paramecium")
DEFAULT_MAC_FASTA = DEFAULT_SHARED_ROOT / "ptetraurelia_mac_51.fa"
DEFAULT_DEV_IES_MAC_GFF3 = DEFAULT_SHARED_ROOT / "refs" / "dev_ies_mac.gff3"
DEFAULT_DEV_IES_MIC_GFF3 = DEFAULT_SHARED_ROOT / "refs" / "dev_ies_mac_with_ies.gff3"
DEFAULT_B1_DIR = DEFAULT_SHARED_ROOT / "b1_core_wgs"
DEFAULT_ANNOT_DIR = DEFAULT_SHARED_ROOT / "annotations"
DEFAULT_OUT_TSV_GZ = DEFAULT_B1_DIR / "dev_ies_covariates.tsv.gz"
DEFAULT_OUT_AUDIT_JSON = REPO_ROOT / "results" / "paramecium_exp_b" / "stage1_dev_covariate_audit.json"

EXPECTED_DEV_IESS, EXPECTED_DEV_WGD1_COMPONENTS, EXPECTED_DEV_LONG_ISOLATED_300 = 33987, 400, 461
EXPECTED_MAC_FASTA_SHA256 = "1d9155a9a38f4bb11b08ee898af1ce1c6340f33fd0b52417d8be15f8ffad35e5"

SELLIS_ZENODO_URL = "https://zenodo.org/records/4836464/files/PaperReproducibility_v3.tar.gz?download=1"
SELLIS_FILENAME, SELLIS_EXPECTED_MD5 = "PaperReproducibility_v3.tar.gz", "459940f944434418f0508c3fc4fc046a"
SELLIS_DESC_MEMBER = "PaperReproducibility_v3/Data/1_All_IESs/IES_paramecia_description.txt"
SELLIS_ANNOT_MEMBER = "PaperReproducibility_v3/Data/1_All_IESs/IES_paramecia_annotation.txt"

WAYBACK_GFF3_URL = (
    "https://web.archive.org/web/20260414131721id_/"
    "https://paramecium.i2bc.paris-saclay.fr/files/Paramecium/tetraurelia/51/"
    "annotations/ptetraurelia_mac_51/ptetraurelia_mac_51_annotation_v2.0.gff3"
)
WAYBACK_GFF3_FILENAME = "ptetraurelia_mac_51_annotation_v2.0.gff3"
WAYBACK_GFF3_EXPECTED_SHA1_B32 = "P7CUOSSRHBQ2ZAAIG5OPKHOFRVN4PXZR"

DEVPF_EPI_URL = (
    "https://raw.githubusercontent.com/Swart-lab/DevPF_code/main/"
    "IRS_analysis/huge_IRS_tab/PS17s-ICOP-AS17-all-TOU1-Ptiwi-Ku80s.tab.gz"
)
DEVPF_EPI_FILENAME = "PS17s-ICOP-AS17-all-TOU1-Ptiwi-Ku80s.tab.gz"
DEVPF_EPI_EXPECTED_SHA256 = "7c2c6e5240b01fadeba42fb5c3f929e5190673f231a17626ddba69529b7d4f57"

# Strictly allowlisted published upstream epigenetic pathway columns ONLY (NEVER ISWI/ICOP outcomes).
EPI_PATHWAY_ALLOWLIST: tuple[tuple[str, str], ...] = (
    ("EZL1", "epi_irs_ezl1"), ("DCL2/3", "epi_irs_dcl23"), ("DCL5", "epi_irs_dcl5"),
    ("DCL2/3/5", "epi_irs_dcl235"), ("PTCAF1", "epi_irs_ptcaf1"), ("NOWA1/2_a", "epi_irs_nowa12_a"),
    ("NOWA1/2_b", "epi_irs_nowa12_b"), ("TFIIS4", "epi_irs_tfiis4"), ("PGM", "epi_irs_pgm"),
)
FORBIDDEN_OUTCOME_TOKENS: tuple[str, ...] = ("ISWI", "ICOP", "MIRET", "MILORD")
ALL8_RUNS: tuple[str, ...] = (
    "ERR2010816", "ERR2010817", "ERR2010819", "ERR2010820",
    "ERR12053504", "ERR12053505", "ERR12053506", "ERR12053507",
)
ND7_CTRL_RUNS: tuple[str, ...] = ("ERR2010819", "ERR2010820", "ERR12053504")
BROWSER_UA = "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36"

_COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_TAYAGYNR_IUPAC: tuple[frozenset[str], ...] = (
    frozenset("T"), frozenset("A"), frozenset("CT"), frozenset("A"),
    frozenset("G"), frozenset("CT"), frozenset("ACGT"), frozenset("AG"),
)
_VALID_ACGT = frozenset("ACGT")
OUTPUT_COLUMNS: tuple[str, ...] = (
    "ies_id", "scaffold", "wgd1_component_id", "mac_pos", "mic_start", "mic_end", "ies_len",
    "dist_prev_ies_mac", "dist_next_ies_mac", "min_neighbor_dist_mac", "is_long_isolated_300",
    "left_tayagynr_score", "right_tayagynr_score", "mean_tayagynr_score",
    "mac_flank_gc", "ies_body_gc", "gc_step_inward",
    "mac_flank_g_count", "mac_flank_at_frac", "mac_flank_distinct_3mer",
    "in_cds", "in_intron", "in_utr_or_ncrna", "intergenic", "coding_frame",
    "ies_age_sellis", "ies_age_sellis_class", "ies_age_sellis_lca", "ies_age_sellis_lca_class",
    "baseline_flank_cov_nd7_mean", "baseline_flank_cov_all8_mean", "callable_ge_10x_all8",
    "epi_irs_ezl1", "epi_irs_dcl23", "epi_irs_dcl5", "epi_irs_dcl235",
    "epi_irs_ptcaf1", "epi_irs_nowa12_a", "epi_irs_nowa12_b", "epi_irs_tfiis4", "epi_irs_pgm",
)


def reverse_complement(seq: str) -> str:
    """Return uppercase reverse complement of a DNA string."""
    return seq.upper().translate(_COMP_TABLE)[::-1]


def score_tayagynr_8bp(seq8: str) -> int:
    """Score exact 8-bp inward match to 5'-TAYAGYNR-3' (range 0..8)."""
    s = seq8.upper()
    if len(s) != 8:
        raise ValueError(f"Expected 8-bp motif string, got len={len(s)}: {seq8!r}")
    return sum(1 for ch, allowed in zip(s, _TAYAGYNR_IUPAC) if ch in allowed)


def score_ies_terminal_motifs(ies_seq: str) -> tuple[int, int, float]:
    """Compute left (5'->3') and right (RC 5'->3') 8-bp inward TAYAGYNR match scores.

    In ParTIES GFF3, `ies_seq` begins with the left `TA` and ends just before the right `TA`,
    so left_8 = ies_seq[:8] and right_8 = reverse_complement(ies_seq[-6:] + 'TA').
    """
    sq = ies_seq.upper()
    if len(sq) < 8:
        raise ValueError(f"IES sequence shorter than 8 bp: len={len(sq)}")
    if sq[:2] != "TA":
        raise ValueError(f"IES sequence does not begin with canonical TA: {sq[:8]!r}")
    l_sc = score_tayagynr_8bp(sq[:8])
    r_sc = score_tayagynr_8bp(reverse_complement(sq[-6:] + "TA"))
    return l_sc, r_sc, 0.5 * (l_sc + r_sc)


def compute_flank_and_body_composition(
    mac_seq: str, mac_pos: int, ies_seq: str, *, flank_bp: int = 75,
) -> dict[str, Any]:
    """Compute ±flank_bp external MAC flank composition, IES body GC, and 3-mer complexity."""
    if mac_pos < 1 or mac_pos + 1 > len(mac_seq):
        raise ValueError(f"mac_pos={mac_pos} out of bounds for scaffold len={len(mac_seq)}")
    if mac_seq[mac_pos - 1 : mac_pos + 1].upper() != "TA":
        raise ValueError(f"Expected MAC TA at 1-based pos {mac_pos}, found {mac_seq[mac_pos - 1 : mac_pos + 1]!r}")
    left = mac_seq[max(0, mac_pos - 1 - flank_bp) : mac_pos - 1].upper()
    right = mac_seq[mac_pos + 1 : min(len(mac_seq), mac_pos + 1 + flank_bp)].upper()
    flank = left + right
    g_cnt, c_cnt, a_cnt, t_cnt = flank.count("G"), flank.count("C"), flank.count("A"), flank.count("T")
    vf = a_cnt + c_cnt + g_cnt + t_cnt
    flank_gc = (g_cnt + c_cnt) / vf if vf > 0 else None
    flank_at = (a_cnt + t_cnt) / vf if vf > 0 else None

    body = ies_seq.upper()
    bg, bc, ba, bt = body.count("G"), body.count("C"), body.count("A"), body.count("T")
    vb = ba + bc + bg + bt
    body_gc = (bg + bc) / vb if vb > 0 else None
    kmers = {
        seg[i : i + 3] for seg in (left, right) for i in range(max(0, len(seg) - 2))
        if seg[i] in _VALID_ACGT and seg[i + 1] in _VALID_ACGT and seg[i + 2] in _VALID_ACGT
    }
    return {
        "mac_flank_gc": flank_gc, "ies_body_gc": body_gc,
        "gc_step_inward": (body_gc - flank_gc) if (body_gc is not None and flank_gc is not None) else None,
        "mac_flank_g_count": g_cnt, "mac_flank_at_frac": flank_at, "mac_flank_distinct_3mer": len(kmers),
    }


def compute_neighbor_distances_and_isolation(rows: list[dict[str, Any]]) -> None:
    """Populate MAC neighbor distances and `is_long_isolated_300` in-place."""
    by_scaf: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for rec in rows:
        by_scaf[rec["scaffold"]].append(rec)
    for sc_rows in by_scaf.values():
        sc_rows.sort(key=lambda r: (r["mac_pos"], r["ies_id"]))
        n = len(sc_rows)
        for i, rec in enumerate(sc_rows):
            d_prev = (rec["mac_pos"] - sc_rows[i - 1]["mac_pos"]) if i > 0 else None
            d_next = (sc_rows[i + 1]["mac_pos"] - rec["mac_pos"]) if i + 1 < n else None
            d_min = min(d_prev, d_next) if (d_prev is not None and d_next is not None) else (d_prev if d_prev is not None else d_next)
            rec["dist_prev_ies_mac"], rec["dist_next_ies_mac"], rec["min_neighbor_dist_mac"] = d_prev, d_next, d_min
            rec["is_long_isolated_300"] = 1 if (rec["ies_len"] >= 300 and (d_min is None or d_min > 250)) else 0


def _hash_file_digests(path: Path) -> dict[str, Any]:
    h256, hmd5, hsha1, nbytes = hashlib.sha256(), hashlib.md5(), hashlib.sha1(), 0
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            nbytes += len(chunk); h256.update(chunk); hmd5.update(chunk); hsha1.update(chunk)
    return {
        "bytes": nbytes, "sha256": h256.hexdigest(), "md5": hmd5.hexdigest(),
        "sha1": hsha1.hexdigest(), "sha1_b32": base64.b32encode(hsha1.digest()).decode("ascii"),
    }


def ensure_public_asset(
    url: str, dst: Path, *, expected_sha256: str | None = None,
    expected_md5: str | None = None, expected_sha1_b32: str | None = None, allow_download: bool = True,
) -> dict[str, Any]:
    """Verify local public annotation asset or download atomically and verify digest."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.is_file():
        if not allow_download:
            raise FileNotFoundError(f"Missing annotation asset (download disabled): {dst}")
        tmp = dst.with_name(dst.name + ".part")
        req = urllib.request.Request(url, headers={"User-Agent": BROWSER_UA})
        try:
            with urllib.request.urlopen(req, timeout=120) as resp, tmp.open("wb") as out:
                for chunk in iter(lambda: resp.read(1 << 18), b""):
                    out.write(chunk)
            os.replace(tmp, dst)
        except Exception:
            tmp.unlink(missing_ok=True)
            raise
    dig = _hash_file_digests(dst)
    for k, exp in (("sha256", expected_sha256), ("md5", expected_md5), ("sha1_b32", expected_sha1_b32)):
        if exp and dig[k] != exp:
            raise RuntimeError(f"{k} mismatch for {dst}: got {dig[k]}, expected {exp}")
    return {"url": url, "local_path": str(dst), **dig}


def load_wgd1_component_map(sizing_json_path: Path, lock: Mapping[str, Any]) -> dict[str, str]:
    """Map all 526 locked DEV scaffolds -> exact 400 DEV WGD1 component IDs."""
    man = json.loads(sizing_json_path.read_text(encoding="utf-8"))["assembly_and_wgd_safe_75_25_split"]["locked_partition_manifest"]
    if man.get("manifest_sha256") != lock["manifest_sha256"]:
        raise RuntimeError("Sizing JSON manifest_sha256 does not match locked PARAMECIUM_EXPB_LOCK.json.")
    s2c = {assert_dev_scaffold_only(s, lock): str(b["component_id"]) for b in man["multi_scaffold_wgd1_blocks"] if b.get("split") == "DEV" for s in b["scaffolds"]}
    for sc in lock["dev_scaffolds"]:
        s2c.setdefault(canon := assert_dev_scaffold_only(sc, lock), f"comp_{canon}")
    if len(s2c) != EXPECTED_DEV_COUNT or len(set(s2c.values())) != EXPECTED_DEV_WGD1_COMPONENTS:
        raise RuntimeError(f"DEV WGD1 map invalid: scaffolds={len(s2c)}, comps={len(set(s2c.values()))}")
    return s2c


def _parse_gff3_attrs(attr_field: str) -> dict[str, str]:
    return {k: v for tok in attr_field.strip().split(";") if "=" in tok for k, v in (tok.split("=", 1),)}


def load_dev_mac_fasta(mac_fasta: Path, lock: Mapping[str, Any]) -> dict[str, str]:
    """Load ONLY locked DEV scaffolds from `ptetraurelia_mac_51.fa` (line-1 skip of VAULT_FINAL)."""
    seqs: dict[str, str] = {}
    cur_scaf, buf = None, []
    with mac_fasta.open("r", encoding="utf-8") as fh:
        for raw in fh:
            if raw.startswith(">"):
                if cur_scaf is not None: seqs[cur_scaf] = "".join(buf).upper()
                tok = raw[1:].strip().split()[0]
                cur_scaf, buf = (assert_dev_scaffold_only(tok, lock), []) if is_dev_scaffold(tok, lock) else (None, [])
            elif cur_scaf is not None and (s := raw.strip()):
                buf.append(s)
    if cur_scaf is not None: seqs[cur_scaf] = "".join(buf).upper()
    if len(seqs) != EXPECTED_DEV_COUNT:
        raise RuntimeError(f"Expected {EXPECTED_DEV_COUNT} DEV FASTA scaffolds, loaded {len(seqs)}")
    return seqs


def _iter_dev_ies_gff3(path: Path, lock: Mapping[str, Any]):
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            if not (line := raw.strip()) or line.startswith("#"):
                continue
            cols = line.split("\t")
            sc = assert_dev_scaffold_only(cols[0], lock)
            attrs = _parse_gff3_attrs(cols[8])
            ies_id = attrs["ID"]
            id_sc = extract_scaffold_from_ies_id(ies_id)
            if id_sc is None or assert_dev_scaffold_only(id_sc, lock) != sc:
                raise PermissionError(f"IES ID {ies_id!r} mismatches scaffold {sc!r}")
            yield sc, int(cols[3]), int(cols[4]), ies_id, attrs


def load_dev_ies_coordinates(mac_gff3: Path, mic_gff3: Path, lock: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Parse DEV MAC and MAC+IES GFF3s with line-1 `assert_dev_scaffold_only` guard."""
    mic_map = {ies_id: (sc, s_i, e_i, e_i - s_i + 1) for sc, s_i, e_i, ies_id, _ in _iter_dev_ies_gff3(mic_gff3, lock)}
    rows: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for sc, mac_pos, _e, ies_id, attrs in _iter_dev_ies_gff3(mac_gff3, lock):
        if ies_id in seen_ids or ies_id not in mic_map:
            raise RuntimeError(f"MAC/MIC IES mismatch or duplicate ID: {ies_id!r}")
        seen_ids.add(ies_id)
        mic_sc, mic_s, mic_e, mic_len = mic_map[ies_id]
        seq = attrs["sequence"].upper()
        if mic_sc != sc or len(seq) != mic_len:
            raise RuntimeError(f"Length/scaffold mismatch for {ies_id}: mic={mic_len}, seq={len(seq)}")
        rows.append({"ies_id": ies_id, "scaffold": sc, "mac_pos": mac_pos, "mic_start": mic_s, "mic_end": mic_e, "ies_len": mic_len, "_sequence": seq})
    if len(rows) != len(mic_map):
        raise RuntimeError(f"MAC/MIC row count mismatch: mac={len(rows)}, mic={len(mic_map)}")
    rows.sort(key=lambda r: (r["scaffold"], r["mac_pos"], r["ies_id"]))
    return rows


def _build_interval_index(intervals: list[tuple[Any, ...]]) -> dict[str, Any]:
    ordered = sorted(intervals, key=lambda x: (x[0], x[1]))
    max_ends: list[int] = []
    cur = -1
    for iv in ordered:
        cur = iv[1] if iv[1] > cur else cur
        max_ends.append(cur)
    return {"items": ordered, "starts": [x[0] for x in ordered], "max_ends": max_ends}


def _query_overlaps(index: Mapping[str, Any] | None, q_start: int, q_end: int) -> list[tuple[Any, ...]]:
    if not index:
        return []
    starts, max_ends, items = index["starts"], index["max_ends"], index["items"]
    i = bisect.bisect_right(starts, q_end) - 1
    hits: list[tuple[Any, ...]] = []
    while i >= 0 and max_ends[i] >= q_start:
        if items[i][1] >= q_start:
            hits.append(items[i])
        i -= 1
    return hits


def parse_dev_gene_annotation_gff3(gff3_path: Path, lock: Mapping[str, Any]) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Parse ParameciumDB v2.0 GFF3 for DEV scaffolds ONLY (line-1 skip of VAULT_FINAL)."""
    cds_s: dict[str, list[tuple[int, int, str, int]]] = collections.defaultdict(list)
    gene_s: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    ex_tx: dict[tuple[str, str], list[tuple[int, int]]] = collections.defaultdict(list)
    vault_skipped = dev_features = 0
    with gff3_path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            if not (line := raw.strip()) or line.startswith("#") or len(cols := line.split("\t")) < 9: continue
            if not is_dev_scaffold(cols[0], lock): vault_skipped += 1; continue
            sc = assert_dev_scaffold_only(cols[0], lock); dev_features += 1
            ft, st, en, strand, ph = cols[2], int(cols[3]), int(cols[4]), cols[6], cols[7]
            if ft == "CDS" and strand in ("+", "-") and ph in ("0", "1", "2"): cds_s[sc].append((st, en, strand, int(ph)))
            elif ft == "gene": gene_s[sc].append((st, en))
            elif ft == "exon" and (parent := _parse_gff3_attrs(cols[8]).get("Parent", "")): ex_tx[(sc, parent)].append((st, en))
    intron_s: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for (sc, _tx), exs in ex_tx.items():
        if len(exs) >= 2:
            exs.sort()
            intron_s[sc].extend((exs[i][1] + 1, exs[i + 1][0] - 1) for i in range(len(exs) - 1) if exs[i][1] + 1 <= exs[i + 1][0] - 1)
    annot_index = {
        sc: {"cds": _build_interval_index(cds_s.get(sc, [])), "intron": _build_interval_index(intron_s.get(sc, [])), "gene": _build_interval_index(gene_s.get(sc, []))}
        for sc in (set(cds_s) | set(gene_s) | set(intron_s))
    }
    return annot_index, {
        "dev_features_parsed": dev_features, "vault_features_skipped": vault_skipped, "dev_scaffolds_with_genes": len(gene_s),
        "dev_genes_count": sum(len(v) for v in gene_s.values()), "dev_cds_segments_count": sum(len(v) for v in cds_s.values()),
        "dev_introns_derived_count": sum(len(v) for v in intron_s.values()),
    }


def compute_cds_coding_frame(mac_pos: int, cds_start: int, cds_end: int, strand: str, phase: int) -> int:
    """Compute exact 0/1/2 reading frame of coding-strand 5' T of retained TA dinucleotide."""
    if strand == "+":
        return (mac_pos - cds_start - phase) % 3
    if strand == "-":
        return (cds_end - (mac_pos + 1) - phase) % 3
    raise ValueError(f"Unsupported strand {strand!r}")


def classify_ies_coding_context(
    scaffold: str, mac_pos: int, annot_index: Mapping[str, Mapping[str, Any]],
) -> tuple[int, int, int, int, int]:
    """Classify IES TA `[mac_pos, mac_pos + 1]` into `(in_cds, in_intron, in_utr_or_ncrna, intergenic, coding_frame)`."""
    sc_idx = annot_index.get(scaffold)
    if not sc_idx:
        return 0, 0, 0, 1, -1
    cds_hits = _query_overlaps(sc_idx["cds"], mac_pos, mac_pos + 1)
    if cds_hits:
        full_hits = [h for h in cds_hits if h[0] <= mac_pos and (mac_pos + 1) <= h[1]]
        pool = full_hits or [h for h in cds_hits if h[0] <= mac_pos <= h[1]] or cds_hits
        best = min(pool, key=lambda h: (-(h[1] - h[0]), h[0], h[1], h[2]))
        return 1, 0, 0, 0, compute_cds_coding_frame(mac_pos, best[0], best[1], best[2], best[3])
    if _query_overlaps(sc_idx["intron"], mac_pos, mac_pos + 1):
        return 0, 1, 0, 0, -1
    if _query_overlaps(sc_idx["gene"], mac_pos, mac_pos + 1):
        return 0, 0, 1, 0, -1
    return 0, 0, 0, 1, -1


def _iter_tar_tsv(tf: tarfile.TarFile, member: str):
    fh = tf.extractfile(member)
    if fh is None:
        raise FileNotFoundError(f"Missing {member} inside tar archive")
    hdr: list[str] | None = None
    for raw in fh:
        if not (line := raw.decode("utf-8", errors="replace").rstrip("\r\n")) or line.startswith("#"):
            continue
        cols = line.split("\t")
        if hdr is None:
            hdr = [k.strip() for k in cols]
            continue
        yield hdr, cols


def load_sellis_ages_dev_only(
    tar_gz_path: Path, dev_by_pos: Mapping[tuple[str, int], str], lock: Mapping[str, Any],
) -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    """Stream Sellis et al. 2021 P. tetraurelia IES evolutionary ages for DEV scaffolds ONLY."""
    sellis_to_dev: dict[str, str] = {}
    desc_dev = desc_vault = ann_dev = ann_vault = 0
    out: dict[str, dict[str, str]] = {}
    with tarfile.open(tar_gz_path, "r:gz") as tf:
        for _hdr, cols in _iter_tar_tsv(tf, SELLIS_DESC_MEMBER):
            if len(cols) < 5 or cols[1] != "pte":
                continue
            if not is_dev_scaffold(cols[2], lock):
                desc_vault += 1; continue
            sc = assert_dev_scaffold_only(cols[2], lock)
            desc_dev += 1
            for p_tok in cols[3].split(","):
                if p_tok.isdigit() and (did := dev_by_pos.get((sc, int(p_tok)))) is not None:
                    sellis_to_dev[cols[0]] = did; break
        hm: dict[str, int] | None = None
        for hdr, cols in _iter_tar_tsv(tf, SELLIS_ANNOT_MEMBER):
            if hm is None:
                hm = {k: i for i, k in enumerate(hdr)}
            if len(cols) <= hm["revBayes_ageclass"] or cols[hm["spec"]] != "pte":
                continue
            if not is_dev_scaffold(cols[hm["scaffold"]], lock):
                ann_vault += 1; continue
            assert_dev_scaffold_only(cols[hm["scaffold"]], lock)
            ann_dev += 1
            if (did := sellis_to_dev.get(cols[hm["IES_ID"]])) is None:
                continue
            clean = lambda k: v if (v := cols[hm[k]].strip()) and v.upper() != "NA" else "NA"
            out[did] = {
                "ies_age_sellis": clean("revBayes_age"), "ies_age_sellis_class": clean("revBayes_ageclass"),
                "ies_age_sellis_lca": clean("LCA_age"), "ies_age_sellis_lca_class": clean("LCA_ageclass"),
            }
    return out, {
        "sellis_pte_dev_desc_rows": desc_dev, "sellis_pte_vault_desc_skipped": desc_vault,
        "sellis_pte_dev_annot_rows": ann_dev, "sellis_pte_vault_annot_skipped": ann_vault,
        "matched_dev_ies_records": len(out),
        "dated_revbayes_count": sum(1 for v in out.values() if v["ies_age_sellis"] != "NA"),
        "dated_lca_count": sum(1 for v in out.values() if v["ies_age_sellis_lca"] != "NA"),
    }


def load_epigenetic_pathways_dev_only(
    tab_gz_path: Path, dev_ids: set[str], lock: Mapping[str, Any],
) -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    """Load strictly allowlisted published epigenetic pathway columns (ZERO ISWI/ICOP access)."""
    for src_col, dst_col in EPI_PATHWAY_ALLOWLIST:
        if any(bad in f"{src_col}_{dst_col}".upper() for bad in FORBIDDEN_OUTCOME_TOKENS):
            raise PermissionError(f"BLINDING VIOLATION: forbidden outcome token in {src_col!r}")
    out: dict[str, dict[str, str]] = {}
    vault_skipped = unknown_skipped = 0
    non_missing = {dst: 0 for _, dst in EPI_PATHWAY_ALLOWLIST}
    with gzip.open(tab_gz_path, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\r\n").split("\t")
        hm = {h.strip(): i for i, h in enumerate(hdr)}
        col_idxs = [(hm[src], dst) for src, dst in EPI_PATHWAY_ALLOWLIST]
        for raw in fh:
            if not (line := raw.rstrip("\r\n")):
                continue
            cols = line.split("\t")
            ies_id = cols[0].strip()
            sc = extract_scaffold_from_ies_id(ies_id)
            if sc is None:
                unknown_skipped += 1; continue
            if not is_dev_scaffold(sc, lock):
                vault_skipped += 1; continue
            assert_dev_scaffold_only(sc, lock)
            if ies_id not in dev_ids:
                continue
            rec: dict[str, str] = {}
            for idx, dst_col in col_idxs:
                rv = cols[idx].strip() if idx < len(cols) else ""
                if not rv or rv.upper() == "NA" or rv.lower() == "nan" or not math.isfinite(val := float(rv)):
                    rec[dst_col] = "NA"
                else:
                    rec[dst_col] = f"{val:.6f}"; non_missing[dst_col] += 1
            out[ies_id] = rec
    return out, {
        "matched_dev_ies_records": len(out), "vault_rows_skipped": vault_skipped,
        "unknown_rows_skipped": unknown_skipped,
        "allowlisted_source_columns": [src for src, _ in EPI_PATHWAY_ALLOWLIST],
        "excluded_outcome_columns_present_in_file": [h for h in hdr if any(t in h.upper() for t in ("ISWI", "ICOP"))],
        "non_missing_counts": non_missing,
    }


def load_dev_flank_coverage(b1_dir: Path, dev_ids: set[str], lock: Mapping[str, Any]) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Load baseline WGS flanking coverage ONLY from the 8 runs' `dev_flank_coverage.tsv.gz`."""
    nd7_v: dict[str, list[float]] = collections.defaultdict(list)
    all8_v: dict[str, list[float]] = collections.defaultdict(list)
    call_c: dict[str, int] = collections.defaultdict(int)
    run_audit: dict[str, dict[str, Any]] = {}
    for acc in ALL8_RUNS:
        p = b1_dir / acc / f"{acc}.dev_flank_coverage.tsv.gz"
        if not p.is_file(): raise FileNotFoundError(f"Missing dev_flank_coverage table for {acc}: {p}")
        n_rows = 0
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            im = {h.strip(): i for i, h in enumerate(fh.readline().rstrip("\r\n").split("\t"))}
            i_id, i_sc, i_m, i_c = im["ies_id"], im["scaffold"], im["mean_flank_depth"], im["callable_ge_10x"]
            for raw in fh:
                if not (line := raw.rstrip("\r\n")): continue
                cols = line.split("\t")
                sc = assert_dev_scaffold_only(cols[i_sc], lock)
                ies_id = cols[i_id].strip()
                id_sc = extract_scaffold_from_ies_id(ies_id)
                if id_sc is None or assert_dev_scaffold_only(id_sc, lock) != sc:
                    raise PermissionError(f"Coverage IES ID {ies_id!r} mismatches scaffold {sc!r}")
                if ies_id not in dev_ids: raise RuntimeError(f"Unexpected DEV IES ID in {p}: {ies_id!r}")
                depth = float(cols[i_m]); all8_v[ies_id].append(depth)
                if acc in ND7_CTRL_RUNS: nd7_v[ies_id].append(depth)
                if int(cols[i_c]) == 1: call_c[ies_id] += 1
                n_rows += 1
        if n_rows != len(dev_ids): raise RuntimeError(f"Row count mismatch in {p}: got {n_rows}, expected {len(dev_ids)}")
        run_audit[acc] = {"path": str(p), "sha256": sha256_file(p), "rows_verified_dev_only": n_rows, "is_nd7_control": acc in ND7_CTRL_RUNS}
    out = {
        iid: {
            "baseline_flank_cov_nd7_mean": (sum(nv) / len(nv)) if len(nv := nd7_v[iid]) == len(ND7_CTRL_RUNS) else None,
            "baseline_flank_cov_all8_mean": (sum(av) / len(av)) if len(av := all8_v[iid]) == len(ALL8_RUNS) else None,
            "callable_ge_10x_all8": call_c[iid],
        } for iid in dev_ids
    }
    return out, {"nd7_control_runs": list(ND7_CTRL_RUNS), "all_runs": run_audit}


def _fmt_float(val: float | None, ndigits: int = 6) -> str:
    return "NA" if (val is None or not math.isfinite(val)) else f"{val:.{ndigits}f}"


def _fmt_int(val: int | None) -> str:
    return "NA" if val is None else str(val)


def build_dev_covariates(
    *, lock_path: Path = DEFAULT_LOCK_PATH, mac_fasta: Path = DEFAULT_MAC_FASTA,
    dev_ies_mac_gff3: Path = DEFAULT_DEV_IES_MAC_GFF3, dev_ies_mic_gff3: Path = DEFAULT_DEV_IES_MIC_GFF3,
    sizing_json_path: Path = DEFAULT_SIZING_JSON_PATH, b1_dir: Path = DEFAULT_B1_DIR,
    annot_dir: Path = DEFAULT_ANNOT_DIR, out_tsv_gz: Path = DEFAULT_OUT_TSV_GZ,
    out_audit_json: Path = DEFAULT_OUT_AUDIT_JSON, allow_download: bool = True,
) -> dict[str, Any]:
    """Build blinded DEV-only IES nuisance covariate table and JSON audit receipt."""
    lock = load_paramecium_lock(lock_path)
    if (mac_sha := sha256_file(mac_fasta)) != EXPECTED_MAC_FASTA_SHA256:
        raise RuntimeError(f"Unexpected MAC FASTA SHA-256: {mac_sha}")

    sellis_asset = ensure_public_asset(SELLIS_ZENODO_URL, annot_dir / SELLIS_FILENAME, expected_md5=SELLIS_EXPECTED_MD5, allow_download=allow_download)
    gff3_asset = ensure_public_asset(WAYBACK_GFF3_URL, annot_dir / WAYBACK_GFF3_FILENAME, expected_sha1_b32=WAYBACK_GFF3_EXPECTED_SHA1_B32, allow_download=allow_download)
    epi_asset = ensure_public_asset(DEVPF_EPI_URL, annot_dir / DEVPF_EPI_FILENAME, expected_sha256=DEVPF_EPI_EXPECTED_SHA256, allow_download=allow_download)

    scaf_to_comp = load_wgd1_component_map(sizing_json_path, lock)
    mac_seqs = load_dev_mac_fasta(mac_fasta, lock)
    rows = load_dev_ies_coordinates(dev_ies_mac_gff3, dev_ies_mic_gff3, lock)
    if len(rows) != EXPECTED_DEV_IESS:
        raise RuntimeError(f"Expected {EXPECTED_DEV_IESS} DEV IESs, got {len(rows)}")
    compute_neighbor_distances_and_isolation(rows)
    if (n_long_iso := sum(r["is_long_isolated_300"] for r in rows)) != EXPECTED_DEV_LONG_ISOLATED_300:
        raise RuntimeError(f"Expected {EXPECTED_DEV_LONG_ISOLATED_300} long isolated IESs, got {n_long_iso}")

    dev_ids = {r["ies_id"] for r in rows}
    dev_by_pos = {(r["scaffold"], r["mac_pos"]): r["ies_id"] for r in rows}
    annot_index, gff3_stats = parse_dev_gene_annotation_gff3(Path(gff3_asset["local_path"]), lock)
    sellis_map, sellis_stats = load_sellis_ages_dev_only(Path(sellis_asset["local_path"]), dev_by_pos, lock)
    epi_map, epi_stats = load_epigenetic_pathways_dev_only(Path(epi_asset["local_path"]), dev_ids, lock)
    cov_map, cov_stats = load_dev_flank_coverage(b1_dir, dev_ids, lock)

    coding_counts: collections.Counter[str] = collections.Counter()
    frame_counts: collections.Counter[int] = collections.Counter()
    left_m, right_m, fl_gc, bd_gc, d3m, nd7_c = [], [], [], [], [], []
    non_missing = {c: 0 for c in OUTPUT_COLUMNS}
    out_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp_tsv = out_tsv_gz.with_name(out_tsv_gz.name + ".tmp")
    try:
        with gzip.open(tmp_tsv, "wt", encoding="utf-8", compresslevel=6) as fout:
            fout.write("\t".join(OUTPUT_COLUMNS) + "\n")
            for rec in rows:
                sc = assert_dev_scaffold_only(rec["scaffold"], lock)
                ies_id, seq = rec["ies_id"], rec["_sequence"]
                l_sc, r_sc, m_sc = score_ies_terminal_motifs(seq)
                comp = compute_flank_and_body_composition(mac_seqs[sc], rec["mac_pos"], seq, flank_bp=75)
                in_cds, in_intron, in_utr, interg, cframe = classify_ies_coding_context(sc, rec["mac_pos"], annot_index)
                sel, epi, cov = sellis_map.get(ies_id, {}), epi_map.get(ies_id, {}), cov_map[ies_id]
                left_m.append(l_sc); right_m.append(r_sc); d3m.append(comp["mac_flank_distinct_3mer"])
                if comp["mac_flank_gc"] is not None: fl_gc.append(comp["mac_flank_gc"])
                if comp["ies_body_gc"] is not None: bd_gc.append(comp["ies_body_gc"])
                if cov["baseline_flank_cov_nd7_mean"] is not None: nd7_c.append(cov["baseline_flank_cov_nd7_mean"])
                if in_cds: coding_counts["in_cds"] += 1; frame_counts[cframe] += 1
                else: coding_counts["in_intron" if in_intron else ("in_utr_or_ncrna" if in_utr else "intergenic")] += 1
                vals = [
                    ies_id, sc, scaf_to_comp[sc], str(rec["mac_pos"]), str(rec["mic_start"]), str(rec["mic_end"]),
                    str(rec["ies_len"]), _fmt_int(rec["dist_prev_ies_mac"]), _fmt_int(rec["dist_next_ies_mac"]),
                    _fmt_int(rec["min_neighbor_dist_mac"]), str(rec["is_long_isolated_300"]),
                    str(l_sc), str(r_sc), f"{m_sc:.2f}", _fmt_float(comp["mac_flank_gc"]), _fmt_float(comp["ies_body_gc"]),
                    _fmt_float(comp["gc_step_inward"]), str(comp["mac_flank_g_count"]), _fmt_float(comp["mac_flank_at_frac"]),
                    str(comp["mac_flank_distinct_3mer"]), str(in_cds), str(in_intron), str(in_utr), str(interg), str(cframe),
                    sel.get("ies_age_sellis", "NA"), sel.get("ies_age_sellis_class", "NA"),
                    sel.get("ies_age_sellis_lca", "NA"), sel.get("ies_age_sellis_lca_class", "NA"),
                    _fmt_float(cov["baseline_flank_cov_nd7_mean"], 4), _fmt_float(cov["baseline_flank_cov_all8_mean"], 4),
                    str(cov["callable_ge_10x_all8"]), *(epi.get(dst, "NA") for _, dst in EPI_PATHWAY_ALLOWLIST),
                ]
                for c, v in zip(OUTPUT_COLUMNS, vals):
                    if v != "NA": non_missing[c] += 1
                fout.write("\t".join(vals) + "\n")
        os.replace(tmp_tsv, out_tsv_gz)
    except Exception:
        tmp_tsv.unlink(missing_ok=True)
        raise

    dev_verify = verify_table_dev_only(out_tsv_gz, "scaffold", lock, ies_id_col="ies_id")
    if dev_verify["rows_checked"] != EXPECTED_DEV_IESS or dev_verify["vault_rows_found"] != 0:
        raise RuntimeError(f"Post-write DEV verification failed: {dev_verify}")

    n_rows = len(rows)
    audit: dict[str, Any] = {
        "schema_version": "PARAMECIUM_EXPB_STAGE1_DEV_COVARIATE_AUDIT_v1",
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "blinding_and_vault_seal": {
            "mode": lock["mode"], "vault_final_sealed": lock["vault_final_sealed"],
            "lock_manifest_sha256": lock["manifest_sha256"], "zero_10_3bp_sequence_scoring": True,
            "zero_miret_milord_outcome_files_read": True, "zero_iswi_icop_columns_joined": True,
            "zero_silent_nan_to_zero_fills": True, "post_write_verify_table_dev_only": dev_verify,
        },
        "output_covariate_table": {
            "path": str(out_tsv_gz), "sha256": sha256_file(out_tsv_gz), "bytes": out_tsv_gz.stat().st_size,
            "n_rows": n_rows, "n_columns": len(OUTPUT_COLUMNS), "columns": list(OUTPUT_COLUMNS),
            "n_dev_scaffolds_with_ies": dev_verify["unique_dev_scaffolds"],
            "n_dev_wgd1_components_total": EXPECTED_DEV_WGD1_COMPONENTS,
            "n_dev_wgd1_components_with_ies": len({scaf_to_comp[r["scaffold"]] for r in rows}),
        },
        "reference_inputs": {
            "mac_fasta": {"path": str(mac_fasta), "sha256": mac_sha},
            "dev_ies_mac_gff3": {"path": str(dev_ies_mac_gff3), "sha256": sha256_file(dev_ies_mac_gff3)},
            "dev_ies_mic_gff3": {"path": str(dev_ies_mic_gff3), "sha256": sha256_file(dev_ies_mic_gff3)},
            "sizing_json": {"path": str(sizing_json_path), "sha256": sha256_file(sizing_json_path)},
        },
        "public_annotation_assets": {
            "sellis_2021_zenodo_4836464": {**sellis_asset, "join_stats": sellis_stats},
            "parameciumdb_annotation_v2_wayback": {**gff3_asset, "parse_stats": gff3_stats},
            "swart_lab_devpf_epigenetic_pathways": {**epi_asset, "join_stats": epi_stats},
        },
        "baseline_wgs_flank_coverage_inputs": cov_stats,
        "column_non_missing_counts": non_missing,
        "column_coverage_rates": {c: round(non_missing[c] / n_rows, 6) for c in OUTPUT_COLUMNS},
        "covariate_summary_diagnostics": {
            "is_long_isolated_300_count": n_long_iso, "is_long_isolated_300_matches_lock_461": n_long_iso == EXPECTED_DEV_LONG_ISOLATED_300,
            "tayagynr_left_mean_8bp": round(statistics.mean(left_m), 4), "tayagynr_right_mean_8bp": round(statistics.mean(right_m), 4),
            "mac_flank_gc_mean": round(statistics.mean(fl_gc), 6), "ies_body_gc_mean": round(statistics.mean(bd_gc), 6),
            "mac_flank_distinct_3mer_median": round(statistics.median(d3m), 2),
            "coding_context_counts": dict(coding_counts),
            "coding_frame_counts_within_cds": {str(k): frame_counts[k] for k in (0, 1, 2)},
            "nd7_mean_flank_cov_median": round(statistics.median(nd7_c), 3), "nd7_mean_flank_cov_mean": round(statistics.mean(nd7_c), 3),
        },
    }
    out_audit_json.parent.mkdir(parents=True, exist_ok=True)
    tmp_json = out_audit_json.with_name(out_audit_json.name + ".tmp")
    tmp_json.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_json, out_audit_json)
    return audit


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build blinded Stage-1 DEV IES covariate table (Paramecium Exp B).")
    ap.add_argument("--no-download", action="store_true", help="Fail if public annotation assets are not already local.")
    args = ap.parse_args(argv)
    audit = build_dev_covariates(allow_download=not args.no_download)
    out, diag = audit["output_covariate_table"], audit["covariate_summary_diagnostics"]
    print(f"Built {out['path']} | rows={out['n_rows']} | cols={out['n_columns']} | long_iso_300={diag['is_long_isolated_300_count']} | sha256={out['sha256'][:12]}...")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
