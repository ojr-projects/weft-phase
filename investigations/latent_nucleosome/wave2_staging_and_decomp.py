"""Wave-2 guarded DEV staging (GSE296336 RNA-seq + GSM8968769/70 Mitotic H4S47C)
and exact linear counterfactual coding field decomposition (z_obs = z_prot + Z_syn).

Enforces ``CORDUROY_DEV_LOCK.json`` and line-1 positive ``DEV`` allow-lists in every
parser loop. Zero bare ``assert`` statements (``python3 -O`` safe).
"""
from __future__ import annotations

import argparse, bisect, gzip, hashlib, json, shutil, subprocess, sys, tarfile, time
from collections import defaultdict
from collections.abc import Sequence
from pathlib import Path
from typing import Any
import numpy as np
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
from investigations.latent_nucleosome.assay_kernel import check_dyad_symmetry
from investigations.latent_nucleosome.circular_queries import _CODON_BASES, _CODON_TO_AA, _SHIFTS_MCMC_S3
from investigations.latent_nucleosome.coordinates import CORE_BONDS, CORE_FOOTPRINT_BP, OMEGA_10P3, encode_dna_sequence
from investigations.latent_nucleosome.field_projector import _parse_hard_mask, _solve_single_freq_hybrid
from investigations.latent_nucleosome.guard_and_manifest import HUMAN_DEV_CHROMS, HUMAN_DEV_SET, SplitGuard, canonicalize_chrom, check_path_allowed
from investigations.tree_of_life.pos_lab.masking_gls import WW_SS_LUT

CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/latent_nucleosome_cache")
RESULTS_DIR, TMP_W2_DIR = REPO_ROOT / "results" / "latent_nucleosome", CACHE_DIR / "_tmp_w2"
HUMAN_GTF = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
GSE296336_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296336/suppl/GSE296336_RAW.tar"
GSE296336_MEMBERS = (("ns_rep1", "GSM8968745_Hela-1-2-NS_S3_L002ReadsPerGene.out.tab.gz"), ("ns_rep2", "GSM8968747_Hela-2-NS_S5_L002ReadsPerGene.out.tab.gz"), ("m_rep1", "GSM8968746_Hela-1-2-M_S4_L002ReadsPerGene.out.tab.gz"), ("m_rep2", "GSM8968748_Hela-2-M_S6_L002ReadsPerGene.out.tab.gz"))
MITOTIC_REPS = (("m_rep1", "GSM8968769", "GSM8968769_Hela-M-chem-1_umap.bw"), ("m_rep2", "GSM8968770", "GSM8968770_Hela-M-chem-2_umap.bw"))
BW_CHUNK_BP, TIER_NAMES = 16_777_216, ("Silent", "Low_TPM", "Mid_TPM", "High_TPM")
_CODON_GC = np.sum((_CODON_BASES == 1) | (_CODON_BASES == 2), axis=1).astype(np.int32)
_IS_PUR_LUT, _IS_VALID_LUT = np.array([1, 0, 1, 0, 0], dtype=np.int8), np.array([1, 1, 1, 1, 0], dtype=np.int8)


def _download_with_retry(url: str, dest: Path, retries: int = 8) -> Path:
    check_path_allowed(dest); dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0: return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        res = subprocess.run(["curl", "-fSL", "--http1.1", "-C", "-", "--retry", "4", "--retry-delay", "3", "--connect-timeout", "30", "--speed-time", "45", "--speed-limit", "1000", "-o", str(tmp), url], capture_output=True, text=True)
        if res.returncode == 0 and tmp.is_file() and tmp.stat().st_size > 0:
            tmp.replace(dest); return dest
        if res.returncode == 33: tmp.unlink(missing_ok=True)
        if attempt == retries: raise RuntimeError(f"Failed downloading {url}: {res.stderr.strip()[-240:]}")
        time.sleep(min(12, 2 * attempt))
    return dest


def _merge_union_length(intervals: list[tuple[int, int]]) -> int:
    if not intervals: return 0
    ordered = sorted(intervals); tot, cs, ce = 0, ordered[0][0], ordered[0][1]
    for s, e in ordered[1:]:
        if s <= ce: ce = max(ce, e)
        else: tot += ce - cs; cs, ce = s, e
    return tot + (ce - cs)


def _extract_attr(attrs: str, key: str) -> str:
    tok = f'{key} "'
    pos = attrs.find(tok)
    if pos < 0: return ""
    s = pos + len(tok); e = attrs.find('"', s)
    return attrs[s:e] if e > s else ""


def _parse_dev_protein_coding_genes() -> tuple[list[dict[str, Any]], dict[tuple[str, int, int, int], tuple[str, int]]]:
    check_path_allowed(HUMAN_GTF)
    genes: dict[str, dict[str, Any]] = {}
    gene_exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    gene_cds: dict[str, list[tuple[int, int]]] = defaultdict(list)
    exon_to_gene: dict[tuple[str, int, int, int], tuple[str, int]] = {}
    tx_info: dict[str, tuple[str, int, int, bool]] = {}
    with gzip.open(HUMAN_GTF, "rt", encoding="utf-8") as fh:
        for raw_ln in fh:
            if raw_ln.startswith("#") or raw_ln.split("\t", 1)[0] not in HUMAN_DEV_SET: continue
            p = raw_ln.rstrip("\n").split("\t")
            ch, feat, s0, e0, strand_s, attrs = p[0], p[2], int(p[3]) - 1, int(p[4]), p[6], p[8]
            if 'gene_type "protein_coding"' not in attrs: continue
            gid = _extract_attr(attrs, "gene_id").split(".", 1)[0]
            if not gid: continue
            st = 1 if strand_s == "+" else -1
            if feat == "gene": genes[gid] = {"gene_id_base": gid, "chrom": ch, "start0": s0, "end0": e0, "strand": st}
            elif feat == "transcript" and 'transcript_type "protein_coding"' in attrs:
                if (tid := _extract_attr(attrs, "transcript_id")): tx_info[tid] = (gid, s0, e0, "MANE_Select" in attrs)
            elif feat == "exon" and 'transcript_type "protein_coding"' in attrs:
                gene_exons[gid].append((s0, e0))
                if (tid := _extract_attr(attrs, "transcript_id")) in tx_info:
                    _, ts0, te0, is_m = tx_info[tid]; dist_e = max(0, min(s0 - ts0, te0 - e0)); ek = (ch, s0, e0, st); prev = exon_to_gene.get(ek)
                    if prev is None or is_m or dist_e > prev[1]: exon_to_gene[ek] = (gid, dist_e)
            elif feat == "CDS" and 'transcript_type "protein_coding"' in attrs: gene_cds[gid].append((s0, e0))
    gene_list = []
    for gid in sorted(genes):
        g = genes[gid]; ex_l, cds_l = _merge_union_length(gene_exons.get(gid, [])), _merge_union_length(gene_cds.get(gid, []))
        g["exonic_len"], g["cds_len"] = int(ex_l if ex_l > 0 else max(1, cds_l)), int(cds_l); gene_list.append(g)
    return gene_list, exon_to_gene


def stage_gse296336_expression() -> dict[str, Any]:
    """Download GSE296336 HeLa NS+M RNA-seq, join strictly to hg38 DEV protein-coding genes."""
    t0 = time.time(); SplitGuard().check_path_allowed(CACHE_DIR); TMP_W2_DIR.mkdir(parents=True, exist_ok=True)
    gene_list, exon_to_gene = _parse_dev_protein_coding_genes()
    n_genes = len(gene_list); gid_to_idx = {g["gene_id_base"]: i for i, g in enumerate(gene_list)}
    tar_path = _download_with_retry(GSE296336_URL, TMP_W2_DIR / "GSE296336_RAW.tar")
    raw_cols, col_sums = {}, {}
    with tarfile.open(tar_path, "r") as tf:
        for sk, member in GSE296336_MEMBERS:
            ext_f = tf.extractfile(member)
            if ext_f is None: raise RuntimeError(f"Missing {member} in {tar_path}")
            arr = np.zeros((n_genes, 3), dtype=np.int64)
            with gzip.open(ext_f, "rt", encoding="utf-8") as fh:
                for raw_ln in fh:
                    gid_b = raw_ln.split("\t", 1)[0].split(".", 1)[0]
                    if gid_b not in gid_to_idx: continue
                    p = raw_ln.rstrip("\n").split("\t"); idx = gid_to_idx[gid_b]
                    arr[idx, 0] += int(p[1]); arr[idx, 1] += int(p[2]); arr[idx, 2] += int(p[3])
            raw_cols[sk] = arr
            col_sums[sk] = {"col1_unstranded": int(arr[:, 0].sum()), "col2_forward": int(arr[:, 1].sum()), "col3_reverse": int(arr[:, 2].sum())}
    tar_path.unlink(missing_ok=True)

    tot_c = np.sum([raw_cols[k].sum(axis=0) for k, _ in GSE296336_MEMBERS], axis=0)
    sel_col, sel_label = ((2, "stranded_forward") if int(tot_c[1]) >= int(tot_c[2]) else (3, "stranded_reverse")) if max(int(tot_c[1]), int(tot_c[2])) >= 0.80 * max(1, int(tot_c[0])) else (1, "unstranded")
    ns1, ns2, m1, m2 = raw_cols["ns_rep1"][:, sel_col - 1], raw_cols["ns_rep2"][:, sel_col - 1], raw_cols["m_rep1"][:, sel_col - 1], raw_cols["m_rep2"][:, sel_col - 1]
    ns_cnt, m_cnt, ex_len = ns1 + ns2, m1 + m2, np.asarray([g["exonic_len"] for g in gene_list], dtype=np.float64)
    rpk_ns, rpk_m = ns_cnt / np.maximum(ex_len / 1000.0, 1e-6), m_cnt / np.maximum(ex_len / 1000.0, 1e-6)
    ns_tpm, m_tpm = 1e6 * rpk_ns / max(float(rpk_ns.sum()), 1e-12), 1e6 * rpk_m / max(float(rpk_m.sum()), 1e-12)
    expr_m = ns_cnt > 0; q33, q67 = (float(v) for v in np.quantile(ns_tpm[expr_m], [1.0 / 3.0, 2.0 / 3.0]))
    gene_tier = np.zeros(n_genes, dtype=np.int8)
    gene_tier[expr_m & (ns_tpm <= q33)] = 1; gene_tier[expr_m & (ns_tpm > q33) & (ns_tpm <= q67)] = 2; gene_tier[expr_m & (ns_tpm > q67)] = 3

    by_chr_g: dict[str, list[tuple[int, int, int, int]]] = defaultdict(list)
    for gi, g in enumerate(gene_list): by_chr_g[g["chrom"]].append((g["start0"], g["end0"], g["strand"], gi))
    with np.load(CACHE_DIR / "human_dev_eval_annot.npz", allow_pickle=False) as ha:
        ex_ch, ex_s, ex_e, ex_st = ha["exon_chrom"], ha["exon_start0"], ha["exon_end0"], ha["exon_strand"]
    n_ex = int(ex_ch.size); ex_gidx, ex_dist = np.full(n_ex, -1, dtype=np.int32), np.full(n_ex, -1, dtype=np.int32)
    for i in range(n_ex):
        ch = str(ex_ch[i])
        if ch not in HUMAN_DEV_SET: raise PermissionError(f"Non-DEV exon chrom {ch}")
        s0, e0, st = int(ex_s[i]), int(ex_e[i]), int(ex_st[i])
        if (hit := exon_to_gene.get((ch, s0, e0, st))) is not None and hit[0] in gid_to_idx:
            ex_gidx[i], ex_dist[i] = gid_to_idx[hit[0]], int(hit[1]); continue
        for gs0, ge0, gst, gi in by_chr_g[ch]:
            if gst == st and gs0 <= s0 and e0 <= ge0: ex_gidx[i], ex_dist[i] = gi, max(0, min(s0 - gs0, ge0 - e0)); break

    mapped, g_safe, gids_arr = (ex_gidx >= 0), np.maximum(ex_gidx, 0), np.asarray([g["gene_id_base"] for g in gene_list])
    out_npz = check_path_allowed(CACHE_DIR / "human_dev_gse296336_expr.npz")
    np.savez_compressed(
        out_npz, gene_id_base=gids_arr, gene_chrom=np.asarray([g["chrom"] for g in gene_list]),
        gene_start0=np.asarray([g["start0"] for g in gene_list], dtype=np.int32), gene_end0=np.asarray([g["end0"] for g in gene_list], dtype=np.int32),
        gene_strand=np.asarray([g["strand"] for g in gene_list], dtype=np.int8), gene_exonic_len=ex_len.astype(np.int32),
        gene_cds_len=np.asarray([g["cds_len"] for g in gene_list], dtype=np.int32), gene_ns_rep1=ns1, gene_ns_rep2=ns2,
        gene_ns_count=ns_cnt, gene_ns_tpm=ns_tpm, gene_m_rep1=m1, gene_m_rep2=m2, gene_m_count=m_cnt, gene_m_tpm=m_tpm,
        gene_expr_tier=gene_tier, tier_names=np.asarray(TIER_NAMES), ns_tpm_tertile_cutoffs=np.asarray([q33, q67]),
        selected_star_col=np.int32(sel_col), exon_gene_idx=ex_gidx, exon_gene_id_base=np.where(mapped, gids_arr[g_safe], ""),
        exon_ns_count=np.where(mapped, ns_cnt[g_safe], 0).astype(np.int64), exon_ns_tpm=np.where(mapped, ns_tpm[g_safe], 0.0),
        exon_m_count=np.where(mapped, m_cnt[g_safe], 0).astype(np.int64), exon_m_tpm=np.where(mapped, m_tpm[g_safe], 0.0),
        exon_expr_tier=np.where(mapped, gene_tier[g_safe], -1).astype(np.int8), exon_dist_tss_tes_bp=ex_dist,
    )
    return {"npz_path": str(out_npz), "species": "hg38", "split": "DEV", "chr21_excluded_val_dev": ("chr21" not in HUMAN_DEV_SET), "n_dev_protein_coding_genes": n_genes, "selected_star_col": sel_col, "selected_star_strand_mode": sel_label, "star_col_sums_dev_protein_coding": col_sums, "ns_tpm_tertile_cutoffs": [round(q33, 4), round(q67, 4)], "gene_tier_counts": {TIER_NAMES[k]: int(np.sum(gene_tier == k)) for k in range(4)}, "n_eval_exons_total": n_ex, "n_eval_exons_mapped": int(np.sum(mapped)), "exon_tier_counts": {TIER_NAMES[k]: int(np.sum(np.where(mapped, gene_tier[g_safe], -1) == k)) for k in range(4)}, "elapsed_s": round(time.time() - t0, 2)}


def _extract_human_dev_bw(bw_path: Path, chrom_lens: dict[str, int], allowed_dev: frozenset[str], shift_bp: int) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], dict[str, Any]]:
    check_path_allowed(bw_path); bw = pyBigWig.open(str(bw_path))
    if bw is None: raise RuntimeError(f"Failed opening bigWig: {bw_path}")
    by_raw, min_nz = {}, float("inf")
    try:
        for raw_chrom, bw_len in bw.chroms().items():
            chrom = canonicalize_chrom("hg38", raw_chrom)
            if chrom not in allowed_dev: continue
            tlen, slen, pcs, vcs = chrom_lens[chrom], min(int(bw_len), int(chrom_lens[chrom] + max(0, -shift_bp))), [], []
            for s0 in range(0, slen, BW_CHUNK_BP):
                vals = np.nan_to_num(bw.values(raw_chrom, s0, min(slen, s0 + BW_CHUNK_BP), numpy=True), nan=0.0)
                if (nz := np.flatnonzero(vals > 0.0)).size == 0: continue
                sh, w = (s0 + nz + shift_bp).astype(np.int32), vals[nz].astype(np.float32)
                if np.any(ok := (sh >= 0) & (sh < tlen)): pcs.append(sh[ok]); vcs.append(w[ok]); min_nz = min(min_nz, float(w[ok].min()))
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
        out[chrom] = (pa, ca, wa); tot_sites += int(pa.size); tot_cnt += int(ca.sum()) if ca.size else 0; tot_wt += float(wa.sum()) if wa.size else 0.0
    return out, {"unit_quantum": round(float(quantum), 6), "is_integer_quantized": bool(is_quant), "max_quantization_err": round(float(q_err), 6), "nonzero_sites": tot_sites, "total_integer_dyads": tot_cnt, "total_raw_weight": round(tot_wt, 2), "applied_shift_bp": int(shift_bp)}


def stage_human_mitotic_h4s47c() -> dict[str, Any]:
    """Download GSM8968769/70 Mitotic H4S47C bigWigs, verify -1 bp shift, save DEV-only NPZs."""
    t0 = time.time(); SplitGuard().check_path_allowed(CACHE_DIR); TMP_W2_DIR.mkdir(parents=True, exist_ok=True)
    clens, sym_seqs = {}, {}
    for chrom in HUMAN_DEV_CHROMS:
        if chrom not in HUMAN_DEV_SET: continue
        with np.load(CACHE_DIR / f"human_dev_{chrom}.npz", allow_pickle=False) as z:
            clens[chrom] = int(z["chrom_len"])
            if chrom in ("chr1", "chr22"): sym_seqs[chrom] = z["seq_ascii"].copy()
    rtracks, rmeta = {}, {}
    for rk, gsm, fn in MITOTIC_REPS:
        bw_file = _download_with_retry(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/{gsm}/suppl/{fn}", TMP_W2_DIR / fn)
        raw1, _ = _extract_human_dev_bw(bw_file, {"chr1": clens["chr1"]}, frozenset({"chr1"}), 0)
        raw_sym = check_dyad_symmetry({"chr1": sym_seqs["chr1"]}, {"chr1": (raw1["chr1"][0], raw1["chr1"][2])})
        if int(raw_sym["best_shift_bp"]) != -1:
            bw_file.unlink(missing_ok=True); raise RuntimeError(f"Expected raw best_shift_bp == -1 on {fn}, got {raw_sym}")
        tr, st = _extract_human_dev_bw(bw_file, clens, HUMAN_DEV_SET, -1); bw_file.unlink(missing_ok=True)
        sh_sym = check_dyad_symmetry(sym_seqs, {c: (tr[c][0], tr[c][2]) for c in ("chr1", "chr22")})
        if int(sh_sym["best_shift_bp"]) != 0 or float(sh_sym["best_shift_corr"]) <= 0.95:
            raise RuntimeError(f"Post-shift symmetry check failed on {fn}: {sh_sym}")
        st["raw_unshifted_symmetry_chr1"], st["post_shiftm1_symmetry_chr1_chr22"] = raw_sym, sh_sym; rtracks[rk], rmeta[rk] = tr, st
    for chrom in HUMAN_DEV_CHROMS:
        if chrom not in HUMAN_DEV_SET: continue
        np.savez_compressed(check_path_allowed(CACHE_DIR / f"human_dev_mitotic_{chrom}.npz"), chrom_len=np.int64(clens[chrom]), m_rep1_pos0=rtracks["m_rep1"][chrom][0], m_rep1_count=rtracks["m_rep1"][chrom][1], m_rep1_weight=rtracks["m_rep1"][chrom][2], m_rep2_pos0=rtracks["m_rep2"][chrom][0], m_rep2_count=rtracks["m_rep2"][chrom][1], m_rep2_weight=rtracks["m_rep2"][chrom][2])
    shutil.rmtree(TMP_W2_DIR, ignore_errors=True)
    return {"npz_pattern": str(CACHE_DIR / "human_dev_mitotic_{chrom}.npz"), "species": "hg38", "split": "DEV", "chroms": list(HUMAN_DEV_CHROMS), "chr21_excluded_val_dev": ("chr21" not in HUMAN_DEV_SET), "replicates": rmeta, "elapsed_s": round(time.time() - t0, 2)}


def run_wave2_staging() -> dict[str, Any]:
    """Run full Wave-2 guarded DEV staging and write wave2_staging_receipt.json."""
    guard = SplitGuard(); guard.check_path_allowed(CACHE_DIR); guard.check_path_allowed(RESULTS_DIR)
    expr_meta, mito_meta = stage_gse296336_expression(), stage_human_mitotic_h4s47c()
    cache_mb = round(sum(p.stat().st_size for p in CACHE_DIR.glob("*") if p.is_file()) / (1024 * 1024), 2)
    raw_bw_left = [p.name for p in CACHE_DIR.rglob("*.bw")]
    if cache_mb > 8192.0 or raw_bw_left: raise RuntimeError(f"Cache policy violated: {cache_mb} MB, bw_left={raw_bw_left}")
    manifest: dict[str, Any] = {"lock_receipt": guard.lock_payload, "cache_dir": str(CACHE_DIR), "cache_total_mb": cache_mb, "raw_bw_remaining": raw_bw_left, "gse296336_expression": expr_meta, "gse296340_mitotic_h4s47c": mito_meta}
    manifest["manifest_sha256"] = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode("utf-8")).hexdigest()
    txt = json.dumps(manifest, indent=2) + "\n"
    (CACHE_DIR / "wave2_staging_manifest.json").write_text(txt, encoding="utf-8")
    RESULTS_DIR.mkdir(parents=True, exist_ok=True); check_path_allowed(RESULTS_DIR / "wave2_staging_receipt.json").write_text(txt, encoding="utf-8")
    return manifest


def select_nonoverlapping_intervals(starts: np.ndarray, ends: np.ndarray, priorities: np.ndarray | None = None) -> np.ndarray:
    """Greedily select strictly non-overlapping intervals (end_prev <= start_next), returned sorted."""
    s, e = np.asarray(starts, dtype=np.int64), np.asarray(ends, dtype=np.int64)
    if s.size == 0: return np.empty(0, dtype=np.int64)
    order = np.lexsort((s, -(e - s))) if priorities is None else np.lexsort((s, -(e - s), -np.asarray(priorities, dtype=np.float64)))
    k_starts: list[int] = []; k_ends: list[int] = []; k_idx: list[int] = []
    for idx in order.tolist():
        si, ei = int(s[idx]), int(e[idx])
        if ei <= si: continue
        pos = bisect.bisect_left(k_starts, si)
        if (pos > 0 and k_ends[pos - 1] > si) or (pos < len(k_starts) and k_starts[pos] < ei): continue
        k_starts.insert(pos, si); k_ends.insert(pos, ei); k_idx.insert(pos, idx)
    return np.asarray(k_idx, dtype=np.int64)


def _span_cpg_pur6_list(bl: list[int], lo: int, hi: int) -> tuple[int, int]:
    cpg, pur6, m = 0, 0, hi - lo
    for k in range(lo, hi - 1):
        if bl[k] == 1 and bl[k + 1] == 2:
            cpg += 1
    if m < 6:
        return cpg, 0
    s_v, s_p = 0, 0
    for k in range(lo, lo + 6):
        v = bl[k]
        if v < 4:
            s_v += 1
            if v == 0 or v == 2: s_p += 1
    if s_v == 6 and s_p >= 5: pur6 += 1
    for k in range(lo + 6, hi):
        vo, vn = bl[k - 6], bl[k]
        if vo < 4:
            s_v -= 1
            if vo == 0 or vo == 2: s_p -= 1
        if vn < 4:
            s_v += 1
            if vn == 0 or vn == 2: s_p += 1
        if s_v == 6 and s_p >= 5: pur6 += 1
    return cpg, pur6


def _extract_codons_and_groups(enc0: np.ndarray, fo: int, edge: int) -> tuple[np.ndarray, dict[int, list[int]], int]:
    n_cod = (int(enc0.size) - fo) // 3
    if n_cod < max(4, 2 * edge + 2): return np.empty(0, dtype=np.int16), {}, n_cod
    c_sl = enc0[fo : fo + 3 * n_cod].reshape(n_cod, 3)
    cods = np.where(np.all(c_sl < 4, axis=1), c_sl[:, 0].astype(np.int16) * 16 + c_sl[:, 1].astype(np.int16) * 4 + c_sl[:, 2].astype(np.int16), -1)
    by_aa: dict[int, list[int]] = {}
    for slot in range(edge, n_cod - edge):
        cv = int(cods[slot])
        if cv >= 0 and int(_CODON_TO_AA[cv]) < 20: by_aa.setdefault(int(_CODON_TO_AA[cv]), []).append(slot)
    return cods, by_aa, n_cod


def _run_s3_chain(enc0: np.ndarray, cod_idx0: np.ndarray, valid_step: np.ndarray, y_obs: np.ndarray, arr_p: np.ndarray, arr_q: np.ndarray, fo: int, half_split: int, gc_h0: int, cpg0: int, pur6_0: int, shift: tuple[int, int, int], n_burn: int, n_save: int, thin: int, gen: np.random.Generator, verify_aa: bool) -> tuple[np.ndarray, np.ndarray, int, bool]:
    n, (s_gc, s_cpg, s_pur) = int(enc0.size), shift
    t_bin = ((gc_h0 + s_gc) // 3, (cpg0 + s_cpg) // 2, (pur6_0 + s_pur) // 2)
    bl, cods, y_cur, c_gc, c_cpg, c_pur = enc0.tolist(), cod_idx0.tolist(), y_obs.copy(), gc_h0, cpg0, pur6_0
    vs_l, c_gc_l, c_b_l, ww_l = valid_step.tolist(), _CODON_GC.tolist(), _CODON_BASES.tolist(), WW_SS_LUT.tolist()
    acc, n_acc, n_saved, aa_ok = np.zeros(n - 1, dtype=np.float64), 0, 0, True
    aa_ref = _CODON_TO_AA[np.maximum(cod_idx0, 0)] if verify_aa else None
    ap_l, aq_l = arr_p.tolist(), arr_q.tolist()
    for step_i, pair_i in enumerate(gen.integers(0, len(ap_l), size=n_burn + n_save * thin).tolist(), start=1):
        ps, qs = ap_l[pair_i], aq_l[pair_i]; cp, cq = cods[ps], cods[qs]
        if cp != cq:
            bp, bq = fo + 3 * ps, fo + 3 * qs
            d_gc = 0 if ((bp < half_split) == (bq < half_split)) else ((c_gc_l[cq] - c_gc_l[cp]) if bp < half_split else (c_gc_l[cp] - c_gc_l[cq]))
            if bq - bp >= 9:
                lo1, hi1, lo2, hi2 = (0 if bp < 5 else bp - 5), (n if bp + 8 > n else bp + 8), (0 if bq < 5 else bq - 5), (n if bq + 8 > n else bq + 8)
                oc1, op1 = _span_cpg_pur6_list(bl, lo1, hi1); oc2, op2 = _span_cpg_pur6_list(bl, lo2, hi2)
                bl[bp : bp + 3], bl[bq : bq + 3] = c_b_l[cq], c_b_l[cp]
                nc1, np1 = _span_cpg_pur6_list(bl, lo1, hi1); nc2, np2 = _span_cpg_pur6_list(bl, lo2, hi2)
                n_cpg, n_pur = c_cpg + (nc1 - oc1) + (nc2 - oc2), c_pur + (np1 - op1) + (np2 - op2)
            else:
                lo1, hi1 = (0 if bp < 5 else bp - 5), (n if bq + 8 > n else bq + 8)
                oc1, op1 = _span_cpg_pur6_list(bl, lo1, hi1)
                bl[bp : bp + 3], bl[bq : bq + 3] = c_b_l[cq], c_b_l[cp]
                nc1, np1 = _span_cpg_pur6_list(bl, lo1, hi1)
                n_cpg, n_pur = c_cpg + (nc1 - oc1), c_pur + (np1 - op1)
            n_gc = c_gc + d_gc
            if ((n_gc + s_gc) // 3, (n_cpg + s_cpg) // 2, (n_pur + s_pur) // 2) == t_bin:
                cods[ps], cods[qs], c_gc, c_cpg, c_pur, n_acc = cq, cp, n_gc, n_cpg, n_pur, n_acc + 1
                for b_loc in (bp, bq):
                    for st in range(0 if b_loc == 0 else b_loc - 1, n - 1 if b_loc + 3 > n - 1 else b_loc + 3):
                        if vs_l[st]: y_cur[st] = ww_l[bl[st] * 4 + bl[st + 1]]
            else:
                bl[bp : bp + 3], bl[bq : bq + 3] = c_b_l[cp], c_b_l[cq]
        if step_i > n_burn and ((step_i - n_burn) % thin == 0):
            acc += y_cur; n_saved += 1
            if verify_aa and aa_ref is not None and not np.array_equal(_CODON_TO_AA[np.maximum(np.asarray(cods, dtype=np.int16), 0)], aa_ref): aa_ok = False
    return acc / float(max(n_saved, 1)), y_cur.copy(), n_acc, aa_ok


def sample_synonymous_expectation_interval(
    cds_seq: str | bytes | np.ndarray, frame_offset: int = 0, *, ensemble: str = "C_AA",
    n_draws: int = 80, burn_in_per_shift: int = 24, thin_per_shift: int = 4,
    rng: np.random.Generator | int | None = None, return_null_draw: bool = True, verify_aa: bool = False,
) -> dict[str, Any]:
    """Compute counterfactual ``mu_prot = E_C[w(b)]`` and independent null draw on a 5'->3' CDS."""
    fo, k_draws = int(frame_offset), int(n_draws)
    if fo not in (0, 1, 2) or k_draws < 4 or ensemble not in ("C_AA", "C_S3", "C_broken_nuc"):
        raise ValueError(f"Invalid frame_offset={frame_offset!r}, n_draws={n_draws!r}, or ensemble={ensemble!r}")
    gen, enc0 = (rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)), encode_dna_sequence(cds_seq).copy()
    n = int(enc0.size)
    if n < 2:
        z0 = np.zeros(0, dtype=np.float64)
        return {"w_obs": z0, "mu_prot": z0, "delta_syn": z0, "w_null": z0, "is_dead": True, "aa_preserved": True}
    valid_step = (enc0[:-1] < 4) & (enc0[1:] < 4)
    w_obs = WW_SS_LUT[np.where(valid_step, enc0[:-1].astype(np.int16) * 4 + enc0[1:].astype(np.int16), 16)]

    if ensemble == "C_broken_nuc":
        v_pos = np.flatnonzero(enc0 < 4)
        if v_pos.size < 6: return {"w_obs": w_obs, "mu_prot": w_obs.copy(), "delta_syn": np.zeros_like(w_obs), "w_null": w_obs.copy(), "is_dead": True, "aa_preserved": True}
        acc, buf, w_null, aa_frac, n_cod0 = np.zeros(n - 1), enc0.copy(), w_obs.copy(), 0.0, (n - fo) // 3
        c0 = enc0[fo : fo + 3 * n_cod0].reshape(n_cod0, 3) if n_cod0 > 0 else np.empty((0, 3), dtype=np.uint8)
        aa0 = _CODON_TO_AA[c0[:, 0].astype(np.int16) * 16 + c0[:, 1].astype(np.int16) * 4 + c0[:, 2].astype(np.int16)] if n_cod0 > 0 and np.all(c0 < 4) else None
        for d_i in range(k_draws + (1 if return_null_draw else 0)):
            buf[v_pos] = gen.permutation(enc0[v_pos])
            w_d = WW_SS_LUT[np.where(valid_step, buf[:-1].astype(np.int16) * 4 + buf[1:].astype(np.int16), 16)]
            if d_i < k_draws: acc += w_d
            else: w_null = w_d
            if verify_aa and aa0 is not None and d_i == 0:
                cd = buf[fo : fo + 3 * n_cod0].reshape(n_cod0, 3)
                aa_frac = float(np.mean(_CODON_TO_AA[cd[:, 0].astype(np.int16) * 16 + cd[:, 1].astype(np.int16) * 4 + cd[:, 2].astype(np.int16)] == aa0))
        mu_p = np.where(valid_step, acc / float(k_draws), 0.0)
        return {"w_obs": w_obs, "mu_prot": mu_p, "delta_syn": np.where(valid_step, w_obs - mu_p, 0.0), "w_null": np.where(valid_step, w_null, 0.0), "is_dead": False, "aa_preserved": (aa_frac == 1.0), "aa_identity_frac": aa_frac}

    if ensemble == "C_AA":
        cods, by_aa, _ = _extract_codons_and_groups(enc0, fo, edge=0)
        active = [(np.asarray(sl, dtype=np.int32), cods[sl].copy()) for sl in by_aa.values() if len(sl) >= 2 and len(set(cods[sl].tolist())) >= 2]
        if not active: return {"w_obs": w_obs, "mu_prot": w_obs.copy(), "delta_syn": np.zeros_like(w_obs), "w_null": w_obs.copy(), "is_dead": True, "aa_preserved": True}
        acc, buf, w_null, aa_ok, aa_ref = np.zeros(n - 1), enc0.copy(), w_obs.copy(), True, (_CODON_TO_AA[np.maximum(cods, 0)] if verify_aa else None)
        for d_i in range(k_draws + (1 if return_null_draw else 0)):
            c_draw = cods.copy()
            for sl_arr, c_vals in active:
                perm = gen.permutation(c_vals); c_draw[sl_arr] = perm; bi = fo + 3 * sl_arr
                buf[bi], buf[bi + 1], buf[bi + 2] = _CODON_BASES[perm, 0], _CODON_BASES[perm, 1], _CODON_BASES[perm, 2]
            if verify_aa and aa_ref is not None and not np.array_equal(_CODON_TO_AA[np.maximum(c_draw, 0)], aa_ref): aa_ok = False
            w_d = WW_SS_LUT[np.where(valid_step, buf[:-1].astype(np.int16) * 4 + buf[1:].astype(np.int16), 16)]
            if d_i < k_draws: acc += w_d
            else: w_null = w_d
        mu_p = np.where(valid_step, acc / float(k_draws), 0.0)
        return {"w_obs": w_obs, "mu_prot": mu_p, "delta_syn": np.where(valid_step, w_obs - mu_p, 0.0), "w_null": np.where(valid_step, w_null, 0.0), "is_dead": False, "aa_preserved": aa_ok}

    cods, by_aa, n_cod = _extract_codons_and_groups(enc0, fo, edge=(2 if ((n - fo) // 3) >= 8 else 1))
    pairs_p, pairs_q, has_var = [], [], False
    for sl in by_aa.values():
        if len(sl) >= 2:
            if len({int(cods[s]) for s in sl}) >= 2: has_var = True
            for i in range(len(sl)):
                for j in range(i + 1, len(sl)): pairs_p.append(sl[i]); pairs_q.append(sl[j])
    if not has_var or not pairs_p: return {"w_obs": w_obs, "mu_prot": w_obs.copy(), "delta_syn": np.zeros_like(w_obs), "w_null": w_obs.copy(), "is_dead": True, "aa_preserved": True}
    arr_p, arr_q, half_split = np.asarray(pairs_p, dtype=np.int32), np.asarray(pairs_q, dtype=np.int32), fo + 3 * (n_cod // 2)
    gc_h0 = int(np.sum(((enc0[fo:half_split] == 1) | (enc0[fo:half_split] == 2)) & (enc0[fo:half_split] < 4)))
    cpg0, pur6_0 = _span_cpg_pur6_list(enc0.tolist(), 0, n)
    n_swap_cod = sum(len(sl) for sl in by_aa.values() if len(sl) >= 2 and len({int(cods[s]) for s in sl}) >= 2)
    eff_burn = max(int(burn_in_per_shift), min(1200, 3 * n_swap_cod))
    eff_thin = max(int(thin_per_shift), min(24, max(4, n_swap_cod // 12)))
    n_per_sh, mu_acc, tot_acc, aa_ok = max(1, k_draws // len(_SHIFTS_MCMC_S3)), np.zeros(n - 1), 0, True
    for sh in _SHIFTS_MCMC_S3:
        mu_s, _, na_s, ok_s = _run_s3_chain(enc0, cods, valid_step, w_obs, arr_p, arr_q, fo, half_split, gc_h0, cpg0, pur6_0, sh, eff_burn, n_per_sh, eff_thin, gen, verify_aa)
        mu_acc += mu_s; tot_acc += na_s; aa_ok = aa_ok and ok_s
    mu_p = np.where(valid_step, mu_acc / float(len(_SHIFTS_MCMC_S3)), 0.0)
    if return_null_draw:
        _, w_null, na_n, ok_n = _run_s3_chain(enc0, cods, valid_step, w_obs, arr_p, arr_q, fo, half_split, gc_h0, cpg0, pur6_0, _SHIFTS_MCMC_S3[int(gen.integers(0, len(_SHIFTS_MCMC_S3)))], eff_burn + n_per_sh * eff_thin, 1, 1, gen, verify_aa)
        tot_acc += na_n; aa_ok = aa_ok and ok_n
    else: w_null = w_obs.copy()
    is_dead = (tot_acc == 0)
    return {"w_obs": w_obs, "mu_prot": w_obs.copy() if is_dead else mu_p, "delta_syn": np.zeros_like(w_obs) if is_dead else np.where(valid_step, w_obs - mu_p, 0.0), "w_null": w_obs.copy() if is_dead else np.where(valid_step, w_null, 0.0), "is_dead": is_dead, "aa_preserved": aa_ok, "accepted_swaps": int(tot_acc)}


def decompose_chrom_coding_field(
    seq: str | bytes | np.ndarray, hard_mask: np.ndarray | Sequence[bool] | None, intervals: Sequence[tuple[int, int, int, int]], *,
    ensemble: str = "C_AA", n_draws: int = 80, burn_in_per_shift: int = 24, thin_per_shift: int = 4,
    omega: float = OMEGA_10P3, min_unmasked_bonds: int = 96, seed: int = 20270101, include_null_draw: bool = True, verify_aa: bool = False,
) -> dict[str, Any]:
    """Exact linear coding field decomposition ``z_obs(d) == z_prot(d) + Z_syn(d)``."""
    enc = encode_dna_sequence(seq); n = int(enc.size)
    if n < CORE_FOOTPRINT_BP: raise ValueError(f"Sequence length {n} < CORE_FOOTPRINT_BP ({CORE_FOOTPRINT_BP})")
    hm_base, hm_bond = _parse_hard_mask(hard_mask, n); base_inv = (enc >= 4) | hm_base
    bond_valid = (~(base_inv[:-1] | base_inv[1:])) & (~hm_bond)
    w_obs = WW_SS_LUT[np.where(bond_valid, enc[:-1].astype(np.int16) * 4 + enc[1:].astype(np.int16), 16)]
    mu_prot, w_null_step, coding_mask = w_obs.copy(), w_obs.copy(), np.zeros(n, dtype=bool)
    n_iv, n_dead, aa_ok, rng = 0, 0, True, np.random.default_rng(int(seed))
    clean_ivs = [intervals[int(i)] for i in select_nonoverlapping_intervals(np.asarray([iv[0] for iv in intervals], dtype=np.int64), np.asarray([iv[1] for iv in intervals], dtype=np.int64)).tolist()] if intervals else []
    for s0, e0, strand, frame in clean_ivs:
        s_i, e_i, st_i, fr_i = max(0, int(s0)), min(n, int(e0)), int(strand), int(frame)
        if e_i - s_i < 12 or st_i not in (1, -1) or fr_i not in (0, 1, 2): continue
        n_iv += 1; coding_mask[s_i:e_i] = True; sub = enc[s_i:e_i]
        tx = sub if st_i == 1 else np.where(sub < 4, 3 - sub, 4).astype(np.uint8)[::-1]
        res = sample_synonymous_expectation_interval(tx, fr_i, ensemble=ensemble, n_draws=n_draws, burn_in_per_shift=burn_in_per_shift, thin_per_shift=thin_per_shift, rng=rng, return_null_draw=include_null_draw, verify_aa=verify_aa)
        if res["is_dead"]: n_dead += 1
        if not res["aa_preserved"]: aa_ok = False
        bv_sl = bond_valid[s_i : e_i - 1]
        mu_prot[s_i : e_i - 1] = np.where(bv_sl, res["mu_prot"] if st_i == 1 else res["mu_prot"][::-1], 0.0)
        w_null_step[s_i : e_i - 1] = np.where(bv_sl, res["w_null"] if st_i == 1 else res["w_null"][::-1], 0.0)
    delta_syn, delta_null = np.where(bond_valid, w_obs - mu_prot, 0.0), np.where(bond_valid, w_null_step - mu_prot, 0.0)
    cs_vb = np.concatenate(([0], np.cumsum(bond_valid, dtype=np.int32))); n_vb_win = cs_vb[CORE_BONDS:] - cs_vb[:-CORE_BONDS]
    re_obs, im_obs, valid_c, _ = _solve_single_freq_hybrid(w_obs, bond_valid, n_vb_win, float(omega), min_unmasked_bonds=min_unmasked_bonds, detrend_degree=0, need_v_gain=False)
    re_prot, im_prot, _, _ = _solve_single_freq_hybrid(mu_prot, bond_valid, n_vb_win, float(omega), min_unmasked_bonds=min_unmasked_bonds, detrend_degree=0, need_v_gain=False)
    re_syn, im_syn, _, _ = _solve_single_freq_hybrid(delta_syn, bond_valid, n_vb_win, float(omega), min_unmasked_bonds=min_unmasked_bonds, detrend_degree=0, need_v_gain=False)
    re_null, im_null = (_solve_single_freq_hybrid(delta_null, bond_valid, n_vb_win, float(omega), min_unmasked_bonds=min_unmasked_bonds, detrend_degree=0, need_v_gain=False)[:2]) if include_null_draw else (np.zeros(n), np.zeros(n))
    max_err = max(float(np.max(np.abs(re_obs[valid_c] - (re_prot[valid_c] + re_syn[valid_c])))), float(np.max(np.abs(im_obs[valid_c] - (im_prot[valid_c] + im_syn[valid_c]))))) if np.any(valid_c) else 0.0
    in_c = valid_c & coding_mask; s_o2, s_s2 = float(np.sum(re_obs[in_c] ** 2 + im_obs[in_c] ** 2)), float(np.sum(re_syn[in_c] ** 2 + im_syn[in_c] ** 2))
    return {"re_obs": re_obs, "im_obs": im_obs, "re_prot": re_prot, "im_prot": im_prot, "re_syn": re_syn, "im_syn": im_syn, "re_syn_null": re_null, "im_syn_null": im_null, "valid_center": valid_c, "coding_base_mask": coding_mask, "max_linear_decomp_err": max_err, "v_cond_coding": (s_s2 / s_o2) if s_o2 > 1e-18 else 0.0, "n_intervals": n_iv, "n_dead_intervals": n_dead, "dead_exon_fraction": float(n_dead / max(1, n_iv)), "aa_all_preserved": aa_ok}


def main() -> None:
    ap = argparse.ArgumentParser(description="Wave-2 guarded DEV staging.")
    ap.add_argument("--stage-only", action="store_true"); ap.parse_args()
    r = run_wave2_staging()
    print(f"[wave2_staging] DONE cache={r['cache_total_mb']} MB genes={r['gse296336_expression']['n_dev_protein_coding_genes']} star_col={r['gse296336_expression']['selected_star_col']} m_rep1={r['gse296340_mitotic_h4s47c']['replicates']['m_rep1']['total_integer_dyads']} m_rep2={r['gse296340_mitotic_h4s47c']['replicates']['m_rep2']['total_integer_dyads']} sha256={r['manifest_sha256'][:16]}")


if __name__ == "__main__":
    main()
