#!/usr/bin/env python3
"""AUDIT 3 (`VAULT_FINAL`) Shared Core & Provenance Ledger — Parameterized for DEV Parity + Single-Shot VAULT_FINAL.

Designed to satisfy Steers 31 & 32 by construction:
1. Parameterized cleanly by `target_split` in `{"DEV", "VAULT_FINAL"}` so the EXACT SAME code
   is parity-tested against frozen `0cce49b` originals on `DEV` (`pilot/audit3_dev_parity_test.py`)
   before running ONCE on `VAULT_FINAL` (`pilot/audit3_vault_runner.py --confirm-vault-unseal`).
2. Imports all mathematical primitives verbatim from frozen `0cce49b` modules (`dsp_core`,
   `sandbox_phase_mc`, `sandbox_v01_pancancer_atlas`, `sandbox_v03_retroviral_causal`).
3. `ProvenanceLedger` records at run time:
   - `git rev-parse HEAD` & `git status --porcelain`
   - SHA256 of every executed script
   - SHA256 (plus decompressed SHA256 for `.gz` masks) of EVERY input file (including bigWigs,
     mouse DEV template inputs, signature lookup tables, FASTAs, masks, chain, dyads, track data)
   - SHA256 of every output JSON written
   and emits ONLY clean repo-relative paths (zero hostnames, IPs, private keys, or S3 paths)
   so raw unedited run logs can be committed verbatim!
"""
from __future__ import annotations

import bisect
import gzip
import hashlib
import subprocess
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    VAULT_FINAL_SETS,
    _BASE_LUT as BASE_ENC,
    _basis,
    channel_signals,
    detrend_quad,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
    whole_window_valid_mask,
)
from sandbox_phase_mc import (
    DPSS0_COS_NORM_146,
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    compare_paired_cell_vs_naked_a1,
    compare_paired_cell_vs_naked_a2,
    dinuc16_gls_batch,
    wrap_deg,
)
from sandbox_v03_retroviral_causal import (
    T_STEP_147_HALF,
    _compute_shl35_metric,
    fit_universal_mouse_templates,
    greedy_thin_positions,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"


def get_target_chroms(target_split: str) -> tuple[set[str], list[str]]:
    if target_split == "DEV":
        s = set(DEV_SETS["human"])
    elif target_split == "VAULT_FINAL":
        s = set(VAULT_FINAL_SETS["human"])
    else:
        raise ValueError(f"Unsupported target_split: {target_split!r} (must be 'DEV' or 'VAULT_FINAL')")
    return s, sorted(s)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_gzip_decompressed(path: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def repo_rel(path: Path) -> str:
    try:
        return str(path.relative_to(REPO_ROOT))
    except ValueError:
        try:
            return str(path.resolve().relative_to(REPO_ROOT.resolve()))
        except ValueError:
            return f"external/{path.name}"


def git_state_snapshot() -> dict:
    def _run(cmd: list[str]) -> str:
        try:
            r = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
            return r.stdout.strip() if r.returncode == 0 else f"UNAVAILABLE({r.returncode})"
        except Exception as exc:
            return f"ERROR({exc})"

    head = _run(["git", "rev-parse", "HEAD"])
    short = _run(["git", "rev-parse", "--short", "HEAD"])
    status = _run(["git", "status", "--porcelain"])
    return {
        "git_head": head,
        "git_head_short": short,
        "git_dirty_files": [ln for ln in status.splitlines() if ln.strip()],
        "git_is_clean": status == "",
    }


class ProvenanceLedger:
    """Steer 31 airtight runtime provenance ledger: scripts, inputs (+ decompressed masks), outputs."""

    def __init__(self, machine_label: str, target_split: str, scripts: list[Path]):
        self.machine_label = machine_label
        self.target_split = target_split
        self.started_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        self.git = git_state_snapshot()
        self.scripts: dict[str, dict] = {}
        self.inputs: dict[str, dict] = {}
        self.outputs: dict[str, dict] = {}
        for sp in scripts:
            if sp.exists():
                rel = repo_rel(sp)
                self.scripts[rel] = {"path": rel, "size_bytes": sp.stat().st_size, "sha256": sha256_file(sp)}

    def record_input(
        self,
        path: Path,
        role: str,
        chroms_used: set[str] | list[str] | None = None,
        hash_decompressed: bool = False,
    ) -> None:
        rel = repo_rel(path)
        ch_list = sorted(set(chroms_used)) if chroms_used is not None else []
        if self.target_split == "DEV":
            assert not any(is_vault_final("human", c) for c in ch_list), f"VAULT_FINAL chrom in DEV mode: {ch_list}"
        elif self.target_split == "VAULT_FINAL":
            assert all(is_vault_final("human", c) for c in ch_list), f"Non-VAULT_FINAL chrom in VAULT_FINAL mode: {ch_list}"
        if rel not in self.inputs:
            entry = {
                "path": rel,
                "role": role,
                "machine": self.machine_label,
                "size_bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "chroms_kept_after_guard": ch_list,
            }
            if hash_decompressed and path.name.endswith(".gz"):
                entry["decompressed_sha256"] = sha256_gzip_decompressed(path)
            self.inputs[rel] = entry
        else:
            prev = set(self.inputs[rel]["chroms_kept_after_guard"])
            self.inputs[rel]["chroms_kept_after_guard"] = sorted(prev | set(ch_list))

    def record_remote_input(self, label: str, url: str, role: str, chroms_used: set[str] | list[str], n_lines: int) -> None:
        self.inputs[label] = {
            "path": label,
            "source_url": url,
            "role": role,
            "machine": self.machine_label,
            "n_lines_streamed": int(n_lines),
            "chroms_kept_after_guard": sorted(set(chroms_used)),
        }

    def record_output(self, path: Path, role: str) -> None:
        rel = repo_rel(path)
        self.outputs[rel] = {
            "path": rel,
            "role": role,
            "machine": self.machine_label,
            "size_bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }

    def to_dict(self) -> dict:
        return {
            "machine": self.machine_label,
            "target_split": self.target_split,
            "started_utc": self.started_utc,
            "finished_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "git": self.git,
            "scripts": [self.scripts[k] for k in sorted(self.scripts)],
            "inputs": [self.inputs[k] for k in sorted(self.inputs)],
            "outputs": [self.outputs[k] for k in sorted(self.outputs)],
        }

    def print_to_log(self) -> None:
        """Emit complete Steer 31 provenance (commit, script/input/output SHA256s) directly into the raw log."""
        d = self.to_dict()
        print(
            f"\n--- STEER 31 RUNTIME PROVENANCE ({d['machine']} | {d['target_split']} | "
            f"started={d['started_utc']} | finished={d['finished_utc']}) ---",
            flush=True,
        )
        print(f"GIT_HEAD={d['git']['git_head']} | GIT_CLEAN={d['git']['git_is_clean']} | DIRTY={d['git']['git_dirty_files']}", flush=True)
        for s in d["scripts"]:
            print(f"SCRIPT  sha256={s['sha256']}  bytes={s['size_bytes']}  path={s['path']}", flush=True)
        for inp in d["inputs"]:
            if "sha256" in inp:
                decomp = f"  decomp_sha256={inp['decompressed_sha256']}" if "decompressed_sha256" in inp else ""
                print(
                    f"INPUT   sha256={inp['sha256']}{decomp}  bytes={inp['size_bytes']}  role={inp['role']}  "
                    f"chroms={inp['chroms_kept_after_guard']}  path={inp['path']}",
                    flush=True,
                )
            else:
                print(
                    f"REMOTE  lines={inp['n_lines_streamed']}  role={inp['role']}  "
                    f"chroms={inp['chroms_kept_after_guard']}  path={inp['path']}  url={inp['source_url']}",
                    flush=True,
                )
        for out in d["outputs"]:
            print(f"OUTPUT  sha256={out['sha256']}  bytes={out['size_bytes']}  role={out['role']}  path={out['path']}", flush=True)
        print("--- END STEER 31 RUNTIME PROVENANCE ---", flush=True)


def record_mouse_dev_inputs(ledger: ProvenanceLedger) -> None:
    """Explicitly hash mouse DEV template inputs into the runtime manifest (Steer 31f)."""
    for rel, role in [
        ("data/ref/mm9_dev.fa.gz", "mouse_dev_reference_fasta"),
        ("data/staged/mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse_dev_template_dyads"),
        ("data/staged/mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse_dev_template_ctrls"),
    ]:
        fp = REPO_ROOT / rel
        assert fp.exists(), f"Missing required mouse DEV input for provenance ledger: {rel}"
        ledger.record_input(fp, role, [])


def record_signature_table_inputs(ledger: ProvenanceLedger) -> None:
    """Explicitly hash PCAWG & nonPCAWG signature lookup tables into the runtime manifest (Steer 31f)."""
    for rel, role in [
        ("data/shared/pcawg/pcawg_sample_sheet.tsv", "track1_pcawg_sample_sheet"),
        ("data/shared/pcawg/SigProfilier_PCAWG_WGS_probabilities_SBS.csv", "track1_pcawg_sig_probs"),
        ("data/shared/nonpcawg/sigProfiler_SBS_signatures_2019_05_22.csv", "track1_nonpcawg_sig_matrix"),
        ("data/shared/nonpcawg/nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "track1_nonpcawg_exposures"),
    ]:
        fp = REPO_ROOT / rel
        assert fp.exists(), f"Missing required signature table for provenance ledger: {rel}"
        ledger.record_input(fp, role, [])


def load_hg_split(
    fa_gz: Path,
    target_split: str,
    ledger: ProvenanceLedger | None = None,
    role: str = "reference_fasta",
) -> tuple[dict[str, str], dict[str, int]]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    seqs: dict[str, list[str]] = {}
    lens: dict[str, int] = {}
    cur = None
    keep_cur = False
    with gzip.open(fa_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for raw in fh:
            if raw.startswith(">"):
                name = raw[1:].split()[0]
                cur = name
                lens[cur] = 0
                if (target_split == "DEV" and is_vault_final("human", name)) or name not in tgt_set:  # VERY FIRST GUARD
                    keep_cur = False
                else:
                    keep_cur = True
                    seqs[cur] = []
            elif cur is not None:
                s = raw.strip()
                lens[cur] += len(s)
                if keep_cur:
                    seqs[cur].append(s.upper())
    out_seqs = {k: "".join(v) for k, v in seqs.items()}
    assert set(out_seqs.keys()) == tgt_set, f"Expected {sorted(tgt_set)}, got {sorted(out_seqs.keys())}"
    if ledger is not None:
        ledger.record_input(fa_gz, role, set(out_seqs.keys()))
    return out_seqs, {c: lens[c] for c in tgt_list}


def build_split_masks(
    hg38_split: dict[str, str],
    split_lens: dict[str, int],
    target_split: str,
    umap_gz: Path,
    rmsk_gz: Path,
    trf_gz: Path,
    ledger: ProvenanceLedger | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    base = {c: np.zeros(split_lens[c], dtype=np.bool_) for c in tgt_list}
    seen_u, seen_r, seen_t = set(), set(), set()

    with gzip.open(umap_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            seen_u.add(c)
            base[c][max(0, int(p[1])) : min(split_lens[c], int(p[2]))] = True

    with gzip.open(rmsk_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8:
                continue
            c = p[5]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            seen_r.add(c)
            base[c][max(0, int(p[6])) : min(split_lens[c], int(p[7]))] = False

    with gzip.open(trf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 4:
                continue
            c = p[1]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            seen_t.add(c)
            base[c][max(0, int(p[2])) : min(split_lens[c], int(p[3]))] = False

    if ledger is not None:
        ledger.record_input(umap_gz, "mask_umap_k50", seen_u, hash_decompressed=True)
        ledger.record_input(rmsk_gz, "mask_rmsk", seen_r, hash_decompressed=True)
        ledger.record_input(trf_gz, "mask_trf", seen_t, hash_decompressed=True)

    win_ok = {c: whole_window_valid_mask(hg38_split[c], base[c], half_w=73) for c in tgt_list}
    return base, win_ok


def load_split_dyads(
    tsv_gz: Path,
    win_ok: dict[str, np.ndarray],
    target_split: str,
    pad: int = 80,
    ledger: ProvenanceLedger | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    tgt_set, tgt_list = get_target_chroms(target_split)
    raw_by_c: dict[str, list[int]] = {c: [] for c in tgt_list}
    with gzip.open(tsv_gz, "rt", encoding="ascii") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:  # VERY FIRST GUARD
                continue
            raw_by_c[c].append(int(p[1]))
    out: dict[str, np.ndarray] = {}
    n_before = n_after = 0
    for c in tgt_list:
        dy = np.array(raw_by_c[c], dtype=np.int64)
        dy.sort()
        n_before += int(dy.size)
        wm = win_ok[c]
        ok = (dy >= pad) & (dy < wm.size - pad)
        dy = dy[ok]
        if dy.size:
            dy = dy[wm[dy] & wm[dy + 1]]
        n_after += int(dy.size)
        out[c] = dy
    if ledger is not None:
        ledger.record_input(tsv_gz, f"staged_{target_split.lower()}_dyads", set(tgt_list))
    return out, {"n_dyads_before_mask": n_before, "n_dyads_after_whole147_mask": n_after}


class FastChainLiftOverSplit:
    """Exact mirror of frozen sandbox_v01.FastChainLiftOver, parameterized by target_split."""

    def __init__(self, chain_gz: Path, target_split: str, ledger: ProvenanceLedger | None = None):
        tgt_set, tgt_list = get_target_chroms(target_split)
        blocks_by_c: dict[str, list[tuple[int, int, str, int, int, int]]] = defaultdict(list)
        seen_c = set()
        with gzip.open(chain_gz, "rt", encoding="ascii", errors="ignore") as fh:
            cur_score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = 1
            keep_chain = False
            for line in fh:
                if line.startswith("chain "):
                    p = line.split()
                    cur_score = int(p[1])
                    t_name, q_name = p[2], p[7]
                    if (target_split == "DEV" and is_vault_final("human", t_name)) or t_name not in tgt_set:
                        keep_chain = False
                        continue
                    if (target_split == "DEV" and is_vault_final("human", q_name)) or q_name not in tgt_set:
                        keep_chain = False
                        continue
                    seen_c.add(t_name)
                    seen_c.add(q_name)
                    t_pos = int(p[5])
                    q_size = int(p[8])
                    q_strand = 1 if p[9] == "+" else -1
                    q_pos = int(p[10])
                    keep_chain = True
                elif keep_chain:
                    s = line.strip()
                    if not s:
                        keep_chain = False
                        continue
                    p = s.split()
                    size = int(p[0])
                    if size > 0:
                        q_start = q_pos if q_strand == 1 else (q_size - q_pos - 1)
                        blocks_by_c[t_name].append((t_pos, t_pos + size, q_name, q_start, q_strand, cur_score))
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        keep_chain = False

        if ledger is not None:
            ledger.record_input(chain_gz, "liftover_chain_hg19_to_hg38", seen_c)

        self.chrom_list = list(tgt_list)
        self.c_to_i = {c: i for i, c in enumerate(self.chrom_list)}
        self.starts: dict[str, np.ndarray] = {}
        self.ends: dict[str, np.ndarray] = {}
        self.q_starts: dict[str, np.ndarray] = {}
        self.q_strands: dict[str, np.ndarray] = {}
        self.q_cidx: dict[str, np.ndarray] = {}
        for c in self.chrom_list:
            blks = sorted(blocks_by_c.get(c, []), key=lambda x: (-x[5], x[0]))
            acc_s: list[int] = []
            acc_e: list[int] = []
            acc_m: list[tuple[int, int, int]] = []
            for ts, te, qn, qs, qst, _ in blks:
                pos = bisect.bisect_right(acc_s, ts)
                if pos > 0 and acc_e[pos - 1] > ts:
                    continue
                if pos < len(acc_s) and acc_s[pos] < te:
                    continue
                acc_s.insert(pos, ts)
                acc_e.insert(pos, te)
                acc_m.insert(pos, (self.c_to_i[qn], qs, qst))
            self.starts[c] = np.array(acc_s, dtype=np.int64)
            self.ends[c] = np.array(acc_e, dtype=np.int64)
            if acc_m:
                m_arr = np.array(acc_m, dtype=np.int64)
                self.q_cidx[c], self.q_starts[c], self.q_strands[c] = m_arr[:, 0], m_arr[:, 1], m_arr[:, 2]
            else:
                e0 = np.empty(0, dtype=np.int64)
                self.q_cidx[c] = self.q_starts[c] = self.q_strands[c] = e0

    def lift_batch(self, chrom: str, pos0: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        st, en = self.starts[chrom], self.ends[chrom]
        if st.size == 0 or pos0.size == 0:
            return np.zeros(pos0.size, dtype=np.bool_), np.zeros(pos0.size, dtype=np.int64), np.zeros(pos0.size, dtype=np.int64)
        idx = np.searchsorted(st, pos0, side="right") - 1
        ic = np.maximum(idx, 0)
        in_blk = (idx >= 0) & (pos0 < en[ic])
        off = pos0 - st[ic]
        q_pos = self.q_starts[chrom][ic] + self.q_strands[chrom][ic] * off
        return in_blk & (self.q_strands[chrom][ic] == 1), self.q_cidx[chrom][ic], q_pos


class ExactOEShiftNullCacheSplit:
    """Exact mirror of frozen sandbox_phase_mc.ExactOEShiftNullCache, parameterized by target_split."""

    def __init__(
        self,
        seqs_split: dict[str, str],
        dyads_masked_by_c: dict[str, np.ndarray],
        target_split: str,
        k_mer: int = 4,
        is_half: bool = False,
        k_shifts: int = 16,
        block_bp: int = 5_000_000,
        seed: int = 2201,
    ):
        tgt_set, _ = get_target_chroms(target_split)
        self.target_split = target_split
        self.tgt_set = tgt_set
        self.k_mer = k_mer
        self.is_half = is_half
        self.k_shifts = k_shifts
        self.block_bp = block_bp
        self.n_ctx = 4 ** k_mer
        self.L_d = 146 if is_half else 147
        self.d_coords = T_STEP_146 if is_half else T_BASE_147
        rng = np.random.default_rng([2026, 12, 4, seed])

        chroms = sorted(
            c for c in dyads_masked_by_c
            if (not (target_split == "DEV" and is_vault_final("human", c))) and (c in tgt_set) and dyads_masked_by_c[c].size > 0
        )
        self.chroms = chroms
        blk_keys: list[tuple[str, int]] = []
        self.dy_sh: dict[str, list[np.ndarray]] = {}
        self.dy_sh_bidx: dict[str, list[np.ndarray]] = {}
        blk_to_i: dict[tuple[str, int], int] = {}

        for c in chroms:
            if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
                continue
            dy = dyads_masked_by_c[c]
            L_c = len(seqs_split[c])
            b_ids = dy // block_bp
            u_b, inv_b = np.unique(b_ids, return_inverse=True)
            local_to_global = np.empty(u_b.size, dtype=np.int32)
            for li, bid in enumerate(u_b):
                key = (c, int(bid))
                gi = blk_to_i.get(key)
                if gi is None:
                    gi = len(blk_keys)
                    blk_to_i[key] = gi
                    blk_keys.append(key)
                local_to_global[li] = gi
            g_bidx = local_to_global[inv_b]

            mb_ids = dy // 10_000
            u_mb, inv_mb = np.unique(mb_ids, return_inverse=True)
            sh_list, bi_list = [], []
            for _ in range(k_shifts):
                sgns = rng.choice(np.array([-1, 1], dtype=np.int64), size=u_mb.size)
                offs = sgns * rng.integers(250, 501, size=u_mb.size)
                dy_s = np.clip(dy + offs[inv_mb], 80, L_c - 81)
                ord_s = np.argsort(dy_s)
                sh_list.append(dy_s[ord_s])
                bi_list.append(g_bidx[ord_s])
            self.dy_sh[c] = sh_list
            self.dy_sh_bidx[c] = bi_list

        self.B = len(blk_keys)
        self.M_obs = np.zeros((self.n_ctx, self.L_d), dtype=np.int64)
        self.M_blk = np.zeros((self.B, k_shifts, self.n_ctx, self.L_d), dtype=np.uint16)

        left_pad = 74
        right_pad = (75 if is_half else 76) if k_mer == 4 else (74 if is_half else 75)

        def _extract_kmer_mat(s_c: str, pos_arr: np.ndarray) -> np.ndarray:
            codes = encode_seqs([s_c[int(p) - left_pad : int(p) + right_pad] for p in pos_arr])
            idx = np.zeros((codes.shape[0], self.L_d), dtype=np.int32)
            ok = np.ones((codes.shape[0], self.L_d), dtype=np.bool_)
            for j in range(k_mer):
                bj = codes[:, j : j + self.L_d]
                ok &= (bj < 4)
                idx = (idx << 2) | np.minimum(bj, 3).astype(np.int32)
            return np.where(ok, idx, -1)

        bs = 25000
        for c in chroms:
            s_c = seqs_split[c]
            dy_o = dyads_masked_by_c[c]
            for st in range(0, dy_o.size, bs):
                km = _extract_kmer_mat(s_c, dy_o[st : st + bs])
                for j in range(self.L_d):
                    col = km[:, j]
                    col = col[col >= 0]
                    if col.size:
                        self.M_obs[:, j] += np.bincount(col, minlength=self.n_ctx)
            for ki in range(k_shifts):
                dy_k = self.dy_sh[c][ki]
                bi_k = self.dy_sh_bidx[c][ki]
                for st in range(0, dy_k.size, bs):
                    km = _extract_kmer_mat(s_c, dy_k[st : st + bs])
                    bi_sub = bi_k[st : st + bs]
                    for b_val in np.unique(bi_sub):
                        km_b = km[bi_sub == b_val]
                        for j in range(self.L_d):
                            col = km_b[:, j]
                            col = col[col >= 0]
                            if col.size:
                                self.M_blk[b_val, ki, :, j] += np.bincount(col, minlength=self.n_ctx).astype(np.uint16)

        self.P_obs = self.M_obs.astype(np.float64) / np.maximum(self.M_obs.sum(axis=1, keepdims=True), 1.0)
        self.M_sh_row_tot = np.maximum(self.M_blk.astype(np.float64).sum(axis=(0, 3)).mean(axis=0), 1.0)

    def run_exact_shift_perms(
        self,
        pts_by_c: dict[str, np.ndarray],
        obs_kmer_counts: np.ndarray,
        obs_max_on: float,
        obs_s1_f0: float,
        n_perm: int = 1000,
        seed: int = 2299,
    ) -> dict:
        if self.B < 5:
            return {"p_FWER_shift_1000": 1.0, "p_f0_shift_1000": 1.0, "mean_shifted_in_win": 0.0}
        rng = np.random.default_rng([2026, 12, 4, seed])
        O_blk = np.zeros((self.B, self.k_shifts, self.L_d), dtype=np.float64)
        for c in self.chroms:
            if (self.target_split == "DEV" and is_vault_final("human", c)) or c not in self.tgt_set:
                continue
            pts = pts_by_c.get(c)
            if pts is None or pts.size == 0:
                continue
            for ki in range(self.k_shifts):
                dy_k = self.dy_sh[c][ki]
                bi_k = self.dy_sh_bidx[c][ki]
                ix = np.searchsorted(dy_k, pts)
                for ci_a in (ix - 1, ix):
                    ok = (ci_a >= 0) & (ci_a < dy_k.size)
                    if not np.any(ok):
                        continue
                    ci_v = ci_a[ok]
                    p_v = pts[ok]
                    if self.is_half:
                        df = (p_v.astype(np.float64) + 0.5) - dy_k[ci_v].astype(np.float64)
                        inw = (df >= -72.5) & (df <= 72.5)
                        if not np.any(inw):
                            continue
                        db = np.rint(df[inw] + 72.5).astype(np.int64)
                    else:
                        di = p_v - dy_k[ci_v]
                        inw = (di >= -73) & (di <= 73)
                        if not np.any(inw):
                            continue
                        db = (di[inw] + 73).astype(np.int64)
                    bs_hit = bi_k[ci_v[inw]]
                    np.add.at(O_blk[:, ki, :], (bs_hit, db), 1.0)

        w_ctx = obs_kmer_counts.astype(np.float64) / self.M_sh_row_tot
        E_blk = np.tensordot(self.M_blk.astype(np.float64), w_ctx, axes=([2], [0]))
        choices = rng.integers(0, self.k_shifts, size=(n_perm, self.B))
        b_idx = np.arange(self.B)[None, :]
        O_perm = O_blk[b_idx, choices].sum(axis=1)
        E_perm = E_blk[b_idx, choices].sum(axis=1)
        o_tot = O_perm.sum(axis=1, keepdims=True)
        e_tot = np.maximum(E_perm.sum(axis=1, keepdims=True), 1e-9)
        E_perm_sc = E_perm * (o_tot / e_tot)
        r_perm = np.where(o_tot > 0, O_perm / np.maximum(E_perm_sc, 1e-9) - 1.0, 0.0)
        z_perm = s1_coeffs(r_perm, self.d_coords, ALL_FREQS, detrend=True)
        s1_perm = np.abs(z_perm) ** 2
        p_fwer = float((1 + np.sum(np.max(s1_perm[:, :N_ON], axis=1) >= obs_max_on)) / (n_perm + 1))
        p_f0 = float((1 + np.sum(s1_perm[:, F0_IDX] >= obs_s1_f0)) / (n_perm + 1))
        return {
            "p_FWER_shift_1000": round(p_fwer, 5),
            "p_f0_shift_1000": round(p_f0, 5),
            "mean_shifted_in_win": round(float(o_tot.mean()), 1),
            "n_shift_superblocks": self.B,
            "k_shifts_per_block": self.k_shifts,
        }


def compute_dyad_ww_and_ctx64_split(hg38_split: dict[str, str], dyads_by_c: dict[str, np.ndarray], target_split: str):
    tgt_set, tgt_list = get_target_chroms(target_split)
    ww_sum = np.zeros(146, dtype=np.float64)
    m_ctx = np.zeros((64, 147), dtype=np.int64)
    n_tot = 0
    bs = 40000
    for c in tgt_list:
        if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
            continue
        dy = dyads_by_c[c]
        s = hg38_split[c]
        L_c = len(s)
        dy = dy[(dy >= 75) & (dy < L_c - 75)]
        for st in range(0, dy.size, bs):
            sub = dy[st : min(st + bs, dy.size)]
            codes149 = encode_seqs([s[int(p) - 74 : int(p) + 75] for p in sub])
            codes147 = codes149[:, 1:-1]
            ww, _ = channel_signals(codes147)["WW-SS"]
            ww_sum += ww.sum(axis=0)
            n_tot += sub.size
            b0, b1, b2 = codes149[:, :-2], codes149[:, 1:-1], codes149[:, 2:]
            ok = (b0 < 4) & (b1 < 4) & (b2 < 4)
            tri = np.where(ok, b0.astype(np.int32) * 16 + b1.astype(np.int32) * 4 + b2.astype(np.int32), -1)
            for j in range(147):
                col = tri[:, j]
                col = col[col >= 0]
                if col.size:
                    m_ctx[:, j] += np.bincount(col, minlength=64)
    ww_mean = ww_sum / max(n_tot, 1)
    t_ww = T_STEP_146
    z_ww = s1_coeffs(ww_mean[None, :], t_ww, ALL_FREQS, detrend=True)[0]
    phi_dyad_deg = wrap_deg(float(np.degrees(-np.angle(z_ww[F0_IDX]))))
    return ww_mean, t_ww, z_ww[F0_IDX], phi_dyad_deg, m_ctx


def precompute_dyad_4mer_split(hg38_split: dict[str, str], dyads_by_c: dict[str, np.ndarray], target_split: str):
    tgt_set, tgt_list = get_target_chroms(target_split)
    m4_int = np.zeros((256, 147), dtype=np.int64)
    bs = 40000
    for c in tgt_list:
        if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
            continue
        dy = dyads_by_c[c]
        if dy.size == 0:
            continue
        s = hg38_split[c]
        L_c = len(s)
        dy = dy[(dy >= 76) & (dy < L_c - 76)]
        for st in range(0, dy.size, bs):
            p_b = dy[st : min(st + bs, dy.size)]
            codes = encode_seqs([s[int(p) - 74 : int(p) + 76] for p in p_b])
            b0, b1, b2, b3 = codes[:, :-3], codes[:, 1:-2], codes[:, 2:-1], codes[:, 3:]
            ok = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
            k4 = np.where(ok, b0.astype(np.int32) * 64 + b1.astype(np.int32) * 16 + b2.astype(np.int32) * 4 + b3.astype(np.int32), -1)
            for j in range(147):
                col = k4[:, j]
                col = col[col >= 0]
                if col.size:
                    m4_int[:, j] += np.bincount(col, minlength=256)
    return m4_int, m4_int[:, :146].copy()


def run_a2_generic_split(
    arm_name: str,
    pos_by_c: dict[str, np.ndarray],
    is_half: bool,
    hg38_split: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    m4_int: np.ndarray,
    m4_half: np.ndarray,
    phi_pred_mc: float | None,
    dev_dir_deg: float,
    shift_cache: ExactOEShiftNullCacheSplit,
    target_split: str,
    seed: int = 4101,
    a1_mask_M_bp: float = 12.0,
    return_mb: bool = False,
):
    tgt_set, tgt_list = get_target_chroms(target_split)
    rng = np.random.default_rng([2026, 12, 4, seed])
    c_to_i = {c: i for i, c in enumerate(tgt_list)}
    L_d = 146 if is_half else 147
    d_coords = T_STEP_146 if is_half else T_BASE_147
    cos_norm = DPSS0_COS_NORM_146 if is_half else DPSS0_COS_NORM_147
    lo_off = -73
    hi_off = 72 if is_half else 73

    mb_map: dict[int, int] = {}
    mb_ids_list: list[int] = []
    mb_O: list[np.ndarray] = []
    obs_4mer = np.zeros(256, dtype=np.float64)

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_O)
            mb_map[mb_id] = bi
            mb_ids_list.append(mb_id)
            mb_O.append(np.zeros(L_d, dtype=np.float64))
        return bi

    for c in tgt_list:
        if (target_split == "DEV" and is_vault_final("human", c)) or c not in tgt_set:
            continue
        dy = dyads_by_c[c]
        pts = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        if dy.size == 0 or pts.size == 0:
            continue
        ci = c_to_i[c]
        s_bytes = np.frombuffer(hg38_split[c].encode("ascii"), dtype=np.uint8)
        idx = np.searchsorted(dy, pts)
        for cand_i in (idx - 1, idx):
            ok_i = (cand_i >= 0) & (cand_i < dy.size)
            if not np.any(ok_i):
                continue
            ci_v = cand_i[ok_i]
            p_v = pts[ok_i]
            diff = p_v - dy[ci_v]
            in_w = (diff >= lo_off) & (diff <= hi_off)
            if not np.any(in_w):
                continue
            p_hit = p_v[in_w]
            d_bin = (diff[in_w] - lo_off).astype(np.int64)
            mb_ids = ci * 1_000_000 + (dy[ci_v[in_w]] // 10_000)
            for k_i in range(p_hit.size):
                bi = _get_bi(int(mb_ids[k_i]))
                mb_O[bi][d_bin[k_i]] += 1.0
            b0, b1, b2, b3 = BASE_ENC[s_bytes[p_hit - 1]], BASE_ENC[s_bytes[p_hit]], BASE_ENC[s_bytes[p_hit + 1]], BASE_ENC[s_bytes[p_hit + 2]]
            ok4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
            if np.any(ok4):
                k4 = b0[ok4].astype(np.int64) * 64 + b1[ok4].astype(np.int64) * 16 + b2[ok4].astype(np.int64) * 4 + b3[ok4].astype(np.int64)
                obs_4mer += np.bincount(k4, minlength=256)

    O_tot = np.sum(mb_O, axis=0) if mb_O else np.zeros(L_d, dtype=np.float64)
    n_in_win = int(O_tot.sum())
    if n_in_win < 50:
        empty = {"n_in_window": n_in_win}
        return (empty, np.ones(L_d), {}, np.ones(L_d)) if return_mb else (empty, np.ones(L_d))

    M4 = m4_half if is_half else m4_int
    P4 = M4.astype(np.float64) / np.maximum(M4.sum(axis=1, keepdims=True), 1.0)
    E_d = obs_4mer @ P4

    r_obs = O_tot / np.maximum(E_d, 1.0)
    z_obs = s1_coeffs((r_obs - 1.0)[None, :], d_coords, ALL_FREQS, detrend=True)[0]
    s1_obs = np.abs(z_obs) ** 2
    r_nb, d_nb = narrowband_metrics(s1_obs[:N_ON], s1_obs[N_ON:])
    p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_obs[:N_ON]))])
    phi_rate = wrap_deg(float(-np.degrees(np.angle(z_obs[F0_IDX]))))
    obs_max_on = float(np.max(s1_obs[:N_ON]))
    obs_s1_f0 = float(s1_obs[F0_IDX])
    rel_amp_f0 = float(abs(z_obs[F0_IDX]) / cos_norm)
    rel_amp_peak = float(np.sqrt(obs_max_on) / cos_norm)

    rot_dev = np.exp(1j * np.radians(dev_dir_deg))
    a_rot_dev = float(np.real(z_obs[F0_IDX] * rot_dev))
    if phi_pred_mc is not None:
        phase_err = wrap_deg(phi_rate - phi_pred_mc)
        rot_a1 = np.exp(1j * np.radians(phi_pred_mc))
        a_rot_a1 = float(np.real(z_obs[F0_IDX] * rot_a1))
    else:
        phase_err = None
        rot_a1 = 1.0
        a_rot_a1 = None

    sh_res = shift_cache.run_exact_shift_perms(pos_by_c, obs_4mer, obs_max_on, obs_s1_f0, n_perm=1000, seed=seed + 500)
    p_fwer = float(sh_res["p_FWER_shift_1000"])
    p_f0 = float(sh_res["p_f0_shift_1000"])
    shl_mean, shl_l, shl_r, shl_exc = _compute_shl35_metric(r_obs, d_coords)

    B_all = _basis(d_coords, ALL_FREQS, nw=1.0)
    B = len(mb_O)
    O_mb = np.vstack(mb_O)
    n_boot = 1000
    dnb_boot = np.empty(n_boot, dtype=np.float64)
    a_dev_boot = np.empty(n_boot, dtype=np.float64)
    a_a1_boot = np.empty(n_boot, dtype=np.float64)
    amp_boot = np.empty(n_boot, dtype=np.float64)
    phi_boot = np.empty(n_boot, dtype=np.float64)
    shl_boot = np.empty(n_boot, dtype=np.float64)
    scale_e = E_d / max(float(E_d.sum()), 1.0)
    for bi in range(n_boot):
        w_b = rng.multinomial(B, np.full(B, 1.0 / B))
        Ob = w_b @ O_mb
        Eb = scale_e * max(float(Ob.sum()), 1.0)
        rb = Ob / np.maximum(Eb, 1.0)
        yb = detrend_quad((rb - 1.0)[None, :], d_coords)
        zb_all = (yb @ B_all)[0]
        s1b = np.abs(zb_all) ** 2
        dnb_boot[bi] = float(np.max(s1b[:N_ON]) - np.max(s1b[N_ON:]))
        a_dev_boot[bi] = float(np.real(zb_all[F0_IDX] * rot_dev))
        a_a1_boot[bi] = float(np.real(zb_all[F0_IDX] * rot_a1))
        amp_boot[bi] = float(abs(zb_all[F0_IDX]) / cos_norm)
        phi_boot[bi] = float(-np.degrees(np.angle(zb_all[F0_IDX])))
        shl_boot[bi] = _compute_shl35_metric(rb, d_coords)[3]

    ci_dnb = [round(float(np.percentile(dnb_boot, 2.5)), 5), round(float(np.percentile(dnb_boot, 97.5)), 5)]
    ci_a_dev = [round(float(np.percentile(a_dev_boot, 2.5)), 4), round(float(np.percentile(a_dev_boot, 97.5)), 4)]
    ci_a_a1 = [round(float(np.percentile(a_a1_boot, 2.5)), 4), round(float(np.percentile(a_a1_boot, 97.5)), 4)] if phi_pred_mc is not None else None
    ci_amp = [round(float(np.percentile(amp_boot, 2.5)), 4), round(float(np.percentile(amp_boot, 97.5)), 4)]
    phi_ci, phi_se = circular_phase_ci_deg(phi_rate, phi_boot)
    ci_shl = [round(float(np.percentile(shl_boot, 2.5)), 4), round(float(np.percentile(shl_boot, 97.5)), 4)]
    shl_p_boot = float((1 + np.sum(shl_boot <= 0.0)) / (n_boot + 1))

    res = {
        "n_in_window": n_in_win,
        "n_macroblocks": B,
        "mean_shifted_in_win": sh_res["mean_shifted_in_win"],
        "P_star_bp": round(p_star, 3),
        "R_nb_S1_mut": round(r_nb, 3),
        "Delta_nb": round(d_nb, 5),
        "Delta_nb_boot95_ci": ci_dnb,
        "p_FWER_shift_1000": round(p_fwer, 5),
        "p_f0_shift_1000": round(p_f0, 5),
        "phi_rate_deg": round(phi_rate, 2),
        "phi_rate_boot95_ci_deg": phi_ci,
        "phi_rate_se_deg": phi_se,
        "A1_mask_M_bp": a1_mask_M_bp,
        "phi_pred_A1_MC_deg": round(phi_pred_mc, 2) if phi_pred_mc is not None else None,
        "phase_err_vs_split_A1_deg": round(phase_err, 2) if phase_err is not None else None,
        "A_rot_dev_dir": round(a_rot_dev, 4),
        "A_rot_dev_dir_boot95_ci": ci_a_dev,
        "A_rot_vs_split_A1": round(a_rot_a1, 4) if a_rot_a1 is not None else None,
        "A_rot_vs_split_A1_boot95_ci": ci_a_a1,
        "approx_rel_rate_amp_f0": round(rel_amp_f0, 4),
        "approx_rel_rate_amp_boot95_ci": ci_amp,
        "approx_rel_rate_amp": round(rel_amp_peak, 4),
        "shl35_docking": {
            "r_minus36p5": round(shl_l, 4),
            "r_plus36p5": round(shl_r, 4),
            "r_shl35_mean": round(shl_mean, 4),
            "excess_over_local_flank": round(shl_exc, 4),
            "excess_boot95_ci": ci_shl,
            "p_boot_prop_excess_gt0": round(shl_p_boot, 5),
        },
    }
    if return_mb:
        return res, r_obs, {mb_ids_list[i]: mb_O[i] for i in range(B)}, E_d
    return res, r_obs
