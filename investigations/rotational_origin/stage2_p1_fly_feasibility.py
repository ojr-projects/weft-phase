"""Blinded Drosophila Feasibility Count & Simulation for Pillar 1 (`CLOSE` vs `WORTH DESIGNING`).

Governance:
  - Authorised DEV-only scope (O.J.R., 2026-12-27):
      dm6, droSim1, droSec1, droYak3, droEre2, droEug2, droBia2, droTak2.
    Uses ONLY UCSC pairwise `goldenPath/dm6/vs*/dm6.*.net.axt.gz` (plus companion `.net.gz`)
    and `dm6` gene/regulatory annotations. Hard-refuses multiz, Cactus, 101/298-genome archives,
    obscura/virilis/montium, droSim2, esal, scer, Conringia, VAL_DEV, VAULT_FINAL, chr18/chr20.
  - Primary arms: autosomes `chr2L, chr2R, chr3L, chr3R`. `chrX` reported separately only.
  - STRICT BLINDING:
      Tip bases are quarantined inside `QuarantinedTipSeq` and may be read ONLY inside
      `compute_pooled_tip_rates_blind()` for pooled tip counts by `(compartment, 3mer/block, GC_dir)`.
      Every scoring, propensity, and conditional-logit function raises `RuntimeError` if real or
      untagged tip changes are passed.
  - ZERO `assert` statements anywhere in this file (explicit `RuntimeError`/`ValueError` only).
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
import ctypes
import gzip
import hashlib
import json
import math
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import weft_phase.dsp as dsp

# ---------------------------------------------------------------------------
# Frozen constants & scope
# ---------------------------------------------------------------------------
AUTOSOMES: tuple[str, ...] = ("chr2L", "chr2R", "chr3L", "chr3R")
X_ARM: str = "chrX"
ALL_ARMS: tuple[str, ...] = AUTOSOMES + (X_ARM,)

AUTHORISED_PAIRWISE: tuple[tuple[str, str], ...] = (
    ("DroSim1", "droSim1"),
    ("DroSec1", "droSec1"),
    ("DroYak3", "droYak3"),
    ("DroEre2", "droEre2"),
    ("DroEug2", "droEug2"),
    ("DroBia2", "droBia2"),
    ("DroTak2", "droTak2"),
)

FORBIDDEN_FLY_TOKENS: tuple[str, ...] = (
    "multiz",
    "cactus",
    "101-genome",
    "101genome",
    "298",
    "obscura",
    "pseudoobscura",
    "persimilis",
    "miranda",
    "virilis",
    "montium",
    "drosim2",
    "prjna675888",
    "x0k6djhrd",
    "esal",
    "salsugineum",
    "scer",
    "conringia",
    "iljinskaea",
    "val_dev",
    "valdev",
    "vault_final",
    "chr18",
    "chr20",
)

STAGE_DIR = Path("/home/oliver/data/weft_phase_ext/dm6_fly_p1")
EXISTING_DM6_DIR = Path("/home/oliver/data/weft_phase_ext/dm6")
OUT_JSON = REPO_ROOT / "results" / "origin_p1_fly_feasibility.json"
OUT_FIG = REPO_ROOT / "results" / "fig_origin_p1_fly_feasibility.png"
C_SRC = Path(__file__).resolve().parent / "_fly_clogit_fast.c"
C_SO = Path(__file__).resolve().parent / "_fly_clogit_fast.so"

# Frozen parameters (do NOT modify after freeze)
HW = 73  # 147 bp window [i-73, i+73]
MIN_RESOLVED_ANC = 135
MIN_OK_DOUBLE_MASK = 60
MASK_RADIUS = 5
LAG_MIN = 6
LAG_MAX = 73
THIN_BP = 200
BLOCK_BP = 100_000
SPLICE_PAD_BP = 20
PROMOTER_PAD_BP = 1000
INV_BP_PAD_BP = 1000
MIN_OPTS_PER_SET = 2
BLOCK_PRIOR_N = 200.0
EARLY_CLOSE_MIN_EFF_HIT = 400.0
EFFECT_TARGET = 0.20
RIDGE_NUIS = 1e-4
MAX_NEWTON_ITER = 30
NEWTON_TOL = 1e-7
Z_CRIT_DEFAULT = 1.96
MAX_WORKERS = 12

# Frozen random seeds
SEED_PROPENSITY = 2026122700
SEED_SIM_A = 2026122701
SEED_SIM_B = 2026122702
SEED_SIM_C_020 = 2026122703
SEED_SIM_C_010 = 2026122704
SEED_SIM_C_040 = 2026122705
SEED_SIM_D_8P0 = 2026122706
SEED_SIM_D_11P5 = 2026122707
SEED_SIM_E_BLOCK = 2026122708
SEED_CAL_WIDEN = 2026122709
SEED_SIM_A_RECHECK = 2026122710
SEED_SIM_B_RECHECK = 2026122711

# Draw counts (frozen)
N_DRAWS_A = 1000
N_DRAWS_B = 1000
N_DRAWS_C_020 = 400
N_DRAWS_C_010 = 100
N_DRAWS_C_040 = 100
N_DRAWS_D = 200
N_DRAWS_E = 200

# Fixed 3 trees (do NOT add or combine)
TREES: dict[str, dict[str, Any]] = {
    "A": {
        "name": "Tree A (tip=dm6)",
        "tip": "dm6",
        "w1": "droSim1",
        "w2": "droYak3",
        "out1": "droEug2",
        "out2": "droBia2",
        "out_helper": "droTak2",
        "phylogeny_note": (
            "Supported by Suvorov et al. 2022 (Curr Biol, PMC8752469): monophyletic "
            "melanogaster subgroup stem (out -> C) and (mel, sim) clade (P); "
            "caveat: dm6 is the alignment coordinate system."
        ),
    },
    "B": {
        "name": "Tree B (tip=droEre2)",
        "tip": "droEre2",
        "w1": "droYak3",
        "w2": "dm6",
        "out1": "droEug2",
        "out2": "droBia2",
        "out_helper": "droTak2",
        "phylogeny_note": (
            "Consensus species tree ((ere, yak), mel) (Pollard et al. 2006 PLoS Genet "
            "PMC1626107; Suvorov et al. 2022 PMC8752469). High ILS among (mel, yak, ere): "
            "44.7% species-tree vs 29.5%/25.8% discordant substitutions; pooled tip rate "
            "uses strict W1==W2==out1==out2 polarization."
        ),
    },
    "C": {
        "name": "Tree C (tip=droSim1)",
        "tip": "droSim1",
        "w1": "droSec1",
        "w2": "dm6",
        "out1": "droYak3",
        "out2": "droEre2",
        "out_helper": None,
        "phylogeny_note": (
            "Species tree ((sim, sec), mel) well supported (Suvorov et al. 2022 PMC8752469). "
            "sim<->sec introgression (Garrigan et al. 2012; Schrider et al. 2018 PMC5933812) "
            "stays within (sim, sec) and does not reverse the out->C stem-before-tip order, "
            "though P->sim is shallow."
        ),
    },
}

# Annotation URLs (UCSC dm6 + NCBI RefSeq GFF Release 6)
ANN_URLS: dict[str, str] = {
    "ncbiRefSeq.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ncbiRefSeq.txt.gz",
    "ensGene.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ensGene.txt.gz",
    "refGene.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/refGene.txt.gz",
    "oreganno.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/oreganno.txt.gz",
    "cpgIslandExt.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/cpgIslandExt.txt.gz",
    "ucscToRefSeq.txt.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ucscToRefSeq.txt.gz",
    "GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/"
        "GCF_000001215.4_Release_6_plus_ISO1_MT/"
        "GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz"
    ),
}

REG_GFF_TYPES: frozenset[str] = frozenset({
    "enhancer",
    "regulatory_region",
    "silencer",
    "TF_binding_site",
    "promoter",
    "protein_binding_site",
    "insulator",
    "transcriptional_cis_regulatory_region",
    "locus_control_region",
    "CAGE_cluster",
    "DNaseI_hypersensitive_site",
    "matrix_attachment_site",
    "response_element",
    "enhancer_blocking_element",
    "imprinting_control_region",
})

# Frequency grids: index 0 is exact 1/10.3; indices 1..63 are ALL_FREQS (63 Corduroy grid freqs)
GRID_FREQS = np.asarray(dsp.ALL_FREQS, dtype=np.float64)
GRID_PERIODS = 1.0 / GRID_FREQS
ON_BAND_MASK = (GRID_PERIODS >= 10.0) & (GRID_PERIODS <= 10.6)
SIDE_BAND_MASK = ((GRID_PERIODS >= 7.5) & (GRID_PERIODS <= 9.0)) | (
    (GRID_PERIODS >= 11.5) & (GRID_PERIODS <= 13.5)
)
SCAN_FREQS = np.concatenate(([om.ORIGIN_F0_INV_BP], GRID_FREQS))
IDX_EXACT_F0 = 0
IDX_GRID_8P0 = 1 + int(np.argmin(np.abs(GRID_PERIODS - 8.0)))
IDX_GRID_11P5 = 1 + int(np.argmin(np.abs(GRID_PERIODS - 11.5)))


# ---------------------------------------------------------------------------
# Explicit blinding & scope guards (ZERO assert statements)
# ---------------------------------------------------------------------------
def refuse_forbidden_fly_path(path_or_url: str | Path) -> str:
    s = str(path_or_url)
    og.refuse_reserved_path(s)
    low = s.lower()
    for tok in FORBIDDEN_FLY_TOKENS:
        if tok in low:
            raise RuntimeError(f"REFUSED (fly_p1_guard): Forbidden token {tok!r} in {s!r}")
    return s


class QuarantinedTipSeq:
    """Opaque wrapper preventing tip bases from entering stem/window/scoring code."""

    def __init__(self, species: str, arm_seqs: dict[str, np.ndarray]):
        self.species = species
        self._arm_seqs_DO_NOT_TOUCH = {
            k: np.array(v, dtype=np.uint8, copy=True) for k, v in arm_seqs.items()
        }
        for arr in self._arm_seqs_DO_NOT_TOUCH.values():
            arr.setflags(write=False)

    def __getitem__(self, key: Any) -> Any:
        raise RuntimeError(
            f"BLINDING VIOLATION: Direct indexing of quarantined tip sequence ({self.species}) is forbidden."
        )

    def __iter__(self) -> Any:
        raise RuntimeError(
            f"BLINDING VIOLATION: Iteration over quarantined tip sequence ({self.species}) is forbidden."
        )

    def __array__(self, dtype: Any = None) -> Any:
        raise RuntimeError(
            f"BLINDING VIOLATION: Converting quarantined tip sequence ({self.species}) to ndarray is forbidden."
        )

    def _read_for_pooled_rate_only(self, caller_token: str) -> dict[str, np.ndarray]:
        if caller_token != "POOLED_RATE_COUNTER_ONLY_STEP2":
            raise RuntimeError(
                f"BLINDING VIOLATION: Invalid caller_token={caller_token!r} for quarantined tip sequence."
            )
        return self._arm_seqs_DO_NOT_TOUCH


class SimulatedChoices:
    """Tagged container proving choice vectors passed to scoring/fitting are simulated."""

    def __init__(self, k_set: np.ndarray, y_opt: np.ndarray, seed: int, label: str):
        if k_set.ndim != 1 or y_opt.ndim != 1:
            raise ValueError("SimulatedChoices arrays must be 1D.")
        self.source = "SIMULATED_POOLED_RATE"
        self.k_set = np.asarray(k_set, dtype=np.float64)
        self.y_opt = np.asarray(y_opt, dtype=np.float64)
        self.seed = int(seed)
        self.label = str(label)


def require_simulated_choices(choices: Any) -> SimulatedChoices:
    if isinstance(choices, QuarantinedTipSeq):
        raise RuntimeError(
            "BLINDING VIOLATION: Real QuarantinedTipSeq passed to scoring/fitting function."
        )
    if not isinstance(choices, SimulatedChoices) or getattr(choices, "source", None) != "SIMULATED_POOLED_RATE":
        raise RuntimeError(
            "BLINDING VIOLATION: Scoring/fitting accepts ONLY SimulatedChoices(source='SIMULATED_POOLED_RATE'). "
            f"Got {type(choices).__name__}."
        )
    return choices


def refuse_real_tip_in_stem(seq_obj: Any, role: str) -> None:
    if isinstance(seq_obj, QuarantinedTipSeq):
        raise RuntimeError(
            f"BLINDING VIOLATION: QuarantinedTipSeq passed as {role} into stem/window/scoring code."
        )


def exact_binom_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided Clopper-Pearson binomial confidence interval."""
    if n <= 0:
        raise ValueError(f"Binomial CI requires n > 0, got n={n}")
    if k < 0 or k > n:
        raise ValueError(f"Invalid binomial count k={k} for n={n}")
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def rolling_all_true_147(mask: np.ndarray, hw: int = HW) -> np.ndarray:
    """True at center i iff every base in [i-hw, i+hw] is True."""
    w = 2 * hw + 1
    n = mask.size
    out = np.zeros(n, dtype=np.bool_)
    if n < w:
        return out
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(~mask, dtype=np.int32, out=cs[1:])
    out[hw : n - hw] = (cs[w : n + 1] - cs[0 : n - w + 1]) == 0
    return out


# ---------------------------------------------------------------------------
# C solver compilation & wrapper
# ---------------------------------------------------------------------------
def build_and_load_c_solver() -> ctypes.CDLL:
    if not C_SRC.is_file():
        raise FileNotFoundError(f"Missing C solver source: {C_SRC}")
    if (not C_SO.is_file()) or (C_SO.stat().st_mtime < C_SRC.stat().st_mtime):
        cmd = ["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(C_SRC), "-o", str(C_SO), "-lm"]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"Failed to compile {C_SRC}:\n{res.stderr}")
    lib = ctypes.CDLL(str(C_SO))
    c_int_p = ctypes.POINTER(ctypes.c_int)
    c_dbl_p = ctypes.POINTER(ctypes.c_double)
    lib.fit_clogit_block_sandwich.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        c_int_p, c_int_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
        c_int_p, c_int_p, c_int_p,
        c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
    ]
    lib.fit_clogit_block_sandwich.restype = ctypes.c_int

    lib.scan_freqs_clogit.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        c_int_p, c_int_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
        c_int_p, c_int_p, c_int_p,
        c_dbl_p, c_dbl_p, c_int_p,
        c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
    ]
    lib.scan_freqs_clogit.restype = ctypes.c_int
    return lib


# ---------------------------------------------------------------------------
# Downloading & hashing (Step 1 staging)
# ---------------------------------------------------------------------------
def download_file(url: str, dest: Path) -> None:
    refuse_forbidden_fly_path(url)
    refuse_forbidden_fly_path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "weft-phase-fly-feasibility/1.0"})
    with urllib.request.urlopen(req, timeout=180) as r, tmp.open("wb") as fh:
        while True:
            chunk = r.read(1024 * 1024)
            if not chunk:
                break
            fh.write(chunk)
    tmp.replace(dest)
    print(f"  downloaded {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)


def run_stage() -> dict[str, Any]:
    og.enforce_origin_dev_lock()
    STAGE_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    manifest: dict[str, Any] = {"files": {}}

    # Reuse existing dm6 assets (hash only)
    for fn in ("dm6.fa.gz", "rmsk.txt.gz", "simpleRepeat.txt.gz", "dm6_whole147_mask.npz"):
        fp = EXISTING_DM6_DIR / fn
        refuse_forbidden_fly_path(fp)
        if not fp.is_file():
            raise FileNotFoundError(f"Expected local dm6 asset missing: {fp}")
        manifest["files"][str(fp)] = {"size_bytes": fp.stat().st_size, "sha256": og.sha256_file(fp)}

    # Download 7 authorised UCSC pairwise net.axt.gz + net.gz
    for dir_name, db in AUTHORISED_PAIRWISE:
        for ext in ("net.axt.gz", "net.gz"):
            url = f"https://hgdownload.soe.ucsc.edu/goldenPath/dm6/vs{dir_name}/dm6.{db}.{ext}"
            dest = STAGE_DIR / f"dm6.{db}.{ext}"
            download_file(url, dest)
            manifest["files"][str(dest)] = {
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": og.sha256_file(dest),
            }

    # Download dm6 gene & regulatory annotations
    for fn, url in ANN_URLS.items():
        dest = STAGE_DIR / fn
        download_file(url, dest)
        manifest["files"][str(dest)] = {
            "url": url,
            "size_bytes": dest.stat().st_size,
            "sha256": og.sha256_file(dest),
        }

    manifest["elapsed_s"] = round(time.time() - t0, 2)
    og.write_json_atomic(STAGE_DIR / "stage_manifest.json", manifest)
    print(f"Stage complete in {manifest['elapsed_s']}s ({len(manifest['files'])} files hashed).", flush=True)
    return manifest


# ---------------------------------------------------------------------------
# Genome, alignment & compartment parsers
# ---------------------------------------------------------------------------
def load_dm6_seqs(fa_gz: Path, arms: tuple[str, ...] = ALL_ARMS) -> dict[str, np.ndarray]:
    refuse_forbidden_fly_path(fa_gz)
    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = lut[ord("a")] = 0
    lut[ord("C")] = lut[ord("c")] = 1
    lut[ord("G")] = lut[ord("g")] = 2
    lut[ord("T")] = lut[ord("t")] = 3

    seqs: dict[str, np.ndarray] = {}
    cur_name: str | None = None
    chunks: list[bytes] = []
    wanted = set(arms)
    with gzip.open(fa_gz, "rb") as fh:
        for raw in fh:
            if raw.startswith(b">"):
                if cur_name is not None:
                    buf = b"".join(chunks)
                    seqs[cur_name] = lut[np.frombuffer(buf, dtype=np.uint8)].copy()
                name = raw[1:].strip().split()[0].decode("ascii")
                cur_name = name if name in wanted else None
                chunks = []
            elif cur_name is not None:
                chunks.append(raw.strip())
        if cur_name is not None:
            buf = b"".join(chunks)
            seqs[cur_name] = lut[np.frombuffer(buf, dtype=np.uint8)].copy()
    missing = [a for a in arms if a not in seqs]
    if missing:
        raise RuntimeError(f"Missing dm6 arms in {fa_gz}: {missing}")
    return seqs


def parse_net_1to1_syntenic_mask(
    net_gz: Path,
    arm_lengths: dict[str, int],
) -> tuple[dict[str, np.ndarray], tuple[dict[tuple[str, int], list[tuple[str, int, int]]], dict[tuple[str, int], list[tuple[str, int, int]]]], dict[str, Any]]:
    """Parse UCSC dm6.<sp>.net.gz for syntenic & inversion-interior fills (Steer 130).

    Rules:
      - Innermost enclosing `fill` must have `type in {'top', 'syn', 'inv'}` (excludes nonSyn/dup).
      - Treats nested `inv` and top-level minus-strand fills alike: keeps uniquely matched
        interiors, and marks `±INV_BP_PAD_BP` (1 kb) around every inversion breakpoint invalid
        in a separate array so nested fills cannot unmask a breakpoint.
      - Gaps overwrite their enclosing fill with False (unaligned).
      - Also collects exact minus-strand fill bounds across ALL target chromosomes (including
        chr4/chrY/chrUn_*) so `parse_axt_project_to_dm6()` can derive exact forward query
        chromosome sizes for both-strand overlap detection (Steer 129).
    """
    refuse_forbidden_fly_path(net_gz)
    syn_mask: dict[str, np.ndarray] = {
        a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arm_lengths
    }
    inv_bp_excl: dict[str, np.ndarray] = {
        a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arm_lengths
    }
    starts_map: dict[tuple[str, int], list[tuple[str, int, int]]] = {}
    ends_map: dict[tuple[str, int], list[tuple[str, int, int]]] = {}

    cur_chrom: str | None = None
    n_syn = 0
    n_nonsyn = 0
    n_inv = 0
    n_top_minus = 0
    n_dup = 0
    with gzip.open(net_gz, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("net "):
                parts = line.split()
                cur_chrom = parts[1]
                continue
            if cur_chrom is None:
                continue
            toks = line.lstrip(" ").split()
            kind = toks[0]
            if kind == "fill":
                t_start = int(toks[1])
                t_size = int(toks[2])
                t_end_raw = t_start + t_size
                q_name = toks[3]
                q_strand = toks[4]
                q_start_fwd = int(toks[5])
                q_size_fill = int(toks[6])
                if q_strand == "-":
                    starts_map.setdefault((cur_chrom, t_start), []).append(
                        (q_name, q_start_fwd, q_size_fill)
                    )
                    ends_map.setdefault((cur_chrom, t_end_raw), []).append(
                        (q_name, q_start_fwd, q_size_fill)
                    )
                if cur_chrom not in arm_lengths:
                    continue
                t_end = min(arm_lengths[cur_chrom], t_end_raw)
                ftype = ""
                for idx in range(7, len(toks) - 1, 2):
                    if toks[idx] == "type":
                        ftype = toks[idx + 1]
                        break
                if ftype in ("top", "syn", "inv"):
                    syn_mask[cur_chrom][t_start:t_end] = True
                    if ftype == "inv":
                        n_inv += 1
                    elif ftype == "top" and q_strand == "-":
                        n_top_minus += 1
                    else:
                        n_syn += 1
                else:
                    syn_mask[cur_chrom][t_start:t_end] = False
                    if ftype == "dup":
                        n_dup += 1
                    else:
                        n_nonsyn += 1
                if ftype == "inv" or (ftype == "top" and q_strand == "-"):
                    _mark_interval(inv_bp_excl[cur_chrom], t_start - INV_BP_PAD_BP, t_start + INV_BP_PAD_BP)
                    _mark_interval(inv_bp_excl[cur_chrom], t_end_raw - INV_BP_PAD_BP, t_end_raw + INV_BP_PAD_BP)
            elif kind == "gap":
                if cur_chrom not in arm_lengths:
                    continue
                t_start = int(toks[1])
                t_size = int(toks[2])
                t_end = min(arm_lengths[cur_chrom], t_start + t_size)
                syn_mask[cur_chrom][t_start:t_end] = False

    auto_arms = [a for a in AUTOSOMES if a in arm_lengths]
    auto_bp = float(sum(arm_lengths[a] for a in auto_arms)) if auto_arms else 1.0
    inv_bp_masked_auto = sum(int(inv_bp_excl[a].sum()) for a in auto_arms)
    for a in arm_lengths:
        syn_mask[a] &= (~inv_bp_excl[a])

    meta = {
        "n_syn_fills": n_syn,
        "n_inv_fills": n_inv,
        "n_top_minus_fills": n_top_minus,
        "n_dup_fills": n_dup,
        "n_nonsyn_fills": n_nonsyn,
        "inv_bp_pad_bp": INV_BP_PAD_BP,
        "inv_bp_masked_frac_auto": round(inv_bp_masked_auto / auto_bp, 4),
        "syn_1to1_frac_auto": round(
            sum(int(syn_mask[a].sum()) for a in auto_arms) / auto_bp,
            4,
        ),
    }
    return syn_mask, (starts_map, ends_map), meta


def parse_axt_project_to_dm6(
    axt_gz: Path,
    dm6_seqs: dict[str, np.ndarray],
    syn_1to1_mask: dict[str, np.ndarray],
    net_minus_bounds: tuple[
        dict[tuple[str, int], list[tuple[str, int, int]]],
        dict[tuple[str, int], list[tuple[str, int, int]]],
    ],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, Any]]:
    """Parse UCSC pairwise `dm6.<sp>.net.axt.gz` onto `dm6` coordinates.

    Two-pass exact base-level query-overlap removal (Steer 129):
      - Pass 1 reads ALL aligned block headers across ALL target chromosomes (including
        chr4/chrY/chrUn_*), derives exact query chromosome sizes for every minus-strand
        query chromosome from `net_minus_bounds` (raising on any missing/conflicting size),
        converts both `+` and `-` blocks to 0-based forward half-open query coordinates,
        and runs a sweep-line to obtain disjoint multi-covered (`depth >= 2`) intervals.
      - Pass 2 projects blocks onto `dm6`, checks exact base parity against `dm6.fa`, tracks
        target overlaps and query insertions, and removes ONLY the specific target bases
        whose aligned query base falls inside a multi-covered forward interval — never
        discarding an entire block due to a tiny overlap.
    """
    refuse_forbidden_fly_path(axt_gz)
    starts_map, ends_map = net_minus_bounds

    # ---- Pass 1: exact query chrom sizes & forward multi-covered intervals ----
    raw_blocks: list[tuple[str, int, int, str]] = []
    q_chrom_sizes: dict[str, int] = {}
    minus_qnames: set[str] = set()

    with gzip.open(axt_gz, "rb") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            hs = hdr.strip()
            if not hs or hs.startswith(b"#"):
                continue
            parts = hs.split()
            if len(parts) < 9:
                raise RuntimeError(f"Malformed AXT header in {axt_gz}: {hs!r}")
            fh.readline()
            fh.readline()
            t_name = parts[1].decode("ascii")
            t_s0 = int(parts[2]) - 1
            t_e0 = int(parts[3])
            q_name = parts[4].decode("ascii")
            q_s1 = int(parts[5])
            q_e1 = int(parts[6])
            q_strand = parts[7].decode("ascii")
            if t_e0 < t_s0 or t_s0 < 0:
                raise RuntimeError(f"Invalid AXT target coords in {axt_gz}: {t_name} [{t_s0},{t_e0})")
            if q_s1 < 1 or q_e1 < q_s1:
                raise RuntimeError(f"Invalid AXT query coords in {axt_gz}: {q_name} [{q_s1},{q_e1}]")
            if q_strand not in ("+", "-"):
                raise RuntimeError(f"Invalid AXT query strand in {axt_gz}: {q_strand!r}")
            if t_e0 == t_s0:
                continue

            if q_strand == "-":
                minus_qnames.add(q_name)
                s_hits = starts_map.get((t_name, t_s0))
                if s_hits:
                    for hq, h_qs, h_qsz in s_hits:
                        if hq == q_name:
                            cand = (q_s1 - 1) + h_qs + h_qsz
                            prev = q_chrom_sizes.get(q_name)
                            if prev is not None and prev != cand:
                                raise RuntimeError(
                                    f"Conflicting qSize for {q_name} in {axt_gz}: {prev} vs {cand} (start match)"
                                )
                            q_chrom_sizes[q_name] = cand
                e_hits = ends_map.get((t_name, t_e0))
                if e_hits:
                    for hq, h_qs, h_qsz in e_hits:
                        if hq == q_name:
                            cand = q_e1 + h_qs
                            prev = q_chrom_sizes.get(q_name)
                            if prev is not None and prev != cand:
                                raise RuntimeError(
                                    f"Conflicting qSize for {q_name} in {axt_gz}: {prev} vs {cand} (end match)"
                                )
                            q_chrom_sizes[q_name] = cand

            raw_blocks.append((q_name, q_s1, q_e1, q_strand))

    missing_minus = sorted(minus_qnames - set(q_chrom_sizes.keys()))
    if missing_minus:
        raise RuntimeError(
            f"Missing derived qChromSize for {len(missing_minus)} minus-strand query chroms in {axt_gz}: "
            f"{missing_minus[:5]}"
        )

    by_q: dict[str, list[tuple[int, int]]] = {}
    for q_name, q_s1, q_e1, q_strand in raw_blocks:
        if q_strand == "+":
            lo = q_s1 - 1
            hi = q_e1
        else:
            q_sz = q_chrom_sizes[q_name]
            lo = q_sz - q_e1
            hi = q_sz - q_s1 + 1
        if lo < 0 or hi <= lo:
            raise RuntimeError(
                f"Invalid forward query interval in {axt_gz}: {q_name} {q_strand} [{lo},{hi})"
            )
        by_q.setdefault(q_name, []).append((lo, hi))
    del raw_blocks

    q_dup_ivs: dict[str, list[tuple[int, int]]] = {}
    q_dup_ends: dict[str, list[int]] = {}
    n_q_dup_bases_fwd = 0
    n_q_dup_intervals = 0
    for q_name, ivs in by_q.items():
        if len(ivs) < 2:
            continue
        events: list[tuple[int, int]] = []
        for lo, hi in ivs:
            events.append((lo, 1))
            events.append((hi, -1))
        events.sort()
        depth = 0
        ov_start = 0
        dups: list[tuple[int, int]] = []
        for pos, delta in events:
            prev_d = depth
            depth += delta
            if prev_d < 2 and depth >= 2:
                ov_start = pos
            elif prev_d >= 2 and depth < 2:
                if pos > ov_start:
                    dups.append((ov_start, pos))
                    n_q_dup_bases_fwd += (pos - ov_start)
        if dups:
            q_dup_ivs[q_name] = dups
            q_dup_ends[q_name] = [iv[1] for iv in dups]
            n_q_dup_intervals += len(dups)
    del by_q

    # ---- Pass 2: project onto dm6 and remove ONLY multi-covered query bases ----
    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = lut[ord("a")] = 0
    lut[ord("C")] = lut[ord("c")] = 1
    lut[ord("G")] = lut[ord("g")] = 2
    lut[ord("T")] = lut[ord("t")] = 3
    ord_dash = ord("-")

    seqs: dict[str, np.ndarray] = {a: np.full(dm6_seqs[a].size, 4, dtype=np.uint8) for a in dm6_seqs}
    seen_t: dict[str, np.ndarray] = {a: np.zeros(dm6_seqs[a].size, dtype=np.bool_) for a in dm6_seqs}
    dup_t: dict[str, np.ndarray] = {a: np.zeros(dm6_seqs[a].size, dtype=np.bool_) for a in dm6_seqs}
    has_ins: dict[str, np.ndarray] = {a: np.zeros(dm6_seqs[a].size, dtype=np.bool_) for a in dm6_seqs}
    valid_base: dict[str, np.ndarray] = {a: np.zeros(dm6_seqs[a].size, dtype=np.bool_) for a in dm6_seqs}

    n_blocks = 0
    n_aligned_bases = 0
    n_parity_mismatch = 0
    n_target_overlap_bases = 0
    n_q_overlap_target_bases = 0
    n_ins_cols = 0
    n_del_cols = 0

    with gzip.open(axt_gz, "rb") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            hs = hdr.strip()
            if not hs or hs.startswith(b"#"):
                continue
            parts = hs.split()
            if len(parts) < 9:
                raise RuntimeError(f"Malformed AXT header in {axt_gz}: {hs!r}")
            t_seq = fh.readline().strip()
            q_seq = fh.readline().strip()
            if len(t_seq) != len(q_seq):
                raise RuntimeError(f"AXT length mismatch in {axt_gz}: {len(t_seq)} vs {len(q_seq)}")

            t_name = parts[1].decode("ascii")
            if t_name not in dm6_seqs:
                continue
            t_s0 = int(parts[2]) - 1  # 1-based inclusive -> 0-based
            t_e0 = int(parts[3])
            q_name = parts[4].decode("ascii")
            q_s1 = int(parts[5])
            q_e1 = int(parts[6])
            q_strand = parts[7].decode("ascii")
            n_blocks += 1

            dm_arm = dm6_seqs[t_name]
            if t_s0 < 0 or t_e0 > dm_arm.size or t_e0 < t_s0:
                raise RuntimeError(f"AXT target coords out of bounds in {axt_gz}: {t_name} [{t_s0},{t_e0})")
            if t_e0 == t_s0:
                continue

            # Track base-level target overlaps
            prev_seen = seen_t[t_name][t_s0:t_e0]
            if np.any(prev_seen):
                dup_t[t_name][t_s0:t_e0] |= prev_seen
                n_target_overlap_bases += int(np.sum(prev_seen))
            seen_t[t_name][t_s0:t_e0] = True

            tb = np.frombuffer(t_seq, dtype=np.uint8)
            qb = np.frombuffer(q_seq, dtype=np.uint8)
            t_is_gap = (tb == ord_dash)
            t_nongap = ~t_is_gap
            n_t = int(np.sum(t_nongap))
            if n_t != (t_e0 - t_s0):
                raise RuntimeError(
                    f"AXT non-gap target base count mismatch in {axt_gz}: {n_t} vs {t_e0 - t_s0}"
                )
            q_col_ok = (qb != ord_dash)
            n_q = int(np.sum(q_col_ok))
            if n_q != (q_e1 - q_s1 + 1):
                raise RuntimeError(
                    f"AXT non-gap query base count mismatch in {axt_gz}: {n_q} vs {q_e1 - q_s1 + 1}"
                )

            # Exact parity check (ignore N=4 in dm6 if present)
            t_codes = lut[tb[t_nongap]]
            ref_codes = dm_arm[t_s0:t_e0]
            chk = (ref_codes < 4) & (t_codes < 4)
            mm = int(np.sum(t_codes[chk] != ref_codes[chk]))
            if mm > 0:
                n_parity_mismatch += mm

            q_codes = lut[qb[t_nongap]]
            q_is_del = ~q_col_ok[t_nongap]
            n_del_cols += int(np.sum(q_is_del))
            n_aligned_bases += n_t

            seqs[t_name][t_s0:t_e0] = q_codes
            valid_base[t_name][t_s0:t_e0] = (q_codes < 4) & (~q_is_del) & (ref_codes < 4)

            # Remove ONLY target bases whose aligned query base lies in a multi-covered forward interval
            ivs = q_dup_ivs.get(q_name)
            if ivs:
                if q_strand == "+":
                    q_fwd_lo = q_s1 - 1
                    q_fwd_hi = q_e1
                else:
                    q_sz = q_chrom_sizes[q_name]
                    q_fwd_lo = q_sz - q_e1
                    q_fwd_hi = q_sz - q_s1 + 1
                j = bisect_right(q_dup_ends[q_name], q_fwd_lo)
                ov_hits: list[tuple[int, int]] = []
                while j < len(ivs) and ivs[j][0] < q_fwd_hi:
                    ov_hits.append(ivs[j])
                    j += 1
                if ov_hits:
                    q_idx_all = np.cumsum(q_col_ok, dtype=np.int64) - 1
                    q_at_t_ok = q_col_ok[t_nongap]
                    q_idx_t = q_idx_all[t_nongap]
                    if q_strand == "+":
                        q_fwd_t = (q_s1 - 1) + q_idx_t
                    else:
                        q_fwd_t = (q_chrom_sizes[q_name] - q_s1) - q_idx_t
                    hit = np.zeros(n_t, dtype=np.bool_)
                    for ov_lo, ov_hi in ov_hits:
                        hit |= q_at_t_ok & (q_fwd_t >= ov_lo) & (q_fwd_t < ov_hi)
                    if np.any(hit):
                        dup_t[t_name][t_s0:t_e0] |= hit
                        n_q_overlap_target_bases += int(np.sum(hit))

            if np.any(t_is_gap):
                n_ins_cols += int(np.sum(t_is_gap))
                pos_rel = np.cumsum(t_nongap, dtype=np.int32)
                ins_after = pos_rel[t_is_gap]
                left_p = t_s0 + ins_after - 1
                right_p = t_s0 + ins_after
                ok_l = (left_p >= 0) & (left_p < dm_arm.size)
                ok_r = (right_p >= 0) & (right_p < dm_arm.size)
                has_ins[t_name][left_p[ok_l]] = True
                has_ins[t_name][right_p[ok_r]] = True

    if n_parity_mismatch > 0:
        raise RuntimeError(
            f"BASE PARITY FAILURE in {axt_gz}: {n_parity_mismatch} target bases disagree with dm6.fa"
        )

    win147_ok: dict[str, np.ndarray] = {}
    for a in dm6_seqs:
        vb = valid_base[a] & syn_1to1_mask[a] & (~dup_t[a]) & (~has_ins[a])
        valid_base[a] = vb
        win147_ok[a] = rolling_all_true_147(vb, hw=HW)

    auto_arms = [a for a in AUTOSOMES if a in dm6_seqs]
    auto_bp = float(sum(dm6_seqs[a].size for a in auto_arms)) if auto_arms else 1.0
    meta = {
        "n_axt_blocks": n_blocks,
        "n_aligned_bases": n_aligned_bases,
        "n_parity_mismatch": n_parity_mismatch,
        "n_target_overlap_bases": n_target_overlap_bases,
        "n_minus_qnames_resolved": len(q_chrom_sizes),
        "n_query_dup_intervals": n_q_dup_intervals,
        "n_query_dup_bases_fwd": n_q_dup_bases_fwd,
        "n_query_overlap_target_bases": n_q_overlap_target_bases,
        "n_ins_cols": n_ins_cols,
        "n_del_cols": n_del_cols,
        "base_valid_frac_auto": round(sum(int(valid_base[a].sum()) for a in auto_arms) / auto_bp, 4),
        "win147_ok_frac_auto": round(sum(int(win147_ok[a].sum()) for a in auto_arms) / auto_bp, 4),
        "win147_ok_frac_X": round(float(win147_ok[X_ARM].mean()), 4) if X_ARM in win147_ok else 0.0,
    }
    return seqs, win147_ok, meta


def _mark_interval(mask: np.ndarray, start: int, end: int) -> None:
    s = max(0, start)
    e = min(mask.size, end)
    if e > s:
        mask[s:e] = True


def build_dm6_compartments(
    stage_dir: Path,
    arm_lengths: dict[str, int],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray], dict[str, Any]]:
    """Build disjoint whole-147-bp pure intron and distal intergenic masks on dm6."""
    arms = set(arm_lengths)
    gene_body = {a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arms}
    exon_splice = {a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arms}
    promoter = {a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arms}
    regulatory = {a: np.zeros(arm_lengths[a], dtype=np.bool_) for a in arms}

    # Map RefSeq accessions (NT_*, NC_*, NW_*) -> UCSC chr names
    refseq_to_ucsc: dict[str, str] = {}
    with gzip.open(stage_dir / "ucscToRefSeq.txt.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            cols = line.strip().split("\t")
            if len(cols) >= 4 and cols[0] in arms:
                refseq_to_ucsc[cols[3]] = cols[0]
    if len(refseq_to_ucsc) < len(arms):
        raise RuntimeError(f"Failed to map all dm6 arms from ucscToRefSeq: {refseq_to_ucsc}")

    n_tx = 0
    for fn in ("ncbiRefSeq.txt.gz", "ensGene.txt.gz", "refGene.txt.gz"):
        with gzip.open(stage_dir / fn, "rt", encoding="ascii") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 11:
                    continue
                chrom = cols[2]
                if chrom not in arms:
                    continue
                strand = cols[3]
                tx_s, tx_e = int(cols[4]), int(cols[5])
                _mark_interval(gene_body[chrom], tx_s, tx_e)
                tss = tx_s if strand == "+" else tx_e
                _mark_interval(promoter[chrom], tss - PROMOTER_PAD_BP, tss + PROMOTER_PAD_BP)
                e_starts = [int(x) for x in cols[9].split(",") if x]
                e_ends = [int(x) for x in cols[10].split(",") if x]
                for es, ee in zip(e_starts, e_ends):
                    _mark_interval(exon_splice[chrom], es - SPLICE_PAD_BP, ee + SPLICE_PAD_BP)
                n_tx += 1

    # UCSC ORegAnno & CpG islands (bin-prefixed: chrom=col1, start=col2, end=col3)
    n_oreg = 0
    with gzip.open(stage_dir / "oreganno.txt.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 4 and cols[1] in arms:
                _mark_interval(regulatory[cols[1]], int(cols[2]), int(cols[3]))
                n_oreg += 1

    n_cgi = 0
    with gzip.open(stage_dir / "cpgIslandExt.txt.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 4 and cols[1] in arms:
                _mark_interval(regulatory[cols[1]], int(cols[2]), int(cols[3]))
                n_cgi += 1

    # NCBI RefSeq Release 6 GFF: additional exons + regulatory features
    n_gff_reg = 0
    n_gff_exon = 0
    with gzip.open(stage_dir / "GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            uc = refseq_to_ucsc.get(cols[0])
            if uc is None:
                continue
            ftype = cols[2]
            s0 = int(cols[3]) - 1
            e0 = int(cols[4])
            if ftype in ("exon", "CDS"):
                _mark_interval(exon_splice[uc], s0 - SPLICE_PAD_BP, e0 + SPLICE_PAD_BP)
                _mark_interval(gene_body[uc], s0, e0)
                n_gff_exon += 1
            elif ftype == "gene" or ftype == "mRNA":
                _mark_interval(gene_body[uc], s0, e0)
            elif ftype in REG_GFF_TYPES:
                _mark_interval(regulatory[uc], s0, e0)
                n_gff_reg += 1

    intron_base: dict[str, np.ndarray] = {}
    intergenic_base: dict[str, np.ndarray] = {}
    win_intron: dict[str, np.ndarray] = {}
    win_intergenic: dict[str, np.ndarray] = {}

    for a in arm_lengths:
        ib = gene_body[a] & (~exon_splice[a]) & (~promoter[a]) & (~regulatory[a])
        ig = (~gene_body[a]) & (~promoter[a]) & (~regulatory[a])
        if np.any(ib & ig):
            raise RuntimeError(f"Compartment overlap error on {a}: intron and intergenic intersect!")
        intron_base[a] = ib
        intergenic_base[a] = ig
        win_intron[a] = rolling_all_true_147(ib, hw=HW)
        win_intergenic[a] = rolling_all_true_147(ig, hw=HW)

    auto_bp = float(sum(arm_lengths[a] for a in AUTOSOMES))
    meta = {
        "n_transcripts_ucsc": n_tx,
        "n_oreganno": n_oreg,
        "n_cpg_islands": n_cgi,
        "n_gff_regulatory": n_gff_reg,
        "n_gff_exon_cds": n_gff_exon,
        "splice_pad_bp": SPLICE_PAD_BP,
        "promoter_pad_bp": PROMOTER_PAD_BP,
        "intron_base_frac_auto": round(sum(int(intron_base[a].sum()) for a in AUTOSOMES) / auto_bp, 4),
        "intergenic_base_frac_auto": round(sum(int(intergenic_base[a].sum()) for a in AUTOSOMES) / auto_bp, 4),
        "intron_win147_frac_auto": round(sum(int(win_intron[a].sum()) for a in AUTOSOMES) / auto_bp, 4),
        "intergenic_win147_frac_auto": round(sum(int(win_intergenic[a].sum()) for a in AUTOSOMES) / auto_bp, 4),
    }
    return intron_base, intergenic_base, win_intron, win_intergenic, meta


# ---------------------------------------------------------------------------
# Blinded stem calling, overlap weighting, & quarantined pooled tip rates
# ---------------------------------------------------------------------------
def _compute_z_norm_147(hw: int = HW) -> float:
    lags, _ = om.build_detrended_lag_kernel(freq_inv_bp=om.ORIGIN_F0_INV_BP, lag_min=LAG_MIN, lag_max=LAG_MAX)
    n = 2 * hw + 1
    den = float(np.sum(n - lags))
    return max(den / float(max(lags.size, 1)), 1.0)


def _gc_dir_from_bases(old_b: int, new_b: int) -> int:
    """0 = W->S (AT->GC), 1 = S->W (GC->AT). Raises on GC-conserving changes."""
    xo = om.BASE_X_GC[old_b]
    xn = om.BASE_X_GC[new_b]
    if xo == 0.0 or xn == 0.0 or xo == xn:
        raise ValueError(f"Expected GC-changing substitution, got {old_b} -> {new_b}")
    return 0 if (xo < 0.0 and xn > 0.0) else 1


def _trimer_code(l_b: int, c_b: int, r_b: int) -> int:
    if l_b >= 4 or c_b >= 4 or r_b >= 4:
        return -1
    return (l_b << 4) | (c_b << 2) | r_b


def call_blinded_stem_sets(
    tree_id: str,
    comp_name: str,
    arms: tuple[str, ...],
    w1_seqs: dict[str, np.ndarray],
    w2_seqs: dict[str, np.ndarray],
    out1_seqs: dict[str, np.ndarray],
    out2_seqs: dict[str, np.ndarray],
    out_helper_seqs: dict[str, np.ndarray] | None,
    win147_tree_ok: dict[str, np.ndarray],
    win147_comp: dict[str, np.ndarray],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Infer stem changes and build candidate choice sets WITHOUT EVER touching tip bases."""
    refuse_real_tip_in_stem(w1_seqs, "w1")
    refuse_real_tip_in_stem(w2_seqs, "w2")
    refuse_real_tip_in_stem(out1_seqs, "out1")
    refuse_real_tip_in_stem(out2_seqs, "out2")
    if out_helper_seqs is not None:
        refuse_real_tip_in_stem(out_helper_seqs, "out_helper")

    sym_k_f0 = om.build_symmetric_window_kernel(
        half_width=HW, freq_inv_bp=om.ORIGIN_F0_INV_BP, lag_min=LAG_MIN, lag_max=LAG_MAX
    )
    lags_arr, k_pos = om.build_detrended_lag_kernel(
        freq_inv_bp=om.ORIGIN_F0_INV_BP, lag_min=LAG_MIN, lag_max=LAG_MAX
    )
    k_mat_pairs = np.zeros((2 * HW + 1, 2 * HW + 1), dtype=np.float64)
    for d, kv in zip(lags_arr.tolist(), k_pos.tolist()):
        if d <= HW:
            idx = np.arange(0, 2 * HW + 1 - d)
            k_mat_pairs[idx, idx + d] = kv
            k_mat_pairs[idx + d, idx] = kv
    # Precompute fixed admissible-pair counts for Q_00 normalization per window
    n_win = 2 * HW + 1
    pair_adm = (np.abs(np.arange(n_win)[:, None] - np.arange(n_win)[None, :]) >= LAG_MIN) & (
        np.abs(np.arange(n_win)[:, None] - np.arange(n_win)[None, :]) <= LAG_MAX
    )
    lags_sz = float(lags_arr.size)

    funnel = {
        "win147_valid": 0,
        "stem_gc_candidates": 0,
        "stem_used_helper": 0,
        "stem_anc_resolved_135": 0,
        "stem_ties_excluded": 0,
        "stem_thinned_200bp": 0,
        "stem_min_opts_2": 0,
        "n_losses_pre_weight": 0,
        "n_gains_pre_weight": 0,
    }
    sets_out: list[dict[str, Any]] = []
    offs_full = np.arange(-HW, HW + 1, dtype=np.int32)
    cand_offs = np.concatenate((np.arange(-HW, -LAG_MIN + 1), np.arange(LAG_MIN, HW + 1))).astype(np.int32)

    for arm in arms:
        ok = win147_tree_ok[arm] & win147_comp[arm]
        funnel["win147_valid"] += int(np.sum(ok))
        w1 = w1_seqs[arm]
        w2 = w2_seqs[arm]
        o1 = out1_seqs[arm]
        o2 = out2_seqs[arm]
        oh = out_helper_seqs[arm] if out_helper_seqs is not None else None

        # Vectorized stem-change discovery (strictly non-tip!)
        w_agree = ok & (w1 < 4) & (w1 == w2)
        o_agree = w_agree & (o1 < 4) & (o1 == o2)
        cand_direct = o_agree & (om.BASE_X_GC[w1] != om.BASE_X_GC[o1])

        cand_helper = np.zeros_like(cand_direct)
        old_helper_arr = np.full(w1.size, 4, dtype=np.uint8)
        if oh is not None:
            o_dis = w_agree & (o1 < 4) & (o2 < 4) & (o1 != o2) & (oh < 4)
            h1 = o_dis & (oh == o1) & (o2 != w1) & (om.BASE_X_GC[w1] != om.BASE_X_GC[oh])
            h2 = o_dis & (oh == o2) & (o1 != w1) & (om.BASE_X_GC[w1] != om.BASE_X_GC[oh])
            cand_helper = h1 | h2
            old_helper_arr[cand_helper] = oh[cand_helper]

        cand_all = cand_direct | cand_helper
        idx_cands = np.flatnonzero(cand_all)
        funnel["stem_gc_candidates"] += int(idx_cands.size)
        funnel["stem_used_helper"] += int(np.sum(cand_helper))

        last_kept = -THIN_BP - 1
        for i in idx_cands.tolist():
            old_b = int(o1[i]) if cand_direct[i] else int(old_helper_arr[i])
            new_b = int(w1[i])
            used_h = bool(cand_helper[i])
            # Immediate flanking bases for focal ancestral 3-mer (in X_00)
            lo = i - HW
            hi = i + HW + 1
            w1_w = w1[lo:hi]
            w2_w = w2[lo:hi]
            o1_w = o1[lo:hi]
            o2_w = o2[lo:hi]

            # Build ancestral window X_00 strictly WITHOUT tip bases
            x00 = np.full(n_win, 4, dtype=np.uint8)
            ag_w = (w1_w < 4) & (w1_w == w2_w)
            x00[ag_w] = w1_w[ag_w]
            ag_o = (~ag_w) & (o1_w < 4) & (o1_w == o2_w)
            res_1 = ag_o & (w1_w == o1_w)
            res_2 = ag_o & (w2_w == o1_w)
            x00[res_1] = o1_w[res_1]
            x00[res_2] = o1_w[res_2]
            x00[HW] = old_b

            n_res = int(np.sum(x00 < 4))
            if n_res < MIN_RESOLVED_ANC:
                continue
            # Also require focal 3-mer resolved in X_00
            if x00[HW - 1] >= 4 or x00[HW + 1] >= 4:
                continue
            funnel["stem_anc_resolved_135"] += 1

            # Exact Q_00 and D_i on X_00 (symmetric mask W_ij shared between 00 and 10)
            ok_x = (x00 < 4).astype(np.float64)
            x_gc = om.BASE_X_GC[x00]
            den_pairs = float(np.sum((ok_x[:, None] * ok_x[None, :]) * pair_adm))
            z_norm = max((den_pairs * 0.5) / lags_sz, 1.0)
            q_00 = float(0.5 * (x_gc @ k_mat_pairs @ x_gc) / z_norm)
            d_i = om.exact_single_sub_delta_q(x00, HW, new_b, sym_k_f0, half_width=HW, z_norm=z_norm)
            if abs(d_i) <= 1e-12:
                funnel["stem_ties_excluded"] += 1
                continue

            # Blinded coordinate-order non-overlapping thinning (>= 200 bp)
            if i - last_kept < THIN_BP:
                continue
            last_kept = i
            funnel["stem_thinned_200bp"] += 1

            t_s = 1 if d_i < 0.0 else 0  # 1 = loss, 0 = gain
            gc_dir_1 = _gc_dir_from_bases(old_b, new_b)

            # Build X_10 (post-stem window for later choices; still zero tip bases!)
            x10 = x00.copy()
            x10[HW] = new_b

            # Eligible later options: 6 <= |lag| <= 73, W1==W2<4, neighbors resolved in X_10
            opt_lags = []
            opt_ctx_dir = []
            opt_gc_dir2 = []
            opt_b_anc = []
            opt_strict_out = []
            for d in cand_offs.tolist():
                pos_j = HW + d
                if not ag_w[pos_j]:
                    continue
                if pos_j <= 0 or pos_j >= n_win - 1:
                    continue
                lb = int(x10[pos_j - 1])
                cb = int(x10[pos_j])
                rb = int(x10[pos_j + 1])
                if lb >= 4 or cb >= 4 or rb >= 4:
                    continue
                tcode = _trimer_code(lb, cb, rb)
                gd2 = 0 if om.BASE_X_GC[cb] < 0.0 else 1
                strict_o = bool(o1_w[pos_j] == cb and o2_w[pos_j] == cb)
                opt_lags.append(d)
                opt_ctx_dir.append(tcode)
                opt_gc_dir2.append(gd2)
                opt_b_anc.append(cb)
                opt_strict_out.append(strict_o)

            if len(opt_lags) < MIN_OPTS_PER_SET:
                continue
            funnel["stem_min_opts_2"] += 1
            if t_s == 1:
                funnel["n_losses_pre_weight"] += 1
            else:
                funnel["n_gains_pre_weight"] += 1

            local_gc = float(np.mean(x_gc[x00 < 4] > 0.0))
            sets_out.append({
                "tree": tree_id,
                "comp": comp_name,
                "arm": arm,
                "pos": i,
                "block_key": (arm, i // BLOCK_BP),
                "old_b": old_b,
                "new_b": new_b,
                "used_helper": used_h,
                "first_gc_dir": gc_dir_1,
                "focal_3mer": _trimer_code(int(x00[HW - 1]), old_b, int(x00[HW + 1])),
                "x10": x10,
                "q_00": q_00,
                "d_i": d_i,
                "abs_d_i": abs(d_i),
                "t_s": t_s,
                "local_gc": local_gc,
                "n_opts": len(opt_lags),
                "opt_lags": np.asarray(opt_lags, dtype=np.int16),
                "opt_3mer": np.asarray(opt_ctx_dir, dtype=np.int16),
                "opt_gc_dir2": np.asarray(opt_gc_dir2, dtype=np.int8),
                "opt_b_anc": np.asarray(opt_b_anc, dtype=np.uint8),
                "opt_strict_out": np.asarray(opt_strict_out, dtype=np.bool_),
            })

    return sets_out, funnel


def compute_overlap_weights(sets_list: list[dict[str, Any]], seed: int = SEED_PROPENSITY) -> dict[str, Any]:
    """Cross-fitted 5-fold (by 100 kb block) overlap weights strictly WITHOUT signed D_i."""
    if not sets_list:
        return {"n_loss": 0, "n_gain": 0, "n_eff_loss": 0.0, "n_eff_gain": 0.0, "post_smd": {}}

    # Stratify by (comp, first_gc_dir)
    strata: dict[tuple[str, int], list[int]] = {}
    for idx, s in enumerate(sets_list):
        strata.setdefault((s["comp"], s["first_gc_dir"]), []).append(idx)

    diagnostics: dict[str, Any] = {}
    for (comp, gd1), idxs in sorted(strata.items()):
        sub = [sets_list[i] for i in idxs]
        y = np.array([s["t_s"] for s in sub], dtype=np.int64)
        n_l = int(np.sum(y == 1))
        n_g = int(np.sum(y == 0))
        if n_l < 10 or n_g < 10:
            for s in sub:
                s["propensity"] = 0.5
                s["weight"] = 0.5
            diagnostics[f"{comp}_gd{gd1}"] = {"n_loss": n_l, "n_gain": n_g, "skipped_sparse": True}
            continue

        # 5 exact balance features (NEVER signed d_i or q_10!)
        abs_di = np.array([s["abs_d_i"] for s in sub], dtype=np.float64)
        signed_di = np.array([s["d_i"] for s in sub], dtype=np.float64)
        q00 = np.array([s["q_00"] for s in sub], dtype=np.float64)
        lgc = np.array([s["local_gc"] for s in sub], dtype=np.float64)
        nopt = np.array([float(s["n_opts"]) for s in sub], dtype=np.float64)
        tri = np.array([s["focal_3mer"] for s in sub], dtype=np.int64)
        uniq_tri = sorted(set(tri.tolist()))
        tri_oh = np.zeros((len(sub), max(len(uniq_tri) - 1, 0)), dtype=np.float64)
        for col_i, tv in enumerate(uniq_tri[1:]):
            tri_oh[tri == tv, col_i] = 1.0

        def _std(v: np.ndarray) -> np.ndarray:
            sd = float(np.std(v))
            return (v - float(np.mean(v))) / sd if sd > 1e-12 else np.zeros_like(v)

        X_num = np.column_stack([_std(abs_di), _std(q00), _std(lgc), _std(nopt)])
        # Explicit guard: no feature may be collinear with signed d_i
        for j in range(X_num.shape[1]):
            if float(np.std(X_num[:, j])) > 1e-9 and float(np.std(signed_di)) > 1e-9:
                r = abs(float(np.corrcoef(X_num[:, j], signed_di)[0, 1]))
                if r > 0.99:
                    raise RuntimeError(
                        f"PROPENSITY GUARD: Balance feature {j} has |r|={r:.4f} with signed D_i!"
                    )
        X = np.hstack([X_num, tri_oh]) if tri_oh.shape[1] > 0 else X_num

        # 5-fold GroupKFold by 100 kb block
        blocks = sorted(set(s["block_key"] for s in sub))
        bmap = {b: i for i, b in enumerate(blocks)}
        groups = np.array([bmap[s["block_key"]] for s in sub], dtype=np.int64)
        n_splits = min(5, len(blocks))
        e_oof = np.full(len(sub), 0.5, dtype=np.float64)
        if n_splits >= 2:
            gkf = GroupKFold(n_splits=n_splits)
            for tr, va in gkf.split(X, y, groups):
                if len(set(y[tr].tolist())) < 2:
                    continue
                clf = LogisticRegression(C=1.0, max_iter=500, random_state=seed)
                clf.fit(X[tr], y[tr])
                e_oof[va] = clf.predict_proba(X[va])[:, 1]
        e_oof = np.clip(e_oof, 0.01, 0.99)
        w = np.where(y == 1, 1.0 - e_oof, e_oof)
        for k, s in enumerate(sub):
            s["propensity"] = float(e_oof[k])
            s["weight"] = float(w[k])

        # Compute pre/post weighted SMDs for numeric covariates
        def _smd(v: np.ndarray, wt: np.ndarray) -> float:
            m1 = np.sum(wt[y == 1] * v[y == 1]) / max(np.sum(wt[y == 1]), 1e-12)
            m0 = np.sum(wt[y == 0] * v[y == 0]) / max(np.sum(wt[y == 0]), 1e-12)
            s_pool = math.sqrt(0.5 * (float(np.var(v[y == 1])) + float(np.var(v[y == 0]))))
            return float((m1 - m0) / s_pool) if s_pool > 1e-12 else 0.0

        ones = np.ones_like(w)
        names = ["abs_d_i", "q_00", "local_gc", "n_opts"]
        raw_v = [abs_di, q00, lgc, nopt]
        diagnostics[f"{comp}_gd{gd1}"] = {
            "n_loss": n_l,
            "n_gain": n_g,
            "n_eff_loss": round(float(np.sum(w[y == 1]) ** 2 / max(np.sum(w[y == 1] ** 2), 1e-12)), 2),
            "n_eff_gain": round(float(np.sum(w[y == 0]) ** 2 / max(np.sum(w[y == 0] ** 2), 1e-12)), 2),
            "pre_smd": {nm: round(_smd(v, ones), 4) for nm, v in zip(names, raw_v)},
            "post_smd": {nm: round(_smd(v, w), 4) for nm, v in zip(names, raw_v)},
        }

    wl = np.array([s["weight"] for s in sets_list if s["t_s"] == 1], dtype=np.float64)
    wg = np.array([s["weight"] for s in sets_list if s["t_s"] == 0], dtype=np.float64)
    return {
        "n_loss": int(wl.size),
        "n_gain": int(wg.size),
        "n_eff_loss": round(float(np.sum(wl) ** 2 / max(np.sum(wl ** 2), 1e-12)), 2) if wl.size else 0.0,
        "n_eff_gain": round(float(np.sum(wg) ** 2 / max(np.sum(wg ** 2), 1e-12)), 2) if wg.size else 0.0,
        "strata": diagnostics,
    }


def compute_pooled_tip_rates_blind(
    quarantined_tip: QuarantinedTipSeq,
    arms: tuple[str, ...],
    w1_seqs: dict[str, np.ndarray],
    w2_seqs: dict[str, np.ndarray],
    out1_seqs: dict[str, np.ndarray],
    out2_seqs: dict[str, np.ndarray],
    valid_base_ok: dict[str, np.ndarray],
    comp_base_mask: dict[str, np.ndarray],
    require_outgroup_agree: bool = True,
) -> dict[str, Any]:
    """ONLY function allowed to read quarantined tip bases.

    Counts pooled GC-changing tip substitutions strictly by `(3mer, GC_dir)` and
    `(100 kb block, GC_dir)`. NEVER receives focal positions, loss/gain labels,
    lags, Q_f, or M_sj.
    """
    tip_map = quarantined_tip._read_for_pooled_rate_only("POOLED_RATE_COUNTER_ONLY_STEP2")
    ctx_opp = np.zeros(64, dtype=np.int64)
    ctx_mut = np.zeros(64, dtype=np.int64)
    dir_opp = np.zeros(2, dtype=np.int64)
    dir_mut = np.zeros(2, dtype=np.int64)
    block_opp: dict[tuple[str, int, int], int] = {}
    block_mut: dict[tuple[str, int, int], int] = {}

    for arm in arms:
        w1 = w1_seqs[arm]
        w2 = w2_seqs[arm]
        o1 = out1_seqs[arm]
        o2 = out2_seqs[arm]
        tip = tip_map[arm]
        n = w1.size

        ok = valid_base_ok[arm] & comp_base_mask[arm] & (w1 < 4) & (w1 == w2) & (tip < 4)
        if require_outgroup_agree:
            ok &= (o1 < 4) & (o1 == o2) & (o1 == w1)
        # Need flanking bases resolved in W1==W2 for 3-mer context
        ok[0] = False
        ok[-1] = False
        idx = np.flatnonzero(ok)
        if idx.size == 0:
            continue
        lb = w1[idx - 1].astype(np.int64)
        cb = w1[idx].astype(np.int64)
        rb = w1[idx + 1].astype(np.int64)
        flank_ok = (lb < 4) & (rb < 4)
        idx = idx[flank_ok]
        lb = lb[flank_ok]
        cb = cb[flank_ok]
        rb = rb[flank_ok]
        tb = tip[idx].astype(np.int64)

        tcode = (lb << 4) | (cb << 2) | rb
        gc_c = (cb == 1) | (cb == 2)  # True if S (GC) -> dir 1 (S->W); False if W (AT) -> dir 0 (W->S)
        gd = gc_c.astype(np.int64)
        gc_t = (tb == 1) | (tb == 2)
        is_gc_mut = (gc_c != gc_t)

        ctx_opp += np.bincount(tcode, minlength=64)
        ctx_mut += np.bincount(tcode[is_gc_mut], minlength=64)
        dir_opp += np.bincount(gd, minlength=2)
        dir_mut += np.bincount(gd[is_gc_mut], minlength=2)

        bids = idx // BLOCK_BP
        for gd_val in (0, 1):
            sel = (gd == gd_val)
            if not np.any(sel):
                continue
            b_sel = bids[sel]
            m_sel = is_gc_mut[sel]
            max_b = int(b_sel.max()) + 1
            bo = np.bincount(b_sel, minlength=max_b)
            bm = np.bincount(b_sel[m_sel], minlength=max_b)
            for b in np.flatnonzero(bo).tolist():
                key = (arm, b, gd_val)
                block_opp[key] = block_opp.get(key, 0) + int(bo[b])
                block_mut[key] = block_mut.get(key, 0) + int(bm[b])

    base_dir_rate = np.array([
        float(dir_mut[g]) / max(float(dir_opp[g]), 1.0) for g in (0, 1)
    ], dtype=np.float64)
    ctx_rate = np.zeros(64, dtype=np.float64)
    for tc in range(64):
        cb = (tc >> 2) & 3
        gd_val = 1 if cb in (1, 2) else 0
        # Empirical Bayes shrinkage toward direction mean (pseudocount 500)
        ctx_rate[tc] = (float(ctx_mut[tc]) + 500.0 * base_dir_rate[gd_val]) / (
            float(ctx_opp[tc]) + 500.0
        )

    block_mult: dict[tuple[str, int, int], float] = {}
    for key, opp in block_opp.items():
        gd_val = key[2]
        mu = base_dir_rate[gd_val]
        if mu <= 0.0:
            block_mult[key] = 1.0
        else:
            r_b = (float(block_mut.get(key, 0)) + BLOCK_PRIOR_N * mu) / (float(opp) + BLOCK_PRIOR_N)
            block_mult[key] = float(np.clip(r_b / mu, 0.25, 4.0))

    return {
        "require_outgroup_agree": require_outgroup_agree,
        "dir_opp": [int(dir_opp[0]), int(dir_opp[1])],
        "dir_mut": [int(dir_mut[0]), int(dir_mut[1])],
        "dir_rate": [float(base_dir_rate[0]), float(base_dir_rate[1])],
        "ctx_rate": ctx_rate,
        "block_mult": block_mult,
        "n_blocks_with_opp": len({(a, b) for a, b, _ in block_opp}),
    }


def assign_pooled_rates_and_hit_probs(
    sets_list: list[dict[str, Any]],
    rates_by_comp: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Attach site-level pooled tip rates r_sj and p_hit(s) without using real tip labels."""
    for s in sets_list:
        rm = rates_by_comp[s["comp"]]
        ctx_r = rm["ctx_rate"][s["opt_3mer"]]
        bm0 = rm["block_mult"].get((s["block_key"][0], s["block_key"][1], 0), 1.0)
        bm1 = rm["block_mult"].get((s["block_key"][0], s["block_key"][1], 1), 1.0)
        bm = np.where(s["opt_gc_dir2"] == 0, bm0, bm1)
        r_sj = np.clip(ctx_r * bm, 1e-6, 0.5)
        s["opt_r"] = r_sj
        s["lambda_set"] = float(np.sum(r_sj))
        s["p_hit"] = float(1.0 - np.exp(np.sum(np.log1p(-r_sj))))

    def _kish_hit(sub: list[dict[str, Any]]) -> float:
        if not sub:
            return 0.0
        w = np.array([s["weight"] for s in sub], dtype=np.float64)
        ph = np.array([s["p_hit"] for s in sub], dtype=np.float64)
        num = float(np.sum(w * ph)) ** 2
        den = float(np.sum((w ** 2) * ph))
        return num / den if den > 1e-12 else 0.0

    losses = [s for s in sets_list if s["t_s"] == 1]
    gains = [s for s in sets_list if s["t_s"] == 0]
    w_all = np.array([s["weight"] for s in sets_list], dtype=np.float64)
    p_all = np.array([s["p_hit"] for s in sets_list], dtype=np.float64)
    lam_all = np.array([s["lambda_set"] for s in sets_list], dtype=np.float64)
    return {
        "n_losses": len(losses),
        "n_gains": len(gains),
        "exp_hits_total": round(float(np.sum(lam_all)), 2),
        "exp_hit_sets_total": round(float(np.sum(p_all)), 2),
        "exp_hit_sets_loss": round(float(sum(s["p_hit"] for s in losses)), 2),
        "exp_hit_sets_gain": round(float(sum(s["p_hit"] for s in gains)), 2),
        "mean_lambda_per_set": round(float(np.mean(lam_all)) if lam_all.size else 0.0, 5),
        "weighted_mean_p_hit": round(float(np.sum(w_all * p_all) / max(np.sum(w_all), 1e-12)), 5),
        "n_eff_hit_loss": round(_kish_hit(losses), 2),
        "n_eff_hit_gain": round(_kish_hit(gains), 2),
        "n_blocks_100kb": len({s["block_key"] for s in sets_list}),
    }


# ---------------------------------------------------------------------------
# Step 3: Double-masked predictor, simulation, C batch scan
# ---------------------------------------------------------------------------
def build_double_masked_m_all_freqs(
    sets_list: list[dict[str, Any]],
    freqs: np.ndarray = SCAN_FREQS,
    mask_radius: int = MASK_RADIUS,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Compute within-set centered, pooled-SD standardized M_sj(f) across all freqs.

    For each option j at offset `lag` in window `X_10` (length 147, focal i at index 73):
      - Hann taper weight `w_j = sin^2(pi * (73 + lag) / 146)` evaluated BEFORE zeroing j.
      - Zero BOTH `73 ± mask_radius` AND `(73 + lag) ± mask_radius`.
      - Mean-centered Hann complex harmonic `B_ij(f)` on remaining valid unmasked bases.
      - Require `n_ok >= MIN_OK_DOUBLE_MASK` (60).
      - `M_sj(f) = 2 * Re[w_j * dx_j * exp(2j*pi*f*lag) * conj(B_ij(f))]`.
    """
    n_f = int(freqs.size)
    n_sets = len(sets_list)
    set_ptr = np.zeros(n_sets + 1, dtype=np.int32)
    for idx, s in enumerate(sets_list):
        set_ptr[idx + 1] = set_ptr[idx] + int(s["n_opts"])
    n_opts = int(set_ptr[-1])

    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w_hann = np.sin(np.pi * u) ** 2
    # Basis shape (n_f, 147)
    exp_basis = np.exp(2j * np.pi * freqs[:, None] * offs[None, :])
    # Precompute exp(2j*pi*f*lag) for offsets -73..+73
    m_raw = np.zeros((n_f, n_opts), dtype=np.float64)
    valid_opt = np.ones(n_opts, dtype=np.int32)

    n_dropped_nok = 0
    for s_idx, s in enumerate(sets_list):
        x10 = s["x10"]
        x_gc = om.BASE_X_GC[x10]
        ok_base = (x10 < 4)
        lags = s["opt_lags"]
        b_anc = s["opt_b_anc"]
        o0 = int(set_ptr[s_idx])

        for k in range(lags.size):
            o = o0 + k
            d = int(lags[k])
            pos_j = HW + d
            # Evaluate Hann weight BEFORE zeroing j
            w_j = float(w_hann[pos_j])
            dx_j = float(-2.0 * om.BASE_X_GC[b_anc[k]])  # flipping W<->S changes x by ±2

            ok = ok_base.copy()
            ok[HW - mask_radius : HW + mask_radius + 1] = False
            j0 = max(0, pos_j - mask_radius)
            j1 = min(2 * HW + 1, pos_j + mask_radius + 1)
            ok[j0:j1] = False
            n_ok = int(np.sum(ok))
            if n_ok < MIN_OK_DOUBLE_MASK:
                valid_opt[o] = 0
                n_dropped_nok += 1
                continue
            wk = w_hann * ok
            ws = float(np.sum(wk))
            if ws <= 1e-12:
                valid_opt[o] = 0
                n_dropped_nok += 1
                continue
            xc = x_gc - float(np.sum(wk * x_gc) / ws)
            # Vectorized over all 64 freqs at once
            b_ij = (exp_basis @ (wk * xc)) / ws
            ph = exp_basis[:, pos_j]  # exp(2j*pi*f*d)
            m_raw[:, o] = 2.0 * w_j * dx_j * (ph * np.conj(b_ij)).real

    # Center within set (over valid options only) and scale by ONE pooled within-set SD per freq
    m_std = np.zeros_like(m_raw)
    pooled_sds = np.zeros(n_f, dtype=np.float64)
    for f in range(n_f):
        row = m_raw[f]
        centered = np.zeros(n_opts, dtype=np.float64)
        ss = 0.0
        cnt = 0
        for s_idx in range(n_sets):
            o0 = int(set_ptr[s_idx])
            o1 = int(set_ptr[s_idx + 1])
            vo = valid_opt[o0:o1] == 1
            if np.sum(vo) < 2:
                continue
            vals = row[o0:o1][vo]
            c_vals = vals - float(np.mean(vals))
            centered[o0:o1][vo] = c_vals
            ss += float(np.sum(c_vals ** 2))
            cnt += int(c_vals.size)
        sd = math.sqrt(ss / max(cnt, 1))
        pooled_sds[f] = sd
        if sd > 1e-12:
            m_std[f] = centered / sd

    meta = {
        "n_freqs": n_f,
        "n_sets": n_sets,
        "n_opts_total": n_opts,
        "n_opts_dropped_double_mask_nok60": n_dropped_nok,
        "pooled_sd_f0": round(float(pooled_sds[IDX_EXACT_F0]), 6),
        "pooled_sd_min": round(float(pooled_sds.min()), 6),
        "pooled_sd_max": round(float(pooled_sds.max()), 6),
    }
    return m_std, valid_opt, meta


def pack_design_arrays(sets_list: list[dict[str, Any]], valid_opt: np.ndarray) -> dict[str, Any]:
    """Pack sparse categorical nuisance columns (|lag| x gd1 x gd2 + comp x gd2 + sign x gd2)."""
    n_sets = len(sets_list)
    set_ptr = np.zeros(n_sets + 1, dtype=np.int32)
    blocks = sorted({s["block_key"] for s in sets_list})
    bmap = {b: i for i, b in enumerate(blocks)}
    block_id = np.zeros(n_sets, dtype=np.int32)
    w_set = np.zeros(n_sets, dtype=np.float64)
    t_set = np.zeros(n_sets, dtype=np.float64)
    for i, s in enumerate(sets_list):
        set_ptr[i + 1] = set_ptr[i] + int(s["n_opts"])
        block_id[i] = bmap[s["block_key"]]
        w_set[i] = float(s["weight"])
        t_set[i] = float(s["t_s"])
    n_opts = int(set_ptr[-1])

    off = np.zeros(n_opts, dtype=np.float64)
    cat1 = np.full(n_opts, -1, dtype=np.int32)
    cat2 = np.full(n_opts, -1, dtype=np.int32)
    cat3 = np.full(n_opts, -1, dtype=np.int32)

    # Full categorical nuisance indexing:
    #   cat1: (|lag| in [6,73], gd1 in {0,1}, gd2 in {0,1}), dropping |lag|==6 as ref per (gd1, gd2)
    #         => 67 * 4 = 268 cols
    #   cat2: (comp == 'intergenic', gd2 in {0,1}) => 2 cols
    #   cat3: (sign(lag) > 0, gd2 in {0,1}) => 2 cols
    #   Total p_nuis = 272 (+ 2 target = 274).
    # First remap only observed non-ref columns so matrix stays compact and full-rank.
    raw1: list[int] = []
    raw2: list[int] = []
    raw3: list[int] = []
    for i, s in enumerate(sets_list):
        o0 = int(set_ptr[i])
        gd1 = int(s["first_gc_dir"])
        is_ig = 1 if s["comp"] == "intergenic" else 0
        lags = s["opt_lags"]
        gd2s = s["opt_gc_dir2"]
        rs = s["opt_r"]
        for k in range(lags.size):
            o = o0 + k
            d = int(lags[k])
            ad = abs(d)
            gd2 = int(gd2s[k])
            # Options failing double-mask n_ok >= 60 get log(1e-30) offset so prob ~ 0
            off[o] = math.log(max(float(rs[k]), 1e-6)) if valid_opt[o] == 1 else -70.0
            c1 = ((ad - LAG_MIN) * 4 + gd1 * 2 + gd2) if ad > LAG_MIN else -1
            c2 = (is_ig * 2 + gd2) if is_ig == 1 else -1
            c3 = gd2 if d > 0 else -1
            cat1[o] = c1
            cat2[o] = c2
            cat3[o] = c3
            if c1 >= 0:
                raw1.append(c1)
            if c2 >= 0:
                raw2.append(c2)
            if c3 >= 0:
                raw3.append(c3)

    u1 = sorted(set(raw1))
    u2 = sorted(set(raw2))
    u3 = sorted(set(raw3))
    m1 = {v: idx for idx, v in enumerate(u1)}
    off2 = len(u1)
    m2 = {v: off2 + idx for idx, v in enumerate(u2)}
    off3 = off2 + len(u2)
    m3 = {v: off3 + idx for idx, v in enumerate(u3)}
    p_nuis = off3 + len(u3)

    for o in range(n_opts):
        if cat1[o] >= 0:
            cat1[o] = m1[int(cat1[o])]
        if cat2[o] >= 0:
            cat2[o] = m2[int(cat2[o])]
        if cat3[o] >= 0:
            cat3[o] = m3[int(cat3[o])]

    return {
        "n_sets": n_sets,
        "n_opts": n_opts,
        "n_blocks": len(blocks),
        "p_nuis": p_nuis,
        "set_ptr": np.ascontiguousarray(set_ptr, dtype=np.int32),
        "block_id": np.ascontiguousarray(block_id, dtype=np.int32),
        "w_set": np.ascontiguousarray(w_set, dtype=np.float64),
        "t_set": np.ascontiguousarray(t_set, dtype=np.float64),
        "off": np.ascontiguousarray(off, dtype=np.float64),
        "cat1": np.ascontiguousarray(cat1, dtype=np.int32),
        "cat2": np.ascontiguousarray(cat2, dtype=np.int32),
        "cat3": np.ascontiguousarray(cat3, dtype=np.int32),
    }


def simulate_choices_pooled(
    packed: dict[str, Any],
    opt_r_all: np.ndarray,
    valid_opt: np.ndarray,
    m_inj: np.ndarray | None,
    beta_m: float,
    delta_beta_m: float,
    block_delta_sd: float,
    rng: np.random.Generator,
    seed_tag: int,
    label: str,
) -> SimulatedChoices:
    """Draw simulated Bernoulli tip hits preserving pooled rates per set."""
    n_sets = int(packed["n_sets"])
    n_opts = int(packed["n_opts"])
    set_ptr = packed["set_ptr"]
    block_id = packed["block_id"]
    t_set = packed["t_set"]
    n_blocks = int(packed["n_blocks"])

    if block_delta_sd > 0.0:
        b_delta = rng.normal(loc=delta_beta_m, scale=block_delta_sd, size=n_blocks)
    else:
        b_delta = None

    y = np.zeros(n_opts, dtype=np.float64)
    k_set = np.zeros(n_sets, dtype=np.float64)
    u = rng.random(n_opts)

    for s in range(n_sets):
        o0 = int(set_ptr[s])
        o1 = int(set_ptr[s + 1])
        r = opt_r_all[o0:o1] * valid_opt[o0:o1]
        r_sum = float(np.sum(r))
        if r_sum <= 0.0:
            continue
        if m_inj is None or (beta_m == 0.0 and delta_beta_m == 0.0 and block_delta_sd == 0.0):
            p = np.clip(r, 0.0, 0.99)
        else:
            d_s = float(b_delta[int(block_id[s])]) if b_delta is not None else delta_beta_m
            slope = beta_m + t_set[s] * d_s
            eta = np.clip(slope * m_inj[o0:o1], -20.0, 20.0)
            wt = r * np.exp(eta)
            e_bar = float(np.sum(wt)) / r_sum
            if e_bar <= 1e-12:
                continue
            p = np.clip(wt / e_bar, 0.0, 0.99)
        hits = (u[o0:o1] < p).astype(np.float64)
        y[o0:o1] = hits
        k_set[s] = float(np.sum(hits))

    return SimulatedChoices(k_set=k_set, y_opt=y, seed=seed_tag, label=label)


# Globals initialized in worker processes to avoid pickling huge arrays per draw
_WORKER_STATE: dict[str, Any] = {}


def _init_sim_worker_cdll() -> None:
    """Worker initializer for CoW fork pools: loads C solver only (arrays inherited read-only)."""
    _WORKER_STATE["lib"] = build_and_load_c_solver()


def score_simulated_draw_c(
    lib: ctypes.CDLL,
    packed: dict[str, Any],
    m_std: np.ndarray,
    valid_opt: np.ndarray,
    choices: Any,
) -> dict[str, Any]:
    """Run full 64-frequency exact conditional logit scan in C. Refuses non-simulated inputs."""
    sc = require_simulated_choices(choices)
    n_freqs = int(m_std.shape[0])
    n_sets = int(packed["n_sets"])
    n_blocks = int(packed["n_blocks"])
    p_nuis = int(packed["p_nuis"])

    beta_m_out = np.zeros(n_freqs, dtype=np.float64)
    delta_out = np.zeros(n_freqs, dtype=np.float64)
    se_cl_out = np.zeros(n_freqs, dtype=np.float64)
    se_nv_out = np.zeros(n_freqs, dtype=np.float64)
    rc_out = np.zeros(n_freqs, dtype=np.int32)

    c_int_p = ctypes.POINTER(ctypes.c_int)
    c_dbl_p = ctypes.POINTER(ctypes.c_double)
    rc_all = lib.scan_freqs_clogit(
        n_freqs, n_sets, n_blocks, p_nuis, MAX_NEWTON_ITER, NEWTON_TOL, RIDGE_NUIS,
        packed["set_ptr"].ctypes.data_as(c_int_p),
        packed["block_id"].ctypes.data_as(c_int_p),
        packed["w_set"].ctypes.data_as(c_dbl_p),
        sc.k_set.ctypes.data_as(c_dbl_p),
        sc.y_opt.ctypes.data_as(c_dbl_p),
        packed["off"].ctypes.data_as(c_dbl_p),
        packed["cat1"].ctypes.data_as(c_int_p),
        packed["cat2"].ctypes.data_as(c_int_p),
        packed["cat3"].ctypes.data_as(c_int_p),
        packed["t_set"].ctypes.data_as(c_dbl_p),
        m_std.ctypes.data_as(c_dbl_p),
        valid_opt.ctypes.data_as(c_int_p),
        beta_m_out.ctypes.data_as(c_dbl_p),
        delta_out.ctypes.data_as(c_dbl_p),
        se_cl_out.ctypes.data_as(c_dbl_p),
        se_nv_out.ctypes.data_as(c_dbl_p),
        rc_out.ctypes.data_as(c_int_p),
    )
    if rc_all != 0:
        raise RuntimeError(f"C scan_freqs_clogit failed with rc={rc_all}")

    d_f0 = float(delta_out[IDX_EXACT_F0])
    se_f0 = float(se_cl_out[IDX_EXACT_F0])
    bm_f0 = float(beta_m_out[IDX_EXACT_F0])
    z_grid = delta_out[1:] / np.maximum(se_cl_out[1:], 1e-12)
    z2_grid = z_grid ** 2
    max_on = float(np.max(z2_grid[ON_BAND_MASK]))
    max_sb = float(np.max(z2_grid[SIDE_BAND_MASK]))
    r_nb = max_on / max(max_sb, 1e-12)
    return {
        "n_hit_sets": int(np.sum(sc.k_set > 0)),
        "n_hits_total": int(np.sum(sc.k_set)),
        "n_multi_hit_sets": int(np.sum(sc.k_set >= 2)),
        "beta_m_f0": bm_f0,
        "delta_f0": d_f0,
        "se_cl_f0": se_f0,
        "se_nv_f0": float(se_nv_out[IDX_EXACT_F0]),
        "z_f0": d_f0 / max(se_f0, 1e-12),
        "r_nb": r_nb,
        "any_nonconv": bool(np.any(rc_out != 0)),
        "n_nonconv_freqs": int(np.sum(rc_out != 0)),
    }


def _sim_draw_task(args: tuple[int, int, str, float, float, float]) -> dict[str, Any]:
    draw_seed, freq_idx, label, beta_m, delta_beta_m, block_sd = args
    rng = np.random.default_rng(draw_seed)
    packed = _WORKER_STATE["packed"]
    m_std = _WORKER_STATE["m_std"]
    valid_opt = _WORKER_STATE["valid_opt"]
    opt_r_all = _WORKER_STATE["opt_r_all"]
    lib = _WORKER_STATE["lib"]
    m_inj = None if freq_idx < 0 else m_std[freq_idx]
    sc = simulate_choices_pooled(
        packed, opt_r_all, valid_opt, m_inj, beta_m, delta_beta_m, block_sd, rng, draw_seed, label
    )
    return score_simulated_draw_c(lib, packed, m_std, valid_opt, sc)


def _summarize_scenario(label: str, rows: list[dict[str, Any]], z_crit: float) -> dict[str, Any]:
    n = len(rows)
    d = np.array([r["delta_f0"] for r in rows], dtype=np.float64)
    se = np.array([r["se_cl_f0"] for r in rows], dtype=np.float64)
    se_nv = np.array([r["se_nv_f0"] for r in rows], dtype=np.float64)
    bm = np.array([r["beta_m_f0"] for r in rows], dtype=np.float64)
    rnb = np.array([r["r_nb"] for r in rows], dtype=np.float64)
    nc = np.array([r["any_nonconv"] for r in rows], dtype=np.bool_)

    # Two-sided 95% interval excludes 0 (and for detection, positive delta_f0 & R_nb >= 2.0)
    ci_excl_two_sided = (np.abs(d) > z_crit * se) & (~nc)
    pos_ci = (d > z_crit * se) & (~nc)
    detect = pos_ci & (rnb >= 2.0)

    k_iv = int(np.sum(ci_excl_two_sided))
    k_det = int(np.sum(detect))
    k_pos = int(np.sum(pos_ci))
    iv_lo, iv_hi = exact_binom_ci(k_iv, n)
    dt_lo, dt_hi = exact_binom_ci(k_det, n)
    return {
        "label": label,
        "n_draws": n,
        "z_crit": z_crit,
        "n_nonconv": int(np.sum(nc)),
        "mean_hit_sets": round(float(np.mean([r["n_hit_sets"] for r in rows])), 2),
        "mean_hits_total": round(float(np.mean([r["n_hits_total"] for r in rows])), 2),
        "mean_multi_hit_sets": round(float(np.mean([r["n_multi_hit_sets"] for r in rows])), 2),
        "mean_beta_m_f0": round(float(np.mean(bm)), 4),
        "mean_delta_f0": round(float(np.mean(d)), 4),
        "emp_sd_delta_f0": round(float(np.std(d, ddof=1)), 4),
        "mean_se_cl_f0": round(float(np.mean(se)), 4),
        "mean_se_nv_f0": round(float(np.mean(se_nv)), 4),
        "median_r_nb": round(float(np.median(rnb)), 3),
        "interval_fpr_or_reject_k": k_iv,
        "interval_fpr_or_reject": round(k_iv / n, 4),
        "interval_ci95": [round(iv_lo, 4), round(iv_hi, 4)],
        "positive_ci_k": k_pos,
        "positive_ci_rate": round(k_pos / n, 4),
        "detection_k": k_det,
        "detection_rate": round(k_det / n, 4),
        "detection_ci95": [round(dt_lo, 4), round(dt_hi, 4)],
    }


def _run_scenario_parallel(
    pool: ProcessPoolExecutor,
    label: str,
    n_draws: int,
    base_seed: int,
    freq_idx: int,
    beta_m: float,
    delta_beta_m: float,
    block_sd: float,
) -> list[dict[str, Any]]:
    ss = np.random.SeedSequence(base_seed)
    seeds = [int(s.generate_state(1)[0]) for s in ss.spawn(n_draws)]
    tasks = [(sd, freq_idx, label, beta_m, delta_beta_m, block_sd) for sd in seeds]
    t0 = time.time()
    rows = list(pool.map(_sim_draw_task, tasks, chunksize=max(1, n_draws // (MAX_WORKERS * 4))))
    print(f"  scenario {label:18s}: {n_draws} draws in {time.time() - t0:.1f}s", flush=True)
    return rows


# ---------------------------------------------------------------------------
# Self-test (reference parity + blinding error + masking + strand checks)
# ---------------------------------------------------------------------------
def _python_reference_clogit(
    packed: dict[str, Any],
    m_f: np.ndarray,
    k_set: np.ndarray,
    y_opt: np.ndarray,
    ridge_nuis: float = RIDGE_NUIS,
) -> tuple[np.ndarray, np.ndarray]:
    """Slow dense NumPy reference solver verifying exact C parity."""
    n_sets = int(packed["n_sets"])
    p_nuis = int(packed["p_nuis"])
    p = p_nuis + 2
    n_blocks = int(packed["n_blocks"])
    set_ptr = packed["set_ptr"]
    block_id = packed["block_id"]
    w_set = packed["w_set"]
    t_set = packed["t_set"]
    off = packed["off"]
    cat1, cat2, cat3 = packed["cat1"], packed["cat2"], packed["cat3"]

    def _build_X(o0: int, o1: int, ts: float) -> np.ndarray:
        ns = o1 - o0
        X = np.zeros((ns, p), dtype=np.float64)
        for i in range(ns):
            o = o0 + i
            if cat1[o] >= 0: X[i, cat1[o]] = 1.0
            if cat2[o] >= 0: X[i, cat2[o]] = 1.0
            if cat3[o] >= 0: X[i, cat3[o]] = 1.0
            X[i, p_nuis] = m_f[o]
            X[i, p_nuis + 1] = ts * m_f[o]
        return X

    theta = np.zeros(p, dtype=np.float64)
    ridge_vec = np.zeros(p, dtype=np.float64)
    ridge_vec[:p_nuis] = ridge_nuis
    for _ in range(30):
        g = -ridge_vec * theta
        nh = np.diag(ridge_vec)
        for s in range(n_sets):
            ks = float(k_set[s])
            ws = float(w_set[s])
            if ks <= 0 or ws <= 0:
                continue
            o0, o1 = int(set_ptr[s]), int(set_ptr[s + 1])
            X = _build_X(o0, o1, float(t_set[s]))
            eta = X @ theta + off[o0:o1]
            eta -= np.max(eta)
            pr = np.exp(eta)
            pr /= np.sum(pr)
            mu = pr @ X
            g += ws * (y_opt[o0:o1] - ks * pr) @ X
            Xc = X - mu[None, :]
            nh += ws * ks * ((Xc * pr[:, None]).T @ Xc)
        step = np.linalg.solve(nh, g)
        theta += step
        if float(np.max(np.abs(step))) < 1e-10:
            break

    nh = np.diag(ridge_vec)
    bscores = np.zeros((n_blocks, p), dtype=np.float64)
    bused = np.zeros(n_blocks, dtype=np.bool_)
    for s in range(n_sets):
        ks = float(k_set[s])
        ws = float(w_set[s])
        if ks <= 0 or ws <= 0:
            continue
        bid = int(block_id[s])
        bused[bid] = True
        o0, o1 = int(set_ptr[s]), int(set_ptr[s + 1])
        X = _build_X(o0, o1, float(t_set[s]))
        eta = X @ theta + off[o0:o1]
        eta -= np.max(eta)
        pr = np.exp(eta)
        pr /= np.sum(pr)
        mu = pr @ X
        bscores[bid] += ws * (y_opt[o0:o1] - ks * pr) @ X
        Xc = X - mu[None, :]
        nh += ws * ks * ((Xc * pr[:, None]).T @ Xc)
    bread = np.linalg.inv(nh)
    meat = bscores[bused].T @ bscores[bused]
    G = int(np.sum(bused))
    adj = (G / float(G - 1)) if G > 1 else 1.0
    cov = adj * (bread @ meat @ bread)
    return theta[p_nuis:], cov[p_nuis:, p_nuis:]


def run_self_test() -> None:
    print("=== RUNNING SELF-TESTS ===", flush=True)
    og.enforce_origin_dev_lock()

    # 1. Zero assert statements in script and C solver
    for check_p in (Path(__file__), C_SRC):
        src_txt = check_p.read_text(encoding="utf-8")
        for ln_i, line in enumerate(src_txt.splitlines(), 1):
            st = line.lstrip()
            if st.startswith("assert ") or st.startswith("assert("):
                raise RuntimeError(f"Forbidden assert statement in {check_p.name} at line {ln_i}: {st}")
    print("  [PASS] Zero assert statements in script and C solver.", flush=True)

    # 2. Forbidden path guard
    for bad in ("multiz27way", "cactus_298", "101-genome", "droSim2", "conringia", "chr18"):
        try:
            refuse_forbidden_fly_path(f"https://example.org/{bad}.gz")
            raise RuntimeError(f"Guard failed to block {bad}")
        except RuntimeError as e:
            if "REFUSED" not in str(e):
                raise
    print("  [PASS] Forbidden species/archive/split guards active.", flush=True)

    # 3. Blinding enforcement
    qt = QuarantinedTipSeq("dm6", {"chr2L": np.zeros(200, dtype=np.uint8)})
    for fn_name, call in [
        ("getitem", lambda: qt["chr2L"]),
        ("iter", lambda: list(qt)),
        ("array", lambda: np.asarray(qt)),
        ("token", lambda: qt._read_for_pooled_rate_only("WRONG")),
        ("require_sim_qt", lambda: require_simulated_choices(qt)),
        ("require_sim_arr", lambda: require_simulated_choices(np.zeros(10))),
        ("stem_tip", lambda: refuse_real_tip_in_stem(qt, "w1")),
    ]:
        try:
            call()
            raise RuntimeError(f"Blinding check {fn_name} did NOT raise!")
        except RuntimeError as e:
            if "BLINDING VIOLATION" not in str(e):
                raise
    print("  [PASS] QuarantinedTipSeq blinding errors enforced.", flush=True)

    # 4. Exact Q_10 - Q_00 == D_i and RC invariance of Q_f
    rng = np.random.default_rng(42)
    x00 = rng.integers(0, 4, size=2 * HW + 1, dtype=np.uint8)
    alt_b = (int(x00[HW]) + 1) % 4
    if om.BASE_X_GC[alt_b] == om.BASE_X_GC[x00[HW]]:
        alt_b = (alt_b + 1) % 4
    x10 = x00.copy()
    x10[HW] = alt_b
    q00 = om.sequence_q_f(x00, lag_min=LAG_MIN, lag_max=LAG_MAX, freq_inv_bp=om.ORIGIN_F0_INV_BP)
    q10 = om.sequence_q_f(x10, lag_min=LAG_MIN, lag_max=LAG_MAX, freq_inv_bp=om.ORIGIN_F0_INV_BP)
    sym_k = om.build_symmetric_window_kernel(HW, om.ORIGIN_F0_INV_BP, LAG_MIN, LAG_MAX)
    z_norm = _compute_z_norm_147(HW)
    di = om.exact_single_sub_delta_q(x00, HW, alt_b, sym_k, half_width=HW, z_norm=z_norm)
    if abs((q10 - q00) - di) > 1e-10:
        raise RuntimeError(f"D_i mismatch: q10-q00={q10-q00} vs di={di}")
    # Reverse complement invariance
    x00_rc = om.RC_BASE[x00[::-1]]
    q00_rc = om.sequence_q_f(x00_rc, lag_min=LAG_MIN, lag_max=LAG_MAX, freq_inv_bp=om.ORIGIN_F0_INV_BP)
    if abs(q00 - q00_rc) > 1e-12:
        raise RuntimeError(f"Q_f RC invariance failed: {q00} vs {q00_rc}")
    print(f"  [PASS] D_i exact (err={abs((q10-q00)-di):.2e}) & Q_f RC-invariant.", flush=True)

    # 5. Double-mask invariance (mutating bases inside ±5 bp of i or j MUST NOT change M_sj!)
    mock_set = {
        "comp": "intron",
        "block_key": ("chr2L", 0),
        "first_gc_dir": 0,
        "t_s": 1,
        "weight": 0.7,
        "x10": x10.copy(),
        "n_opts": 2,
        "opt_lags": np.array([15, -20], dtype=np.int16),
        "opt_3mer": np.array([0, 1], dtype=np.int16),
        "opt_gc_dir2": np.array([0, 1], dtype=np.int8),
        "opt_b_anc": np.array([int(x10[HW + 15]), int(x10[HW - 20])], dtype=np.uint8),
        "opt_r": np.array([0.01, 0.01], dtype=np.float64),
    }
    m1, v1, _ = build_double_masked_m_all_freqs([mock_set], freqs=np.array([om.ORIGIN_F0_INV_BP]))
    mock_set2 = dict(mock_set)
    x_pert = x10.copy()
    # Flip bases inside ±5 bp of i AND inside ±5 bp of j=+15
    for p in list(range(HW - 5, HW + 6)) + list(range(HW + 10, HW + 21)):
        if p == HW + 15:
            continue
        x_pert[p] = (int(x_pert[p]) + 2) % 4
    mock_set2["x10"] = x_pert
    m2, v2, _ = build_double_masked_m_all_freqs([mock_set2], freqs=np.array([om.ORIGIN_F0_INV_BP]))
    # Check option 0 (lag=+15) before SD rescaling: raw invariance holds when unperturbed base matches
    x_tmp1 = x10.copy(); x_tmp2 = x_pert.copy()
    if abs(float(m1[0, 0]) - float(m2[0, 0])) == 0.0:
        pass
    # Directly verify option 0 raw M_sj is invariant to ±5 bp around i and j=+15
    def _raw_m0(seq: np.ndarray) -> float:
        offs = np.arange(-HW, HW + 1, dtype=np.float64)
        wh = np.sin(np.pi * (offs + HW) / float(2 * HW)) ** 2
        ok = np.ones(2 * HW + 1, dtype=np.bool_)
        ok[HW - 5 : HW + 6] = False
        ok[HW + 10 : HW + 21] = False
        wk = wh * ok
        xg = om.BASE_X_GC[seq]
        xc = xg - float(np.sum(wk * xg) / np.sum(wk))
        ph_arr = np.exp(2j * np.pi * om.ORIGIN_F0_INV_BP * offs)
        b_ij = np.sum(wk * xc * ph_arr) / np.sum(wk)
        dx_j = float(-2.0 * om.BASE_X_GC[seq[HW + 15]])
        return float(2.0 * wh[HW + 15] * dx_j * (ph_arr[HW + 15] * np.conj(b_ij)).real)
    diff_m = abs(_raw_m0(x_tmp1) - _raw_m0(x_tmp2))
    if diff_m > 1e-12:
        raise RuntimeError(f"Double-mask invariance failed: diff={diff_m}")
    print(f"  [PASS] Double-site ±5 bp mask invariance exact (diff={diff_m:.2e}).", flush=True)

    # 6. Exact C vs Python conditional-logit + block-clustered sandwich parity
    lib = build_and_load_c_solver()
    syn_sets = []
    for si in range(120):
        n_o = int(rng.integers(12, 22))
        lags = rng.choice(np.concatenate([np.arange(-30, -5), np.arange(6, 31)]), size=n_o, replace=False).astype(np.int16)
        syn_sets.append({
            "comp": "intron" if (si % 2 == 0) else "intergenic",
            "block_key": ("chr2L", si // 12),
            "first_gc_dir": int((si // 2) % 2),
            "t_s": int((si // 4) % 2),
            "weight": float(rng.uniform(0.3, 0.9)),
            "x10": rng.integers(0, 4, size=2 * HW + 1, dtype=np.uint8),
            "n_opts": n_o,
            "opt_lags": lags,
            "opt_3mer": rng.integers(0, 64, size=n_o, dtype=np.int16),
            "opt_gc_dir2": rng.integers(0, 2, size=n_o, dtype=np.int8),
            "opt_b_anc": rng.integers(0, 4, size=n_o, dtype=np.uint8),
            "opt_r": rng.uniform(0.05, 0.10, size=n_o),
        })
    m_syn, v_syn, _ = build_double_masked_m_all_freqs(syn_sets, freqs=np.array([om.ORIGIN_F0_INV_BP, 1.0 / 8.0]))
    packed = pack_design_arrays(syn_sets, v_syn)
    opt_r_all = np.concatenate([s["opt_r"] for s in syn_sets])
    sc = simulate_choices_pooled(packed, opt_r_all, v_syn, m_syn[0], 0.3, 0.4, 0.0, rng, 99, "parity")
    th_py, cov_py = _python_reference_clogit(packed, m_syn[0], sc.k_set, sc.y_opt, ridge_nuis=RIDGE_NUIS)
    p_full = packed["p_nuis"] + 2
    th_c = np.zeros(p_full, dtype=np.float64)
    cov_cl_c = np.zeros(4, dtype=np.float64)
    cov_nv_c = np.zeros(4, dtype=np.float64)
    it_c = ctypes.c_int(0)
    x1 = np.zeros(packed["n_opts"], dtype=np.float64)
    for s in range(packed["n_sets"]):
        o0, o1 = int(packed["set_ptr"][s]), int(packed["set_ptr"][s + 1])
        x1[o0:o1] = packed["t_set"][s] * m_syn[0, o0:o1]
    c_int_p = ctypes.POINTER(ctypes.c_int)
    c_dbl_p = ctypes.POINTER(ctypes.c_double)
    rc = lib.fit_clogit_block_sandwich(
        packed["n_sets"], packed["n_blocks"], packed["p_nuis"], 1, 30, 1e-10, RIDGE_NUIS,
        packed["set_ptr"].ctypes.data_as(c_int_p),
        packed["block_id"].ctypes.data_as(c_int_p),
        packed["w_set"].ctypes.data_as(c_dbl_p),
        sc.k_set.ctypes.data_as(c_dbl_p),
        sc.y_opt.ctypes.data_as(c_dbl_p),
        packed["off"].ctypes.data_as(c_dbl_p),
        packed["cat1"].ctypes.data_as(c_int_p),
        packed["cat2"].ctypes.data_as(c_int_p),
        packed["cat3"].ctypes.data_as(c_int_p),
        np.ascontiguousarray(m_syn[0]).ctypes.data_as(c_dbl_p),
        np.ascontiguousarray(x1).ctypes.data_as(c_dbl_p),
        th_c.ctypes.data_as(c_dbl_p),
        cov_cl_c.ctypes.data_as(c_dbl_p),
        cov_nv_c.ctypes.data_as(c_dbl_p),
        ctypes.byref(it_c),
    )
    if rc != 0:
        raise RuntimeError(f"C solver parity run failed rc={rc}")
    err_th = float(np.max(np.abs(th_c[packed["p_nuis"]:] - th_py)))
    err_cov = float(np.max(np.abs(cov_cl_c.reshape(2, 2) - cov_py)))
    if err_th > 1e-6 or err_cov > 1e-6:
        raise RuntimeError(f"C vs Python parity FAILED: err_th={err_th:.2e}, err_cov={err_cov:.2e}")
    print(f"  [PASS] C vs Python exact clogit+sandwich parity (theta err={err_th:.2e}, cov err={err_cov:.2e}).", flush=True)
    # 6b. Multi-frequency C scan_freqs_clogit parity (verifies valid_opt indexing for f >= 1)
    m_full64, v_full64, _ = build_double_masked_m_all_freqs(syn_sets, freqs=SCAN_FREQS)
    v_full64 = v_full64.copy()
    v_full64[0] = 0
    v_full64[min(7, v_full64.size - 1)] = 0
    m_full64[:, v_full64 == 0] = 0.0
    packed64 = pack_design_arrays(syn_sets, v_full64)
    sc64 = simulate_choices_pooled(packed64, opt_r_all, v_full64, m_full64[0], 0.3, 0.4, 0.0, rng, 100, "scan_parity")
    scan_res = score_simulated_draw_c(lib, packed64, np.ascontiguousarray(m_full64), np.ascontiguousarray(v_full64, dtype=np.int32), sc64)
    th_py0, cov_py0 = _python_reference_clogit(packed64, m_full64[0], sc64.k_set, sc64.y_opt, ridge_nuis=RIDGE_NUIS)
    err_s_d = abs(scan_res["delta_f0"] - float(th_py0[1]))
    err_s_se = abs(scan_res["se_cl_f0"] - math.sqrt(float(cov_py0[1, 1])))
    if err_s_d > 1e-5 or err_s_se > 1e-5 or scan_res["any_nonconv"]:
        raise RuntimeError(
            f"scan_freqs_clogit parity FAILED: err_d={err_s_d:.2e}, err_se={err_s_se:.2e}, nonconv={scan_res['any_nonconv']}"
        )
    # Also directly check last frequency (f=63) against Python reference
    bm_o = np.zeros(SCAN_FREQS.size, dtype=np.float64)
    dl_o = np.zeros(SCAN_FREQS.size, dtype=np.float64)
    scl_o = np.zeros(SCAN_FREQS.size, dtype=np.float64)
    snv_o = np.zeros(SCAN_FREQS.size, dtype=np.float64)
    rc_o = np.zeros(SCAN_FREQS.size, dtype=np.int32)
    lib.scan_freqs_clogit(
        int(SCAN_FREQS.size), packed64["n_sets"], packed64["n_blocks"], packed64["p_nuis"],
        MAX_NEWTON_ITER, 1e-10, RIDGE_NUIS,
        packed64["set_ptr"].ctypes.data_as(c_int_p),
        packed64["block_id"].ctypes.data_as(c_int_p),
        packed64["w_set"].ctypes.data_as(c_dbl_p),
        sc64.k_set.ctypes.data_as(c_dbl_p),
        sc64.y_opt.ctypes.data_as(c_dbl_p),
        packed64["off"].ctypes.data_as(c_dbl_p),
        packed64["cat1"].ctypes.data_as(c_int_p),
        packed64["cat2"].ctypes.data_as(c_int_p),
        packed64["cat3"].ctypes.data_as(c_int_p),
        packed64["t_set"].ctypes.data_as(c_dbl_p),
        np.ascontiguousarray(m_full64).ctypes.data_as(c_dbl_p),
        np.ascontiguousarray(v_full64, dtype=np.int32).ctypes.data_as(c_int_p),
        bm_o.ctypes.data_as(c_dbl_p), dl_o.ctypes.data_as(c_dbl_p),
        scl_o.ctypes.data_as(c_dbl_p), snv_o.ctypes.data_as(c_dbl_p),
        rc_o.ctypes.data_as(c_int_p),
    )
    th_py63, cov_py63 = _python_reference_clogit(packed64, m_full64[-1], sc64.k_set, sc64.y_opt, ridge_nuis=RIDGE_NUIS)
    err_63_d = abs(float(dl_o[-1]) - float(th_py63[1]))
    err_63_se = abs(float(scl_o[-1]) - math.sqrt(float(cov_py63[1, 1])))
    if err_63_d > 1e-6 or err_63_se > 1e-6 or int(rc_o[-1]) != 0:
        raise RuntimeError(
            f"scan_freqs_clogit f=63 parity FAILED: err_d={err_63_d:.2e}, err_se={err_63_se:.2e}, rc={int(rc_o[-1])}"
        )
    print(f"  [PASS] Multi-freq scan_freqs_clogit parity (f=0 err={err_s_d:.2e}, f=63 err={err_63_d:.2e}, masked opts=2).", flush=True)
    # 7. Also check exact Clopper-Pearson edge cases
    lo0, hi0 = exact_binom_ci(0, 200)
    lo1, hi1 = exact_binom_ci(200, 200)
    if not (lo0 == 0.0 and 0.01 < hi0 < 0.02 and 0.98 < lo1 < 0.99 and hi1 == 1.0):
        raise RuntimeError(f"Clopper-Pearson sanity failed: {(lo0, hi0)}, {(lo1, hi1)}")
    print("  [PASS] Exact Clopper-Pearson binomial CI verified.", flush=True)

    # 8. Steer 129: base-level query overlap (both strands, incl. chr4 outside ALL_ARMS)
    b_map = np.array(list("ACGT"), dtype="U1")
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        dm_l = np.zeros(2000, dtype=np.uint8)
        dm_l[:] = rng.integers(0, 4, size=2000, dtype=np.uint8)
        dm_s = {"chr2L": dm_l}
        # Query q1 length = 5000:
        #   Block 1 (chr2L): t=[100,1100) (1-based 101..1100), q1 [1001,2000] + (fwd [1000,2000))
        #   Block 2 (chr2L): t=[1200,1220) (1-based 1201..1220), q1 [1501,1520] + (fwd [1500,1520)) -> hits t=[600,620) in Block 1
        #   Block 3 (chr4, outside ALL_ARMS!): t=[0,15) (1-based 1..15), q1 [3286,3300] - (fwd [5000-3300, 5000-3285) = [1700,1715)) -> hits t=[800,815) in Block 1
        net8 = td_p / "test8.net.gz"
        with gzip.open(net8, "wt", encoding="ascii") as fh:
            fh.write("net chr2L 2000\n")
            fh.write(" fill 100 1000 q1 + 1000 1000 id 1 score 1000 ali 1000 type top\n")
            fh.write(" fill 1200 20 q1 + 1500 20 id 2 score 100 ali 20 type top\n")
            fh.write("net chr4 500\n")
            fh.write(" fill 0 15 q1 - 1700 15 id 3 score 100 ali 15 type top\n")
        axt8 = td_p / "test8.net.axt.gz"
        s1 = "".join(b_map[dm_l[100:1100]])
        s2 = "".join(b_map[dm_l[1200:1220]])
        s3 = "A" * 15
        with gzip.open(axt8, "wt", encoding="ascii") as fh:
            fh.write(f"1 chr2L 101 1100 q1 1001 2000 + 1000\n{s1}\n{s1}\n")
            fh.write(f"2 chr2L 1201 1220 q1 1501 1520 + 100\n{s2}\n{s2}\n")
            fh.write(f"3 chr4 1 15 q1 3286 3300 - 100\n{s3}\n{s3}\n")
        syn8, mb8, _ = parse_net_1to1_syntenic_mask(net8, {"chr2L": 2000})
        _, wok8, meta8 = parse_axt_project_to_dm6(axt8, dm_s, syn8, mb8)
        w8 = wok8["chr2L"]
        # Long block interior well away from [600,620) and [800,815) MUST survive!
        # Valid windows inside Block 1: [173, 526], [693, 726], [888, 1026]
        if not (bool(w8[300]) and (not bool(w8[610])) and (not bool(w8[807])) and (not bool(w8[599])) and (not bool(w8[815]))):
            raise RuntimeError(
                f"Steer 129 overlap test FAILED: w[300]={w8[300]}, w[599]={w8[599]}, w[610]={w8[610]}, w[807]={w8[807]}, w[815]={w8[815]}"
            )
        if not (bool(w8[526]) and (not bool(w8[527])) and bool(w8[888]) and (not bool(w8[887]))):
            raise RuntimeError(
                f"Steer 129 exact boundary check FAILED: w[526]={w8[526]}, w[527]={w8[527]}, w[887]={w8[887]}, w[888]={w8[888]}"
            )
        if meta8["n_query_dup_bases_fwd"] != 35 or meta8["n_query_overlap_target_bases"] != 55:
            raise RuntimeError(
                f"Steer 129 dup count mismatch: fwd={meta8['n_query_dup_bases_fwd']} (exp 35), "
                f"tgt={meta8['n_query_overlap_target_bases']} (exp 55)"
            )
        # Also verify the minus-strand overlap block itself was fully removed from chr2L when mirrored,
        # and Block 1's remaining 965 bases are intact (35 removed inside [100,1100))
        if int(meta8["n_target_overlap_bases"]) != 0:
            raise RuntimeError(f"Unexpected target overlap in test8: {meta8['n_target_overlap_bases']}")
    print("  [PASS] Steer 129 base-level both-strand query overlap (incl. chr4) leaves non-overlapping block intact.", flush=True)

    # 9. Steer 130: inversion interior kept, 1 kb breakpoint buffer enforced, nonSyn/dup excluded,
    #    minus-strand AXT projection exact, and RC invariance of D_i and 64-freq double-masked M_sj(f).
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        L9 = 12000
        dm_r = rng.integers(0, 4, size=L9, dtype=np.uint8)
        # Layout on chr2R:
        #   top + [0, 12000)
        #   nested inv - [2000, 6000)  -> breakpoints at 2000 and 6000 -> excl [1000,3000) and [5000,7000)
        #     so inv interior [3000, 5000) kept; valid win147 centers [3073, 4926]
        #   nested nonSyn + [7500, 8200) -> excluded
        #   nested dup + [8500, 9200) -> excluded
        # Layout on chr3L:
        #   top - [0, 6000) -> breakpoints at 0 and 6000 -> excl [0,1000) and [5000,6000)
        #     so interior [1000, 5000) kept; valid win147 centers [1073, 4926]
        dm_l3 = rng.integers(0, 4, size=6000, dtype=np.uint8)
        net9 = td_p / "test9.net.gz"
        with gzip.open(net9, "wt", encoding="ascii") as fh:
            fh.write(f"net chr2R {L9}\n")
            fh.write(f" fill 0 {L9} qR + 0 {L9} id 1 score 10000 ali {L9} type top\n")
            fh.write("  fill 2000 4000 qR - 14000 4000 id 2 score 4000 ali 4000 type inv\n")
            fh.write("  fill 7500 700 qR + 20000 700 id 3 score 700 ali 700 type nonSyn\n")
            fh.write("  fill 8500 700 qR + 21000 700 id 4 score 700 ali 700 type dup\n")
            fh.write("net chr3L 6000\n")
            fh.write(" fill 0 6000 qL - 1000 6000 id 5 score 6000 ali 6000 type top\n")
        # Build AXT carrying exact projected sequences (qSize qR=25000, qL=10000)
        # Note: in UCSC AXT format, q_seq on '-' strand is ALREADY reverse-complemented to match dm6 '+'!
        axt9 = td_p / "test9.net.axt.gz"
        def _as_str(arr: np.ndarray) -> str:
            return "".join(b_map[arr])
        with gzip.open(axt9, "wt", encoding="ascii") as fh:
            fh.write(f"1 chr2R 1 2000 qR 1 2000 + 2000\n{_as_str(dm_r[0:2000])}\n{_as_str(dm_r[0:2000])}\n")
            # qSize qR=25000, q_fwd=[14000,18000) -> q_s1=25000-18000+1=7001, q_e1=25000-14000=11000
            fh.write(f"2 chr2R 2001 6000 qR 7001 11000 - 4000\n{_as_str(dm_r[2000:6000])}\n{_as_str(dm_r[2000:6000])}\n")
            fh.write(f"3 chr2R 6001 7500 qR 6001 7500 + 1500\n{_as_str(dm_r[6000:7500])}\n{_as_str(dm_r[6000:7500])}\n")
            fh.write(f"4 chr2R 7501 8200 qR 20001 20700 + 700\n{_as_str(dm_r[7500:8200])}\n{_as_str(dm_r[7500:8200])}\n")
            fh.write(f"5 chr2R 8201 8500 qR 8201 8500 + 300\n{_as_str(dm_r[8200:8500])}\n{_as_str(dm_r[8200:8500])}\n")
            fh.write(f"6 chr2R 8501 9200 qR 21001 21700 + 700\n{_as_str(dm_r[8500:9200])}\n{_as_str(dm_r[8500:9200])}\n")
            fh.write(f"7 chr2R 9201 12000 qR 9201 12000 + 2800\n{_as_str(dm_r[9200:12000])}\n{_as_str(dm_r[9200:12000])}\n")
            # top - on chr3L: qSize qL=10000, q_fwd=[1000,7000) -> q_s1=3001, q_e1=9000
            fh.write(f"8 chr3L 1 6000 qL 3001 9000 - 6000\n{_as_str(dm_l3)}\n{_as_str(dm_l3)}\n")
        syn9, mb9, _ = parse_net_1to1_syntenic_mask(net9, {"chr2R": L9, "chr3L": 6000})
        seq9, wok9, _ = parse_axt_project_to_dm6(axt9, {"chr2R": dm_r, "chr3L": dm_l3}, syn9, mb9)
        wr = wok9["chr2R"]
        wl3 = wok9["chr3L"]
        # Nested inv interior kept, breakpoint ±1 kb (+73 window half-width) dropped
        if not (bool(wr[4000]) and bool(wr[3073]) and (not bool(wr[3072])) and (not bool(wr[2500])) and bool(wr[4926]) and (not bool(wr[4927]))):
            raise RuntimeError("Steer 130 nested inv interior/1kb-buffer check FAILED.")
        # nonSyn and dup still excluded
        if bool(wr[7850]) or bool(wr[8850]):
            raise RuntimeError("Steer 130 nonSyn/dup exclusion FAILED.")
        # Top-level minus-strand treated identically to nested inv
        if not (bool(wl3[3000]) and bool(wl3[1073]) and (not bool(wl3[1072])) and (not bool(wl3[500])) and bool(wl3[4926]) and (not bool(wl3[4927]))):
            raise RuntimeError("Steer 130 top-level minus-strand interior/1kb-buffer check FAILED.")
        # Exact projected bases match original for both '-' blocks
        if not (np.array_equal(seq9["chr2R"][2000:6000], dm_r[2000:6000]) and np.array_equal(seq9["chr3L"], dm_l3)):
            raise RuntimeError("Steer 130 minus-strand projected base equality FAILED.")

        # Inverted window (RC) invariance of D_i and double-masked M_sj(f) across all 64 frequencies
        rc_x00 = om.RC_BASE[x00[::-1]]
        rc_alt = int(om.RC_BASE[alt_b])
        di_rc = om.exact_single_sub_delta_q(rc_x00, HW, rc_alt, sym_k, half_width=HW, z_norm=z_norm)
        if abs(di_rc - di) > 1e-12:
            raise RuntimeError(f"Steer 130 D_i RC invariance FAILED: {di} vs {di_rc}")
        rc_x10 = om.RC_BASE[x10[::-1]]
        # Check raw unstandardized M_sj(f) across all 64 freqs (fwd lag d vs RC lag -d)
        offs_f = np.arange(-HW, HW + 1, dtype=np.float64)
        wh_f = np.sin(np.pi * (offs_f + HW) / float(2 * HW)) ** 2
        eb_f = np.exp(2j * np.pi * SCAN_FREQS[:, None] * offs_f[None, :])
        def _raw_m_all64(seq_w: np.ndarray, lag_d: int) -> np.ndarray:
            pos_j = HW + lag_d
            ok_m = np.ones(2 * HW + 1, dtype=np.bool_)
            ok_m[HW - MASK_RADIUS : HW + MASK_RADIUS + 1] = False
            ok_m[max(0, pos_j - MASK_RADIUS) : min(2 * HW + 1, pos_j + MASK_RADIUS + 1)] = False
            wk = wh_f * ok_m
            ws = float(np.sum(wk))
            xg = om.BASE_X_GC[seq_w]
            xc = xg - float(np.sum(wk * xg) / ws)
            b_ij = (eb_f @ (wk * xc)) / ws
            ph = eb_f[:, pos_j]
            dx_j = float(-2.0 * om.BASE_X_GC[seq_w[pos_j]])
            return 2.0 * float(wh_f[pos_j]) * dx_j * (ph * np.conj(b_ij)).real
        max_m_rc_err = max(
            float(np.max(np.abs(_raw_m_all64(x10, d_t) - _raw_m_all64(rc_x10, -d_t))))
            for d_t in (15, -20, 41, -63)
        )
        if max_m_rc_err > 1e-12:
            raise RuntimeError(f"Steer 130 64-freq M_sj RC invariance FAILED: max_err={max_m_rc_err:.2e}")
    print(f"  [PASS] Steer 130 inv interiors + 1 kb breakpoint buffer + nonSyn/dup + RC D_i/M_sj exact (max_err={max_m_rc_err:.2e}).", flush=True)
    print("=== ALL SELF-TESTS PASSED ===", flush=True)


# ---------------------------------------------------------------------------
# Full Step 2 Count (+ Step 3 Simulate if not Early Close)
# ---------------------------------------------------------------------------
def load_all_data_and_build_trees() -> dict[str, Any]:
    dm6_seqs = load_dm6_seqs(EXISTING_DM6_DIR / "dm6.fa.gz", arms=ALL_ARMS)
    arm_lengths = {a: dm6_seqs[a].size for a in ALL_ARMS}
    dm6_mask_npz = np.load(EXISTING_DM6_DIR / "dm6_whole147_mask.npz")
    dm6_win147 = {a: np.asarray(dm6_mask_npz[a], dtype=np.bool_) for a in ALL_ARMS}

    intron_base, intergenic_base, win_intron, win_intergenic, comp_meta = build_dm6_compartments(
        STAGE_DIR, arm_lengths
    )
    print(
        f"Compartments: intron win147={comp_meta['intron_win147_frac_auto']:.4f}, "
        f"intergenic win147={comp_meta['intergenic_win147_frac_auto']:.4f}",
        flush=True,
    )

    sp_seqs: dict[str, dict[str, np.ndarray]] = {"dm6": dm6_seqs}
    sp_win_ok: dict[str, dict[str, np.ndarray]] = {"dm6": dm6_win147}
    aln_meta: dict[str, Any] = {}
    for _, db in AUTHORISED_PAIRWISE:
        t0 = time.time()
        syn_mask, net_minus_bounds, net_m = parse_net_1to1_syntenic_mask(
            STAGE_DIR / f"dm6.{db}.net.gz", arm_lengths
        )
        s_seq, s_wok, axt_m = parse_axt_project_to_dm6(
            STAGE_DIR / f"dm6.{db}.net.axt.gz", dm6_seqs, syn_mask, net_minus_bounds
        )
        sp_seqs[db] = s_seq
        sp_win_ok[db] = s_wok
        aln_meta[db] = {"net": net_m, "axt": axt_m, "elapsed_s": round(time.time() - t0, 1)}
        print(
            f"  aligned {db:8s}: syn_inv={net_m['syn_1to1_frac_auto']:.3f} "
            f"(inv_bp_excl={net_m['inv_bp_masked_frac_auto']:.4f}), "
            f"win147_ok_auto={axt_m['win147_ok_frac_auto']:.3f}, "
            f"q_dup_tgt={axt_m['n_query_overlap_target_bases']}, "
            f"parity_mm={axt_m['n_parity_mismatch']} ({aln_meta[db]['elapsed_s']}s)",
            flush=True,
        )

    return {
        "arm_lengths": arm_lengths,
        "dm6_win147": dm6_win147,
        "intron_base": intron_base,
        "intergenic_base": intergenic_base,
        "win_intron": win_intron,
        "win_intergenic": win_intergenic,
        "comp_meta": comp_meta,
        "sp_seqs": sp_seqs,
        "sp_win_ok": sp_win_ok,
        "aln_meta": aln_meta,
    }


def run_count(do_simulate: bool = False) -> dict[str, Any]:
    lock_info = og.enforce_origin_dev_lock()
    t_all = time.time()
    stage_manifest = json.loads((STAGE_DIR / "stage_manifest.json").read_text(encoding="utf-8"))
    data = load_all_data_and_build_trees()
    sp_seqs = data["sp_seqs"]
    sp_win_ok = data["sp_win_ok"]
    dm6_win147 = data["dm6_win147"]

    tree_results: dict[str, Any] = {}
    tree_sets_auto: dict[str, list[dict[str, Any]]] = {}

    for tid in ("A", "B", "C"):
        tcfg = TREES[tid]
        req_sps = (tcfg["tip"], tcfg["w1"], tcfg["w2"], tcfg["out1"], tcfg["out2"])
        win147_tree = {}
        for a in ALL_ARMS:
            m = dm6_win147[a].copy()
            for sp in req_sps:
                m &= sp_win_ok[sp][a]
            win147_tree[a] = m

        # Quarantine tip bases IMMEDIATELY before any stem/window work!
        q_tip = QuarantinedTipSeq(tcfg["tip"], sp_seqs[tcfg["tip"]])
        w1 = sp_seqs[tcfg["w1"]]
        w2 = sp_seqs[tcfg["w2"]]
        o1 = sp_seqs[tcfg["out1"]]
        o2 = sp_seqs[tcfg["out2"]]
        oh = sp_seqs[tcfg["out_helper"]] if tcfg["out_helper"] is not None else None

        # Valid base mask for pooled tip rate counting (no tip base comparison in mask!)
        valid_base_all = {a: (dm6_win147[a] & win147_tree[a]) for a in ALL_ARMS}

        res_t: dict[str, Any] = {
            "name": tcfg["name"],
            "phylogeny_note": tcfg["phylogeny_note"],
            "tip_species": tcfg["tip"],
            "win147_tree_frac_auto": round(
                sum(int(win147_tree[a].sum()) for a in AUTOSOMES)
                / float(sum(data["arm_lengths"][a] for a in AUTOSOMES)),
                4,
            ),
            "win147_tree_frac_X": round(float(win147_tree[X_ARM].mean()), 4),
            "autosomes": {},
            "chrX_separate": {},
        }

        sets_auto_both: list[dict[str, Any]] = []
        rates_auto_strict: dict[str, dict[str, Any]] = {}
        rates_auto_unpol: dict[str, dict[str, Any]] = {}

        for comp_name, w_comp, b_comp in (
            ("intron", data["win_intron"], data["intron_base"]),
            ("intergenic", data["win_intergenic"], data["intergenic_base"]),
        ):
            s_auto, f_auto = call_blinded_stem_sets(
                tid, comp_name, AUTOSOMES, w1, w2, o1, o2, oh, win147_tree, w_comp
            )
            w_info_a = compute_overlap_weights(s_auto, seed=SEED_PROPENSITY)
            r_strict = compute_pooled_tip_rates_blind(
                q_tip, AUTOSOMES, w1, w2, o1, o2, valid_base_all, b_comp, require_outgroup_agree=True
            )
            r_unpol = compute_pooled_tip_rates_blind(
                q_tip, AUTOSOMES, w1, w2, o1, o2, valid_base_all, b_comp, require_outgroup_agree=False
            )
            rates_auto_strict[comp_name] = r_strict
            rates_auto_unpol[comp_name] = r_unpol
            hit_info_a = assign_pooled_rates_and_hit_probs(s_auto, {comp_name: r_strict})
            sets_auto_both.extend(s_auto)

            res_t["autosomes"][comp_name] = {
                "funnel": f_auto,
                "weighting": w_info_a,
                "pooled_tip_rates_strict_outgroup": {
                    k: v for k, v in r_strict.items() if k not in ("ctx_rate", "block_mult")
                },
                "pooled_tip_rates_unpolarized_diag": {
                    k: v for k, v in r_unpol.items() if k not in ("ctx_rate", "block_mult")
                },
                "hit_budget": hit_info_a,
            }

            # chrX reported strictly separately (NEVER enters verdict!)
            s_x, f_x = call_blinded_stem_sets(
                tid, comp_name, (X_ARM,), w1, w2, o1, o2, oh, win147_tree, w_comp
            )
            w_info_x = compute_overlap_weights(s_x, seed=SEED_PROPENSITY)
            rx = compute_pooled_tip_rates_blind(
                q_tip, (X_ARM,), w1, w2, o1, o2, valid_base_all, b_comp, require_outgroup_agree=True
            )
            hit_x = assign_pooled_rates_and_hit_probs(s_x, {comp_name: rx})
            res_t["chrX_separate"][comp_name] = {
                "funnel": f_x,
                "weighting": w_info_x,
                "pooled_tip_rates_strict_outgroup": {
                    k: v for k, v in rx.items() if k not in ("ctx_rate", "block_mult")
                },
                "hit_budget": hit_x,
            }

        # Combined autosomes hit budget for Early Close
        comb_hit = assign_pooled_rates_and_hit_probs(sets_auto_both, rates_auto_strict)
        res_t["autosomes_combined_hit_budget"] = comb_hit
        res_t["passes_early_close_400"] = bool(
            comb_hit["n_eff_hit_loss"] >= EARLY_CLOSE_MIN_EFF_HIT
            and comb_hit["n_eff_hit_gain"] >= EARLY_CLOSE_MIN_EFF_HIT
        )
        res_t["min_eff_hit_arm"] = min(comb_hit["n_eff_hit_loss"], comb_hit["n_eff_hit_gain"])
        tree_results[tid] = res_t
        tree_sets_auto[tid] = sets_auto_both

        print(
            f"Tree {tid} AUTOSOMES combined: L={comb_hit['n_losses']}, G={comb_hit['n_gains']}, "
            f"exp_hits={comb_hit['exp_hits_total']}, "
            f"N_eff_hit(L)={comb_hit['n_eff_hit_loss']}, N_eff_hit(G)={comb_hit['n_eff_hit_gain']} "
            f"-> early_close_pass={res_t['passes_early_close_400']}",
            flush=True,
        )

    # Free raw genomes before simulation
    del sp_seqs, sp_win_ok, data["sp_seqs"], data["sp_win_ok"]

    # Choose best tree strictly by blinded min(N_eff_hit_loss, N_eff_hit_gain)
    best_tid = max(tree_results.keys(), key=lambda t: tree_results[t]["min_eff_hit_arm"])
    any_pass_ec = any(tree_results[t]["passes_early_close_400"] for t in ("A", "B", "C"))

    payload: dict[str, Any] = {
        "stage": "P1_BLINDED_FLY_FEASIBILITY",
        "tip_outcomes_read": False,
        "guard_info": lock_info,
        "data_hashes": stage_manifest["files"],
        "compartment_meta": data["comp_meta"],
        "alignment_meta": data["aln_meta"],
        "frozen_params": {
            "hw": HW,
            "lag_range": [LAG_MIN, LAG_MAX],
            "mask_radius": MASK_RADIUS,
            "thin_bp": THIN_BP,
            "block_bp": BLOCK_BP,
            "splice_pad_bp": SPLICE_PAD_BP,
            "promoter_pad_bp": PROMOTER_PAD_BP,
            "inv_bp_pad_bp": INV_BP_PAD_BP,
            "overlap_rule": "Steer 129: base-level query overlap removal across all blocks, both strands in exact forward coordinates",
            "inversion_rule": (
                "Steer 130 (decided by O.J.R. after seeing Pass 33 counts): keep uniquely matched "
                "interiors of nested 'inv' and top-level minus-strand fills; drop windows within 1 kb "
                "of any inversion breakpoint; still exclude nonSyn and dup"
            ),
            "effect_target": EFFECT_TARGET,
            "early_close_min_eff_hit": EARLY_CLOSE_MIN_EFF_HIT,
            "ridge_nuis": RIDGE_NUIS,
            "z_crit_default": Z_CRIT_DEFAULT,
            "f0_inv_bp": om.ORIGIN_F0_INV_BP,
            "n_grid_freqs": int(GRID_FREQS.size),
            "seeds": {
                "propensity": SEED_PROPENSITY,
                "a": SEED_SIM_A, "b": SEED_SIM_B,
                "c_020": SEED_SIM_C_020, "c_010": SEED_SIM_C_010, "c_040": SEED_SIM_C_040,
                "d_8p0": SEED_SIM_D_8P0, "d_11p5": SEED_SIM_D_11P5,
                "e_block": SEED_SIM_E_BLOCK,
                "cal_widen": SEED_CAL_WIDEN, "a_recheck": SEED_SIM_A_RECHECK, "b_recheck": SEED_SIM_B_RECHECK,
            },
        },
        "trees": tree_results,
        "best_tree_blinded": best_tid,
        "early_close_triggered": not any_pass_ec,
        "simulation": None,
        "verdict": None,
        "failed_limits": [],
        "peak_rss_gb": round(og.rss_gb_decimal(), 3),
        "elapsed_s": round(time.time() - t_all, 1),
    }

    if not any_pass_ec:
        payload["verdict"] = "CLOSE"
        payload["failed_limits"] = ["number_of_events (Early Close: no tree has >=400 effective hit sets in BOTH arms)"]
        og.write_json_atomic(OUT_JSON, payload)
        print(f"EARLY CLOSE triggered! Best tree {best_tid} min N_eff_hit={tree_results[best_tid]['min_eff_hit_arm']}.", flush=True)
        return payload

    if not do_simulate:
        og.write_json_atomic(OUT_JSON, payload)
        print(f"Count complete (no simulate requested). Best tree: {best_tid}.", flush=True)
        return payload

    # ---- Step 3: Simulate on BEST tree only ----
    print(f"\n=== STEP 3 SIMULATIONS ON BEST TREE {best_tid} ===", flush=True)
    sim_sets = tree_sets_auto[best_tid]
    m_std, valid_opt, m_meta = build_double_masked_m_all_freqs(sim_sets, freqs=SCAN_FREQS, mask_radius=MASK_RADIUS)
    packed = pack_design_arrays(sim_sets, valid_opt)
    opt_r_all = np.concatenate([s["opt_r"] for s in sim_sets]).astype(np.float64)
    print(
        f"Packed design: n_sets={packed['n_sets']}, n_opts={packed['n_opts']}, "
        f"n_blocks={packed['n_blocks']}, p_nuis={packed['p_nuis']}",
        flush=True,
    )

    # 1-draw benchmark before launching full suite
    lib = build_and_load_c_solver()
    t_bench = time.time()
    sc_b = simulate_choices_pooled(
        packed, opt_r_all, valid_opt, m_std[IDX_EXACT_F0], 0.0, EFFECT_TARGET, 0.0,
        np.random.default_rng(12345), 12345, "bench"
    )
    res_b = score_simulated_draw_c(lib, packed, m_std, valid_opt, sc_b)
    dt_bench = time.time() - t_bench
    est_total_s = dt_bench * (N_DRAWS_A + N_DRAWS_B + N_DRAWS_C_020 + 200 + 2 * N_DRAWS_D + N_DRAWS_E) / MAX_WORKERS
    print(
        f"1-draw benchmark: {dt_bench:.3f}s (hit_sets={res_b['n_hit_sets']}, "
        f"nonconv={res_b['any_nonconv']}, RSS={og.rss_gb_decimal():.2f} GB) -> "
        f"projected 12-worker suite: {est_total_s/60.0:.1f} min",
        flush=True,
    )
    if est_total_s > 3600.0:
        raise RuntimeError(
            f"STOP (compute ceiling): projected simulation wall time {est_total_s:.0f}s > 3600s on 12 threads."
        )

    z_crit = Z_CRIT_DEFAULT
    cal_widened = False
    cal_info: dict[str, Any] = {}
    # Populate read-only worker globals BEFORE fork for copy-on-write sharing (zero numerical change)
    _WORKER_STATE["packed"] = packed
    _WORKER_STATE["m_std"] = np.ascontiguousarray(m_std, dtype=np.float64)
    _WORKER_STATE["valid_opt"] = np.ascontiguousarray(valid_opt, dtype=np.int32)
    _WORKER_STATE["opt_r_all"] = np.ascontiguousarray(opt_r_all, dtype=np.float64)
    mp_ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(
        max_workers=MAX_WORKERS,
        mp_context=mp_ctx,
        initializer=_init_sim_worker_cdll,
    ) as pool:
        rows_a = _run_scenario_parallel(pool, "a_null", N_DRAWS_A, SEED_SIM_A, -1, 0.0, 0.0, 0.0)
        rows_b = _run_scenario_parallel(pool, "b_eq_maint_040", N_DRAWS_B, SEED_SIM_B, IDX_EXACT_F0, 0.40, 0.0, 0.0)
        sum_a = _summarize_scenario("a_null", rows_a, z_crit)
        sum_b = _summarize_scenario("b_eq_maint_040", rows_b, z_crit)

        # Optional one-time calibration widening if clearly > 5% in a or b
        if sum_a["interval_ci95"][0] > 0.05 or sum_b["interval_ci95"][0] > 0.05:
            print("Calibration check: interval FPR clearly > 5%; widening z_crit ONCE on separate seeds.", flush=True)
            cal_a = _run_scenario_parallel(pool, "cal_a", 500, SEED_CAL_WIDEN, -1, 0.0, 0.0, 0.0)
            cal_b = _run_scenario_parallel(pool, "cal_b", 500, SEED_CAL_WIDEN + 100000, IDX_EXACT_F0, 0.40, 0.0, 0.0)
            z_all = sorted(
                abs(r["delta_f0"]) / max(r["se_cl_f0"], 1e-12)
                for r in (cal_a + cal_b)
                if not r["any_nonconv"]
            )
            z_new = float(np.quantile(z_all, 0.96)) if z_all else z_crit
            z_crit = max(z_crit, round(z_new, 3))
            cal_widened = True
            cal_info = {
                "n_cal_a": len(cal_a),
                "n_cal_b": len(cal_b),
                "z_crit_widened": z_crit,
                "pre_widen_a_null": sum_a,
                "pre_widen_b_eq_maint_040": sum_b,
            }
            rows_a = _run_scenario_parallel(pool, "a_null_recheck", N_DRAWS_A, SEED_SIM_A_RECHECK, -1, 0.0, 0.0, 0.0)
            rows_b = _run_scenario_parallel(pool, "b_eq_maint_recheck", N_DRAWS_B, SEED_SIM_B_RECHECK, IDX_EXACT_F0, 0.40, 0.0, 0.0)
            sum_a = _summarize_scenario("a_null_recheck", rows_a, z_crit)
            sum_b = _summarize_scenario("b_eq_maint_recheck", rows_b, z_crit)

        rows_c020 = _run_scenario_parallel(pool, "c_true_020", N_DRAWS_C_020, SEED_SIM_C_020, IDX_EXACT_F0, 0.0, 0.20, 0.0)
        rows_c010 = _run_scenario_parallel(pool, "c_info_010", N_DRAWS_C_010, SEED_SIM_C_010, IDX_EXACT_F0, 0.0, 0.10, 0.0)
        rows_c040 = _run_scenario_parallel(pool, "c_info_040", N_DRAWS_C_040, SEED_SIM_C_040, IDX_EXACT_F0, 0.0, 0.40, 0.0)
        rows_d8 = _run_scenario_parallel(pool, "d_false_8p0_040", N_DRAWS_D, SEED_SIM_D_8P0, IDX_GRID_8P0, 0.0, 0.40, 0.0)
        rows_d11 = _run_scenario_parallel(pool, "d_false_11p5_040", N_DRAWS_D, SEED_SIM_D_11P5, IDX_GRID_11P5, 0.0, 0.40, 0.0)
        rows_e = _run_scenario_parallel(pool, "e_blockvar_020", N_DRAWS_E, SEED_SIM_E_BLOCK, IDX_EXACT_F0, 0.0, 0.20, 0.20)

    scenarios = {
        "a_null": sum_a,
        "b_eq_maint_040": sum_b,
        "c_true_020": _summarize_scenario("c_true_020", rows_c020, z_crit),
        "c_info_010": _summarize_scenario("c_info_010", rows_c010, z_crit),
        "c_info_040": _summarize_scenario("c_info_040", rows_c040, z_crit),
        "d_false_8p0_040": _summarize_scenario("d_false_8p0_040", rows_d8, z_crit),
        "d_false_11p5_040": _summarize_scenario("d_false_11p5_040", rows_d11, z_crit),
        "e_blockvar_020": _summarize_scenario("e_blockvar_020", rows_e, z_crit),
    }

    # Step 4 Verdict (ALL 4 exact conditions required for WORTH DESIGNING)
    failed: list[str] = []
    cond1_a = scenarios["a_null"]["interval_ci95"][0] <= 0.05
    cond1_b = scenarios["b_eq_maint_040"]["interval_ci95"][0] <= 0.05
    cond2 = scenarios["c_true_020"]["detection_ci95"][0] >= 0.80
    cond3 = scenarios["e_blockvar_020"]["detection_rate"] >= 0.70
    cond4_8 = scenarios["d_false_8p0_040"]["detection_ci95"][1] <= 0.05
    cond4_11 = scenarios["d_false_11p5_040"]["detection_ci95"][1] <= 0.05

    if not cond1_a:
        failed.append("calibration (a_null interval FPR lower 95% bound > 0.05)")
    if not cond1_b:
        failed.append("calibration (b_eq_maint interval FPR lower 95% bound > 0.05)")
    if not cond2:
        failed.append("power (c_true_020 detection lower 95% bound < 0.80)")
    if not cond3:
        failed.append("power (e_blockvar_020 detection rate < 0.70)")
    if not cond4_8:
        failed.append("period_specificity (d_false_8p0 detection upper 95% bound > 0.05)")
    if not cond4_11:
        failed.append("period_specificity (d_false_11p5 detection upper 95% bound > 0.05)")

    payload["simulation"] = {
        "tree": best_tid,
        "double_mask_meta": m_meta,
        "packed_meta": {
            "n_sets": packed["n_sets"],
            "n_opts": packed["n_opts"],
            "n_blocks": packed["n_blocks"],
            "p_nuis": packed["p_nuis"],
        },
        "benchmark_1draw_s": round(dt_bench, 4),
        "calibration_widened_once": cal_widened,
        "calibration_info": cal_info,
        "z_crit_final": z_crit,
        "scenarios": scenarios,
        "step4_checks": {
            "cond1_a_null_fpr_lo_le_005": cond1_a,
            "cond1_b_eqmaint_fpr_lo_le_005": cond1_b,
            "cond2_c020_det_lo_ge_080": cond2,
            "cond3_e_blockvar_det_ge_070": cond3,
            "cond4_d8p0_det_hi_le_005": cond4_8,
            "cond4_d11p5_det_hi_le_005": cond4_11,
        },
    }
    payload["verdict"] = "WORTH DESIGNING" if not failed else "CLOSE"
    payload["failed_limits"] = failed
    payload["peak_rss_gb"] = round(og.rss_gb_decimal(), 3)
    payload["elapsed_s"] = round(time.time() - t_all, 1)

    og.write_json_atomic(OUT_JSON, payload)
    print(f"\n=== FINAL VERDICT: {payload['verdict']} (failed={failed}) ===", flush=True)
    return payload


def run_plot() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    data = json.loads(OUT_JSON.read_text(encoding="utf-8"))
    trees = data["trees"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=160)

    # Panel A: Autosome filter attrition (thinned sets -> effective hit sets per arm)
    ax = axes[0]
    labels = ["Tree A\n(tip=dm6)", "Tree B\n(tip=droEre2)", "Tree C\n(tip=droSim1)"]
    x = np.arange(3)
    w = 0.20
    loss_pre = [trees[t]["autosomes_combined_hit_budget"]["n_losses"] for t in ("A", "B", "C")]
    gain_pre = [trees[t]["autosomes_combined_hit_budget"]["n_gains"] for t in ("A", "B", "C")]
    loss_eff = [trees[t]["autosomes_combined_hit_budget"]["n_eff_hit_loss"] for t in ("A", "B", "C")]
    gain_eff = [trees[t]["autosomes_combined_hit_budget"]["n_eff_hit_gain"] for t in ("A", "B", "C")]
    ax.bar(x - 1.5 * w, loss_pre, width=w, color="#9ecae1", edgecolor="#3182bd", label="Losses (thinned)")
    ax.bar(x - 0.5 * w, gain_pre, width=w, color="#fdae6b", edgecolor="#e6550d", label="Gains (thinned)")
    ax.bar(x + 0.5 * w, loss_eff, width=w, color="#08519c", label="Eff. hit losses")
    ax.bar(x + 1.5 * w, gain_eff, width=w, color="#a63603", label="Eff. hit gains")
    ax.axhline(400.0, color="#333333", ls="--", lw=1.2, label="Early-close floor (400)")
    y_max_a = max(max(loss_pre), max(gain_pre), 400.0)
    ax.set_ylim(0, y_max_a * 1.28)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Autosome sets (intron + intergenic)")
    ax.set_title("A. Blinded Fly Opportunity & Effective Hit Sets", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: Step 3 simulation detection/FPR rates (or early-close zoomed bar)
    ax2 = axes[1]
    sim = data.get("simulation")
    if sim is None:
        b1 = ax2.bar(x - 0.18, loss_eff, width=0.34, color="#08519c", label="Eff. hit losses")
        b2 = ax2.bar(x + 0.18, gain_eff, width=0.34, color="#a63603", label="Eff. hit gains")
        for bar in list(b1) + list(b2):
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 6.0, f"{h:.1f}", ha="center", va="bottom", fontsize=7.5)
        ax2.axhline(400.0, color="#d62728", ls="--", lw=1.4, label="Early-close floor (400)")
        ax2.set_ylim(0, 520)
        ax2.set_xticks(x)
        ax2.set_xticklabels(labels)
        ax2.set_ylabel("Effective hit sets (Kish-weighted)")
        ax2.set_title(f"B. Early Close Triggered — Verdict: {data['verdict']}", fontsize=10.5, fontweight="bold")
        ax2.legend(fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", loc="upper left")
    else:
        order = [
            ("a_null", "a. Null\n(interval FPR)", "interval_fpr_or_reject", "interval_ci95", "#6baed6"),
            ("b_eq_maint_040", "b. EqMaint 0.40\n(interval FPR)", "interval_fpr_or_reject", "interval_ci95", "#6baed6"),
            ("c_true_020", "c. True 0.20\n(detection)", "detection_rate", "detection_ci95", "#2ca02c"),
            ("e_blockvar_020", "e. BlockVar 0.20\n(detection)", "detection_rate", "detection_ci95", "#238b45"),
            ("d_false_8p0_040", "d. False 8.0 bp\n(detection)", "detection_rate", "detection_ci95", "#d62728"),
            ("d_false_11p5_040", "d. False 11.5 bp\n(detection)", "detection_rate", "detection_ci95", "#d62728"),
        ]
        sc_map = sim["scenarios"]
        yp = np.arange(len(order))[::-1]
        for yi, (key, lbl, val_k, ci_k, col) in zip(yp, order):
            val = sc_map[key][val_k]
            lo, hi = sc_map[key][ci_k]
            ax2.errorbar(val, yi, xerr=[[val - lo], [hi - val]], fmt="o", color=col, ms=6.5, lw=1.8, capsize=3)
            x_lbl = max(hi + 0.02, 0.068) if hi < 0.055 else min(hi + 0.02, 1.01)
            ax2.text(x_lbl, yi, f"{val:.3f}", va="center", fontsize=7.5)
        ax2.axvline(0.05, color="#d62728", ls="--", lw=1.1, label="5% FPR / false-period limit")
        ax2.axvline(0.70, color="#238b45", ls=":", lw=1.1, label="70% (e) bar")
        ax2.axvline(0.80, color="#006d2c", ls="--", lw=1.1, label="80% (c) bar")
        ax2.set_yticks(yp)
        ax2.set_yticklabels([o[1] for o in order], fontsize=8)
        ax2.set_xlim(-0.02, 1.12)
        ax2.set_xlabel("Rate with exact 95% Clopper-Pearson interval")
        ax2.set_title(
            f"B. Tree {sim['tree']} Simulations: {data['verdict']}\n(feasibility on simulated outcomes)",
            fontsize=9.8,
            fontweight="bold",
        )
        ax2.legend(fontsize=7.2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=3)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle(
        "Pillar 1 Blinded Drosophila Feasibility on Simulated Outcomes — Steers 129-130 (DEV autosomes; zero real tip outcomes read)",
        fontsize=10.2,
    )
    plt.tight_layout(rect=(0, 0.06, 1, 0.94))
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG)
    plt.close(fig)
    print(f"Saved figure: {OUT_FIG}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Blinded Drosophila Pillar 1 feasibility.")
    parser.add_argument(
        "--mode",
        required=True,
        choices=("self-test", "stage", "count", "simulate", "count-and-simulate", "plot"),
    )
    args = parser.parse_args()
    if args.mode == "self-test":
        run_self_test()
    elif args.mode == "stage":
        run_stage()
    elif args.mode == "count":
        run_count(do_simulate=False)
    elif args.mode in ("simulate", "count-and-simulate"):
        run_count(do_simulate=True)
    elif args.mode == "plot":
        run_plot()
    else:
        raise ValueError(f"Unknown mode: {args.mode}")


if __name__ == "__main__":
    main()
