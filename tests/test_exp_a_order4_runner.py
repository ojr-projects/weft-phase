"""End-to-End Synthetic & Adversarial Test Suite for `exp_a_order4_runner.py` (Pass 40 Steers 176/178/179/183/184).

Strictly synthetic fixtures ONLY — NEVER reads real GSE279993 outcomes or `dev_opportunity_v2/`.
Enforces `python3 -O` safety (ZERO bare `assert` statements).
"""
from __future__ import annotations

import ast
import gzip
import json
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
TOL_DIR = REPO_ROOT / "investigations" / "tree_of_life"
if str(TOL_DIR) not in sys.path:
    sys.path.insert(0, str(TOL_DIR))

import tol_guard as tg
from investigations.tree_of_life import exp_a_order4_pipeline as pipe
from investigations.tree_of_life import exp_a_order4_runner as runner

DEV_CHROMS = ("chr10", "chr7", "chr4", "chr1")
TISSUES = ("Endosperm", "Primary_Leaf", "Pollen", "Root")
N_PLANTS = 17


def _z_indep_cosine(seg_code: np.ndarray, mr: int = 10) -> np.ndarray:
    """Independent plain cosine projection of WW-SS steps outside ±mr (NOT using pipeline projector)."""
    w = (seg_code == 0) | (seg_code == 3)
    s = (seg_code == 1) | (seg_code == 2)
    steps = (w[:-1] & w[1:]).astype(np.float64) - (s[:-1] & s[1:]).astype(np.float64)
    t = np.arange(146, dtype=np.float64) - 72.5
    kernel = np.cos(2.0 * np.pi * t / 10.3) * (np.abs(t) > float(mr))
    return np.convolve(steps, kernel[::-1], mode="valid")


def _build_synthetic_genome_fixture(
    base_dir: Path,
    *,
    n_blocks_per_chr: int = 20,
    conc_tpb: int = 4,
    outer_tpb: int = 3,
    p_e4: float = 0.42,
    seed: int = 2026401,
) -> dict[str, Any]:
    """Build synthetic 4-chrom W22-style FASTA (plus sealed chr2/chr3 decoys), 4 eligibility `.npz`,
    and synthetic `tol_exp_a_blind_opportunity.json` with outer single-border tiles."""
    rng = np.random.default_rng(seed)
    cache_dir = base_dir / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = base_dir / "synthetic_w22.fna.gz"
    opp_json_path = base_dir / "synthetic_opp.json"

    chr_len = (n_blocks_per_chr * 200 + 20) * 500  # e.g. 2,010,000 bp per DEV chrom
    n_tiles_per_chr = chr_len // 500

    # Generate realistic palindromic [-15, +15] motif frequencies and PWM
    tile_bg = np.array([0.23, 0.27, 0.27, 0.23], dtype=np.float64)
    raw_logits = rng.normal(0.0, 0.28, size=(31, 4))
    raw_logits *= np.exp(-np.abs(np.arange(-15, 16)) / 5.5)[:, None]
    raw_logits = 0.5 * (raw_logits + raw_logits[::-1, ::-1])
    per_offset = []
    pwm_true = np.zeros((31, 4), dtype=np.float64)
    for idx in range(31):
        off = idx - 15
        probs = tile_bg * np.exp(raw_logits[idx])
        probs /= float(np.sum(probs))
        pwm_true[idx] = np.log(probs / tile_bg)
        per_offset.append({
            "offset_bp": off,
            "A": round(float(probs[0]), 6),
            "C": round(float(probs[1]), 6),
            "G": round(float(probs[2]), 6),
            "T": round(float(probs[3]), 6),
        })
    pwm_true = 0.5 * (pwm_true + pwm_true[::-1, ::-1])

    opp_payload = {
        "audit_version": "SYNTHETIC_UNIT_TEST_ONLY",
        "real_10_3bp_phase_outcomes_computed": False,
        "common_contract_opportunity_and_motif": {
            "extended_motif_footprint_pm15": {
                "bound_B_primary_unique_coords_E4": {
                    "tile_bg_acgt": tile_bg.tolist(),
                    "per_offset_pm15": per_offset,
                }
            }
        },
    }
    opp_json_path.write_text(json.dumps(opp_payload, indent=2) + "\n", encoding="utf-8")

    # Select well-separated tile IDs per block:
    # conc_tiles: 4 tiles/block at offsets 10, 60, 110, 160 (25 kb apart -> nice thinned_10kb!)
    # outer_L_tiles: 3 tiles/block strictly OUTSIDE conc_tiles (3 / (4+3) = 42.9% outer!)
    # outer_R_tiles: 3 tiles/block strictly OUTSIDE conc_tiles (partially overlapping outer_L)
    # bound_C_extra_tiles: 1 extra tile on first 2 blocks per chrom
    conc_tiles: list[tuple[int, int]] = []
    outer_L_tiles: list[tuple[int, int]] = []
    outer_R_tiles: list[tuple[int, int]] = []
    bc_extra_tiles: list[tuple[int, int]] = []

    conc_offs = [10 + k * (180 // max(conc_tpb, 1)) for k in range(conc_tpb)]
    outer_L_offs = [25 + k * 50 for k in range(outer_tpb)]
    outer_R_offs = [35 + k * 50 for k in range(outer_tpb)]
    for ci in range(4):
        for b in range(n_blocks_per_chr):
            base_tid = b * 200 + 2
            for o in conc_offs:
                conc_tiles.append((ci, base_tid + o))
            for o in outer_L_offs:
                outer_L_tiles.append((ci, base_tid + o))
            for o in outer_R_offs:
                outer_R_tiles.append((ci, base_tid + o))
            if b < 2:
                bc_extra_tiles.append((ci, base_tid + 190))

    all_active_tiles = sorted(set(conc_tiles) | set(outer_L_tiles) | set(outer_R_tiles) | set(bc_extra_tiles))
    tile_to_seq: dict[tuple[int, int], np.ndarray] = {}
    tile_to_e4: dict[tuple[int, int], np.ndarray] = {}

    bases_upper = np.frombuffer(b"ACGT", dtype=np.uint8)
    bases_lower = np.frombuffer(b"acgt", dtype=np.uint8)

    with gzip.open(fasta_path, "wb") as fz:
        # Write a sealed decoy chr2 first to confirm tol_guard skips sealed contigs cleanly
        fz.write(b">chr2\n" + b"ACGT" * 250 + b"\n")
        for ci, cname in enumerate(DEV_CHROMS):
            # Random background chromosome
            seq_code = rng.integers(0, 4, size=chr_len, dtype=np.uint8)
            soft_mask = rng.random(chr_len) < 0.12
            e4_bits = np.zeros(chr_len, dtype=bool)
            imm_bits = np.zeros(chr_len, dtype=bool)

            # Populate active tiles with tile-varying GC and E4 eligibility
            chr_active = [tid for c_i, tid in all_active_tiles if c_i == ci]
            for tid in chr_active:
                t_lo = tid * 500
                s_lo = t_lo - 73
                s_hi = t_lo + 500 + 73
                g = float(rng.uniform(0.36, 0.58))
                probs = [(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0]
                seg_c = rng.choice(4, size=646, p=probs).astype(np.uint8)
                seg_s = rng.random(646) < 0.15
                seq_code[s_lo:s_hi] = seg_c
                soft_mask[s_lo:s_hi] = seg_s

                e4_t = rng.random(500) < p_e4
                if int(np.sum(e4_t)) < 20:
                    e4_t[:25] = True
                imm_t = e4_t & (rng.random(500) < 0.80)
                e4_bits[t_lo : t_lo + 500] = e4_t
                imm_bits[t_lo : t_lo + 500] = imm_t
                tile_to_seq[(ci, tid)] = seg_c | (seg_s.astype(np.uint8) << np.uint8(3))
                tile_to_e4[(ci, tid)] = e4_t

            # Write eligibility .npz matching real schema
            tile_m_e4 = e4_bits.reshape(n_tiles_per_chr, 500).sum(axis=1).astype(np.uint16)
            np.savez_compressed(
                cache_dir / f"dev_eligibility_{cname}.npz",
                chrom=np.array(cname),
                chr_len=np.int64(chr_len),
                tile_bp=np.int32(500),
                uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
                elig_e4_packed=np.packbits(e4_bits),
                elig_e4_imm31_packed=np.packbits(imm_bits),
                tile_m_e4=tile_m_e4,
            )

            # Write FASTA contig
            ascii_arr = np.where(soft_mask, bases_lower[seq_code], bases_upper[seq_code])
            fz.write(f">{cname}\n".encode("ascii"))
            # Write in 100-kb chunks
            raw_bytes = ascii_arr.tobytes()
            for off in range(0, len(raw_bytes), 100_000):
                fz.write(raw_bytes[off : off + 100_000] + b"\n")
        # Write a sealed decoy chr3 at end
        fz.write(b">chr3\n" + b"TGCA" * 250 + b"\n")

    # Compute pooled within-tile SD of z_indep across concordant tiles
    ss = 0.0
    dof = 0
    for key in conc_tiles:
        seg = tile_to_seq[key]
        e4_t = tile_to_e4[key]
        z_t = _z_indep_cosine(seg & np.uint8(7))[e4_t]
        zd = z_t - float(np.mean(z_t))
        ss += float(np.dot(zd, zd))
        dof += int(z_t.size) - 1
    sd_z = float(np.sqrt(ss / max(dof, 1)))

    return {
        "cache_dir": cache_dir,
        "fasta_path": fasta_path,
        "opp_json_path": opp_json_path,
        "pwm_true": pwm_true,
        "conc_tiles": conc_tiles,
        "outer_L_tiles": outer_L_tiles,
        "outer_R_tiles": outer_R_tiles,
        "bc_extra_tiles": bc_extra_tiles,
        "tile_to_seq": tile_to_seq,
        "tile_to_e4": tile_to_e4,
        "sd_z": sd_z,
        "chr_len": chr_len,
    }


def _write_scenario_events(
    genome: dict[str, Any],
    scen_dir: Path,
    *,
    a_bio: float = 0.0,
    g_left: float = 0.0,
    g_right: float = 0.0,
    q_recov: float = 0.254,
    per_tile_raw: int = 1600,
    seed: int = 777,
    masks: tuple[int, ...] = (10, 7, 8, 15),
    n_boot: int = 200,
) -> dict[str, Any]:
    """Generate scenario-specific `dev_events_common_contract.npz`, `dev_border_strata.npz`,
    symlinks/copies to the 4 eligibility `.npz`, and a signed synthetic execution lock."""
    rng = np.random.default_rng(seed)
    cache_dir = scen_dir / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    for cname in DEV_CHROMS:
        src_el = genome["cache_dir"] / f"dev_eligibility_{cname}.npz"
        dst_el = cache_dir / f"dev_eligibility_{cname}.npz"
        if not dst_el.exists():
            shutil.copy2(src_el, dst_el)

    pwm = genome["pwm_true"]
    sd_z = float(genome["sd_z"])
    logit_q = float(np.log(q_recov / (1.0 - q_recov)))

    plant_names = np.array([f"ND58-{i:02d}" for i in range(N_PLANTS)])
    tissue_names = np.array(TISSUES)
    bio_names_list = []
    bio_plant_idx_list = []
    bio_tissue_idx_list = []
    for p_i in range(N_PLANTS):
        for t_i, t_nm in enumerate(TISSUES):
            bio_names_list.append(f"{t_nm[0]}{p_i:02d}")
            bio_plant_idx_list.append(p_i)
            bio_tissue_idx_list.append(t_i)
    bio_names = np.array(bio_names_list)
    bio_plant_idx = np.array(bio_plant_idx_list, dtype=np.int16)
    bio_tissue_idx = np.array(bio_tissue_idx_list, dtype=np.int16)

    ev_rows: list[tuple[int, ...]] = []
    bs_rows: list[tuple[int, ...]] = []

    def _sample_tile_insertions(key: tuple[int, int], n_raw: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        seg = genome["tile_to_seq"][key]
        e4_t = genome["tile_to_e4"][key]
        idx = np.flatnonzero(e4_t)
        z = _z_indep_cosine(seg & np.uint8(7))[idx]
        z_std = (z - float(np.mean(z))) / sd_z
        X = pipe.build_order4_nuisance({"packed_seg": seg, "idx_cand": idx, "pwm_pm15": pwm})
        base = X[:, :11].sum(axis=1)
        eta = base + a_bio * z_std
        p = np.exp(eta - float(np.max(eta)))
        p /= float(np.sum(p))
        n_draw = int(rng.poisson(n_raw))
        if n_draw <= 0:
            return np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.bool_), np.empty(0, np.bool_)
        j = rng.choice(idx.size, size=n_draw, p=p)
        z_j = z_std[j]
        pL = 1.0 / (1.0 + np.exp(-(logit_q + g_left * z_j)))
        pR = 1.0 / (1.0 + np.exp(-(logit_q + g_right * z_j)))
        L_hit = rng.random(n_draw) < pL
        R_hit = rng.random(n_draw) < pR
        centers = key[1] * 500 + idx[j]
        return centers, j, L_hit, R_hit

    # 1. Concordant tiles: generate concordant + in-tile left_only/right_only + shared coords + secondary flags
    for key in genome["conc_tiles"]:
        ci, tid = key
        centers, _, L_hit, R_hit = _sample_tile_insertions(key, per_tile_raw)
        det = L_hit | R_hit
        if not np.any(det):
            continue
        c_det = centers[det]
        strat_det = np.where(L_hit[det] & R_hit[det], 2, np.where(L_hit[det], 0, 1))
        n_d = int(c_det.size)
        pl_det = rng.integers(0, N_PLANTS, size=n_d)
        ti_det = rng.integers(0, len(TISSUES), size=n_d)
        bio_det = pl_det * len(TISSUES) + ti_det

        # Build realistic flags and read depths
        u_roll = rng.random(n_d)
        for ii in range(n_d):
            cc = int(c_det[ii])
            pl = int(pl_det[ii])
            bi = int(bio_det[ii])
            st = int(strat_det[ii])
            ur = float(u_roll[ii])

            # Assign read depths covering reads_1, reads_2_3, reads_ge4
            if st == 0:
                lr = 1 if ur < 0.55 else (int(rng.integers(2, 4)) if ur < 0.80 else int(rng.integers(4, 10)))
                rr = 0
            elif st == 1:
                lr = 0
                rr = 1 if ur < 0.55 else (int(rng.integers(2, 4)) if ur < 0.80 else int(rng.integers(4, 10)))
            else:
                if ur < 0.40:
                    lr, rr = 1, int(rng.integers(1, 3))
                else:
                    lr, rr = int(rng.integers(2, 8)), int(rng.integers(2, 8))

            # Assign endpoint flags:
            # ~80% bound_B_primary_ts (bit 128=1, bit 32=0), ~10% bound_C_ts (bit 128=1, bit 32=1),
            # ~10% bound_C_all multi-tissue (bit 128=0, bit 32=1)
            r_fl = float(rng.random())
            if r_fl < 0.82:
                flags = 128  # bound_B_primary_ts
                if r_fl < 0.45:
                    flags |= 1  # singleton_1p1t
                if r_fl > 0.72:
                    flags |= 64  # excluded by bound_B_strict
                if 0.60 < r_fl < 0.70:
                    flags |= 4  # MuKiller / excluded by clean_bound_B_ts
                elif 0.70 <= r_fl < 0.72:
                    flags |= 8  # P99
            elif r_fl < 0.92:
                flags = 128 | 32 | 64  # bound_C_ts (excluded by bound_B_primary)
            else:
                flags = 32 | 64  # bound_C_all multi-tissue
                bi = -1

            bs_rows.append((ci, cc, tid, pl, bi, 1, 1, 1 if (flags & 128) else 2, st, flags, 31, lr, rr))
            if st == 2:
                ev_rows.append((ci, cc, tid, pl, bi, 1, 1, 1 if (flags & 128) else 2, flags, 31, lr, rr))
                # Inject ~12% exact shared-coordinate second plant on bound_B_primary_ts so 1/m_coord differs from w=1
                if (flags & 32) == 0 and (flags & 128) != 0 and (flags & 1) == 0 and rng.random() < 0.25:
                    pl2 = (pl + 1) % N_PLANTS
                    bi2 = pl2 * len(TISSUES) + int(ti_det[ii])
                    ev_rows.append((ci, cc, tid, pl2, bi2, 2, 2, 1, flags, 31, lr, rr))
                    bs_rows.append((ci, cc, tid, pl2, bi2, 2, 2, 1, 2, flags, 31, lr, rr))

    # 2. Outer left_only tiles (real DEV has 52% of single-border tiles holding 17% of events outside primary tiles)
    for key in genome["outer_L_tiles"]:
        ci, tid = key
        centers, _, L_hit, R_hit = _sample_tile_insertions(key, int(per_tile_raw * 0.55))
        m_lo = L_hit & (~R_hit)
        if not np.any(m_lo):
            continue
        c_lo = centers[m_lo]
        n_d = int(c_lo.size)
        pl_d = rng.integers(0, N_PLANTS, size=n_d)
        ti_d = rng.integers(0, len(TISSUES), size=n_d)
        bio_d = pl_d * len(TISSUES) + ti_d
        u_r = rng.random(n_d)
        for ii in range(n_d):
            lr = 1 if u_r[ii] < 0.55 else (int(rng.integers(2, 4)) if u_r[ii] < 0.80 else int(rng.integers(4, 9)))
            flags = 128 | (1 if u_r[ii] < 0.5 else 0)
            bs_rows.append((ci, int(c_lo[ii]), tid, int(pl_d[ii]), int(bio_d[ii]), 1, 0, 1, 0, flags, 31, lr, 0))

    # 3. Outer right_only tiles (real DEV has 52% of single-border tiles holding 17% of events outside primary tiles)
    for key in genome["outer_R_tiles"]:
        ci, tid = key
        centers, _, L_hit, R_hit = _sample_tile_insertions(key, int(per_tile_raw * 0.55))
        m_ro = R_hit & (~L_hit)
        if not np.any(m_ro):
            continue
        c_ro = centers[m_ro]
        n_d = int(c_ro.size)
        pl_d = rng.integers(0, N_PLANTS, size=n_d)
        ti_d = rng.integers(0, len(TISSUES), size=n_d)
        bio_d = pl_d * len(TISSUES) + ti_d
        u_r = rng.random(n_d)
        for ii in range(n_d):
            rr = 1 if u_r[ii] < 0.55 else (int(rng.integers(2, 4)) if u_r[ii] < 0.80 else int(rng.integers(4, 9)))
            flags = 128 | (1 if u_r[ii] < 0.5 else 0)
            bs_rows.append((ci, int(c_ro[ii]), tid, int(pl_d[ii]), int(bio_d[ii]), 1, 0, 1, 1, flags, 31, 0, rr))

    # 4. Extra bound_C_all tiles outside concordant bound_B tiles
    for key in genome["bc_extra_tiles"]:
        ci, tid = key
        idx = np.flatnonzero(genome["tile_to_e4"][key])
        if idx.size >= 4:
            for k in range(3):
                cc = tid * 500 + int(idx[k])
                pl = int(k % N_PLANTS)
                ev_rows.append((ci, cc, tid, pl, -1, 2, 2, 2, 32 | 64, 31, 3, 3))
                bs_rows.append((ci, cc, tid, pl, -1, 2, 2, 2, 2, 32 | 64, 31, 3, 3))

    ev_arr = np.array(ev_rows, dtype=np.int64)
    bs_arr = np.array(bs_rows, dtype=np.int64)

    np.savez_compressed(
        cache_dir / "dev_events_common_contract.npz",
        chrom_names=np.array(DEV_CHROMS),
        plant_names=plant_names,
        tissue_names=tissue_names,
        bio_names=bio_names,
        bio_plant_idx=bio_plant_idx,
        bio_tissue_idx=bio_tissue_idx,
        uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
        columns=np.array(runner.EXPECTED_EVENT_COLUMNS),
        events=ev_arr,
    )

    np.savez_compressed(
        cache_dir / "dev_border_strata.npz",
        chrom_names=np.array(DEV_CHROMS),
        plant_names=plant_names,
        tissue_names=tissue_names,
        bio_names=bio_names,
        bio_plant_idx=bio_plant_idx,
        bio_tissue_idx=bio_tissue_idx,
        stratum_labels=np.array(["left_only", "right_only", "concordant"]),
        uniqueness_scope=np.array("genome_wide_w22_v2_all_191_contigs"),
        real_10_3bp_phase_stored=np.bool_(False),
        chrom_idx=bs_arr[:, 0].astype(np.uint8),
        center_0based=bs_arr[:, 1].astype(np.int32),
        tile_500_id=bs_arr[:, 2].astype(np.int32),
        plant_idx=bs_arr[:, 3].astype(np.int16),
        bio_idx_or_neg1=bs_arr[:, 4].astype(np.int16),
        n_plants_any=bs_arr[:, 5].astype(np.uint8),
        border_stratum=bs_arr[:, 8].astype(np.uint8),
        flags_bitmask=bs_arr[:, 9].astype(np.uint16),
        elig_bitmask=bs_arr[:, 10].astype(np.uint8),
        left_reads=bs_arr[:, 11].astype(np.int32),
        right_reads=bs_arr[:, 12].astype(np.int32),
    )

    lock_path = scen_dir / "synthetic_execution_lock.json"
    manifest = runner.build_execution_lock_manifest(
        signer="O.J.R.",
        allow_real_order4_execution=True,
        pre_registration_pass="UNIT_TEST_SYNTHETIC_ONLY",
        cache_dir=cache_dir,
        fasta_path=genome["fasta_path"],
        opp_json_path=genome["opp_json_path"],
        w22_report_path=None,
        masks=masks,
        n_boot=n_boot,
        seed=runner.CANONICAL_SEED,
        nuis_dim=runner.CANONICAL_NUIS_DIM,
    )
    lock_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    return {
        "scen_dir": scen_dir,
        "cache_dir": cache_dir,
        "lock_path": lock_path,
        "receipt_path": scen_dir / "run_receipt.json",
        "checkpoint_dir": scen_dir / "checkpoints",
        "evidence_dir": scen_dir / "evidence",
        "out_json_path": scen_dir / "order4_out.json",
        "fig_stub_path": scen_dir / "stipulation_s1_spec.json",
        "masks": masks,
        "n_boot": n_boot,
    }


class TestExpAOrder4Runner(unittest.TestCase):
    """Comprehensive Pass 40 Steer 176/178/179/183/184 runner tests on synthetic real-layout data."""

    tmpdir_obj: tempfile.TemporaryDirectory[str]
    base_dir: Path
    genome: dict[str, Any]
    scen_pos: dict[str, Any]

    @classmethod
    def setUpClass(cls) -> None:
        cls.tmpdir_obj = tempfile.TemporaryDirectory(prefix="weft_order4_runner_test_")
        cls.base_dir = Path(cls.tmpdir_obj.name)
        cls.genome = _build_synthetic_genome_fixture(
            cls.base_dir, n_blocks_per_chr=20, conc_tpb=4, outer_tpb=3, p_e4=0.42, seed=2026401
        )
        cls.scen_pos = _write_scenario_events(
            cls.genome,
            cls.base_dir / "scen_pos",
            a_bio=0.10,
            g_left=0.0,
            g_right=0.0,
            per_tile_raw=1800,
            seed=1001,
            masks=(10, 7, 8, 15),
            n_boot=200,
        )

    @classmethod
    def tearDownClass(cls) -> None:
        cls.tmpdir_obj.cleanup()

    def test_01_zero_ast_asserts(self) -> None:
        """Runner and its test file must contain ZERO bare AST `assert` statements (`python3 -O` safe)."""
        for p in (
            REPO_ROOT / "investigations" / "tree_of_life" / "exp_a_order4_runner.py",
            Path(__file__).resolve(),
        ):
            tree = ast.parse(p.read_text(encoding="utf-8"))
            asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            self.assertEqual(len(asserts), 0, f"Found {len(asserts)} bare AST assert(s) in {p}")

    def test_02_vectorized_tile_source_exact_parity_20col(self) -> None:
        """VectorizedPackedTileSource matches pipe.PackedTileSource to < 1e-14 on all 20 cols & Z_chunk."""
        ds = runner.load_order4_dataset(
            cache_dir=self.scen_pos["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            w22_report_path=None,
            expected_counts=None,
            verbose=False,
        )
        grid, proj_info = pipe.build_order4_projectors(mask_radii=(10, 7, 8, 15))
        sub = ds.primary_tile_indices_in_union[:12]
        blk_sub = np.arange(sub.size, dtype=np.int64)
        ref_src = pipe.PackedTileSource(
            ds.union_tile_seq_packed[sub],
            ds.union_tile_e4_mask[sub],
            ds.pwm_pm15,
            blk_sub,
            proj_info,
            tile_imm31_mask=ds.union_tile_imm31_mask[sub],
            d3mer_147_cache=ds.union_tile_d3mer_cache[sub],
            include_outer_pm15_comp=True,
        )
        vec_src = runner.VectorizedPackedTileSource(
            ds.union_tile_seq_packed[sub],
            ds.union_tile_e4_mask[sub],
            ds.pwm_pm15,
            blk_sub,
            proj_info,
            tile_imm31_mask=ds.union_tile_imm31_mask[sub],
            d3mer_147_cache=ds.union_tile_d3mer_cache[sub],
            include_outer_pm15_comp=True,
        )
        self.assertEqual(vec_src.n_nuis, 20)
        for mr in (10, 7, 8, 15):
            ref_chunks = list(ref_src.iter_chunks(chunk_tiles=5, mask_radius=mr, include_pos_flank=True))
            vec_chunks = list(vec_src.iter_chunks(chunk_tiles=5, mask_radius=mr, include_pos_flank=True))
            self.assertEqual(len(ref_chunks), len(vec_chunks))
            for rc, vc in zip(ref_chunks, vec_chunks):
                self.assertEqual(rc.X_chunk.shape, vc.X_chunk.shape)
                self.assertLess(float(np.max(np.abs(rc.X_chunk - vc.X_chunk))), 1e-14)
                self.assertIsNotNone(rc.Z_chunk)
                self.assertIsNotNone(vc.Z_chunk)
                self.assertLess(float(np.max(np.abs(rc.Z_chunk - vc.Z_chunk))), 1e-14)
                self.assertIsNotNone(rc.X_pos_chunk)
                self.assertIsNotNone(vc.X_pos_chunk)
                self.assertLess(float(np.max(np.abs(rc.X_pos_chunk - vc.X_pos_chunk))), 1e-14)

    def test_03_real_mode_refuses_overrides_and_missing_lock_and_synthetic_isolation(self) -> None:
        """Real mode forbids overrides (incl. expected_n_plants & chunk_tiles) & missing lock; synthetic refuses real paths."""
        # Real mode without canonical lock -> Order4LockTamperError
        if not runner.CANONICAL_LOCK_PATH.is_file():
            with self.assertRaises(runner.Order4LockTamperError):
                runner.execute_order4_run(synthetic_test_mode=False, verbose=False)

        # Real mode with ANY override (Steer 199: including expected_n_plants, chunk_tiles, evidence_dir) -> Order4InputError
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, masks=(10,), verbose=False)
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, n_boot=50, verbose=False)
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, lock_path=self.scen_pos["lock_path"], verbose=False)
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, expected_n_plants=17, verbose=False)
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, chunk_tiles=300, verbose=False)
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(synthetic_test_mode=False, evidence_dir=self.base_dir / "ev", verbose=False)

        # Synthetic mode pointing at real dev_opportunity_v2, real receipt, or real evidence dir -> Order4InputError
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=self.base_dir / "iso_r.json",
                checkpoint_dir=self.base_dir / "iso_ck",
                out_json_path=self.base_dir / "iso_out.json",
                cache_dir=runner.CANONICAL_CACHE_DIR,
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                verbose=False,
            )
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=runner.CANONICAL_RECEIPT_PATH,
                checkpoint_dir=self.base_dir / "iso_ck2",
                out_json_path=self.base_dir / "iso_out2.json",
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                verbose=False,
            )
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=self.base_dir / "iso_r3.json",
                checkpoint_dir=self.base_dir / "iso_ck3",
                evidence_dir=runner.CANONICAL_EVIDENCE_DIR,
                out_json_path=self.base_dir / "iso_out3.json",
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                verbose=False,
            )

        # Steer 202 mutation-killer: canonical real expected counts must match frozen opportunity JSON exactly
        expected_frozen_counts = {
            "bound_B_primary_ts": 150_529,
            "left_only": 442_375,
            "right_only": 442_786,
            "concordant": 150_529,
            "singleton_1p1t": 74_209,
            "bound_B_strict": 136_074,
            "bound_C_ts": 189_901,
            "bound_C_all": 217_999,
            "clean_bound_B_ts": 129_955,
        }
        self.assertEqual(runner.CANONICAL_REAL_EXPECTED_COUNTS, expected_frozen_counts)

    def test_04_tamper_proof_lock_rejects_code_weft_phase_versions_signer_seed_and_input_tamper(self) -> None:
        """Steers 199 & 202: lock enforces weft_phase hashes, numpy/scipy versions, signer, seed, explicit args & inputs."""
        tamper_dir = self.base_dir / "tamper_test"
        tamper_dir.mkdir(exist_ok=True)

        # (a) build_execution_lock_manifest must have NO defaults for signer or allow_real_order4_execution
        with self.assertRaises(TypeError):
            runner.build_execution_lock_manifest()  # type: ignore[call-arg]
        with self.assertRaises(TypeError):
            runner.build_execution_lock_manifest(
                signer="O.J.R.", pre_registration_pass="P42"  # type: ignore[call-arg]
            )
        with self.assertRaises(TypeError):
            runner.build_execution_lock_manifest(
                allow_real_order4_execution=True, pre_registration_pass="P42"  # type: ignore[call-arg]
            )

        # (b) Verify weft_phase/{__init__,dsp,analysis}.py are in CANONICAL_CODE_FILES
        code_keys = {k for k, _ in runner.CANONICAL_CODE_FILES}
        for req_k in ("weft_phase/__init__.py", "weft_phase/dsp.py", "weft_phase/analysis.py"):
            self.assertIn(req_k, code_keys)

        # (c) 1-byte tamper in choice_lab/clustered_cv.py -> Order4LockTamperError
        ccv_copy = tamper_dir / "clustered_cv.py"
        shutil.copy2(REPO_ROOT / "investigations" / "tree_of_life" / "choice_lab" / "clustered_cv.py", ccv_copy)
        with ccv_copy.open("ab") as fh:
            fh.write(b"\n# 1-byte tamper\n")
        with self.assertRaises(runner.Order4LockTamperError) as ctx:
            runner.verify_tamper_proof_lock(
                self.scen_pos["lock_path"],
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                w22_report_path=None,
                expected_masks=self.scen_pos["masks"],
                expected_n_boot=self.scen_pos["n_boot"],
                code_overrides={"choice_lab/clustered_cv.py": ccv_copy},
            )
        self.assertIn("choice_lab/clustered_cv.py", str(ctx.exception))

        # (d) 1-byte tamper in weft_phase/dsp.py -> Order4LockTamperError (Steer 199)
        dsp_copy = tamper_dir / "dsp.py"
        shutil.copy2(REPO_ROOT / "weft_phase" / "dsp.py", dsp_copy)
        with dsp_copy.open("ab") as fh:
            fh.write(b"\n# dsp tamper\n")
        with self.assertRaises(runner.Order4LockTamperError) as ctx_dsp:
            runner.verify_tamper_proof_lock(
                self.scen_pos["lock_path"],
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                w22_report_path=None,
                expected_masks=self.scen_pos["masks"],
                expected_n_boot=self.scen_pos["n_boot"],
                code_overrides={"weft_phase/dsp.py": dsp_copy},
            )
        self.assertIn("weft_phase/dsp.py", str(ctx_dsp.exception))

        # (e) Wrong signer / authorized_by -> Order4LockTamperError (kills Opus mutant 'lock authorised_by unchecked')
        base_lock = json.loads(self.scen_pos["lock_path"].read_text(encoding="utf-8"))
        bad_signer = dict(base_lock, authorized_by="NOT_OJR", signer="NOT_OJR")
        bad_signer_p = tamper_dir / "bad_signer.json"
        bad_signer_p.write_text(json.dumps(bad_signer) + "\n", encoding="utf-8")
        with self.assertRaises(runner.Order4LockTamperError):
            runner.verify_tamper_proof_lock(
                bad_signer_p,
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                w22_report_path=None,
                expected_masks=self.scen_pos["masks"],
                expected_n_boot=self.scen_pos["n_boot"],
            )

        # (f) Wrong canonical_seed -> Order4LockTamperError (kills Opus mutant 'lock seed unchecked')
        bad_seed = dict(base_lock, canonical_seed=runner.CANONICAL_SEED + 1)
        bad_seed_p = tamper_dir / "bad_seed.json"
        bad_seed_p.write_text(json.dumps(bad_seed) + "\n", encoding="utf-8")
        with self.assertRaises(runner.Order4LockTamperError):
            runner.verify_tamper_proof_lock(
                bad_seed_p,
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                w22_report_path=None,
                expected_masks=self.scen_pos["masks"],
                expected_n_boot=self.scen_pos["n_boot"],
                expected_seed=runner.CANONICAL_SEED,
            )

        # (g) Wrong numpy_version or scipy_version -> Order4LockTamperError (Steer 199)
        for v_key in ("numpy_version", "scipy_version"):
            bad_v = dict(base_lock)
            bad_v[v_key] = "0.0.0-mismatch"
            bad_vp = tamper_dir / f"bad_{v_key}.json"
            bad_vp.write_text(json.dumps(bad_v) + "\n", encoding="utf-8")
            with self.assertRaises(runner.Order4LockTamperError) as ctx_v:
                runner.verify_tamper_proof_lock(
                    bad_vp,
                    cache_dir=self.scen_pos["cache_dir"],
                    fasta_path=self.genome["fasta_path"],
                    opp_json_path=self.genome["opp_json_path"],
                    w22_report_path=None,
                    expected_masks=self.scen_pos["masks"],
                    expected_n_boot=self.scen_pos["n_boot"],
                )
            self.assertIn(v_key, str(ctx_v.exception))

        # (h) --create-lock CLI requires explicit --signer & --allow-real-order4-execution (Steer 199)
        runner_script = REPO_ROOT / "investigations" / "tree_of_life" / "exp_a_order4_runner.py"
        cli_lock_out = tamper_dir / "cli_created_lock.json"
        p_miss = subprocess.run(
            [sys.executable, "-O", str(runner_script), "--create-lock", "--lock-out", str(cli_lock_out)],
            capture_output=True, text=True, check=False,
        )
        self.assertNotEqual(p_miss.returncode, 0)
        self.assertFalse(cli_lock_out.exists())
        p_ok = subprocess.run(
            [
                sys.executable, "-O", str(runner_script),
                "--create-lock",
                "--signer", "O.J.R.",
                "--allow-real-order4-execution", "true",
                "--pre-registration-pass", "UNIT_TEST_CLI_LOCK",
                "--lock-out", str(cli_lock_out),
                "--cache-dir", str(self.scen_pos["cache_dir"]),
                "--fasta", str(self.genome["fasta_path"]),
                "--opp-json", str(self.genome["opp_json_path"]),
                "--masks", *[str(m) for m in self.scen_pos["masks"]],
                "--n-boot", str(self.scen_pos["n_boot"]),
            ],
            capture_output=True, text=True, check=False,
        )
        # Note: real w22_report_path defaults to canonical real path in --create-lock when not passed,
        # so verify CLI wrote a valid lock JSON whenever canonical W22 report exists on this host
        if runner.CANONICAL_W22_REPORT.is_file():
            self.assertEqual(p_ok.returncode, 0, f"--create-lock failed: {p_ok.stderr}")
            self.assertTrue(cli_lock_out.is_file())
            cli_ld = json.loads(cli_lock_out.read_text(encoding="utf-8"))
            self.assertEqual(cli_ld["authorized_by"], "O.J.R.")
            self.assertTrue(cli_ld["allow_real_order4_execution"])
            self.assertIn("weft_phase/dsp.py", cli_ld["code_hashes"])

        # (i) 1-byte tamper in dev_border_strata.npz -> Order4LockTamperError
        tampered_cache = tamper_dir / "cache_tampered"
        shutil.copytree(self.scen_pos["cache_dir"], tampered_cache)
        with (tampered_cache / "dev_border_strata.npz").open("ab") as fh:
            fh.write(b"\x00")
        with self.assertRaises(runner.Order4LockTamperError) as ctx2:
            runner.verify_tamper_proof_lock(
                self.scen_pos["lock_path"],
                cache_dir=tampered_cache,
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                w22_report_path=None,
                expected_masks=self.scen_pos["masks"],
                expected_n_boot=self.scen_pos["n_boot"],
            )
        self.assertIn("dev_border_strata.npz", str(ctx2.exception))

    def test_05_validate_only_receipt_ordering_validator_call_and_sigterm_crash(self) -> None:
        """Steers 198 & 202: --validate-only writes no receipt, input faults never waste receipt, validator is called, SIGTERM writes crash_log."""
        rc_dir = self.base_dir / "receipt_test"
        rc_dir.mkdir(exist_ok=True)

        # (a) --validate-only succeeds, verifies inputs, and writes ZERO receipt and ZERO outcomes
        val_rp = rc_dir / "val_only_receipt.json"
        val_out = rc_dir / "val_only_out.json"
        val_res = runner.execute_order4_run(
            synthetic_test_mode=True,
            validate_only=True,
            lock_path=self.scen_pos["lock_path"],
            receipt_path=val_rp,
            checkpoint_dir=rc_dir / "val_ck",
            evidence_dir=rc_dir / "val_ev",
            out_json_path=val_out,
            cache_dir=self.scen_pos["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            masks=self.scen_pos["masks"],
            n_boot=self.scen_pos["n_boot"],
            verbose=False,
        )
        self.assertEqual(val_res["status"], "validated_only")
        self.assertFalse(val_res["real_10_3bp_phase_outcomes_computed"])
        self.assertFalse(val_res["receipt_created"])
        self.assertFalse(val_rp.exists())
        self.assertFalse(val_out.exists())

        # (b) Mutation-killer (Steer 202): runner MUST invoke pipe.validate_order4_inputs before any fit!
        with mock.patch.object(pipe, "validate_order4_inputs", side_effect=runner.Order4InputError("SENTINEL_VALIDATOR_CALLED")) as m_val:
            with self.assertRaises(runner.Order4InputError) as ctx_v:
                runner.execute_order4_run(
                    synthetic_test_mode=True,
                    validate_only=True,
                    lock_path=self.scen_pos["lock_path"],
                    receipt_path=rc_dir / "val_sent_r.json",
                    checkpoint_dir=rc_dir / "val_sent_ck",
                    out_json_path=rc_dir / "val_sent_out.json",
                    cache_dir=self.scen_pos["cache_dir"],
                    fasta_path=self.genome["fasta_path"],
                    opp_json_path=self.genome["opp_json_path"],
                    masks=self.scen_pos["masks"],
                    n_boot=self.scen_pos["n_boot"],
                    verbose=False,
                )
            self.assertIn("SENTINEL_VALIDATOR_CALLED", str(ctx_v.exception))
            self.assertGreaterEqual(m_val.call_count, 1)

        # (c) Steer 198: Wrong expected_counts fails during load/validation BEFORE receipt creation -> receipt NOT wasted!
        bad_cnt_rp = rc_dir / "bad_count_receipt.json"
        with self.assertRaises(runner.Order4InputError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=bad_cnt_rp,
                checkpoint_dir=rc_dir / "bad_cnt_ck",
                out_json_path=rc_dir / "bad_cnt_out.json",
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                masks=self.scen_pos["masks"],
                n_boot=self.scen_pos["n_boot"],
                expected_counts={"bound_B_primary_ts": 999_999_999},
                verbose=False,
            )
        self.assertFalse(bad_cnt_rp.exists(), "Input validation failure must NOT consume single-shot receipt!")

        # (d) Existing receipt hard-refuses repeat runs (Order4RepeatRunError)
        rp = rc_dir / "started_receipt.json"
        lock_info = runner.verify_tamper_proof_lock(
            self.scen_pos["lock_path"],
            cache_dir=self.scen_pos["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            w22_report_path=None,
            expected_masks=self.scen_pos["masks"],
            expected_n_boot=self.scen_pos["n_boot"],
        )
        runner.create_atomic_started_receipt(
            rp, lock_info, checkpoint_dir=rc_dir / "ck", out_json_path=rc_dir / "out.json", mode_label="synthetic_test"
        )
        self.assertTrue(rp.is_file())
        with self.assertRaises(runner.Order4RepeatRunError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=rp,
                checkpoint_dir=rc_dir / "ck",
                out_json_path=rc_dir / "out.json",
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                masks=self.scen_pos["masks"],
                n_boot=self.scen_pos["n_boot"],
                verbose=False,
            )

        # (e) Mid-fit crash AFTER receipt creation preserves 'started' receipt, writes crash_log.json, & refuses retry
        crash_rp = rc_dir / "crash_receipt.json"
        crash_ck = rc_dir / "crash_ck"
        with mock.patch.object(pipe, "fit_order4_cv_and_scores_batch", side_effect=RuntimeError("SIMULATED_MIDFIT_CRASH")):
            with self.assertRaises(RuntimeError):
                runner.execute_order4_run(
                    synthetic_test_mode=True,
                    lock_path=self.scen_pos["lock_path"],
                    receipt_path=crash_rp,
                    checkpoint_dir=crash_ck,
                    out_json_path=rc_dir / "crash_out.json",
                    cache_dir=self.scen_pos["cache_dir"],
                    fasta_path=self.genome["fasta_path"],
                    opp_json_path=self.genome["opp_json_path"],
                    masks=self.scen_pos["masks"],
                    n_boot=self.scen_pos["n_boot"],
                    verbose=False,
                )
        self.assertTrue(crash_rp.is_file())
        self.assertEqual(json.loads(crash_rp.read_text(encoding="utf-8"))["status"], "started")
        self.assertTrue((crash_ck / "crash_log.json").is_file())
        with self.assertRaises(runner.Order4RepeatRunError):
            runner.execute_order4_run(
                synthetic_test_mode=True,
                lock_path=self.scen_pos["lock_path"],
                receipt_path=crash_rp,
                checkpoint_dir=crash_ck,
                out_json_path=rc_dir / "crash_out.json",
                cache_dir=self.scen_pos["cache_dir"],
                fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"],
                masks=self.scen_pos["masks"],
                n_boot=self.scen_pos["n_boot"],
                verbose=False,
            )

        # (f) Steer 198 SIGTERM test: real subprocess receiving SIGTERM during fit writes crash_log.json cleanly!
        sig_rp = rc_dir / "sigterm_receipt.json"
        sig_ck = rc_dir / "sigterm_ck"
        sig_ev = rc_dir / "sigterm_ev"
        sig_out = rc_dir / "sigterm_out.json"
        runner_script = REPO_ROOT / "investigations" / "tree_of_life" / "exp_a_order4_runner.py"
        proc = subprocess.Popen(
            [
                sys.executable, "-O", str(runner_script),
                "--synthetic-test-mode",
                "--lock-path", str(self.scen_pos["lock_path"]),
                "--receipt-path", str(sig_rp),
                "--checkpoint-dir", str(sig_ck),
                "--evidence-dir", str(sig_ev),
                "--out-json", str(sig_out),
                "--cache-dir", str(self.scen_pos["cache_dir"]),
                "--fasta", str(self.genome["fasta_path"]),
                "--opp-json", str(self.genome["opp_json_path"]),
                "--masks", *[str(m) for m in self.scen_pos["masks"]],
                "--n-boot", str(self.scen_pos["n_boot"]),
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        t_wait0 = time.monotonic()
        sent_sig = False
        while time.monotonic() - t_wait0 < 30.0:
            if sig_rp.is_file():
                proc.send_signal(signal.SIGTERM)
                sent_sig = True
                break
            if proc.poll() is not None:
                break
            time.sleep(0.05)
        _so, _se = proc.communicate(timeout=30)
        self.assertTrue(sent_sig, f"Subprocess exited before receipt created: rc={proc.returncode}, stderr={_se}")
        self.assertEqual(proc.returncode, 128 + int(signal.SIGTERM))
        self.assertTrue(sig_rp.is_file())
        self.assertEqual(json.loads(sig_rp.read_text(encoding="utf-8"))["status"], "started")
        crash_log_p = sig_ck / "crash_log.json"
        self.assertTrue(crash_log_p.is_file(), f"SIGTERM did not write crash_log.json; stderr={_se}")
        clog = json.loads(crash_log_p.read_text(encoding="utf-8"))
        self.assertEqual(clog["interrupted_by_signal"], int(signal.SIGTERM))

    def test_06_malformed_inputs_refused_end_to_end(self) -> None:
        """Loader refuses shifted centers, mismatched concordant stratum, identical L/R, sealed chr2, zero PWM."""
        mal_dir = self.base_dir / "malformed"
        mal_dir.mkdir(exist_ok=True)

        # (a) Shifted center_0based -> Order4InputError
        c_shift = mal_dir / "shift"
        shutil.copytree(self.scen_pos["cache_dir"], c_shift)
        with np.load(c_shift / "dev_events_common_contract.npz", allow_pickle=False) as d:
            data = {k: d[k].copy() for k in d.files}
        data["events"][:, 1] += 5
        np.savez_compressed(c_shift / "dev_events_common_contract.npz", **data)
        with self.assertRaises(runner.Order4InputError):
            runner.load_order4_dataset(
                cache_dir=c_shift, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )

        # (b) Mismatched concordant border stratum (drop 1 concordant row) -> Order4InputError
        c_mm = mal_dir / "mismatch_conc"
        shutil.copytree(self.scen_pos["cache_dir"], c_mm)
        with np.load(c_mm / "dev_border_strata.npz", allow_pickle=False) as d:
            bd = {k: d[k].copy() for k in d.files}
        idx_conc = np.flatnonzero(bd["border_stratum"] == 2)
        keep = np.ones(bd["border_stratum"].size, dtype=bool)
        keep[idx_conc[0]] = False
        for k in ("chrom_idx", "center_0based", "tile_500_id", "plant_idx", "bio_idx_or_neg1",
                  "n_plants_any", "border_stratum", "flags_bitmask", "elig_bitmask", "left_reads", "right_reads"):
            bd[k] = bd[k][keep]
        np.savez_compressed(c_mm / "dev_border_strata.npz", **bd)
        with self.assertRaises(runner.Order4InputError):
            runner.load_order4_dataset(
                cache_dir=c_mm, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )

        # (c) Sealed chromosome chr2 inside events .npz -> RuntimeError (tol_guard)
        c_seal = mal_dir / "sealed_chr"
        shutil.copytree(self.scen_pos["cache_dir"], c_seal)
        with np.load(c_seal / "dev_events_common_contract.npz", allow_pickle=False) as d:
            sd = {k: d[k].copy() for k in d.files}
        sd["chrom_names"] = np.array(["chr2", "chr7", "chr4", "chr1"])
        np.savez_compressed(c_seal / "dev_events_common_contract.npz", **sd)
        with self.assertRaises(RuntimeError):
            runner.load_order4_dataset(
                cache_dir=c_seal, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )

        # (d) All-zero motif PWM -> Order4InputError
        zero_opp = mal_dir / "zero_opp.json"
        opp_d = json.loads(self.genome["opp_json_path"].read_text(encoding="utf-8"))
        bg = opp_d["common_contract_opportunity_and_motif"]["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]["tile_bg_acgt"]
        for rec in opp_d["common_contract_opportunity_and_motif"]["extended_motif_footprint_pm15"]["bound_B_primary_unique_coords_E4"]["per_offset_pm15"]:
            rec["A"], rec["C"], rec["G"], rec["T"] = bg[0], bg[1], bg[2], bg[3]
        zero_opp.write_text(json.dumps(opp_d), encoding="utf-8")
        with self.assertRaises(runner.Order4InputError):
            runner.load_motif_pwm_from_opp_json(zero_opp)

        # (e) Identical left_only and right_only border strata -> Order4InputError
        c_lr = mal_dir / "same_lr"
        shutil.copytree(self.scen_pos["cache_dir"], c_lr)
        with np.load(c_lr / "dev_border_strata.npz", allow_pickle=False) as d:
            bd2 = {k: d[k].copy() for k in d.files}
        m_L = bd2["border_stratum"] == 0
        m_C = bd2["border_stratum"] == 2
        keys_1d = ("chrom_idx", "center_0based", "tile_500_id", "plant_idx", "bio_idx_or_neg1",
                   "n_plants_any", "border_stratum", "flags_bitmask", "elig_bitmask", "left_reads", "right_reads")
        # Duplicate left_only rows as right_only
        for k in keys_1d:
            arr_L = bd2[k][m_L]
            arr_R_dup = arr_L.copy()
            if k == "border_stratum":
                arr_R_dup[:] = 1
            bd2[k] = np.concatenate([arr_L, arr_R_dup, bd2[k][m_C]])
        np.savez_compressed(c_lr / "dev_border_strata.npz", **bd2)
        with self.assertRaises(runner.Order4InputError):
            runner.load_order4_dataset(
                cache_dir=c_lr, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )

        # (f) Event coordinate falling onto ineligible base (with matching tile_500_id) -> dropped_unexplained > 0
        c_inel = mal_dir / "inelig_drop"
        shutil.copytree(self.scen_pos["cache_dir"], c_inel)
        with np.load(c_inel / "dev_events_common_contract.npz", allow_pickle=False) as d:
            ed = {k: d[k].copy() for k in d.files}
        with np.load(c_inel / "dev_border_strata.npz", allow_pickle=False) as d:
            bd3 = {k: d[k].copy() for k in d.files}
        # Find an ineligible base inside the first concordant tile
        ci0, tid0 = self.genome["conc_tiles"][0]
        inel_offs = np.flatnonzero(~self.genome["tile_to_e4"][(ci0, tid0)])
        self.assertGreater(inel_offs.size, 0)
        bad_center = tid0 * 500 + int(inel_offs[0])
        m_prim_ev = ((ed["events"][:, 8] & 32) == 0) & ((ed["events"][:, 8] & 128) != 0) & ((ed["events"][:, 9] & 16) != 0)
        idx_first = int(np.flatnonzero(m_prim_ev)[0])
        old_ci, old_cen, old_pl = int(ed["events"][idx_first, 0]), int(ed["events"][idx_first, 1]), int(ed["events"][idx_first, 3])
        ed["events"][idx_first, 0] = ci0
        ed["events"][idx_first, 1] = bad_center
        ed["events"][idx_first, 2] = tid0
        # Update matching concordant row in border_strata so parity passes and zero-drop check fires
        m_bs_match = (
            (bd3["border_stratum"] == 2)
            & (bd3["chrom_idx"] == old_ci)
            & (bd3["center_0based"] == old_cen)
            & (bd3["plant_idx"] == old_pl)
        )
        bs_idx = int(np.flatnonzero(m_bs_match)[0])
        bd3["chrom_idx"][bs_idx] = ci0
        bd3["center_0based"][bs_idx] = bad_center
        bd3["tile_500_id"][bs_idx] = tid0
        np.savez_compressed(c_inel / "dev_events_common_contract.npz", **ed)
        np.savez_compressed(c_inel / "dev_border_strata.npz", **bd3)
        with self.assertRaises(runner.Order4InputError) as ctx_drop:
            runner.load_order4_dataset(
                cache_dir=c_inel, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )
        self.assertIn("dropped_unexplained", str(ctx_drop.exception))

        # (g) Active plant with 0 primary events -> Order4InputError
        c_16p = mal_dir / "missing_plant"
        shutil.copytree(self.scen_pos["cache_dir"], c_16p)
        with np.load(c_16p / "dev_events_common_contract.npz", allow_pickle=False) as d:
            ed4 = {k: d[k].copy() for k in d.files}
        with np.load(c_16p / "dev_border_strata.npz", allow_pickle=False) as d:
            bd4 = {k: d[k].copy() for k in d.files}
        ed4["events"][ed4["events"][:, 3] == 16, 3] = 0
        bd4["plant_idx"][bd4["plant_idx"] == 16] = 0
        np.savez_compressed(c_16p / "dev_events_common_contract.npz", **ed4)
        np.savez_compressed(c_16p / "dev_border_strata.npz", **bd4)
        with self.assertRaises(runner.Order4InputError):
            runner.load_order4_dataset(
                cache_dir=c_16p, fasta_path=self.genome["fasta_path"],
                opp_json_path=self.genome["opp_json_path"], w22_report_path=None,
                expected_counts=None, verbose=False,
            )

    def test_07_e2e_positive_or_1p10_pass_all_7_endpoints_and_outer_tiles(self) -> None:
        """Planted OR~1.10 -> PASS, outer border tiles retained, all 7 endpoints, checkpoints & Steer-192 .npz verified."""
        res = runner.execute_order4_run(
            synthetic_test_mode=True,
            lock_path=self.scen_pos["lock_path"],
            receipt_path=self.scen_pos["receipt_path"],
            checkpoint_dir=self.scen_pos["checkpoint_dir"],
            out_json_path=self.scen_pos["out_json_path"],
            fig_stub_path=self.scen_pos["fig_stub_path"],
            cache_dir=self.scen_pos["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            masks=self.scen_pos["masks"],
            n_boot=self.scen_pos["n_boot"],
            verbose=False,
        )
        # Verdict & positive direction
        self.assertEqual(res["verdict"]["verdict"], "PASS")
        self.assertEqual(res["verdict"]["direction"], "positive")
        self.assertTrue(res["verdict"]["meets_or_min_1p05"])

        # Zero unexplained drops & ~43% outer tiles explicitly resolved (zero silent dropping!)
        ld = res["loader_diagnostics"]
        self.assertEqual(ld["dropped_unexplained"], 0)
        self.assertGreater(ld["left_only_outer_tile_frac"], 0.35)
        self.assertGreater(ld["right_only_outer_tile_frac"], 0.35)
        self.assertGreater(ld["left_only_events_union"], ld["left_only_events_in_concordant_tiles"])
        self.assertGreater(ld["right_only_events_union"], ld["right_only_events_in_concordant_tiles"])

        # All 4 masks checkpointed
        ck_dir = self.scen_pos["checkpoint_dir"]
        for mr in (10, 7, 8, 15):
            self.assertIn(f"pm{mr}", res["primary_results_by_mask"])
            self.assertTrue((ck_dir / f"mask_pm{mr}.json").is_file())
        self.assertTrue((ck_dir / "border_breakdowns_pm10.json").is_file())

        # Read-depth & tissue breakdowns populated (Steer 183)
        bd = res["border_breakdowns_pm10"]
        self.assertIn("concordant_tile_restricted_sensitivity", bd)
        for rb in ("reads_1", "reads_2_3", "reads_ge4"):
            self.assertIn(rb, bd["by_read_depth"])
        for t_nm in TISSUES:
            self.assertIn(t_nm, bd["by_tissue"])
            self.assertEqual(bd["by_tissue"][t_nm]["mode"], "full_border_gate")

        # All 7 secondary endpoints populated & checkpointed (Steer 179)
        expected_eps = (
            "thinned_10kb",
            "bound_B_inv_m_coord",
            "singleton_1p1t",
            "bound_B_strict",
            "bound_C_ts",
            "bound_C_all",
            "clean_bound_B_ts",
        )
        for ep in expected_eps:
            self.assertIn(ep, res["secondary_endpoints"])
            self.assertTrue((ck_dir / f"endpoint_{ep}.json").is_file())
            self.assertGreater(res["secondary_endpoints"][ep]["metadata"]["n_events"], 0)

        # Thinned spacing >= 10,000 bp strictly verified
        thin_meta = res["secondary_endpoints"]["thinned_10kb"]["metadata"]["thinning_details"]
        self.assertGreaterEqual(thin_meta["min_observed_same_chrom_spacing_bp"], 10_000)

        # Receipt transitioned to completed & Stipulation-S1 figure stub written
        rec = json.loads(self.scen_pos["receipt_path"].read_text(encoding="utf-8"))
        self.assertEqual(rec["status"], "completed")
        self.assertEqual(rec["final_verdict"], "PASS")
        self.assertTrue(self.scen_pos["fig_stub_path"].is_file())

        # Steer 199: lock path in saved spec & stub MUST be EXP_A_ORDER4_EXECUTION_LOCK.json (never DEV_AUTHORIZED)
        self.assertTrue(res["frozen_spec"]["order4_auth_lock_path"].endswith("EXP_A_ORDER4_EXECUTION_LOCK.json"))
        self.assertNotIn("EXP_A_ORDER4_DEV_AUTHORIZED", res["frozen_spec"]["order4_auth_lock_path"])
        stub_data = json.loads(self.scen_pos["fig_stub_path"].read_text(encoding="utf-8"))
        self.assertTrue(stub_data["execution_lock_path"].endswith("EXP_A_ORDER4_EXECUTION_LOCK.json"))

        # Steers 194, 196, 197, 200: honest wording, corrected OR, Ruling-A range, non_gating_conflicts
        self.assertNotIn("rules out", bd["steer183_interpretation_caveat"].lower())
        self.assertIn("artefact or noisy single-border calls", bd["steer183_interpretation_caveat"].lower())
        self.assertIn("or_corrected", res["verdict"])
        self.assertIn("or_corrected_ci95_low", res["verdict"])
        self.assertIn("or_corrected_ci95_high", res["verdict"])
        self.assertIn("non_gating_conflicts", res)
        self.assertIn("numpy_version", res["runtime_environment"])
        self.assertIn("scipy_version", res["runtime_environment"])

        # Steer 192 [BLOCKING]: verify EVERY mask, endpoint, and breakdown has a SHA256-verified `.npz`
        # and EVERY gate recomputes BIT-IDENTICALLY directly from the saved `.npz` file alone!
        ev_arch = res["evidence_archive"]
        for mr in (10, 7, 8, 15):
            mk = f"pm{mr}"
            ev_rec = ev_arch["masks"][mk]
            ev_p = Path(ev_rec["path"])
            self.assertTrue(ev_p.is_file())
            self.assertEqual(tg.sha256_file(ev_p), ev_rec["sha256"])
            with np.load(ev_p, allow_pickle=False) as z:
                for req_arr in (
                    "freqs", "freqs_bp", "periods_bp", "oof_dll_per_freq", "per_rival_gains",
                    "blk_ids", "block_k", "U_blk_full", "V_blk_full", "K3_blk_full", "K4_blk_full",
                    "beta_fold", "beta_nuis", "U_plant_full", "V_plant_full",
                    "border_psi_left", "border_psi_right", "border_psi_conc", "border_block_ids",
                ):
                    self.assertIn(req_arr, z.files, f"Missing {req_arr} in {ev_p.name}")
                self.assertEqual(z["oof_dll_per_freq"].shape, (1, 91))
                self.assertEqual(z["per_rival_gains"].shape, (1, 76))
            recomp = pipe.recompute_gates_from_evidence_npz(ev_p)
            orig = res["primary_results_by_mask"][mk]
            self.assertEqual(recomp["waterfall"], orig["waterfall"])
            for dk in (
                "col1_z_block", "col1_p_block", "col1_or_hat", "col1_or_ci95",
                "col2_oof_delta_ll_per_event_mean", "col3_observed_margin_mean",
                "col3_lb_percentile_mean", "col3_lb_studentized_mean",
                "col3_strongest_rival_period_median_bp", "col4_lopo_mean_positive_plants",
                "col5_border_status", "col5_or_corrected", "col5_max_artefact_share_uneven",
            ):
                self.assertEqual(recomp["step_diagnostics"][dk], orig["step_diagnostics"][dk], f"Drift in {mk}.{dk}")
            self.assertEqual(recomp["model2_vs_model3"], orig["model2_vs_model3"])

        for ep in expected_eps:
            ev_rec = ev_arch["secondary_endpoints"][ep]
            ev_p = Path(ev_rec["path"])
            self.assertTrue(ev_p.is_file())
            self.assertEqual(tg.sha256_file(ev_p), ev_rec["sha256"])
            recomp_ep = pipe.recompute_gates_from_evidence_npz(ev_p)
            orig_ep = res["secondary_endpoints"][ep]["gate_results"]
            self.assertEqual(recomp_ep["waterfall"], orig_ep["waterfall"])
            self.assertEqual(recomp_ep["step_diagnostics"]["col1_or_hat"], orig_ep["step_diagnostics"]["col1_or_hat"])
            self.assertEqual(recomp_ep["step_diagnostics"]["col3_observed_margin_mean"], orig_ep["step_diagnostics"]["col3_observed_margin_mean"])

        # Recompute border-only breakdowns bit-identically from their `.npz` archives
        bd_ev = ev_arch["border_breakdowns_pm10"]
        self.assertIn("concordant_tile_restricted", bd_ev)
        self.assertIn("read_depth_reads_1", bd_ev)
        for bk, b_obj in (
            ("concordant_tile_restricted", bd["concordant_tile_restricted_sensitivity"]),
            ("read_depth_reads_2_3", bd["by_read_depth"]["reads_2_3"]["border_gate"]),
            ("read_depth_reads_ge4", bd["by_read_depth"]["reads_ge4"]["border_gate"]),
            *[(f"tissue_{tn}", bd["by_tissue"][tn]["border_gate"]) for tn in TISSUES],
        ):
            bp = Path(bd_ev[bk]["path"])
            self.assertTrue(bp.is_file())
            self.assertEqual(tg.sha256_file(bp), bd_ev[bk]["sha256"])
            rec_b = pipe.recompute_border_gate_from_evidence_npz(bp)
            for fk in ("border_status", "beta_corr", "or_corrected", "artefact_share_corr", "max_artefact_share_uneven"):
                self.assertEqual(rec_b[fk], b_obj[fk], f"Border breakdown drift in {bk}.{fk}")

    def test_08_e2e_negative_or_0p91_passes_anti_phase(self) -> None:
        """Planted negative OR~0.91 -> signed PASS with direction='negative_anti_phase'."""
        sc = _write_scenario_events(
            self.genome,
            self.base_dir / "scen_neg",
            a_bio=-0.10,
            g_left=0.0,
            g_right=0.0,
            per_tile_raw=1800,
            seed=1002,
            masks=(10, 7, 8, 15),
            n_boot=200,
        )
        res = runner.execute_order4_run(
            synthetic_test_mode=True,
            lock_path=sc["lock_path"],
            receipt_path=sc["receipt_path"],
            checkpoint_dir=sc["checkpoint_dir"],
            out_json_path=sc["out_json_path"],
            fig_stub_path=sc["fig_stub_path"],
            cache_dir=sc["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            masks=sc["masks"],
            n_boot=sc["n_boot"],
            verbose=False,
        )
        self.assertEqual(res["verdict"]["verdict"], "PASS")
        self.assertEqual(res["verdict"]["direction"], "negative_anti_phase")
        or_pm10 = float(res["primary_results_by_mask"]["pm10"]["step_diagnostics"]["col1_mean_or_hat"])
        self.assertLess(or_pm10, 0.95)

    def test_09_e2e_no_signal_fails(self) -> None:
        """Planted a_bio=0.0 -> FAIL."""
        sc = _write_scenario_events(
            self.genome,
            self.base_dir / "scen_null",
            a_bio=0.0,
            g_left=0.0,
            g_right=0.0,
            per_tile_raw=1600,
            seed=1003,
            masks=(10, 15),
            n_boot=200,
        )
        res = runner.execute_order4_run(
            synthetic_test_mode=True,
            lock_path=sc["lock_path"],
            receipt_path=sc["receipt_path"],
            checkpoint_dir=sc["checkpoint_dir"],
            out_json_path=sc["out_json_path"],
            fig_stub_path=sc["fig_stub_path"],
            cache_dir=sc["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            masks=sc["masks"],
            n_boot=sc["n_boot"],
            verbose=False,
        )
        self.assertEqual(res["verdict"]["verdict"], "FAIL")

    def test_10_e2e_symmetric_border_artefact_fails(self) -> None:
        """Planted symmetric border artefact (a=0, gL=gR=+0.24) -> Col 1-4 pass but Col 5 rejects -> FAIL."""
        sc = _write_scenario_events(
            self.genome,
            self.base_dir / "scen_sym_art",
            a_bio=0.0,
            g_left=0.24,
            g_right=0.24,
            per_tile_raw=1800,
            seed=1004,
            masks=(10, 15),
            n_boot=200,
        )
        res = runner.execute_order4_run(
            synthetic_test_mode=True,
            lock_path=sc["lock_path"],
            receipt_path=sc["receipt_path"],
            checkpoint_dir=sc["checkpoint_dir"],
            out_json_path=sc["out_json_path"],
            fig_stub_path=sc["fig_stub_path"],
            cache_dir=sc["cache_dir"],
            fasta_path=self.genome["fasta_path"],
            opp_json_path=self.genome["opp_json_path"],
            masks=sc["masks"],
            n_boot=sc["n_boot"],
            verbose=False,
        )
        self.assertEqual(res["verdict"]["verdict"], "FAIL")
        wf = res["primary_results_by_mask"]["pm10"]["waterfall"]
        self.assertEqual(int(wf["col1_fixed_score"]["pass_count"]), 1)
        self.assertEqual(int(wf["col5_border_recovery_gate"]["pass_count"]), 0)


def run_1unit_timing_benchmark(
    *,
    n_blocks_per_chr: int = 50,
    conc_tpb: int = 5,
    outer_tpb: int = 4,
    p_e4: float = 0.876,
    per_tile_raw: int = 60,
    n_boot: int = 2000,
    chunk_tiles: int = 300,
) -> dict[str, Any]:
    """Committed 1-unit real-density synthetic timing benchmark (`Steer 184`).

    Simulates ~1,000 concordant tiles (~438 E4_gw candidates/tile matching real W22 v2)
    plus outer left_only/right_only tiles (real DEV: 52% of single-border tiles holding 17% of events), times each stage of `exp_a_order4_runner.py`,
    and projects full-DEV (`44,311` concordant / `~110,000` union tiles, 4 masks + 7 endpoints
    + Steer-183 breakdowns) wall-clock runtime for AWS EC2 Spot box sizing.
    """
    import resource

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="weft_o4_bench_") as td:
        bd = Path(td)
        genome = _build_synthetic_genome_fixture(
            bd,
            n_blocks_per_chr=n_blocks_per_chr,
            conc_tpb=conc_tpb,
            outer_tpb=outer_tpb,
            p_e4=p_e4,
            seed=202699,
        )
        sc = _write_scenario_events(
            genome,
            bd / "scen",
            a_bio=0.10,
            per_tile_raw=per_tile_raw,
            seed=999,
            masks=(10,),
            n_boot=n_boot,
        )

        t1 = time.monotonic()
        ds = runner.load_order4_dataset(
            cache_dir=sc["cache_dir"],
            fasta_path=genome["fasta_path"],
            opp_json_path=genome["opp_json_path"],
            w22_report_path=None,
            expected_counts=None,
            verbose=False,
        )
        t_load = time.monotonic() - t1

        grid, pi = pipe.build_order4_projectors(mask_radii=(10,))
        u_ch = [ds.chrom_names[int(ci)] for ci in ds.union_tile_chrom_idx.tolist()]
        p_ch = [u_ch[int(i)] for i in ds.primary_tile_indices_in_union.tolist()]
        u_src = runner.VectorizedPackedTileSource(
            ds.union_tile_seq_packed,
            ds.union_tile_e4_mask,
            ds.pwm_pm15,
            ds.union_tile_block_idx,
            pi,
            tile_imm31_mask=ds.union_tile_imm31_mask,
            d3mer_147_cache=ds.union_tile_d3mer_cache,
            include_outer_pm15_comp=True,
            tile_chroms=u_ch,
        )
        p_src = runner.VectorizedPackedTileSource(
            ds.union_tile_seq_packed[ds.primary_tile_indices_in_union],
            ds.union_tile_e4_mask[ds.primary_tile_indices_in_union],
            ds.pwm_pm15,
            ds.primary_tile_block_idx,
            pi,
            tile_imm31_mask=ds.union_tile_imm31_mask[ds.primary_tile_indices_in_union],
            d3mer_147_cache=ds.union_tile_d3mer_cache[ds.primary_tile_indices_in_union],
            include_outer_pm15_comp=True,
            tile_chroms=p_ch,
        )

        t2 = time.monotonic()
        cv_scores = pipe.fit_order4_cv_and_scores_batch(
            p_src,
            [ds.primary_events_on_primary_tiles],
            ds.primary_cv_info,
            grid,
            mask_radius=10,
            n_plants=N_PLANTS,
            l2_penalty=pipe.NUISANCE_L2_STABILIZER,
            warm_start=None,
            r_batch=1,
            chunk_tiles=chunk_tiles,
            include_model3=True,
            exact_oof_f0=True,
            exact_oof_all_freqs=True,
        )
        t_cv = time.monotonic() - t2

        t3 = time.monotonic()
        sd_f0 = float(cv_scores["sd_within"][grid.f0_index])
        b_res = pipe.evaluate_border_recovery_gate(
            u_src,
            ds.left_only_union,
            ds.right_only_union,
            ds.concordant_union,
            n_blocks=int(ds.union_uniq_blocks.size),
            sd_within_f0=sd_f0,
            mask_radius=10,
            f0_idx=int(grid.f0_index),
            alpha=pipe.ALPHA_TWO_SIDED,
            l2_nuisance=pipe.NUISANCE_L2_STABILIZER,
            chunk_tiles=chunk_tiles,
        )
        t_border = time.monotonic() - t3

        t4 = time.monotonic()
        pipe.evaluate_order4_gates(
            cv_scores,
            ds.primary_cv_info,
            grid,
            pi,
            ds.plant_names,
            border_gate_results=b_res,
            alpha=pipe.ALPHA_TWO_SIDED,
            n_boot_spec=n_boot,
            seed=runner.CANONICAL_SEED,
        )
        t_gates = time.monotonic() - t4

        t5 = time.monotonic()
        runner._run_secondary_endpoint(
            ds,
            "singleton_1p1t",
            u_src,
            grid,
            pi,
            mask_radius=10,
            n_boot_spec=n_boot,
            chunk_tiles=chunk_tiles,
            seed=runner.CANONICAL_SEED,
            include_outer_pm15_comp=True,
            border_row_mask=None,
        )
        t_sec1 = time.monotonic() - t5

        n_pt = int(p_src.n_tiles)
        n_ut = int(u_src.n_tiles)
        cands_p = int(p_src.tile_sizes.sum())
        cands_u = int(u_src.tile_sizes.sum())
        scale_p = 44_311.0 / float(n_pt)
        scale_u = 100_000.0 / float(n_ut)  # ~95-110k real union tiles (44.3k conc U 77.4k L U 77.7k R)
        # 4 masks: CV+Model3 on 44,311 tiles + full union border gate + 2000-boot gates (blocks scale ~34x on real DEV)
        proj_4masks_sec = 4.0 * (t_cv * scale_p + t_border * scale_u + t_gates * 34.0)
        # 7 secondary endpoints (~5.6x primary tile-equiv without Model3) + 5 secondary/breakdown union border gates
        proj_sec_sec = 5.6 * (t_sec1 * scale_p) + 6.0 * (t_border * scale_u)
        proj_load_sec = 180.0  # W22 v2 FASTA gzip stream + 6 .npz unpack + d3mer cache
        proj_total_sec = proj_4masks_sec + proj_sec_sec + proj_load_sec
        rss_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6

    summary = {
        "bench_conc_tiles": n_pt,
        "bench_conc_cands": cands_p,
        "bench_cands_per_tile": round(cands_p / max(n_pt, 1), 1),
        "bench_union_tiles": n_ut,
        "bench_union_cands": cands_u,
        "t_load_sec": round(t_load, 2),
        "t_cv_model3_1mask_sec": round(t_cv, 2),
        "t_union_border_1mask_sec": round(t_border, 2),
        "t_gates_2000boot_sec": round(t_gates, 2),
        "t_1_secondary_ep_sec": round(t_sec1, 2),
        "proj_4masks_min": round(proj_4masks_sec / 60.0, 1),
        "proj_7sec_and_breakdowns_min": round(proj_sec_sec / 60.0, 1),
        "proj_total_min": round(proj_total_sec / 60.0, 1),
        "proj_total_hours": round(proj_total_sec / 3600.0, 2),
        "bench_peak_rss_gb": round(rss_gb, 3),
        "bench_wall_sec": round(time.monotonic() - t0, 2),
    }
    print(json.dumps(summary, indent=2), flush=True)
    return summary


if __name__ == "__main__":
    if "--benchmark" in sys.argv:
        run_1unit_timing_benchmark()
    else:
        unittest.main()
