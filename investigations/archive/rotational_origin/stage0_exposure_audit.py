"""Stage 0a — Programmatic Prior-Exposure Audit & Split Lock (`rotational_origin`, DEV Only).

Zero biological outcomes are read. Inspects repository scripts and split manifests to record:
  1. Every chromosome/map previously exposed across `weft-phase` (`human`, `yeast`, `dm6`, `ce11`, `mouse`).
  2. Orthology-safe single-axis split assignments for `ROTATIONAL_ORIGIN_PLAN.md`.
  3. Access/permission classification for human pedigree & sperm datasets (open vs managed DAC).
  4. Frozen frequency convention (`exact_1_over_10p3` vs `ALL_FREQS[F0_IDX]`).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og

OUT_JSON = REPO_ROOT / "results" / "origin_stage0_exposure_audit.json"


def _scan_tokens(rel_path: str, tokens: tuple[str, ...]) -> dict[str, int]:
    p = REPO_ROOT / rel_path
    if not p.is_file():
        return {"missing": 1}
    txt = p.read_text(encoding="utf-8", errors="ignore")
    return {t: txt.count(t) for t in tokens}


def main() -> None:
    guard_info = og.enforce_origin_dev_lock()

    prior_fly_scripts = {
        "investigations/translational_positioning/run_stage2_dev.py": _scan_tokens(
            "investigations/translational_positioning/run_stage2_dev.py",
            ("chr2L", "chr2R", "chr3L", "chr3R", "chrX", "S2_nucleosome_map"),
        ),
        "pilot/run_v2_track5_cross_phylum.py": _scan_tokens(
            "pilot/run_v2_track5_cross_phylum.py",
            ("DM6_CHROMS", "chr2L", "chr2R", "chr3L", "chr3R", "chrX", "GSE267055"),
        ),
        "pilot/track5_cross_phylum_uv.py": _scan_tokens(
            "pilot/track5_cross_phylum_uv.py",
            ("DM6_CHROMS", "chr2L", "chr2R", "chr3L", "chr3R", "chrX", "GSE267055"),
        ),
    }

    local_germline_dir = Path("/home/oliver/code/WEFT/data/germline")
    local_germline_files = []
    if local_germline_dir.is_dir():
        for entry in sorted(local_germline_dir.iterdir()):
            if entry.is_file():
                low = entry.name.lower()
                blocked = ("chr18" in low) or ("chr20" in low)
                local_germline_files.append({
                    "name": entry.name,
                    "size_mb": round(entry.stat().st_size / (1024 * 1024), 2),
                    "origin_guard_status": "HARD_BLOCKED_HELD_OUT" if blocked else "DEV_OR_REF",
                })

    payload = {
        "stage": "STAGE0_EXPOSURE_AUDIT",
        "outcome_data_read": False,
        "guard_info": guard_info,
        "frozen_frequency_convention": {
            "mode": og.ORIGIN_F0_MODE,
            "f0_inv_bp": og.ORIGIN_F0_INV_BP,
            "period_bp": 10.3,
            "corduroy_grid_f0_inv_bp": og.CORDUROY_GRID_F0_INV_BP,
            "corduroy_grid_period_bp": round(1.0 / og.CORDUROY_GRID_F0_INV_BP, 4),
            "abs_delta_inv_bp": round(og.ORIGIN_F0_GRID_DELTA_INV_BP, 8),
        },
        "species_exposure_and_split_lock": {
            "human_hg38": {
                "split_source": "splits/human_chrom_splits.tsv",
                "dev_chroms": guard_info["human_splits"]["dev_chroms"],
                "val_dev_sealed": guard_info["human_splits"]["val_dev_chroms"],
                "vault_final_sealed": guard_info["human_splits"]["vault_final_chroms"],
                "prior_exposure": "1000G chr22 DEV, chr18 VAL_DEV (spent), chr20 VAULT_FINAL (spent); somatic/UV/cfDNA/PRO-seq across all 3 legacy splits.",
                "origin_role": "Calibration / mutational-input arm ONLY (DEV 11 autosomes; chr18 & chr20 hard-blocked).",
            },
            "saccharomyces_cerevisiae": {
                "split_source": "splits/yeast_chrom_splits.tsv",
                "dev_chroms": guard_info["yeast_splits"]["dev_chroms"],
                "val_dev_sealed": guard_info["yeast_splits"]["val_dev_chroms"],
                "vault_final_sealed": guard_info["yeast_splits"]["vault_final_chroms"],
                "build_crosswalk": "sacCer2 -> sacCer3 1-to-1 chromosome identity only (14/16 differ in length by -7..+362 bp within <1%; see origin_stage0_staging_manifest.json)",
                "prior_exposure": "GSE36063 H4S47C DEV dyads already staged locally for template/benchmark checks; phylogenetic ordered-pair outcomes UNEXPOSED.",
                "origin_role": "Pillar 1 DEV clade (ordered-pair test strictly on 8 DEV chromosomes; orthologous windows in S. paradoxus/S. mikatae/S. jurei/S. kudriavzevii/S. uvarum inherit exact DEV/VAL_DEV/VAULT_FINAL chromosome assignment).",
                "chemical_map_separation": {
                    "H4S47C": "GSE36063 (local staged DEV)",
                    "H3Q85C": "GSE97290 (separate assay; NEVER pooled with H4S47C)",
                },
            },
            "schizosaccharomyces_pombe": {
                "prior_exposure": "None in repo.",
                "origin_role": "Stage-1 H4S47C cross-species physical calibration ONLY (GSE46975; corrected from typo GSE57179).",
            },
            "drosophila_melanogaster_dm6": {
                "prior_exposure_scan": prior_fly_scripts,
                "invalid_legacy_proposal": "dm6 chr3L as fresh VAULT_FINAL is RETIRED/WITHDRAWN (chr2L/chr3L exposed in translational_positioning DEV; all 5 major arms exposed in Track 5 UV).",
                "origin_role": "Mapped-vs-masked calibration arm (Langley 2014 reproduction on S2 map) — NOT a fresh VAULT_FINAL holdout.",
                "stage3_unexposed_transfer_clade": "Non-dm6 closed drosophilid clade from Kim et al. 2021 (PRJNA675888), reserved unopened until post-AUDIT 1b.",
            },
            "brassicaceae_pillar2": {
                "dev_loss_transition": "Eutrema salsugineum (with retained close sister Schrenkiella parvula + A. thaliana, A. lyrata, C. rubella + Aethionema arabicum outgroup).",
                "stage3_sealed_holdout_transition": "Conringia planisiliqua (independent CMT3/gbM loss; HARD-BLOCKED by origin_guard.py — zero downloads or reads until Stage 3).",
                "prior_exposure": "None in repo.",
            },
        },
        "human_pedigree_and_sperm_access_inventory": {
            "ceph_3gen_quinlan_2019": {
                "access": "OPEN (GitHub raw TSV)",
                "url": "https://github.com/quinlan-lab/ceph-dnm-manuscript",
                "stage0_staged": True,
                "note": "Check exact callable territory and family structure before Stage-2 J(mu).",
            },
            "decode_halldorsson_2019_aau1043": {
                "access": "OPEN_SUPPLEMENT_BROWSER_REQUIRED (403 to automated HEAD)",
                "url": "https://www.science.org/doi/suppl/10.1126/science.aau1043/suppl_file/aau1043_datas5_revision1.tsv",
                "stage0_staged": False,
                "note": "Verify overlap with Jonsson 2017 & site-level callability before pooling.",
            },
            "genomics_england_2025_garcia_salinas": {
                "access": "MANAGED_ACCESS (GEL Research Environment TRE)",
                "doi": "10.1038/s41467-025-59750-x",
                "stage0_staged": False,
            },
            "neville_2025_sperm_nanoseq": {
                "access": "MANAGED_ACCESS (EGA EGAD00001015590 / EGAD00001015592)",
                "doi": "10.1038/s41586-025-09448-3",
                "stage0_staged": False,
            },
            "qin_2026_infant_wgs": {
                "access": "RESTRICTED_COHORT (summary/application required)",
                "doi": "10.1038/s41591-026-04585-2",
                "stage0_staged": False,
            },
        },
        "local_weft_germline_dir_audit": local_germline_files,
        "physical_assay_separation_policy": {
            "H4S47C": ["mouse GSE82127", "human GSE296340 (-1 bp shift)", "S. cerevisiae GSE36063", "S. pombe GSE46975"],
            "H3Q85C": ["S. cerevisiae GSE97290"],
            "MNase": ["human GSE36979", "mouse GSE82127 MNase", "D. melanogaster S2"],
            "rule": "Never pool distinct cleavage chemistries in a single reference benchmark or training set.",
        },
    }

    og.write_json_atomic(OUT_JSON, payload)
    print(f"Saved {OUT_JSON}")
    print(f"  Human DEV: {len(payload['species_exposure_and_split_lock']['human_hg38']['dev_chroms'])} chroms (chr18/chr20 hard-blocked)")
    print(f"  Yeast DEV: {len(payload['species_exposure_and_split_lock']['saccharomyces_cerevisiae']['dev_chroms'])} chroms")
    print(f"  Pillar 2 holdout SEALED: {guard_info['reserved_pillar2_holdout']}")


if __name__ == "__main__":
    main()
