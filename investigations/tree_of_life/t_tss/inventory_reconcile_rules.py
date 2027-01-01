"""Declarative Wave-2 reconciliation rules for Exp T-TSS Stage-0 master inventories.

Pure metadata reconciliation (ZERO biological outcomes, ZERO vault reads, ZERO AST
``assert`` statements; ``python3 -O`` safe). Consolidates the 8 Wave-1 raw TSVs with
all verified Wave-2 adversarial catches (``WAVE2_ADV_1``..``WAVE2_ADV_4``).
"""
from __future__ import annotations

from typing import Any

SPECIES_RAW_COLS: tuple[str, ...] = (
    "record_id", "clade_group", "ncbi_taxid", "species_name", "strain_or_accession",
    "assembly_accession_and_version", "annotation_version", "tss_accession", "tss_assay",
    "tss_sample_and_condition", "physical_map_accession", "physical_map_assay",
    "physical_map_sample_and_condition", "biological_replicates", "coordinate_and_resolution",
    "processed_and_raw_availability", "verified_urls_and_sizes", "existing_local_assets",
    "prior_exposure_and_split_status", "expected_compatibility", "evidence_state",
    "evidence_source", "specific_blockers", "proposed_resolution",
)
SPECIES_EXTRA_COLS: tuple[str, ...] = ("target_objective_role", "tss_evidence_state", "physical_map_evidence_state")
SPECIES_OUT_COLS: tuple[str, ...] = SPECIES_RAW_COLS + SPECIES_EXTRA_COLS

PAIRS_COLS: tuple[str, ...] = (
    "pair_id", "clade_system", "species_or_population_pair", "evolutionary_relationship",
    "tss_compatibility", "physical_measurement_compatibility", "alignment_and_orthology_resources",
    "expected_ortholog_availability_and_evidence", "independent_evolutionary_contrast",
    "major_confounds", "likely_attrition_risks", "proposed_scientific_endpoint",
    "evidence_state", "priority_rank_and_tier", "justification",
    "missing_information_before_promotion", "preliminary_disposition",
)

ALLOWED_EVIDENCE_STATES: frozenset[str] = frozenset(
    {"VERIFIED", "PARTIALLY_VERIFIED", "UNVERIFIED_LEAD", "INCOMPATIBLE", "BLOCKED_BY_PRIOR_EXPOSURE"}
)
ALLOWED_OBJECTIVE_ROLES: frozenset[str] = frozenset(
    {"OBJ1_CALIBRATION_ONLY", "OBJ2_PHYSICAL_TRANSFER", "OBJ3_MAP_FREE_ATLAS", "OBJ4_EVO_PHYSICAL", "QUARANTINED_EXCLUDED"}
)

DISP_GO_VERIFIED = "GO — INVENTORY VERIFIED"
DISP_GO_COND_CAL = "GO — CONDITIONAL ON ESTIMATOR CALIBRATION"
DISP_GO_ENG_REQ = "GO — ADDITIONAL DATA ENGINEERING REQUIRED"
DISP_HOLD_POWER = "HOLD — POWER OR IDENTIFIABILITY UNRESOLVED"
DISP_CALIB_ONLY = "CALIBRATION ONLY"
DISP_STOP_FUND = "STOP — FUNDAMENTAL LIMITATION"
ALLOWED_DISPOSITIONS: frozenset[str] = frozenset(
    {DISP_GO_VERIFIED, DISP_GO_COND_CAL, DISP_GO_ENG_REQ, DISP_HOLD_POWER, DISP_CALIB_ONLY, DISP_STOP_FUND}
)

# Canonical species-level NCBI TaxID normalization (resolves all 9 Wave-2 TaxID conflicts)
CANONICAL_TAXID_MAP: dict[str, str] = {
    "559292": "4932", "237561": "5476", "284592": "4959", "402676": "4897",
    "483514": "4899", "284591": "4952", "564608": "38833", "381124": "4577",
    "39947": "4530", "112509": "4513",
}

# Redundant cross-agent duplicate species dropped in favor of specialist rows (52 rows)
DROP_SPECIES_RECORD_IDS: frozenset[str] = frozenset(
    {
        "D_SAC_001", "D_SAC_002", "D_SAC_003", "D_SAC_004", "D_SAC_005", "D_SAC_006",
        "D_SAC_007", "D_SAC_008", "D_SAC_010", "D_SAC_011", "D_SAC_012", "D_SAC_013",
        "D_SAC_014", "D_FUN_007", "D_FUN_008", "D_FUN_014",
        "D_ART_001", "D_ART_002", "D_ART_003", "D_ART_004", "D_ART_005", "D_ART_006",
        "D_NEM_001", "D_VER_001", "D_VER_002", "D_VER_009", "D_VER_012", "D_VER_013",
        "D_VER_014", "D_VER_015", "D_VER_016", "D_MET_001", "D_MET_005", "MET_INV_02",
        "D_ARC_001", "D_ARC_002", "D_ARC_003", "D_ARC_004", "D_ARC_005", "D_ARC_006",
        "D_ARC_007", "D_ARC_008", "D_ARC_009", "D_ARC_010", "D_ARC_011", "D_ARC_012",
        "D_ARC_013", "D_ARC_014", "D_ARC_015", "D_ARC_016", "D_ARC_017", "D_ARC_020",
    }
)


def _sp_patch(ev: str, role: str, tss_ev: str, phys_ev: str, **extra: str) -> dict[str, str]:
    out = {
        "evidence_state": ev, "target_objective_role": role,
        "tss_evidence_state": tss_ev, "physical_map_evidence_state": phys_ev,
    }
    out.update(extra)
    return out


SPECIES_PATCHES: dict[str, dict[str, str]] = {
    # 1. Whole-genome / legacy exposed calibration anchors
    "YEA_SCER_CALIB": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        ncbi_taxid="4932",
        prior_exposure_and_split_status="WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY (cal_c1_yeast_trna.py read all 16 chroms chrI-XVI of R64 + GSE97290 H3Q85C with 0 split filter; mask cal_c1's 82 orthologs in sister VAULT_FINAL)",
    ),
    "YEA_SPOM_CALIB": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY (chrI-III exposed in Origin/Cal C1/Hermes/pos_lab)",
    ),
    "MET_DRO_01": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (dm6 whole-genome exposed in Track 5 v2 / translational_positioning / Dreos 2016)",
    ),
    "MET_DRO_02": _sp_patch("BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "PARTIALLY_VERIFIED"),
    "MET_NEM_01": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (ce11 exposed in Track 5 UV GSE280347; Tier-1 #3b locks chrI,III VAULT)",
    ),
    "C22_atha_col0_calibration": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        physical_map_accession="GSE64397/PRJNA270886 (rosette leaf PE-MNase + matched naked gDNA control, 15.4 GB) + GSE94377/PRJNA472593 (cells, 305 MB midpoints) + PRJEB83278 (seedling PE-MNase)",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (TAIR10 whole-genome exposed in Origin Pillar 2; targeted FLC-only MNase purged; use GSE64397 + naked gDNA)",
    ),
    "C23_atha_natural_accessions": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "PARTIALLY_VERIFIED", "INCOMPATIBLE",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (Col-0 TAIR10 substrate exposed in Origin Pillar 2; 4 accessions TSS-only)",
    ),
    "C24_brassicaceae_relatives": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "QUARANTINED_EXCLUDED", "INCOMPATIBLE", "INCOMPATIBLE",
        prior_exposure_and_split_status="BLOCKED_BY_PRIOR_EXPOSURE (atha/alyr/bole exposed in Origin Pillar 2; Conringia planisiliqua HARD-BLOCKED)",
    ),
    # 2. Human hg38 DEV & Mouse mm10 DEV calibration upgrades (WAVE2_ADV_2)
    "MET_MAM_01": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        tss_accession="GSE60453 (K562/GM12878 GRO-cap, 49.1 MB tar) + GSE135498 (K562 csRNA-seq) + GSE110638 (K562 PRO-cap)",
        physical_map_accession="GSE266494 (PRJNA1107337, Chen & Pugh 2026 K562 Benzonase-seq: 37 PE runs, 79.41 GB, 1,170.2M PE reads + naked-DNA GSM9848460/SRR39391852; HepG2 GSE267711 is TF ChIP-exo only) + GSE36979 (LCL PE MNase DEV)",
        physical_map_assay="Benzonase-seq PE (10.2 bp rotational cleavage + naked DNA; replaces ENCODE GSE35586 66% CpG miss) & PE-MNase",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (hg38 DEV 11 autosomes ONLY = 51.12% bp; VAL_DEV/VAULT_FINAL permanently spent)",
    ),
    "MET_MAM_02": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (hg38 DEV 11 autosomes ONLY; GSE296340 -1 bp shift locked; VAL_DEV/VAULT spent)",
    ),
    "MET_MAM_03": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "PARTIALLY_VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (hg38 DEV 11 autosomes ONLY; GSM2842967 human brain only 109.0M PE = ~6-12 frags/+1, M_i>=50 wipes >95% promoters; unspecified brain region; n=1)",
    ),
    "MET_MAM_11": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        tss_accession="GSE347543 (PRJNA1530480, Nov 2026 E14 mESC NET-CAGE, n=3 DMSO) + GSE115710 (E14TG2a CAGE, n=2) + GSE342711 (v6.5 PRO-cap) + FANTOM5/EPDnew",
        tss_assay="NET-CAGE / CAGE / PRO-cap (exact E14/129 mESC match to GSE82127)",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (mm9/mm10 DEV 10 autosomes ONLY = 52.10% bp; VAL_DEV/VAULT_FINAL sealed)",
    ),
    "MET_MAM_12": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="ZERO public CAST/129xCAST mESC 5'-cap TSS; Zero-Core-SNP [-50,+15] salvage via GSE347543 E14 NET-CAGE (n=3) + allelic QC via GSE178230 (F121-9 PRO-seq, n=4)",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (mm10 DEV 10 autosomes ONLY; Zero-Core-SNP Frame-F1 salvage ~4,000-4,800 DEV loci, gated on Stage-1A per-allele 120-170 bp depth in 14.01 GB GSE125053)",
    ),
    "MET_MAM_13": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "QUARANTINED_EXCLUDED", "VERIFIED", "INCOMPATIBLE",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (mm10 DEV 10 autosomes ONLY; 0 B6xSPRET BMDM PE-MNase exists publicly)",
    ),
    # 3. Wheat, Maize, Sorghum, Cotton, Rice, Chlamydomonas (WAVE2_ADV_1)
    "C15_taes_cs_subgenomes": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        assembly_accession_and_version="IWGSC RefSeq v2.1 unified remap target (GCF_018294505.1; 14.55 Gb; never mix v1.0 CAGE BEDs with v2.1 MNase!)",
        tss_assay="Raw PE150 CAGE-seq (remapped GSE198284 CS seedling 17.73 GB, MAPQ>=30, AS-XS>=10; reject published HMM CTCs & Bowtie2 unique_best)",
        physical_map_accession="GSE153289 (PRJNA564769, Jordan 2020 PMC7368981: Chinese Spring 2wk leaf PE 2x50 bp DNS-seq, 120.32 GB, 1.75B pairs; PRJNA893232 DROPPED = Aikang 58 cultivar, NOT Chinese Spring!)",
        physical_map_assay="PE 2x50 bp DNS-seq (Light 10U + Heavy 100U, n=2 reps, 0 naked DNA -> Regime 4B coarse-only)",
        physical_map_sample_and_condition="Chinese Spring 2-week Leaf ONLY (GSE153289, 2 reps x 10U/100U; 0 CS root MNase exists after dropping Aikang 58 PRJNA893232)",
        biological_replicates="TSS: n=2 bio reps CS 9d seedling (4 PE150 runs, 17.73 GB); Physical: n=2 bio reps CS 2wk leaf x 2 digests (GSE153289, 4 PE 2x50 bp runs)",
        coordinate_and_resolution="Remap raw GSE198284 CS seedling PE150 CAGE (17.73 GB, MAPQ>=30, AS-XS>=10; reject published HMM CTCs & unique_best) + GSE153289 onto unified IWGSC v2.1; c6id.8xlarge (64 GiB) mandatory (32 GiB OOMs)",
        processed_and_raw_availability="Raw PE150 CS seedling CAGE (17.73 GB) + raw PE 2x50 bp CS leaf DNS-seq GSE153289 (120.32 GB) on ENA; reject published GSE198284 HMM CTCs & unique_best BEDs",
        verified_urls_and_sizes="ENA PRJNA814385 CS seedling CAGE = 17.73 GB (4 runs); ENA PRJNA564769 / GSE153289 CS leaf DNS-seq = 120.32 GB (4 runs, max SRR10098334 ~28.1 GB)",
        expected_compatibility="Conditional Tier 1B / Regime 4B coarse-only (mild 9d seedling vs 14d leaf stage offset; exact rank-2 Helmert contrasts; panel_restricted)",
        evidence_source="GEO SOFT GSE198284 & GSE153289; ENA PRJNA814385 & PRJNA564769; PMC10656477, PMC7368981, WAVE2_ADV_1 (confirmed PRJNA893232=AK58)",
        specific_blockers="(1) 14.55 Gb hexaploid wheat OOMs c6id.4xlarge (32 GiB) -> requires c6id.8xlarge (64 GiB) + pre-built .bt2l; (2) 2x50 bp GSE153289 + 0 naked DNA limits to Regime 4B; (3) ~1,000-1,700 S_indel0 DEV triads (<5,000 standalone)",
        proposed_resolution="Enroll as Regime 4B multi-kingdom Obj 4 panel constituent on unified IWGSC v2.1; run Stage-1A 1-unit benchmark on SRR10098334 (~28.1 GB) on c6id.8xlarge (64 GiB) with rank-2 Helmert contrasts",
    ),
    "C10_zmay_b73_seedling": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (MUST inherit locked W22 v2 TOL_STAGE0_LOCK.json DEV=chr1,4,7,10 ONLY! chr2,5,8 VAL_DEV & chr3,6,9 VAULT_FINAL sealed)",
    ),
    "C11_zmay_b73_rampage_nucort4": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (MUST inherit locked W22 v2 DEV=chr1,4,7,10 ONLY; chr2,5,8 & chr3,6,9 sealed)",
    ),
    "C12_zmay_w22_locked": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "VERIFIED",
        prior_exposure_and_split_status="BLOCKED_BY_PRIOR_EXPOSURE (Exp A W22 v2 TOL_STAGE0_LOCK.json: DEV=chr1,4,7,10 exposed; VAL_DEV/VAULT sealed)",
    ),
    "C13_zmay_a632_nc350_til11": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ3_MAP_FREE_ATLAS", "PARTIALLY_VERIFIED", "INCOMPATIBLE",
        ncbi_taxid="4577",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (intra-species Zea mays cultivars inherit W22 v2 DEV=chr1,4,7,10 ONLY)",
    ),
    "C14_sbic_btx623_rampage_mnase": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "PARTIALLY_VERIFIED", "VERIFIED",
        tss_sample_and_condition="PRJEB42222 decoded (ENA submitted_ftp): n=1 Root (R21/R23) + n=1 Shoot (Sh21/Sh23) in Tx2783 & RTx436; exact seedling age in days unstated; +324,883 SNPs & 36 BTx623 v3.1 inversions -> SNP-mask mandatory",
        specific_blockers="(1) PRJEB42222 decoded as n=1 Root + n=1 Shoot per cultivar (no single-genotype Frame-RepSplit; exact seedling age in days unstated); (2) +324,883 SNPs in RTx436 vs Tx2783 & 36 BTx623 v3.1 inversions",
        proposed_resolution="Match Root-to-Root (PRJEB42222 R21/R23 vs PRJNA952350 ctrl root); mask all Tx2783/RTx436 vs BTx623 SNPs/indels & require R21/R23 <=2 bp agreement; confirm seedling age in days",
    ),
    "C25_garb_cotton_leaf": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        ncbi_taxid="29729",
        strain_or_accession="TSS: Shixiya1 (SXY1, PRJNA507565); MNase: A2-101 (PRJNA529909, PMC11140268) — CULTIVAR MISMATCH",
        tss_accession="PRJNA507565 (PMC6797763 VERIFIED cap-trapped RAMPAGE, 6xN UMI, PE150; SRR8268752 CAGE_Leaf n=1, 13.89 GB) + rescue lead PRJNA542558 SRR9046758 (13.20 GB, verify leaf tissue)",
        specific_blockers="Cultivar mismatch (Shixiya1 vs A2-101 -> SNP mask); n=1 leaf rep unless SRR9046758 verified; PRJNA529909 SRR8837441 8x shallow (23.8M vs 176-203M) & 0 naked DNA; reject 400-nt IGIA merged TSSs",
    ),
    "C18_osat_japonica_sealed": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "QUARANTINED_EXCLUDED", "VERIFIED", "PARTIALLY_VERIFIED",
        ncbi_taxid="4530", species_name="Oryza sativa",
        prior_exposure_and_split_status="HARD_BLOCKED (STOP_AT_INVENTORY pending written O.J.R. B2 ruling on IRGSP-1.0 3-way vs 75/25 split)",
    ),
    "C01_crei_invivo": _sp_patch(
        "VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED",
        specific_blockers="3-way strain mismatch (CC 1609/1690 vs CC-503 vs UCSD -> remap v6.1 & SNP mask); n=1 bio rep (~19-24 frags/W, Tier 2/3, panel_restricted); ~2,800-4,100 DEV units (<5,000 standalone)",
    ),
    "C02_crei_invitro": _sp_patch(
        "VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED",
        physical_map_accession="PRJNA1075298 (SRR28069067, 15.0M PE pairs, 1.72 GB, Mondo 2025 CC-503 in vitro DNA-Nuc-Seq; Wave-2 verified C. reinhardtii, NOT a fungus)",
    ),
    "C19_hvul_morex_tss_only": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE", ncbi_taxid="4513", species_name="Hordeum vulgare"),
    "C08_mpol_tss_only": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE", species_name="Marchantia polymorpha"),
    "C27_gmax_soybean": _sp_patch(
        "VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE",
        tss_accession="GSE302313 (PRJNA1223007) + PRJNA757465 (8 PE STRIPE-seq runs, leaf/root)",
    ),
    # 4. Sea Urchin, 5 GSE342012/342013 Mammals & Pig (WAVE2_ADV_2)
    "D_MET_004": _sp_patch(
        "VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="GSE169227 (PRJNA715756: 9 SE DNAFORM CAGE runs, 36.00 GB, 958.9M reads, 0-48 hpf; Wave-2 verified genuine CAGE; use post-ZGA 18-48 hpf remapped to Spur_5.0; exclude eRNA liftover BED)",
        physical_map_accession="GSE283453 (PRJNA1193689: 15 PE adult female gonad MNase, 67.27 GB, 1,244M PE -> tissue-mismatched housekeeping sensitivity ONLY)",
    ),
    "MET_MAM_05": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="GSE342013 (NaOH-hydrolyzed PE PRO-seq, 3'-end bigWigs & DENR counts, ZERO 1-bp TSS in TXT; 3 shared CD4+ donors; ALL 79/79 ENA Macaque CAGE runs [PRJDB5314+GSE87176] are 100% brain/CNS)",
        physical_map_accession="GSE342012 (PRJNA1505005: Exo-III/streptavidin Micro-C; PMC13692615 fell back to +75 bp SE-like shift -> MUST pass <$1.50 / 23 GB Stage-1A unligated 120-170 bp yield & R_Delta,tr>=0.45 probe)",
        biological_replicates="CD4+: n=6 Micro-C donors (20 runs, 355.75 GB), n=4 PRO-seq donors (7 runs, 18.22 GB), 3 shared CD4+ donors (#4,5,6)",
    ),
    "MET_MAM_06": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ1_CALIBRATION_ONLY", "VERIFIED", "PARTIALLY_VERIFIED",
        assembly_accession_and_version="rheMac10 (Mmul_10, GCF_003339765.1; re-align GSE106578 & GSE87176 [originally MMUL 1.0/rheMac2, 0 bigWigs] natively onto Mmul_10)",
        tss_accession="GSE87176 (64 polyA+ TEX-CAGE brain runs on MMUL 1.0/rheMac2, 0 bigWigs -> raw remap to rheMac10) + PRJDB5314 (15 CNS CAGE runs; 0 non-brain tissues!)",
        tss_sample_and_condition="100% brain/CNS across ALL 79/79 ENA macaque CAGE runs (GSE87176 8 brain regions + PRJDB5314 15 CNS regions; 0 heart/kidney/liver/muscle/blood runs)",
        physical_map_accession="GSE106578 (GSM2842969 brain 180.7M PE + GSM2842973 muscle 183.8M PE; n=1 male, brain region unspecified)",
    ),
    "MET_MAM_07": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="GSE342013 (NaOH-hydrolyzed PE PRO-seq; ZERO ENA Baboon CAGE runs exist -> 100% dependent on Stage-1A PE PRO-seq 5'-end <=2 bp validation!)",
        physical_map_accession="GSE342012 (Exo-III/streptavidin Micro-C, 6 CD4+ donors; gated on <$1.50 Stage-1A unligated 120-170 bp probe)",
        biological_replicates="CD4+: n=6 Micro-C donors (13 runs, 261.92 GB), n=7 PRO-seq donors (9 runs, 29.96 GB), 6 shared CD4+ donors (#3-8)",
    ),
    "MET_MAM_08": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="PRJNA1378173 (NEW DoGA Consortium CAGE Atlas, Apr 2026: 114 runs incl. Spleen & Bone Marrow!) + PRJDB4900 FANTOM5 + Cf_EPDnew + GSE342013 (NaOH PRO-seq, 5 shared CD4+ donors)",
        physical_map_accession="GSE342012 (CD4+ Micro-C, 7 donors, 141.84 GB; gated on <$1.50 Stage-1A unligated 120-170 bp probe)",
        biological_replicates="CD4+: n=7 Micro-C donors (11 runs, 141.84 GB), n=6 PRO-seq donors (12 runs, 35.75 GB), 5 shared donors; DoGA CAGE 114 runs",
    ),
    "MET_MAM_09": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        species_name="Bos taurus",
        assembly_accession_and_version="bosTau9 (ARS-UCD1.2, GCF_002263795.1; Equus caballus split cleanly into MET_MAM_09B_ECAB)",
        tss_accession="PRJEB43235 (NEW BOVREG FAANG CAGE: 109 runs incl. Lymph-node, TB-Lymph, Spleen!) + PRJEB43513 (14 FAANG CAGE runs incl. 2x Spleen) + GSE342013 (NaOH PRO-seq, n=4 donors)",
        physical_map_accession="GSE342012 (CD4+ Micro-C, n=4 donors, 261.79 GB; gated on <$1.50 Stage-1A unligated 120-170 bp probe)",
        biological_replicates="CD4+: n=4 donors (11 Micro-C runs 261.79 GB, 8 PRO-seq runs 29.20 GB); BOVREG FAANG CAGE 109 runs across 6 cattle + PRJEB43513 14 runs",
        specific_blockers="Exo-III/streptavidin Micro-C mononucleosome yield & NaOH PRO-seq 5'-end precision gates (rescued on TSS by BOVREG PRJEB43235 + PRJEB43513 FAANG CAGE!)",
    ),
    "MET_MAM_10": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED",
        species_name="Sus scrofa",
        tss_accession="PRJEB111781 (NEW Pig T2T fetal CAGE atlas, Apr 21 2026: 12 fetal tissues; stage mismatch vs adult GSE106578)",
        tss_assay="CAGE-seq (fetal T2T atlas)",
        proposed_resolution="Include PRJEB111781 fetal CAGE in Stage-2 Map-Free Mammalian Atlas; keep GSE106578 (117.19 GB adult PE-MNase) strictly as stage-mismatched housekeeping sensitivity",
    ),
    # 5. Reconciled fresh metazoan map-free anchors
    "MET_DRO_03": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE", prior_exposure_and_split_status="FRESH_75_25_ELIGIBLE (Origin P1 sequence-only opportunity counts; 0 tip outcomes read)"),
    "MET_DRO_04": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE", prior_exposure_and_split_status="FRESH_75_25_ELIGIBLE (Origin P1 sequence-only opportunity counts; 0 tip outcomes read)"),
    "MET_DRO_05": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE"),
    "MET_DRO_06": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE"),
    "MET_VER_03": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", tss_accession="PRJNA880269 (7-species avian fibroblast CAGE) + GSE328084 + EPDnew Gg_EPDnew"),
    "MET_INV_01": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE"),
    "MET_INV_03": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED"),
    "MET_INV_04": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", specific_blockers="GSE260571 (196.0 GB) Krietenstein/Hsieh Micro-C (<200 bp discard) in ELAV+ neurons vs whole-animal GSE135498 csRNA -> Obj 3 verified; physical sensitivity Stage-1A gated"),
    "MET_MAM_14": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "INCOMPATIBLE"),
    "MET_VER_01": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED"),
    "MET_VER_02": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED"),
    "YEA_KLAC_YAC": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (K. lactis YACs hosted in whole-genome-exposed S. cerevisiae; trans-NRL ceiling benchmark)",
    ),
    "YEA_F1_SCER_SPAR": _sp_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", "OBJ1_CALIBRATION_ONLY", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
        prior_exposure_and_split_status="EXPOSED_CALIBRATION_ONLY (S. cer subgenome whole-genome exposed; GSE18939 SE 34-40 bp n=1 Tier 3 benchmark)",
    ),
    # 6. Yeasts & Non-Model Protists/Fungi (WAVE2_ADV_3)
    "YEA_SPAR_CORE": _sp_patch(
        "VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="PRJNA510689 (nAnT-iCAGE, n=2) + PRJNA390293 (Spealman 2018 TAP-dependent TL-seq, NOT CAGE)",
        physical_map_accession="GSE71929 (PRJNA292493: 3 PE-MNase runs, 21.5M, meiotic 4h KAc — sole PE Saccharomyces map; constitutive stratum) + GSE22211/PRJNA128881 (alias GSE21960: 1 SE 36 bp run -> Tier 3 only)",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (inherit sacCer3 DEV synteny when paired with S. cer; mask cal_c1's 82 orthologs in VAULT_FINAL)",
    ),
    "YEA_SMIK_CORE": _sp_patch(
        "VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        physical_map_accession="GSE71929 (PRJNA292493: 2 PE-MNase runs, 13.6M, meiotic 4h KAc, exact IFO1815) + GSE22211/PRJNA128881 (1 SE 36 bp run, 2.22M -> Tier 3/4 only)",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (inherit sacCer3 DEV synteny; mask cal_c1's 82 orthologs in VAULT_FINAL)",
    ),
    "YEA_SUVA_CORE": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="PRJNA510689 (nAnT-iCAGE, n=2) + PRJNA390293 (TL-seq, NOT CAGE)",
        physical_map_accession="GSE23577 (Tsui 2011: 2 SE 36-40 bp runs, 47.7M -> Tier 3 Matched-Group Aggregate only) + GSE22211/PRJNA128881 (1 SE 36 bp run); 0 PE-MNase exists",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (inherit sacCer3 DEV synteny; mask cal_c1's 82 orthologs in VAULT_FINAL)",
    ),
    "YEA_SKUD_CORE": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ4_EVO_PHYSICAL", "VERIFIED", "PARTIALLY_VERIFIED",
        tss_accession="PRJNA390293 (Spealman 2018 TAP-dependent TL-seq, SE 50 bp, n=2 YPD — NOT CAGE)",
        physical_map_accession="GSE23577 (1 SE 36-40 bp YPD run, 13.6M -> Tier 3 only) + GSE71929 (2 meiotic 9h KAc PE runs, 12.6M, ZP591 ~4% diverged from IFO1802 TL-seq)",
        prior_exposure_and_split_status="PARTIAL_DEV_LOCKED (inherit sacCer3 DEV synteny; mask cal_c1's 82 orthologs in VAULT_FINAL)",
    ),
    "YEA_CALB_CORE": _sp_patch(
        "VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED", ncbi_taxid="5476",
        physical_map_accession="PRJNA980125 (NEW 2023 unmodified WT PE-MNase SRR24826740, 23.8M pairs, 2.59 GB) + PRJNA1390212/GSE314174 (8 PE runs) + PRJNA1574023/GSE358542 (NEW Dec 2026 Chd1 PE-MNase, 8 runs) + GSE22211/PRJNA128881 (1 SE run)",
    ),
    "YEA_LWAL_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", physical_map_accession="GSE22211/PRJNA128881 (1 SE 36 bp run, 2.10M lowest depth -> Tier 3/4 only; 0 PE-MNase)"),
    "YEA_LKLU_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", physical_map_accession="GSE22211/PRJNA128881 (1 SE 36 bp run, 3.56M -> Tier 3 only; 0 PE-MNase)"),
    "YEA_KLAC_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", physical_map_accession="GSE22211/PRJNA128881 (1 SE 36 bp run -> Tier 3 only; 0 PE-MNase)"),
    "YEA_NCAS_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", physical_map_accession="GSE22211/PRJNA128881 (1 SE 36 bp run -> Tier 3 only; 0 PE-MNase)"),
    "YEA_YLIP_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", ncbi_taxid="4952", physical_map_accession="GSE22211/PRJNA128881 (1 SE 36 bp run -> Tier 3 only; 0 PE-MNase)"),
    "YEA_SJAP_CORE": _sp_patch("VERIFIED", "OBJ3_MAP_FREE_ATLAS", "VERIFIED", "PARTIALLY_VERIFIED", ncbi_taxid="4897", physical_map_accession="GSE52170/PRJNA227083 (1 SE 40 bp run, 25.5M -> Tier 3 / coarse Obj 2 only; 0 PE-MNase)"),
    "D_ALV_001": _sp_patch(
        "VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "PARTIALLY_VERIFIED", "VERIFIED",
        tss_accession="PRJNA1048844 (SRR30503809 Cap-seq PE150, 81.7M pairs, SB210, n=1 — sole public 5'-end dataset; molecule-deduplicated 50/50 Poisson split; EXCLUDE circular Zenodo:14048241 V2024_TSSanno.gff3!)",
        physical_map_accession="GSE64061 (PRJNA269988, 100% SB210 exact match: in vivo + in vitro + naked gDNA PE-MNase) + GSE94421 (SB210); DEMOTE GSE77660 (100% CU428 mismatch) to sensitivity; GSE104699 WGA 6mA is SE only",
    ),
    "D_ALV_002": _sp_patch(
        "PARTIALLY_VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "PARTIALLY_VERIFIED", "VERIFIED",
        tss_accession="PRJEB19343: ONLY VK1.5pCap (ERR1827414, 46.94M pairs) is deep veg 5pCap (V3_5pCap ERR1827415 is 57x shallow 0.82M; ERR1827416-418 are autogamy T0/T11); molecule-dedup 50/50 split + VK1∩T0 overlap",
        specific_blockers="20-30 bp 5'-UTRs place +1 100% inside CDS (Table 6 -> A3 coding stratum ONLY); WGD1 lock 4e21542c... has Kish N_eff=18.65 DEV / 8.87 VAULT (secondary Tier F2/A3 arm only, NOT primary Obj 4)",
    ),
    "D_ALV_003": _sp_patch("VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED"),
    "D_ALV_004": _sp_patch("VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED"),
    "D_FUN_001": _sp_patch(
        "VERIFIED", "OBJ2_PHYSICAL_TRANSFER", "VERIFIED", "VERIFIED",
        physical_map_accession="57 PE-MNase runs across 8 studies (PRJNA259408 408M, GSE141676/PRJNA594357 3-sp Rapid PE bridge, PRJNA386896, PRJNA706722, PRJNA1086494) — #1 fresh fungal PE-MNase Obj 2 anchor",
    ),
}


def _make_row(cols: tuple[str, ...], vals: tuple[str, ...]) -> dict[str, str]:
    if len(cols) != len(vals):
        raise ValueError(f"Row tuple length mismatch: {len(vals)} != {len(cols)}")
    return dict(zip(cols, vals))


NEW_SPECIES_ROWS: tuple[dict[str, str], ...] = (
    _make_row(SPECIES_OUT_COLS, (
        "MET_MAM_09B_ECAB", "Metazoa (Mammalia — Perissodactyla)", "9796", "Equus caballus",
        "Primary peripheral blood CD4+ T cells & CD14+ monocytes (n=4 donors)", "EquCab3.0 (GCF_002863925.1)",
        "Ensembl / RefSeq EquCab3.0",
        "GSE342013 (PRJNA1505004: NaOH-hydrolyzed PE PRO-seq, 8 CD4+ runs 27.31 GB; ZERO ENA Horse CAGE runs exist)",
        "PE PRO-seq (NaOH base-hydrolyzed; NOT PRO-cap; 3'-end bigWigs only)", "Primary CD4+ & CD14+ (n=4 donors)",
        "GSE342012 (PRJNA1505005: Exo-III/streptavidin Micro-C, 10 CD4+ runs 145.74 GB, 995M pairs)",
        "Micro-C (Exo-III + streptavidin; PMC13692615 fell back to +75 bp SE-like shift)", "Matched CD4+ & CD14+ (n=4 donors)",
        "n=4 donors (corrected from Wave 1 '6-8')", "0-based; gated on Stage-1A unligated 120-170 bp & PRO-seq 5'-end <=2 bp validation",
        "Raw FASTQs on ENA PRJNA1505004/5005; 0 1-bp TSS in GEO TXT", "CD4+ Micro-C 145.74 GB + PRO-seq 27.31 GB; CD14+ 239.39 GB",
        "None", "FRESH_75_25_ELIGIBLE (0% prior exposure)",
        "Conditional on <$1.50 Stage-1A probe passing BOTH Micro-C mononucleosome yield AND PRO-seq 5'-end precision",
        "PARTIALLY_VERIFIED", "Live ENA PRJNA1505004/5005, GEO GSE342012/342013, PMC13692615, WAVE2_ADV_2",
        "0 independent ENA Horse CAGE runs; NaOH PRO-seq hydrolysis; Exo-III Micro-C mononucleosome depletion",
        "Split cleanly out of MET_MAM_09; defer behind CAGE-anchored Macaque-Dog-Cow unless PRO-seq 5' ends pass Stage-1A",
        "OBJ4_EVO_PHYSICAL", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
    )),
    _make_row(SPECIES_OUT_COLS, (
        "YEA_F1_SCER_SUVA_ATAC", "Fungi (Saccharomycetaceae — Interspecific F1 Hybrid)", "595493",
        "Saccharomyces cerevisiae x Saccharomyces uvarum", "S. cerevisiae x S. uvarum F1 diploid hybrid (30 C YPD)",
        "Diploid concatenated R64 + S. uvarum CBS7001", "SGD R64 + YGOB syntenic orthologs",
        "No F1-hybrid-native TSS; parental S. cer PRJNA483730 + S. uva PRJNA510689/PRJNA390293 (H1 stable-TSS only)",
        "Parental nAnT-iCAGE / TL-seq (restrict to H1 stable-TSS)", "Vegetative YPD 30 C",
        "PRJNA576599 (NEW Wave-2 discovery: n=3 PE ATAC-seq F1 hybrid 97.4M pairs + n=3 S. cer parental 105.0M, 18.0 GB)",
        "PE ATAC-seq (non-MNase sensitivity ONLY — Tn5 insertion bias & NFR skew)", "Vegetative YPD 30 C (n=3 bio reps)",
        "n=3 bio reps (F1 + parental)", "PE mononucleosomal 180-247 bp sensitivity check only (NOT primary MNase/chemical dyad assay)",
        "Raw PE FASTQs on ENA PRJNA576599 (18.0 GB)", "ENA PRJNA576599: 18.0 GB total",
        "R64 + S. uvarum FASTA/GFF in tol_calibration_refs/saccharomyces/",
        "PARTIAL_DEV_LOCKED (S. cer subgenome WHOLE_GENOME_EXPOSED; sensitivity-only cis-accessibility check)",
        "Secondary replicated F1 cis-accessibility sensitivity check ONLY (NOT primary MNase substitute)",
        "PARTIALLY_VERIFIED", "Live ENA fungal census PRJNA576599, WAVE2_ADV_3 §2.2",
        "ATAC-seq Tn5 insertion bias & NFR skew; exposed S. cer subgenome; no F1-native TSS",
        "Retain strictly as secondary replicated F1 cis-accessibility sensitivity arm (never primary Obj 4)",
        "OBJ1_CALIBRATION_ONLY", "PARTIALLY_VERIFIED", "PARTIALLY_VERIFIED",
    )),
)

# Redundant overlapping or cleanly split pair IDs dropped during consolidation
DROP_PAIR_IDS: frozenset[str] = frozenset(
    {"P04_LACHANCEA_SISTER_PHYSICAL", "P08_SCHIZOSACCHAROMYCES_SISTER", "P14_POACEAE_MONOCOT_SISTERS", "PAIR_YEA_02_SPAR_SMIK"}
)


def _pr_patch(ev: str, disp: str, **extra: str) -> dict[str, str]:
    out = {"evidence_state": ev, "preliminary_disposition": disp}
    out.update(extra)
    return out


PAIR_PATCHES: dict[str, dict[str, str]] = {
    # Yeast pairs (WAVE2_ADV_3)
    "PAIR_YEA_01_SCER_SPAR_HYBRID": _pr_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY,
        physical_measurement_compatibility="GSE18939 SE 34-40 bp MNase (n=1 pooled WT hybrid 5.36M -> ~2.68M/allele; A_DW<1e-38, R_Delta,tr<=0.24 -> Tier 3 Matched-Group Aggregate ONLY; Tirosh 2010 got null shifts/dinucleotides; S. cer whole-genome exposed)",
        expected_ortholog_availability_and_evidence="~940 S_indel0 / ~1,440 S_indel_small DEV units (below 5,000 floor)",
        proposed_scientific_endpoint="Calibration / prospective Tier 3 Matched-Group Aggregate Regime 4B benchmark ONLY",
    ),
    "PAIR_YEA_03_SKUD_SUVA": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_GO_COND_CAL,
        physical_measurement_compatibility="GSE23577 SE 36-40 bp MNase (13.6M Skud, 47.7M Suva; SE floor caps R_Delta,tr<=0.236 -> prospective Tier 3 Matched-Group Aggregate Regime 4B ONLY); PRJNA390293 TL-seq",
        expected_ortholog_availability_and_evidence="Regime 3 (~20-25% div): ~235 S_indel0 / ~540 S_indel_small DEV units (multi-kingdom panel constituent)",
        proposed_scientific_endpoint="Prospective Tier 3 Matched-Group Aggregate Regime 4B (multi-kingdom panel + R3 ascertainment check)",
    ),
    "PAIR_YEA_04_SPAR_SUVA": _pr_patch("PARTIALLY_VERIFIED", DISP_GO_COND_CAL, physical_measurement_compatibility="SE 36-40 bp MNase (GSE22211/GSE23577 -> Tier 3 Matched-Group only); Regime 3"),
    "PAIR_YEA_05_LWAL_LKLU": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="GSE22211 SE 36 bp (2.10M Lwal lowest depth -> Tier 3/4 STOP_AT_CEILING) + Regime 4 (40-60 Mya, Frame-H fails!)"),
    "PAIR_YEA_06_SPOM_SJAP": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="Asymmetric exposed S. pombe PE vs S. japonicus SE 40 bp + Regime 4 (200-220 Mya, 0% promoter alignment; Frame-H fails!)"),
    "PAIR_YEA_07_KLAC_YAC_SWAP": _pr_patch("BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY),
    "PAIR_YEA_08_NCAS_SUVA": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="SE 36 bp MNase + Regime 4 (>70 Mya, Frame-H fails)"),
    "PAIR_YEA_09_KLAC_LKLU": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="SE 36 bp MNase + Regime 4 (Frame-H fails)"),
    "PAIR_YEA_10_CALB_YLIP": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="Regime 4 (>300 Mya, 0% promoter alignment -> Obj 2/3 cross-clade transfer only, never Frame-H Obj 4)"),
    "PAIR_YEA_11_SCER_NGLA": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    "PAIR_YEA_12_SPOM_SOCT": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    # Metazoan pairs (WAVE2_ADV_2)
    "PAIR_MET_01": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_GO_ENG_REQ,
        tss_compatibility="GSE342013 NaOH-hydrolyzed PE PRO-seq (0 1-bp TSS in TXT; 0 Baboon ENA CAGE; 79/79 Macaque CAGE = 100% brain -> MUST pass <$1.50 / 23 GB Stage-1A PE PRO-seq 5'-end <=2 bp validation!)",
        physical_measurement_compatibility="GSE342012 Exo-III/streptavidin Micro-C (PMC13692615 fell back to +75 bp SE-like shift -> MUST pass <$1.50 Stage-1A unligated 120-170 bp yield & R_Delta,tr>=0.45 probe; if passes, CD4+ 665.9 GB ~$12-20 Spot)",
        justification="Unexposed ~3-5% diverged catarrhine pair (3 shared Macaque & 6 shared Baboon CD4+ donors) with >=6,000 DEV pairs IF AND ONLY IF <$1.50 Stage-1A probe clears both Micro-C mononucleosome yield and PE PRO-seq 5'-end precision",
    ),
    "PAIR_MET_02": _pr_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY,
        physical_measurement_compatibility="GSE106578 GSM2842967 Human brain only 109.0M PE (~6-12 frags/+1 -> M_i>=50 wipes >95% promoters); brain region unspecified; n=1 male; locked hg38 DEV (51.12%) yields ~1,000-2,000 H1 pairs (<5,000 floor) -> calibration benchmark only",
        expected_ortholog_availability_and_evidence="~16,000 1:1 orthologs -> ~8,180 on hg38 DEV (51.12%) -> ~1,800-3,100 all-brain pairs (M_i>=10) -> ~1,000-2,000 H1 stable-TSS pairs (2.5x-5x below 5,000 floor)",
        likely_attrition_risks="(1) Low GSM2842967 depth (109.0M PE -> M_i>=10 yields R_Delta,tr~0.41); (2) locked hg38 DEV 51.12% caps H1 pairs at ~1,000-2,000; (3) unspecified brain region & n=1 digestion drift",
        missing_information_before_promotion="Verify M_i>=10 depth, 147+-10 bp fragment-length matching, adult male neocortex CAGE (GSE87176 10M/20M PFC/TC/PC/OC remapped to rheMac10), and deeper skeletal muscle control (GSM2842968 174M vs GSM2842973 184M PE)",
    ),
    "PAIR_MET_03": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_GO_ENG_REQ,
        tss_compatibility="CAGE-ANCHORED FALLBACK RESCUED IN WAVE 2: Dog DoGA CAGE (PRJNA1378173, 114 runs incl. spleen/BM) + Cow BOVREG FAANG CAGE (PRJEB43235, 109 runs incl. lymph/spleen) + Macaque CAGE (survives if PRO-seq 5' fails!)",
        physical_measurement_compatibility="GSE342012 CD4+ Micro-C (Macaque-Dog-Cow = 842.6 GB, ~$15-25 Spot; Cow/Horse n=4 donors); gated on <$1.50 / 23 GB Stage-1A unligated 120-170 bp yield & R_Delta,tr>=0.45 probe; pair Frame-H with Tier F2 ATG",
    ),
    "PAIR_MET_04": _pr_patch(
        "BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY,
        tss_compatibility="0 CAST/129xCAST mESC 5'-cap TSS publicly; Zero-Core-SNP [-50,+15] Frame-F1 salvage via GSE347543 E14 NET-CAGE (n=3) + GSE178230 F121-9 PRO-seq allelic balance QC (~4,000-4,800 mm10 DEV loci)",
        physical_measurement_compatibility="GSE125053 (14.01 GB local-ready, 807.2M PE reads, MNase-SSP) on locked mm10 DEV 10 autosomes -> Stage-1A per-allele 120-170 bp depth check",
        major_confounds="(1) Zero public CAST/129xCAST mESC 5'-cap TSS (bypassed via Zero-Core-SNP [-50,+15] anchored on E14 GSE347543 NET-CAGE + GSE178230 allelic balance); (2) MNase-SSP short-TF enrichment; (3) O_allelic(u) SNP sparsity & locked mm10 DEV 10 autosomes only",
        missing_information_before_promotion="Local Stage-1A check on 14.01 GB GSE125053 verifying per-allele 120-170 bp mononucleosome depth M_i on mm10 DEV Zero-Core-SNP [-50,+15] promoters anchored by GSE347543 E14 NET-CAGE + GSE178230 PRO-seq balance",
    ),
    "PAIR_MET_05": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="0 B6xSPRET BMDM PE-MNase exists publicly"),
    "PAIR_MET_06": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="SRP008998 is SE MNase (teleost SE fails per-promoter Obj 4)"),
    "PAIR_MET_07": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, physical_measurement_compatibility="GSE44269 & SRP008998 are SE MNase + >110 Myr teleost Regime 4"),
    "PAIR_MET_08": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND, species_or_population_pair="Drosophila 5-species PHYSICAL-MAP arm (D. mel/sim/ere/ana/pse — 0 matched embryo PE-MNase in 4 sisters)"),
    "PAIR_MET_09": _pr_patch("BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY),
    "PAIR_MET_10": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    "PAIR_MET_11": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    "PAIR_MET_12": _pr_patch("PARTIALLY_VERIFIED", DISP_GO_ENG_REQ),
    # Plant & Algal pairs (WAVE2_ADV_1)
    "P_C01_wheat_ABD_triads": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_GO_ENG_REQ,
        tss_compatibility="Raw remapped GSE198284 CS 9d seedling PE150 CAGE (17.73 GB, MAPQ>=30, AS-XS>=10; reject published HMM CTCs & unique_best)",
        physical_measurement_compatibility="GSE153289 (PRJNA564769, CS 2wk leaf PE 2x50 bp DNS-seq, 120.32 GB, 0 naked DNA -> Regime 4B coarse-only; PRJNA893232 DROPPED = Aikang 58!); requires c6id.8xlarge (64 GiB) + unified IWGSC v2.1",
        independent_evolutionary_contrast="EXACT RANK 2 per triad (Helmert contrasts A-D & (A+D-2B)/sqrt(6)); K_phylo=2 -> panel_restricted",
        expected_ortholog_availability_and_evidence="~1,000-1,700 S_indel0 / ~2,100-3,500 S_indel_small DEV triads (5/7 groups; multi-kingdom panel constituent)",
        likely_attrition_risks="High promoter TE occupancy (78.9% within 2 kb, PMC12177504), 2x50 bp A/B/D cross-mapping loss, and 120.32 GB raw DNS-seq alignment on 14.55 Gb genome (requires c6id.8xlarge 64 GiB)",
        proposed_scientific_endpoint="Obj 4 Regime 4B coarse displacement (rank-2 Helmert contrasts) on 2-week CS leaf GSE153289 10U vs 100U DNS-seq against 9-day CS seedling CAGE on unified IWGSC v2.1",
        justification="100% virgin pure-cis hexaploid nucleus (zero trans-remodeler/NRL/batch confounds across A:B:D subgenomes); genuinely unscooped on +1 dyads; multi-kingdom Obj 4 panel anchor (panel_restricted, K_phylo=2)",
        missing_information_before_promotion="(1) Exact post-MAPQ>=30 & S_indel0 triad count on 5/7 DEV chromosome groups; (2) Stage-1A 1-unit benchmark on 1 GSE153289 CS heavy DNS-seq run SRR10098334 (~28.1 GB) on c6id.8xlarge 64 GiB RAM with pre-built IWGSC v2.1 .bt2l index",
    ),
    "P_C02_wheat_vs_urartu": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_HOLD_POWER,
        physical_measurement_compatibility="POOR DEPTH MATCH: T. aestivum has deep PE DNS-seq (GSE153289 120.3 GB CS; PRJNA893232 excluded = Aikang 58), whereas T. urartu has only n=1 low-depth PE MNase run (PRJNA353049 SRR5096899)",
    ),
    "P_C03_maize_b73_vs_sorghum": _pr_patch(
        "PARTIALLY_VERIFIED", DISP_HOLD_POWER,
        major_confounds="B73 vs locked W22 v2 seal collision (chr2,5,8 VAL_DEV!) + Sorghum Tier-1 #3a straddling (~45-55%); PRJEB42222 n=1 Root + n=1 Shoot/cultivar (+324k SNPs); WGD 2:1 exclusion + Regime 3 (~170-300 S_indel0 DEV singletons)",
        justification="Requires inheriting W22 v2 DEV=chr1,4,7,10 lock on B73 + O.J.R. cross-track split ruling; demoted to Tier 2 post-fractionation 1:1 syntenic singletons + Root-to-Root matching & Tier F1/F2 fallback",
        missing_information_before_promotion="(1) Written O.J.R. ruling on B73/W22 seal inheritance vs Sorghum Tier-1 #3a; (2) exact seedling age in days of PRJEB42222 (n=1 Root + n=1 Shoot already decoded from ENA submitted_ftp) & Tx2783/RTx436 vs BTx623 SNP-free promoter overlap",
    ),
    "P_C04_chlamy_invivo_vs_invitro": _pr_patch(
        "VERIFIED", DISP_GO_VERIFIED,
        major_confounds="3-way strain mismatch (v6.1 remap + SNP mask); n=1 bio rep (~19-24 frags/W, Tier 2/3, panel_restricted); ~2,800-4,100 DEV units (<5,000 standalone) -> local-first (8.34 GB) mechanistic benchmark & Obj 2 panel constituent",
    ),
    "P_C05_maize_b73_vs_rice": _pr_patch("BLOCKED_BY_PRIOR_EXPOSURE", DISP_HOLD_POWER),
    "P_C06_atha_vs_maize_crossclade": _pr_patch("BLOCKED_BY_PRIOR_EXPOSURE", DISP_CALIB_ONLY),
    "P_C07_maize_b73_vs_w22": _pr_patch("BLOCKED_BY_PRIOR_EXPOSURE", DISP_STOP_FUND),
    "P_C08_cotton_A2_vs_D5_F1_AD1": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    "P_C09_soybean_wgd_homeologs": _pr_patch("PARTIALLY_VERIFIED", DISP_GO_COND_CAL),
    "P_C10_poaceae_mapfree_panel": _pr_patch("VERIFIED", DISP_GO_VERIFIED),
    "P_C11_deep_viridiplantae_mapfree": _pr_patch("VERIFIED", DISP_GO_VERIFIED),
    "P_C12_rejected_plant_algal_pairs": _pr_patch("INCOMPATIBLE", DISP_STOP_FUND),
    # Non-Model & Cross-Kingdom pairs from Agent D (WAVE2_ADV_3)
    "P01_APICOMPLEXA_GC_EXTREME": _pr_patch("VERIFIED", DISP_GO_VERIFIED, proposed_scientific_endpoint="Obj 1/2 Physical Calibration & Extreme-GC Transfer ONLY (>500 Myr Regime 4 -> NEVER Frame-H Obj 4!)"),
    "P02_CILIOPHORA_PHYSICAL": _pr_patch("PARTIALLY_VERIFIED", DISP_GO_COND_CAL, proposed_scientific_endpoint="Obj 2 Physical Transfer (Tetrahymena SB210 GSE64061 noncoding vs Paramecium A3 coding-embedded; Regime 4 -> NOT Frame-H Obj 4)"),
    "P03_TETRAHYMENA_INVIVO_VS_INVITRO": _pr_patch(
        "VERIFIED", DISP_GO_COND_CAL,
        physical_measurement_compatibility="SB210 exact-match GSE64061 PE in vivo vs in vitro + naked gDNA (stratify 6mA-free + coarse SE GSE104699 WGA control; molecule-dedup 50/50 Poisson split on n=1 SRR30503809; panel_restricted)",
    ),
    "P05_FUNGI_SHARED_MNASE_BRIDGE": _pr_patch("VERIFIED", DISP_GO_VERIFIED, proposed_scientific_endpoint="Obj 1/2 Cross-Assay Calibration & Fresh Fungal PE Transfer (N. crassa 8 PE studies bridged to exposed S. cer/S. pom chem dyads)"),
    "P06_CRYPTOCOCCUS_BASIDIO_SISTER": _pr_patch("VERIFIED", DISP_GO_VERIFIED),
    "P07_DROSOPHILA_5SP_RAMPAGE": _pr_patch("VERIFIED", DISP_GO_VERIFIED, species_or_population_pair="Drosophila 5-species MAP-FREE RAMPAGE panel (4 fresh sisters D. sim/ere/ana/pse + D. mel calibration anchor)"),
    "P09_VIRIDIPLANTAE_TERRESTRIALIZATION": _pr_patch(
        "VERIFIED", DISP_GO_VERIFIED,
        physical_measurement_compatibility="PARTIAL: Physical MNase anchors at both ends — Chlamydomonas (GSM1666100 + PRJNA1075298 in vitro) and Sorghum (PRJNA952350) / Arabidopsis (GSE64397 / GSE94377, exposed calibration only); map-free intermediate land plants",
    ),
    "P10_AVIAN_7SP_FIBROBLAST": _pr_patch("VERIFIED", DISP_GO_VERIFIED),
    "P11_CNIDARIA_BASAL_METAZOA": _pr_patch("VERIFIED", DISP_GO_VERIFIED),
    "P12_DEUTEROSTOME_NONVERTEBRATE": _pr_patch("VERIFIED", DISP_GO_VERIFIED, tss_compatibility="VERIFIED post-ZGA 18-48 hpf DNAFORM CAGE in S. purpuratus (GSE169227 remapped Spur_5.0) + B. lanceolatum GSE106429 CAGE"),
    "P13_RUMINANT_FAANG_CAGE": _pr_patch("VERIFIED", DISP_GO_VERIFIED, tss_compatibility="Bos taurus (PRJEB43235 BOVREG 109 runs + PRJEB43513) vs Bos indicus vs Ovis aries FAANG CAGE"),
    "P15_PLASMODIUM_INTRAGENERIC_FAILED": _pr_patch("UNVERIFIED_LEAD", DISP_STOP_FUND),
}

NEW_PAIR_ROWS: tuple[dict[str, str], ...] = (
    _make_row(PAIRS_COLS, (
        "PAIR_YEA_02_PE", "Fungi (Saccharomyces sensu stricto — Sole PE-MNase Yeast Sister Pair)",
        "Saccharomyces paradoxus (YPS138) <-> Saccharomyces mikatae (IFO1815) [GSE71929 Constitutive PE-MNase]",
        "Regime 2/3 sister species (~15-20% neutral divergence, ~10-15 Mya)",
        "VERIFIED: PRJNA510689 nAnT-iCAGE (n=2 YPD reps, exact IFO1815 in S. mik; Frame-RepSplit supported)",
        "GSE71929 (PRJNA292493: 3 Spar 21.5M + 2 Smik 13.6M PE-MNase, 4h KAc meiotic ONLY, 0 veg runs) -> sole PE Saccharomyces pair; test La-2026 142-152 bp core stratum (Tier 1B) & 120-170 bp (Tier 2) on constitutive housekeeping genes",
        "YGOB ancestral pillars + dual-aligner PRANK/MAFFT Frame-H; inherit sacCer3 DEV synteny + mask cal_c1 82 orthologs",
        "~600-940 S_indel0 / ~1,100-1,440 S_indel_small DEV units (multi-kingdom Obj 4 panel constituent)",
        "1 independent terminal Saccharomyces branch (edge-disjoint from S. kud <-> S. uva)",
        "Meiotic KAc vs vegetative YPD condition mismatch; 0 naked DNA in GSE71929; sub-5,000 standalone N_dev",
        "Meiosis-remodeled gene exclusion + 142-152 bp ~19% depth filter (verify M_core>=50 in Stage 1A)",
        "Obj 4 Regime 4A (Tier 1B if 142-152 bp + end-bias check passes) / Regime 4B (Tier 2) constitutive housekeeping arm",
        "PARTIALLY_VERIFIED", "Tier 1B / Tier 2 — Sole PE Yeast Obj 4 Anchor",
        "Exhaustive ENA census (3,919 fungal PE runs) proves GSE71929 is the ONLY multi-species Saccharomyces PE-MNase dataset on Earth",
        "Stage-1A S. cer YPD-vs-GSE71929 constitutive-promoter stability & 142-152 bp depth check",
        DISP_GO_COND_CAL,
    )),
    _make_row(PAIRS_COLS, (
        "PAIR_YEA_02_SE", "Fungi (Saccharomyces sensu stricto — Vegetative SE-MNase Branch)",
        "Saccharomyces paradoxus <-> Saccharomyces mikatae [GSE22211 Vegetative SE-MNase]",
        "Regime 2/3 sister species (~15-20% neutral divergence)",
        "VERIFIED: PRJNA510689 nAnT-iCAGE (n=2 YPD reps, Frame-RepSplit supported)",
        "GSE22211/PRJNA128881 SE 36 bp MNase (5.38M Spar, 2.22M Smik, n=1 -> A_DW<1e-38, R_Delta,tr<=0.23 -> Tier 3 Matched-Group Aggregate ONLY!)",
        "YGOB ancestral pillars + Frame-H; inherit sacCer3 DEV synteny + mask cal_c1 82 orthologs",
        "~600-940 S_indel0 / ~1,100-1,440 S_indel_small DEV units",
        "Same phylogenetic branch as PAIR_YEA_02_PE (do NOT double-count branches!)",
        "SE 36 bp assay floor (sigma_assay~15 bp); very low 2.22M Smik depth; n=1 replicate",
        "Risk of Stage-1A Tier 4 STOP_AT_CEILING on 2.22M Smik depth",
        "Prospective Tier 3 Matched-Group Aggregate Regime 4B vegetative sensitivity arm (unscooped Lu & Lin + Tsankov join)",
        "PARTIALLY_VERIFIED", "Tier 3 — Matched-Group Aggregate Sensitivity",
        "Unscooped vegetative CAGE + MNase join, honestly bounded to Tier 3 Matched-Group Aggregate under Agent F Table 1.2",
        "Stage-1A blinded split-half reliability r_half >= 0.15 on 2.22M Smik SE reads",
        DISP_GO_COND_CAL,
    )),
    _make_row(PAIRS_COLS, (
        "P_C01B_wheat_CS_vs_AK58_REJECTED", "Viridiplantae (Poaceae — Quarantined Cultivar-Mismatch Route)",
        "Triticum aestivum Chinese Spring CAGE (GSE198284) x Aikang 58 DNS-seq (PRJNA893232)",
        "Divergent hexaploid wheat cultivars (landrace CS vs elite winter AK58)",
        "9-day Chinese Spring seedling CAGE",
        "INCOMPATIBLE: Wave-2 NCBI BioProject/BioSample XML (SAMN31416241) proved PRJNA893232 is 21-day Aikang 58 (AK58), NOT Chinese Spring!",
        "N/A — major cultivar TE PAV & structural introgressions between AK58 and Chinese Spring (PMC12177504)",
        "Quarantined (0 eligible pairs for primary CS triad join)", "None",
        "Cultivar mismatch + 9d vs 21d stage mismatch + extensive TE presence/absence variation",
        "Fatal cultivar/stage confounding", "NONE — Hard-excluded from P_C01 (replaced by verified Chinese Spring GSE153289)",
        "INCOMPATIBLE", "STOP — Quarantined Wave-2 Forensic Catch",
        "Prevents silent cultivar contamination in the wheat flagship (WAVE2_ADV_1 §1.1)",
        "None (permanently dropped unless matched AK58 CAGE is released)",
        DISP_STOP_FUND,
    )),
    _make_row(PAIRS_COLS, (
        "PAIR_FUN_NCRA_SMAC", "Fungi (Sordariaceae — Filamentous Ascomycete PE Sister Lead)",
        "Neurospora crassa (OR74A) <-> Sordaria macrospora (k-hell)",
        "Close filamentous Sordariaceae genera (Regime 3/4 boundary)",
        "INCOMPATIBLE/MISSING: N. crassa has verified GSE135498 csRNA-seq, but S. macrospora has ZERO public experimental TSSs",
        "N. crassa (57 PE-MNase runs, 8 studies) vs S. macrospora (PRJNA357608, 1 PE-MNase run 13.5M pairs)",
        "Sordariaceae 1:1 syntenic orthologs", "Blocked on missing S. macrospora experimental TSSs",
        "1 independent filamentous fungal branch if S. macrospora TSSs emerge",
        "Missing experimental TSSs in S. macrospora; RIP/H3K9me3 heterochromatin in N. crassa",
        "Zero public S. macrospora 5'-cap datasets", "Held for Obj 4; retain N. crassa standalone as #1 fresh fungal Obj 2 PE-MNase anchor",
        "UNVERIFIED_LEAD", "HOLD — Missing Sister TSS",
        "Exhaustive ENA fungal census confirms S. macrospora lacks public experimental TSSs (WAVE2_ADV_3 §4.3)",
        "Public experimental CAGE/csRNA/PRO-cap dataset for S. macrospora",
        DISP_HOLD_POWER,
    )),
)


def classify_species_defaults(row: dict[str, str]) -> dict[str, Any]:
    """Infer default Wave-3 role and split TSS/physical evidence states for unpatched rows."""
    ev = row["evidence_state"].strip()
    tss = row["tss_accession"].strip().lower()
    phys = row["physical_map_accession"].strip().lower()
    exp = row["prior_exposure_and_split_status"].strip().lower()

    has_tss = bool(tss) and not tss.startswith(("none", "n/a", "0 ", "no ", "incompatible", "unverified"))
    has_phys = bool(phys) and not phys.startswith(("none", "n/a", "0 ", "no ", "incompatible", "unverified"))
    if "unreleased" in tss or "embargoed" in tss:
        has_tss = False

    if ev == "BLOCKED_BY_PRIOR_EXPOSURE" or "hard_blocked" in exp or "stop_at_inventory" in exp:
        role = "QUARANTINED_EXCLUDED" if ("hard_blocked" in exp or "stop_at_inventory" in exp or "conringia" in exp) else "OBJ1_CALIBRATION_ONLY"
        return {"target_objective_role": role, "tss_evidence_state": "VERIFIED" if has_tss else "INCOMPATIBLE", "physical_map_evidence_state": "VERIFIED" if has_phys else "INCOMPATIBLE"}
    if ev == "INCOMPATIBLE":
        return {"target_objective_role": "QUARANTINED_EXCLUDED", "tss_evidence_state": "PARTIALLY_VERIFIED" if has_tss else "INCOMPATIBLE", "physical_map_evidence_state": "PARTIALLY_VERIFIED" if has_phys else "INCOMPATIBLE"}
    if ev == "UNVERIFIED_LEAD":
        return {"target_objective_role": "QUARANTINED_EXCLUDED", "tss_evidence_state": "UNVERIFIED_LEAD" if not has_tss else "PARTIALLY_VERIFIED", "physical_map_evidence_state": "INCOMPATIBLE" if not has_phys else "UNVERIFIED_LEAD"}
    if has_tss and has_phys:
        return {"target_objective_role": "OBJ2_PHYSICAL_TRANSFER", "tss_evidence_state": ev, "physical_map_evidence_state": ev}
    if has_tss:
        return {"target_objective_role": "OBJ3_MAP_FREE_ATLAS", "tss_evidence_state": ev, "physical_map_evidence_state": "INCOMPATIBLE"}
    return {"target_objective_role": "QUARANTINED_EXCLUDED", "tss_evidence_state": "INCOMPATIBLE", "physical_map_evidence_state": ev if has_phys else "INCOMPATIBLE"}
