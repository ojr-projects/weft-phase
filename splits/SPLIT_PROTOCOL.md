# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Phase`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery data. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off.**

> **Post-Chimera Single-Axis Split & `N >= 5,000` Rule (2026-12-01):** Split on a single axis (odd chroms `DEV`, even chroms `VAL_DEV`/`VAULT_FINAL`—never chroms × donors). Require post-filter $N_{\text{dev}} \ge 5{,}000$, `umap k50 == 1.0`, TRF masking, and narrowband-vs-sideband specificity in `CP0`.

> **Post-Microbe/Epidemiology Spatial-ACF & Phylogenetic Independence Rule (2026-12-02):** In `CP0`, measure spatial ACF across lags `40–5,000 bp` for chemical dyads / DSBs and phylogenetic clade blocking for prokaryotes/Zoonomia; verify post-thinning effective $N_{\text{dev}}$ still meets `MDE_80%` before entering `CP1`.

## Planned Split Architecture (Populate Exact Counts & Hashes at `CP0`)
- **`DEV`:** Odd human/mouse chromosomes; PCAWG discovery; 20-genome dev prokaryote panel (5 Histone-Archaea, 5 Asgard, 5 Crenarchaeota, 5 Bacteria); dev yeast/NCAP-SELEX TFs.
- **`VAL_DEV`:** Secondary dev chroms / non-overlapping clade replicates for CP1–CP3 audit follow-ups.
- **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):** Untouched even chromosomes, non-PCAWG external cohorts, held-out GTDB clades, and held-out Zoonomia loci.

## Split Registry & SHA256 Checksums
*(Populate at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Split | Role | Exact File / Manifest Path | $N$ Units | Seed / Rule | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| `DEV` | Day 1–2 smoke & rapid iteration | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP0)` |
| `VAL_DEV` | Internal replication & CP1–CP3 audit follow-ups | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP1+)` |
| `VAULT_FINAL` | Single-shot untouched final confirmation | *(TBD at CP0)* | — | — | `TBD` | **`SEALED (UNLOCK ONLY POST-CP3)`** |

## Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
