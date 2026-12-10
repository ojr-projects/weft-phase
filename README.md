# WEFT-Phase

**Map-Free Nucleosome Rotational Geometry Across Cancer, Retroviruses, DNA Damage, and Plasma cfDNA**

*Part of the [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Built and audited under a three-split (`DEV` / `VAL_DEV` / single-shot `VAULT_FINAL`) adversarial verification protocol.*

<p align="center">
  <img src="results/fig_audit3_vault_curves_breakdown.png" alt="WEFT-Phase VAULT_FINAL Rotational Phasing Breakdown" width="98%">
</p>

> **What WEFT-Phase does in one sentence:** Given any BED/VCF/TSV of genomic point events (somatic mutations, viral integrations, DNA lesions, or plasma cfDNA fragment ends) plus a reference FASTA, `weft-phase` detects **10.3-bp nucleosome rotational phasing** and resolves **minor-groove-OUT (`~0°`) vs. minor-groove-IN (`~±180°`)** orientation—**either completely map-free** (`scan`, using a bundled `7.6 KB` mouse ESC chemical-dyad template with zero target-species nucleosome maps required) or via **context-normalized physical dyad overlay** (`overlay`, with an automated `check-dyads` coordinate-shift audit).

---

## 30-Second Quickstart

Requires Python `>= 3.10`, `numpy`, and `scipy` (add `[plot]` for PNG figure generation):

```bash
pip install "weft-phase[plot] @ git+https://github.com/ojr-projects/weft-phase.git"

# 1. Zero-download synthetic verification (~5-10 s)
weft-phase demo --out demo.json --plot demo.png

# 2. Map-free A1 scan on your own VCF/BED/TSV (zero nucleosome map needed!)
weft-phase scan \
  --events my_mutations.vcf.gz \
  --fasta hg38.fa.gz \
  --mask-radius 5 \
  --exclude-mask hg38_rmsk.bed.gz \
  --out scan_a1.json \
  --plot scan_a1.png

# 3. Audit any external dyad map for +/-1 bp export shifts, then run A2 overlay
weft-phase check-dyads --dyads dyads.tsv.gz --fasta hg38.fa.gz --chroms chr22
weft-phase overlay \
  --events cellular.bed.gz --naked naked_dna.bed.gz \
  --dyads dyads.tsv.gz --dyad-shift -1 \
  --fasta hg38.fa.gz --half-int --kmer 4 \
  --out overlay_a2.json --plot overlay_a2.png
```

See [**`docs/QUICKSTART.md`**](docs/QUICKSTART.md) for copy-paste recipes by assay type (cancer VCFs, paired retroviral/UV `--naked` controls, strand-aware `--center 5p` cfDNA ends, repeat masking, parameter cheat sheet, and Python API).

---

## What WEFT-Phase IS — and What It Is NOT

| What WEFT-Phase **IS** | What WEFT-Phase **Is NOT** |
| :--- | :--- |
| **A zero-map, cross-species rotational phase detector (`scan`):** Projects 16-dinucleotide masked-GLS spectra onto a frozen mouse ESC Kirchhoff rank-12 template (`M = 5, 6, 10, 12, 15 bp`), recovering human cancer, retroviral, UV, cfDNA, and germline rotational phases without any human nucleosome map. | **Not a single-locus nucleosome caller:** `weft-phase` pools thousands of genomic events (in injected-signal calibration: `~5,000` in-window events for 10% / `~20,000` for 5% on physical `overlay`; `~50,000–100,000` for 10% / `>200,000` for 5% on map-free `scan` at `M = 5`, with stronger 20%–38% biological signals succeeding at `~5,600–44,000` events) to measure population-level rotational geometry. Phase-invariant single-window detection (`S_cross`) was explicitly falsified and killed in `CP1`. |
| **A rigor-hardened physical dyad overlay & QC toolkit (`overlay`, `check-dyads`):** Catches silent `±1 bp` (`±35°`) dyad-map coordinate shifts (e.g., `-1 bp` in human HeLa `GSE296340`), normalizes exact `3/4`-mer context expectations inside an `O_perm / E_perm` block-shift null, and supports paired `--naked` chromatin-specificity tests. | **Not proof of chromatin causality without a naked-DNA control:** An unpaired `scan` or `overlay` hit is *consistent with* nucleosome rotational phasing; direct chromatin-vs-naked specificity requires a paired `--naked` control (as demonstrated for PFV and UV CPD below). |

---

## Headline Confirmatory Results (`AUDIT 3` — Single-Shot `VAULT_FINAL`)

All confirmatory arms below were frozen prior to unsealing `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20` — strictly held out from `DEV` discovery and `VAL_DEV` validation) and executed once (`AUDIT 3`, accepted in Claude Fable Pass 13). The four pre-registered tallies are reported strictly separately:

- **Tier-1 Physical `A2` Arms:** **`10 / 10` PASS** (all `p_FWER <= 0.001 (1,000 draws)`, `max |Δφ vs DEV| = 9.56°`, amplitude ratios `0.814×–1.116×`; all `10 / 10` also pass map-free `A1` using the mouse ESC template alone).
- **Tier-2 Replicated Physical `A2` & Docking Arms:** **`SBS7c` = `1 / 1` PASS**; **`SHL ±3.5` Docking (`PFV WT vs. Naked`) = PASS** (`+2.218`, 95% CI `[+1.860, +2.597]`, `p <= 0.001 (1,000 draws)`).
- **Separate Sequence-Level (`A1`-Only) Germline Arm (`1000G` `chr16+chr20` Rare `AC=2–5` non-CpG, `M=5`):** **PASS** (rank-12: `z = 3.55`, `R_nb = 4.28`, `P* = 10.44 bp`, `p_FWER <= 0.001 (1,000 draws)`, `φ = +167.2°` [95% CI `143.1° to -168.3°`, arc width `48.6°`]; 1-ch `WW-SS`: `R_nb = 1.93, p_FWER = 0.057`; descriptive HeLa `A2` null `R_nb = 1.21, p = 0.333`; `DEV → VAULT_FINAL` `z`: `4.88 → 3.55`).
- **O.J.R.-Authorized `+2` Healthy `cfDNA` Donors (`IH01`, `BH01`; `D = 3` healthy Snyder-2016 donors total):** **`2 / 2` PASS** (per-donor `A2` amplitudes: `0.076` `IH02`, `0.122` `IH01`, `0.134` `BH01` — `1.8×` inter-donor spread with phases within `4°`; per-donor replication consistent with rotational phasing, no donor-level population inference at `D = 3`).

### `VAULT_FINAL` Arm-by-Arm Summary

| Track / Group | Arm | Orientation | `A2` `N` (in-win) | `A2` `φ` (`VAULT`) | `A1` `φ` (Mouse Template) | `A2` Amp (`f₀`) | `A2` `R_nb` | `p_FWER` (`1,000` draws) | Paired / Control Notes |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| **T1 · Tier 1** | `SBS7a` (UV melanoma) | OUT | 483,604 | `+1.74°` | `+2.14°` | `0.162` | `43.66` | `<= 0.001` | Consistent with UV minor-OUT phasing |
| **T1 · Tier 1** | `SBS7d` (UV melanoma) | OUT | 7,022 | `-2.60°` | `+9.76°` | `0.216` | `25.20` | `<= 0.001` | Consistent with UV minor-OUT phasing |
| **T1 · Tier 1** | `SBS17a` (gastric/oesoph.) | IN | 15,282 | `+178.75°` | `-179.45°` | `0.378` | `36.81` | `<= 0.001` | Strong minor-IN oxidative/repair geometry |
| **T1 · Tier 1** | `SBS17b` (gastric/oesoph.) | IN | 43,507 | `+179.99°` | `+179.76°` | `0.385` | `35.90` | `<= 0.001` | Within `0.01°` of exact `±180°` dyad antiphase |
| **T1 · Tier 1** | `SBS1` (5mC deamination) | OUT | 48,354 | `+6.49°` | `+1.67°` | `0.086` | `13.87` | `<= 0.001` | 3/5/7-mer stable on `DEV` |
| **T2 · Tier 1** | `PFV WT vs. Naked` | IN | 6,497 | `+179.24°` | `+175.72°` | `0.305` | `8.87` | `<= 0.001` | **Paired swap `p <= 0.001`**; naked null (`amp=0.008, R_nb=0.50, p=0.254`) |
| **T2 · Tier 1** | `MLV_K562_WT` | IN | 5,606 | `-174.80°` | `+179.86°` | `0.216` | `11.55` | `<= 0.001` | Unpaired retroviral minor-IN replication |
| **T4 · Tier 1** | `UV CPD Cell vs. Naked` | OUT | 214,494 | `+3.09°` | `+2.52°` | `0.078` | `72.71` | `<= 0.001` | **Paired swap `p <= 0.001`**; naked shows weak opposite-phase signal (`amp=0.012, R_nb=3.29, p=0.039, φ=-176.0°`), far below cellular |
| **T4 · Tier 1** | `UV CPD GM12878` | OUT | 99,215 | `-7.20°` | `+5.55°` | `0.041` | `29.40` | `<= 0.001` | Independent lymphoblastoid cell line (`GSE98025`) |
| **T4 · Tier 1** | `cfDNA IH02` (100–150 bp 5') | OUT | 48,532 | `+1.16°` | `-3.42°` | `0.076` | `12.23` | `<= 0.001` | Healthy donor `EE86275` (`5×20 Mb` euchromatin) |
| **T1 · Tier 2** | `SBS7c` (UV melanoma) | OUT | 11,664 | `+11.56°` | `+1.39°` | `0.078` | `4.93` | `<= 0.001` | Replicated Tier-2 somatic arm (`1/1`) |
| **T2 · Tier 2** | `SHL ±3.5` Docking (`PFV`) | `±36.5 bp` | 6,497 | — | — | `+2.218` | — | `<= 0.001` | `PFV WT − Naked` spike excess; 95% CI `[+1.860, +2.597]` |
| **T4 · `A1`-Only** | `1000G` Rare non-CpG (`M=5`) | IN | *73,919 pairs* | *(HeLa null)* | `+167.18°` | — | `4.28` (`A1`) | `<= 0.001` | Rank-12 `z=3.55, P*=10.44 bp`; `WW-SS` `R_nb=1.93, p=0.057`; HeLa `A2` `p=0.333` |
| **T4 · Ext. (`D=3`)** | `cfDNA IH01` (100–150 bp 5') | OUT | 46,233 | `+4.72°` | `+4.17°` | `0.122` | `10.64` | `<= 0.001` | Healthy donor `EE86274` (per-donor replication) |
| **T4 · Ext. (`D=3`)** | `cfDNA BH01` (100–150 bp 5') | OUT | 50,514 | `+1.72°` | `-3.85°` | `0.134` | `21.62` | `<= 0.001` | Healthy donor `EE86217` (per-donor replication) |

---

## Honest Kills, Retired Arms & Future Work

Science works best when falsified ideas stay visible:
- **Killed in `CP1` (`Claim B`):** Phase-invariant single-window cross-spectral detection (`S_cross`) failed to beat simple composition/autocorrelation baselines on yeast/mouse nucleosomes and was cleanly killed (no Rust rewrite was forked for it).
- **Retired on `DEV` (`Track 3` Pioneer vs. Non-Pioneer TFBS):** Across 20 human UniBind TFs (13 pioneers, CTCF, 6 non-pioneers), `3 of 20` pass the `A2` gate on `DEV` (`SPI1, MAX, NRF1`; `1/13` pioneers vs. `2/6` non-pioneers), none passes `A1` and `A2` together, and no negative boundary is claimed (`results/sandbox_v04_pioneer_tfs.json`).
- **Retired on `VAL_DEV` (`AUDIT 2`):** `HIV1_293T_WT` (weak/non-replicating), `cfDNA` mononucleosomal `160–175 bp` midpoints (failed `VAL_DEV`), and 6 non-replicated Tier-2 somatic arms (`SBS4`, `SBS5`, `SBS12`, `SBS18`, `SBS40`, `SBS28`) were retired prior to unsealing `VAULT_FINAL`.
- **Future Work (Next Papers):** Cross-species Tree-of-Life chromatin code surveys (GTDB archaeal/bacterial histones, Zoonomia 241-mammal alignments) and multi-donor clinical cancer `cfDNA` cohorts (`D >= 20` donors for true donor-level population inference).

---

## Repository Layout

```text
weft-phase/
├── weft_phase/              # Installable Python package & CLI (`weft-phase`)
│   ├── data/                # Frozen mouse ESC Kirchhoff rank-12 & WW-SS templates (7.6 KB)
│   ├── dsp.py               # Exact masked-GLS, Slepian DPSS-0, narrowband & circular stats
│   ├── io.py                # Auto-detect BED/VCF/TSV + FASTA + whole-147bp mask loaders
│   ├── analysis.py          # `scan`, `overlay`, `check-dyads`, `demo`, paired `--naked` swap
│   ├── plotting.py          # Broken-line spectra & dyad overlay plots with black dashed mean
│   └── cli.py               # Entry point (`weft-phase`)
├── tests/                   # Zero-download unittest/pytest suite + 15-digit pilot/ parity tests
├── pilot/                   # Committed research scripts for CP0, SANDBOX, AUDIT 2, AUDIT 3
├── results/                 # Committed JSON results, SHA256 manifests, raw logs, & figures
├── splits/                  # Locked DEV / VAL_DEV / VAULT_FINAL split protocol & AUDIT3_LOCK.json
└── docs/                    # QUICKSTART.md, AUDIT3_PREREGISTRATION.md, audit/AUDIT_LOG.md
```

Run the test suite locally (zero external data downloads required):

```bash
python -m unittest discover -s tests -v
```

---

## Governance & AI-Assisted Development Disclosure

This repository was developed under an explicit human-directed, cross-model adversarial research workflow: **O.J.R.** directed scientific scope, split locks, and release decisions; **Gemini Neon** served as implementer; and **Claude Fable / Opus** served as an independent read-only statistical and methodological auditor across 14 recorded audit passes ([`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md); all 42 steers `VERIFIED_CLOSED` at Pass 14). Every confirmatory metric in `results/audit3_vault_*.json` is backed by SHA256-locked pre-flight manifests, unmodified raw run logs, and committed regenerating scripts.

## License

MIT — see [`LICENSE`](LICENSE).
