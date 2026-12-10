# WEFT-Phase Quickstart Guide

`weft-phase` measures **10.3-bp nucleosome rotational phasing** directly from genomic point-event coordinates (`BED`, `VCF`, or `TSV`) plus a reference genome `FASTA`—either **completely map-free** (`scan`, using bundled mouse ESC chemical-dyad templates with zero external training downloads) or by **context-normalized physical dyad overlay** (`overlay`, with an automated `check-dyads` coordinate-shift audit).

---

## 1. Install (30 seconds)

Requires Python `>= 3.10`, `numpy`, and `scipy` (add `[plot]` for PNG figure output):

```bash
# Core CLI + Python API (numpy + scipy only)
pip install "git+https://github.com/ojr-projects/weft-phase.git"

# With matplotlib plotting support (--plot)
pip install "weft-phase[plot] @ git+https://github.com/ojr-projects/weft-phase.git"
```

Verify the install with a zero-download synthetic benchmark (~5–10 s):

```bash
weft-phase demo --out demo.json --plot demo.png
```

You should see:
- `check-dyads` recover `recommended_shift=+0 bp` (`WW-SS φ ≈ -180°`, palindrome `r > 0.99`),
- `Planted OUT (0°)` recover `φ ≈ 0°` and **PASS** both `A1` (map-free) and `A2` (dyad overlay),
- `Planted IN (180°)` recover `φ ≈ ±180°` and **PASS** both `A1` and `A2`,
- `Random Null` cleanly **FAIL** both gates (`R_nb < 2`, `p > 0.05`).

---

## 2. Copy-Paste Recipes by Assay Type

### Recipe A — Somatic Mutations (Cancer VCF, Map-Free)
Zero nucleosome map needed. `VCF` 1-based coordinates are automatically converted to 0-based and filtered to `PASS`/`.` records:

```bash
weft-phase scan \
  --events mutations_SBS17b.vcf.gz \
  --fasta hg38.fa.gz \
  --mask-radius 5 \
  --include-mask hg38_k50_umap.bed.gz \
  --exclude-mask hg38_rmsk.bed.gz \
  --exclude-mask hg38_simpleRepeat.bed.gz \
  --out sbs17b_a1.json \
  --plot sbs17b_a1.png
```

> **Donor-level inference:** If your TSV has a donor/sample ID column (0-based index `k`), pass `--group-col k` (when `>= 20` groups are present, `weft-phase scan` automatically switches from 10-kb genomic macro-block sign-flips to donor-clustered sign-flips and donor-clustered bootstraps).

### Recipe B — Paired Cellular vs. In Vitro Naked-DNA Control (Retroviruses, UV CPD, Drug Adducts)
Whenever you have an *in vitro* naked-DNA control (e.g., integrase on naked genomic DNA, or naked-DNA UV irradiation), pass `--naked` to run a direct **10-kb macro-block swap test** proving chromatin specificity rather than intrinsic sequence-motif preference:

```bash
# Example: PFV retroviral integration (2-bp TSD -> --half-int, M=12 bp mask around target site)
weft-phase scan \
  --events PFV_cellular_WT.bed.gz \
  --naked PFV_naked_DNA.bed.gz \
  --fasta hg38.fa.gz \
  --half-int \
  --mask-radius 12 \
  --exclude-mask hg38_rmsk.bed.gz \
  --out pfv_a1.json \
  --plot pfv_a1.png
```

### Recipe C — Plasma cfDNA Fragment 5' Ends (Strand-Aware)
Short cell-free DNA fragments (`100–150 bp`) carry strong minor-groove-OUT (`~0°`) cleavage phasing at their 5' ends. Pass `--center 5p` (uses `start` on `+` and `end - 1` on `-`) and `--mask-radius 6`:

```bash
weft-phase scan \
  --events cfdna_short_100_150.bed.gz \
  --fasta hg38.fa.gz \
  --center 5p \
  --mask-radius 6 \
  --exclude-mask hg38_rmsk.bed.gz \
  --out cfdna_a1.json \
  --plot cfdna_a1.png
```

### Recipe D — Audit Any External Nucleosome Dyad Map Before Overlaying
Before overlaying events onto any chemical or MNase dyad map, always run `check-dyads`. Many public bigWig/BED dyad tracks have a silent **`+1 bp` (`35°`) 1-based export offset** (for example, human HeLa `GSE296340` required a `-1 bp` shift to restore exact WW-SS dyad symmetry):

```bash
weft-phase check-dyads \
  --dyads hela_dyads.tsv.gz \
  --fasta hg38.fa.gz \
  --chroms chr22 \
  --out dyad_audit.json
```

If `check-dyads` reports `recommended_shift=-1 bp`, apply it directly on the CLI with `--dyad-shift -1` (no file preprocessing needed!):

```bash
weft-phase overlay \
  --events UV_CPD_cellular.bed.gz \
  --naked UV_CPD_naked.bed.gz \
  --dyads hela_dyads.tsv.gz \
  --dyad-shift -1 \
  --fasta hg38.fa.gz \
  --half-int \
  --kmer 4 \
  --out uv_cpd_a2.json \
  --plot uv_cpd_a2.png
```

---

## 3. Parameter Cheat Sheet

| Assay / Event Type | `--center` | `--half-int` | `--mask-radius` (`scan`) | `--kmer` (`overlay`) | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Point SNVs / Germline (`SBS7a`, `SBS17b`, `SBS1`, 1000G) | `start` (or VCF auto) | No | `5` bp | `3` | `M=5` masks `[-5, +5]` bp around the mutated base |
| Dinucleotide lesions (UV CPD, `TT`/`TC` dimers) | `start` | Yes | `6` bp | `4` | Center is `pos + 0.5` between the two bases |
| Short plasma cfDNA 5' cleavage ends | `5p` | No | `6` bp | `4` | Masks the local end-motif (`±6 bp`) |
| Even-bp TSD integrations (`PFV` 2-bp, `MLV` 4-bp) | `start` (or `mid`) | Yes | `12` bp | `4` | Masks integrase consensus palindrome (`±12 bp`) |
| Transcription factor motifs (ChIP / UniBind) | `mid` | If width even | `15` bp | `4` | Masks full TF motif core (`±15 bp`) |

### Minimum Sample Size Rule of Thumb (Calibrated to `v0.7` Power Curves)
- **Physical dyad overlay (`overlay`):** reaches ≥ 80% joint power at **`~5,000` in-window events** for a `10%` modulation (`0.85`) and **`~20,000` in-window events** for a `5%` modulation (`0.89`).
- **Map-free scan (`scan`, `rank-12` at `M = 5 bp`):** reaches `0.63–0.96` joint power at **`~50,000–100,000` thinned events** for a `10%` modulation and `0.62` at **`200,000` events** for a `5%` modulation (roughly doubling `WW-SS` power at `100,000`); stronger `20%–38%` biological signals (e.g., `SBS17a/b`, `PFV`, `MLV`) succeed at **`~5,600–44,000` in-window events**.
- **Always mask tandem repeats & low-mappability DNA** (`--include-mask`, `--exclude-mask`) on real mammalian genomes: unmasked satellite/TRF repeats can generate spurious 10-bp spectral peaks even on random events.

---

## 4. Interpreting Outputs & Guardrails

1. **Joint Narrowband Gate (`passes_joint_A1_gate` / `passes_A2_gate`):**
   - Requires **both** FWER-corrected permutation significance (`p_FWER <= 0.05`) across the 13-point ON band `[10.0, 10.6] bp` **and** narrowband selectivity `R_nb >= 2.0` (ON-band peak power divided by the maximum sideband power across `[7.5, 9.0] U [11.5, 13.5] bp`), plus `Delta_nb` lower 95% bootstrap CI `> 0` for `A2`.
2. **Phase Convention (`phi_pred_deg` / `phi_rate_deg`):**
   - **`~0°` (`Minor-Groove-OUT`):** Events peak where the DNA minor groove faces *away* from the histone octamer (`d = 0, ±10.3, ±20.6, ... bp` from the dyad; e.g., UV CPD, `SBS7a/c/d`, `SBS1`, `cfDNA` 5' ends).
   - **`~±180°` (`Minor-Groove-IN`):** Events peak where the DNA minor groove faces *toward* the histone octamer (`d = ±5.15, ±15.45, ... bp`; e.g., `SBS17a/b`, `PFV`, `MLV`, rare non-CpG germline variants).
   - Circular 95% CIs are always accompanied by their **arc width** (`phi_ci95_width_deg`); wide arcs (`> 90°`) indicate poorly constrained phase even if power is non-zero.
3. **Do Not Conflate `A1` and `A2` Amplitudes:**
   - `A1` `amp_norm_f0` is the projection norm onto the mouse ESC Kirchhoff rank-12 dinucleotide template (arbitrary template units).
   - `A2` `amp_f0` is the relative cosine modulation amplitude of `O/E` event rate on physical nucleosome dyads (e.g., `0.38` = `±38%` peak-to-mean modulation).
4. **Chromatin-Specificity Scope:**
   - Passing `scan` or `overlay` *without* `--naked` demonstrates 10.3-bp rotational phasing **consistent with** nucleosome geometry, but does **not** by itself rule out intrinsic naked-DNA sequence affinity. Supply `--naked` whenever a naked-DNA control exists to make a direct chromatin-specificity claim.

---

## 5. Python API Example

```python
from weft_phase.io import load_fasta, load_events, build_valid_window_masks
from weft_phase.analysis import run_mapfree_scan, run_dyad_overlay

seqs = load_fasta("hg38.fa.gz", chroms={"chr22"})
win_ok = build_valid_window_masks(seqs, exclude_beds=["hg38_rmsk.bed.gz"])
events, _, _ = load_events("my_events.bed.gz", set(seqs.keys()))

# Map-free A1 scan (bundled mouse ESC templates; zero dyad map needed)
res = run_mapfree_scan(seqs, events, win_ok, mask_radius=5, n_perm=1000)
mc = res["A1"]["rank12"]
print(f"Orientation: {mc['orientation']} | phi={mc['phi_pred_deg']:+.1f} deg | R_nb={mc['R_nb']:.2f} | p_FWER {mc['p_FWER_str']}")
```
