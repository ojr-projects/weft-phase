# Confirmatory Handoff — `AUDIT 1a`: Rotational Origin Stage 1 + Stage-0 Remedial Cleanup

- **Track:** [`docs/ROTATIONAL_ORIGIN_PLAN.md`](../ROTATIONAL_ORIGIN_PLAN.md)
- **Gate:** **`AUDIT 1a`** — Stage 1 (identities, 4 real-genome oracles, separated physical calibration + Stipulation-S1 plots) **plus** Stage-0 remedial fixes for Pass 28 Steers `100–108` (`0b6be9d`). **STOPPED prior to Stage 2.**
- **Frozen Code / Results / Figure Commit:** `563c66e779bf42a69a7cf3c1aed784d8bba9f18d` (`563c66e`, pushed to `origin/main`).
- **Mode:** `CONFIRMATORY — AWAITING AUDIT` (`CORDUROY_DEV_LOCK.json` = `DEV_ONLY`).

---

## 1. Seals, Honest Provenance (`Steer 106`) & Verification

- **Protected paths unchanged:** `git diff --stat a56c945..HEAD -- weft_phase/ rust/ splits/ manuscript/` is empty.
- **Frozen Corduroy binary SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (`./rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so`).
- **Honest provenance (`Steer 106(i–ii)`):** Full `scer` and 5 *Saccharomyces* relative genomes (including held-out chromosomes) are staged on disk from Stage 0b; downstream scripts filter strictly to the 8 `DEV` chromosomes and now apply a syntenic-block filter (`>= 60 kb` AND `>= 50%` of query contig length on `DEV`, `Steer 106(iii)`). `scer` sequence is used strictly as the alignment reference frame (NEVER compared with any ancestral or relative call; 4D status comes strictly from unanimous outgroup ancestor `{smik, sjur, skud, suva}`). `esal` genome is loaded strictly for genome-wide methylome build verification and `gbM`-loss confirmation (zero `esal` substitutions computed).
- **Hard blocks (`Steer 106(v)`):** `origin_guard.py` refuses `Conringia`/`Iljinskaea`/`planisiliqua`, `GCA_900108845`, `SAMEA4523483`, `SAMEA4537240`, `SAMEA4640842`, `SAMEA6915125`, `SAMEA6915126`, `SAMN10862814`, `txid311912`, `1000g_30x_chr18*`, `1000g_30x_chr20*`, `val_dev`, and `vault_final`.
- **Zero `assert`s & `-O` tests:** `0` `assert` statements across all 11 scripts in `investigations/rotational_origin/` and both `tests/test_origin_*.py` files. `chimera/bin/python -O -m unittest tests/test_origin_safeguards.py tests/test_origin_identities.py tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` → **`15/15 OK` (`3.151s`)**.
- **Resources (decimal GB via `rss_gb_decimal()`):** Staged = **50 files / `3.795 GB`** (`< 5.0 GB` cap). Max peak RSS across all Stage 0/1 scripts = **`3.4625 GB`** (`stage1_physical_calibration.py`, `<< 12.0 GB` ceiling); `0` NaNs/infs across all 8 origin JSONs.

---

## 2. Headline Results & Critical Honest Gate Flag

### A. Stage-1 Physical Calibration (`results/origin_stage1_physical_calibration.json`) — **Stipulation-S1 Plots**
- **Assays strictly separated (never pooled):** `H4S47C`, `H3Q85C`, and `MNase`. Primary `Q_f` taper frozen to `outer_cos` (`[6, 59]` flat, cosine roll-off `[60, 73]`, preserving `6–13 bp` weight vs `0.04%` Hann; `flat`/`hann` sensitivity stored in JSON).
- **Unseen 2-fold chromosome-block CV masked flanking direction (`|t| > 5 bp`):**
  | Assay | Map | `n` valid | `Q_f Δ` (`R_nb`) | `A_bg R_nb` | CV `acc` (`t`, `p`, `φ`) | `D_i` vs WW/SS `r` |
  |---|---|---:|---:|---:|---|---:|
  | `H4S47C` | `Mouse_GSE82127` | 25,000 | `+0.00311` (`5.98`) | `1.21` | `59.8%` (`+39.18`, `<1e-300`, `+1.7°`) | `+0.167` |
  | `H4S47C` | `Human_GSE296340_m1` | 25,000 | `-0.00036` (`0.42`) | `1.37` | `59.9%` (`+39.82`, `<1e-300`, `-1.6°`) | `+0.240` |
  | `H4S47C` | `Scerevisiae_GSE36063_lifted` | 8,128 | `+0.01415` (`4.32`) | `1.14` | `67.4%` (`+40.59`, `<1e-300`, `+0.3°`) | `+0.349` |
  | `H4S47C` | `Scerevisiae_nativeS2` *(parity)* | 8,176 | `+0.01405` (`4.13`) | `1.13` | `67.4%` (`+40.73`, `<1e-300`, `+0.3°`) | `+0.349` |
  | `H4S47C` | `Spombe_GSE46975` (`142–148 bp`) | 24,999 | `-0.00132` (`0.14`) | `1.59` | `55.3%` (`+20.53`, `6.01e-94`, `+8.2°`) | `+0.278` |
  | `H3Q85C` | `Scerevisiae_GSE97290` *(rep1)* | 32,636 | `-0.00103` (`0.22`) | `1.10` | `64.6%` (`+65.96`, `<1e-300`, `-10.6°`) | `+0.098` |
  | `MNase` | `Dmelanogaster_S2` | 25,000 | `-0.00125` (`-0.16`) | `0.39` | `51.1%` (`+4.43`, `4.82e-06`, `+10.5°`) | `-0.473` |
  | `MNase` | `Human_GSE36979` | 25,000 | `-0.00087` (`0.81`) | `0.51` | `54.0%` (`+14.72`, `2.33e-49`, `-3.0°`) | `-0.125` |
  | `MNase` | `Mouse_GSE82127_MNase` | 25,000 | `+0.00078` (`1.15`) | `0.33` | `50.3%` (`+1.21`, `0.114`, `+2.2°`) | `-0.293` |
- **CRITICAL HONEST GATE RESULT:** **`stage1_histone_face_gate_passed = false`** in the JSON solely because the script required `A_bg_R_nb_63pt >= 2.0`, whereas every map returned `A_bg_R_nb_63pt = 1.10–1.59` (chemical) / `0.33–0.51` (MNase). Internal auditor `eccbe22e` verified that a pure `10.3 bp` cosine passed through the exact same notched `[1, z, z²]`-detrended `a_spec` formula gives `R_nb = 4.459` (vs `5.531` un-notched), proving the real `mean(Xd)` profiles genuinely carry `11.5–13.5 bp` amplitude (clearly visible in `fig_s1` right panels). Also note: `Q_f Δ < 0` on Human/Pombe/`H3Q85C`, weak `D_i` vs `WW/SS` correlations on 4/5 chemical maps (`p = 0.079–0.543`, only Yeast lifted reaches `p = 0.025`), and `Spombe` `-1 bp` shift was selected globally in-sample on `pts[:2000]` (small impact on `24,999` dyads). **We ask `AUDIT 1a` to rule explicitly on whether the strong unseen directional CV (`t = +20.5..+66.0`, `φ = -1.6°..+8.2°`) satisfies Plan §7.2 or whether Stage 2 must narrow histone-face claims.**

### B. Four Real-Genome Oracle-Fail Checks (`results/origin_stage1_oracles.json`, `chr22 DEV`)
- **`all_4_oracles_discriminated = true`** (`12.06s`, `1.0341 GB` decimal RSS; zero real `scer`/`esal` descendant changes):
  - **O1 (`REF`-matched vs `ANC`-matched twins, `chr22` `CpG→TpG`):** broken `p = 8.63e-04` | intact `p = 0.4379`.
  - **O2 (CpG survivorship vs unconditional anc CpG opp w/ known `p_mut` offset):** broken `p = 7.80e-05` | intact `p = 0.8422`.
  - **O3 (Unconditioned `W↔S` pooling vs stratified, `chr22` dyads):** broken `p = 2.35e-15` | intact `p = 0.8307`.
  - **O4 (Blind 10bp count & `R_ij`-only vs `M_ij` over nuisances):** broken 4a `p = 7.99e-18` | broken 4b `R_ij`-only `p = 4.54e-71` | intact 4c `M_ij` `p = 0.7864` | sensitivity 4d (true `M_ij` injected) `p = 5.46e-47`.

### C. Pillar 1 & Pillar 2 Remedial Highlights
- **Pillar 1 (`origin_stage0_opportunity_audit.json` + superseded notes + `origin_stage0_4d_pooled_diag.json`):**
  - Base-level `sacCer2→sacCer3` liftover (`Steer 103`): `dyads 8,176→8,128` (`moved=6,642, moved>=2bp=4,172, seq147_drop=48`), `ctrls 5,216→5,166`, `matched_dyads 3,644→3,621`, `matched_ctrls 3,644→3,614`. `GSE97290` rep1–3 `all_8_dev_exact_match=true`.
  - Off-block filter removed `spar 307,448 bp (8 contigs)` (exact Pass 28 match); `63,306` hidden-insertion windows dropped (`1,260,431→1,197,125`); `0` whole-window intergenic; `86` focal intergenic. Frozen anc-4D arm (`n_ok >= 100`): **`2,156` choice sets**, median `5` (IQR `3–6`) 4D sites/set, `1,263` both GC signs, `2,015/12,827 = 15.71%` `spar != anc` excluded.
  - **Pooled `M_ij` diagnostic (`origin_stage0_4d_pooled_diag.json` supersedes per-set `0.0` & single-lag `R_nb=0.94` inside `origin_stage0_opportunity_audit.json`!):** Across `21,624` rows, **`pooled_resid_var_frac = 0.8396`** (`within-set FE = 0.8459`) over `[1, R, I, sin, cos, |lag|, lag², gc]`. Proper 8-period `M_ij(f)` score `z` peaks at **`10.3 bp = +12.86`** (`10.0=+10.89`, `10.6=+11.07`) vs `7.5=-0.28`, `8.5=+1.03`, `12.0=+1.58`, `13.5=+0.42`, **`3.0 bp codon = +0.13`**. Turnover ACF jump at `120 bp` (`+0.0386` vs `-0.0159..-0.0178` at `118,119,121,122`) confirms pure 3-bp codon periodicity.
- **Pillar 2 (`origin_stage0_opportunity_audit.json` + `origin_stage0_bole_verified9.json`):**
  - Genome-wide C/G verification: `atha 1.0000` (`10,335 gbM / 13,016 UM / 2,829 teM`), `esal 0.9999` (`130 gbM / 20,502 UM / 5,362 teM`), `alyr 0.9994` (`14,525 gbM / 7,000 UM / 6,321 teM`), **`bole 1.000000` (`332,038/332,038` across 9/9 chromosomes after exact `C6` `NC_027753.1` RC transform — verified `500/500` on `CG` & `CHG` by internal auditor!; `14,556 gbM / 11,399 UM / 12,089 teM / 7,893 intermediate`, `median mCG = 0.0798`)**. Rejected: `crub 0.2039`, `brap 0.1749`.
  - Exon-excluded `atha` CpGs (`Steer 105`): `281,868` exonic-UTR vs `243,860` true-intron (`legacy_non_cds = 525,728`); `gbM` (`9,967` coding genes, `125,171` true-intron CpGs), `UM` (`10,456`, `55,191`), `teM` (`2,158`, `27,072`).

---

## 3. Steers `100–108` Status & Known Minor Items (Audited by `eccbe22e`)

| Steer | Status | Note / Remaining Item for Stage 2 |
|---|---|---|
| **100** | Mostly closed | Anc-4D arm frozen, `0` whole-window intergenic, off-block & insertion filters applied; stale `"126/341"` string remains in `origin_stage0_opportunity_audit.json:582` (actual `0/86`); synonymous-codon null & full 63-pt `M_ij(f)` scan deferred to Stage 2. |
| **101** | Design done | `M_ij` primary term frozen & verified (`0.8459` within-set FE resid var in `origin_stage0_4d_pooled_diag.json`, superseding per-set `0.0`); full `lag × GC-direction` kernel nuisance deferred to Stage 2. |
| **102** | Mostly closed | Funnel, insertion exclusion, `X_10` resolution (`15.71%` excluded), `40–50 kb` turnover ACF, and MC power sim done; MC sim lacks gene clustering & 4-col nuisance, and uses **one-sided `α = 0.0125`** (now accurately labeled on `fig_s1b` Panel c!). |
| **103** | **CLOSED** | Base-level `sacCer2→sacCer3` liftover, identical 147-bp check on all 4 `GSE36063` tables, `GSE97290` rep1–3 length parity. |
| **104** | **CLOSED for Pillar-2 lineage side** | **`bole` 9/9 verified (`1.000000`, `C6` RC)** provides verified *Eutrema*-side Lineage II `gbM` coverage alongside `atha`/`alyr`/`esal`. `crub`/`brap` stay excluded pending original builds. |
| **105** | Mostly closed | Exon-excluded introns & Bewick CHG/CHH binomial calls done across all 4 verified species; multi-species orthologue ancestral `gbM` reconstruction runs in Stage 2. |
| **106** | **CLOSED** | Honest provenance text above, syntenic-block filter applied, *Conringia*/*Iljinskaea* accessions blocked, identity test suite separated. |
| **107** | **Awaiting `AUDIT 1a` ruling** | Identities (`9/9 -O` + broken fails), 4 oracles, `outer_cos` taper, separated Stipulation-S1 plots complete. **Open `[CRITICAL]`:** `stage1_histone_face_gate_passed = false` (`A_bg_R_nb < 2.0`), weak `D_i` corr, `H3Q85C` uncapped `32,636` / rep1-only, `Spombe` in-sample `-1 bp` shift. |
| **108** | **CLOSED** | `fig_origin_stage0_opportunities.png` redrawn (funnel, `±1.96 SE` + `120 bp` codon callout, `bole* 100.0%` C6 RC, split `d1/d2`). |

**Visual Inspection Request (`AGENTS.md` §2 Rule 11):** Please inspect all 3 committed PNGs:
1. [`results/fig_s1_origin_stage1_physical_calibration.png`](../../results/fig_s1_origin_stage1_physical_calibration.png) (**Stipulation-S1 phasing plots**, strictly separated `H4S47C`, `H3Q85C`, `MNase`)
2. [`results/fig_s1b_origin_stage1_oracles_and_4d_sim.png`](../../results/fig_s1b_origin_stage1_oracles_and_4d_sim.png)
3. [`results/fig_origin_stage0_opportunities.png`](../../results/fig_origin_stage0_opportunities.png)

*(Minor internal-audit note: `Human_GSE36979_MNase` left panel stretches y-axis to `±0.8` from `±73 bp` MNase edge bias; `origin_stage0_4d_pooled_diag.json`, `origin_stage0_exposure_audit.json`, and `origin_stage0_staging_manifest.json` omit `peak_rss_gb_decimal`.)*

---

## 4. Programmatic Claims-to-Artifacts Ledger (`SHA256`, all 25 verified 64-char)

| Artifact Path | SHA256 |
|---|---|
| `investigations/rotational_origin/origin_guard.py` | `15661ef7ccc48565b17fc00409fd690a1b56328ea730ae0d6d69bc4a972ff199` |
| `investigations/rotational_origin/origin_metrics.py` | `47a7c61d8f54be00ce7e2ae673c448ed423a8f5855c644b994242f246411d161` |
| `investigations/rotational_origin/stage0_stage_dev_refs.py` | `17b8ff16ccb73ab0cf876b0a66b1dc39b7869b213b032304424a85d860a530d7` |
| `investigations/rotational_origin/stage0_opportunity_audit.py` | `f5efe10099bf814a6f9011c801458352bce2dbc71427754e5b48040f2c71e497` |
| `investigations/rotational_origin/stage0_diag_4d_pooled.py` | `932125bbbec69df7d1558fe681c0c16cae43e66c47444964dce150a894ca03e3` |
| `investigations/rotational_origin/stage0_bole_verified9.py` | `f155f0460d2946645550ef81d09ae93cdc226aa88c86a888cd4e758c5a648145` |
| `investigations/rotational_origin/stage0_replot_fig.py` | `8a5e62fcb1c3961736137896e694414612b8253d649f626c562fd917a8fcd850` |
| `investigations/rotational_origin/stage1_yeast_liftover.py` | `6df59c0223de652565da46b7f3f615a0ad43c37840af5384990543946d67de41` |
| `investigations/rotational_origin/stage1_oracles.py` | `ed6376cd9ea24cfdc07a84ef9c079cb0d12a1e403598c99e60cbc992e95a6495` |
| `investigations/rotational_origin/stage1_physical_calibration.py` | `aa5a54ecb3102a74e23d2ef352c764d9730fbe37a682055bb40c15ff8b780250` |
| `tests/test_origin_safeguards.py` | `3ccdcca89270a177940a75eb64786a79b44ed4e8519d083a220b597a751355b2` |
| `tests/test_origin_identities.py` | `022fd7721cf72d50874a9a1ac43844b6c7720219898b5f7f1249741c2638d84d` |
| `results/origin_stage0_staging_manifest.json` | `04d38fb44350c8483af649f14de689af29ebe2126c407db9bc80663c7950961a` |
| `results/origin_stage0_opportunity_audit.json` | `2a2b29afd43f5aa10b1e3ee0f3d21cbdf464f28647292f4ac6ac170996f6c5c0` |
| `results/origin_stage0_4d_pooled_diag.json` | `ab4a2011e849b55eee0467f0638edadfced2e430262be62ac6b9230dfa7ae065` |
| `results/origin_stage0_bole_verified9.json` | `26aebe6685b21b6f5b8ad5e99f18246f9131c9dfbd76d4d3f71b206a81d221eb` |
| `results/origin_stage1_yeast_liftover.json` | `3d991a6a94250ec3e6159c4b03a725f1b7c74862a2d708cd5a182a06c9b9e105` |
| `results/origin_stage1_oracles.json` | `610b3fe466cfe09130987affc1fcbb13474d2ba716128802c8529859817dc9ca` |
| `results/origin_stage1_physical_calibration.json` | `e3f6977b0256c818a28f5204671893efe95f7feb0d1880c1a4957c865df2f9f4` |
| `results/fig_origin_stage0_opportunities.png` | `4440b81c0630ba75f1ea5a79ff3a91333eee40c2b925ee4f1b5a7566441f6f6c` |
| `results/fig_s1_origin_stage1_physical_calibration.png` | `e6154b95763b2948b347af22866416426dcef2bf3c385e65a1abe1abf93bd2f0` |
| `results/fig_s1b_origin_stage1_oracles_and_4d_sim.png` | `86df45832d6e086f1595df1466964848262deb76d6bde4b62edce901de3b6f24` |
| `splits/human_chrom_splits.tsv` | `ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338` |
| `splits/yeast_chrom_splits.tsv` | `cfe12e12f8dea2c97e231829af65a233a0abd662e351ed43f32fd48a6ad7f3ab` |
| `splits/CORDUROY_DEV_LOCK.json` | `d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd` |

---

## 5. Copy-Paste External `AUDIT 1a` Prompt

```text
Please perform external AUDIT 1a (read-only) on weft-phase commit 563c66e779bf42a69a7cf3c1aed784d8bba9f18d (docs/audit/HANDOFF_AUDIT_29_ORIGIN_STAGE1_AUDIT1A.md, docs/ROTATIONAL_ORIGIN_PLAN.md).
Verify: (1) resolution of Pass 28 Steers 100-108, Conringia/Iljinskaea blocks, sacCer2->sacCer3 liftover, B. oleracea 9/9 RC transform, and pooled M_ij / 4-oracle results; (2) all 3 PNGs including Stipulation-S1 phasing plot results/fig_s1_origin_stage1_physical_calibration.png.
Please rule explicitly on: (a) stage1_histone_face_gate_passed = false (A_bg_R_nb = 1.10-1.59 < 2.0 vs unseen 2-fold CV direction t = +20.5..+66.0 on 4/4 H4S47C + H3Q85C) and weak D_i / negative Q_f Δ on Human/Pombe/H3Q85C; (b) whether B. oleracea (9/9 = 1.000000) opens Pillar 2 Stage 2 alongside atha/alyr/esal; and (c) whether Pillar 1 Stage 2 (anc-4D M_ij + full lag x GC nuisance + synonymous-codon null) is cleared to open.
Tag every steer [BLOCKING] or [WORDING]. Do NOT touch VAL_DEV, VAULT_FINAL, or Conringia planisiliqua.
```
