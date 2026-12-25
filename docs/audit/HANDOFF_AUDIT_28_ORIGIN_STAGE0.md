# Confirmatory Handoff — `AUDIT 0`: Rotational Periodicity Origin Stage 0

- **Track:** `docs/ROTATIONAL_ORIGIN_PLAN.md` (*"Does evolution preserve the face of DNA presented to histones?"*)
- **Gate:** **`AUDIT 0`** — post-Stage 0 exposure audit, `DEV`-only staging, and blinded opportunity/power audit (**STOPPED prior to Stage 1**; `AUDIT 1a` and `AUDIT 1b` follow Stage 1 and Stage 2 respectively).
- **Frozen Stage-0 Code/Results/Figure Commit:** `17b315d1d90794e8978024b4b66c3892bf1f9228` (`17b315d`, pushed to `origin/main`).
- **Preceding Docs Tidy-Up Commit:** `a56c945` (`docs/` top-level collapsed to 5 active files + 3 dirs; index in `docs/archive/README.md`). Astra Pass 27 closed at `ab11862` (`HARD_KILL`).
- **Mode:** `CONFIRMATORY — AWAITING AUDIT` (`VAL_DEV`, `VAULT_FINAL`, `1000g_30x_chr18*`, `1000g_30x_chr20*`, and *Conringia planisiliqua* strictly sealed/unfetched).

---

## 1. Seals, Blindness & Test Integrity

- **Protected repository paths unchanged:** `git diff --stat a56c945..HEAD -- weft_phase/ rust/ splits/ manuscript/` is empty.
- **Frozen Corduroy binary SHA256:** `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` (`./rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so`).
- **Lock state:** `splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY` (`val_dev_sealed: true`, `vault_final_sealed: true`).
- **Outcome blindness:** `outcome_data_read: false` in both `origin_stage0_exposure_audit.json` and `origin_stage0_opportunity_audit.json`. *S. cerevisiae* (`scer`) sequence was withheld from ancestral `00`, disruption `D_i`, and opportunity `R_ij` calls; zero *E. salsugineum* (`esal`) substitutions were read; *Conringia planisiliqua* was never downloaded (`reserved_pillar2_holdout_downloaded: false`, `conringia_guard_verified: true`).
- **Frozen frequency convention:** `exact_1_over_10p3` (`f0 = 0.0970873786407767 bp⁻¹`, period `10.3 bp`; `Δ = 8.243267997801174e-05 bp⁻¹` vs Corduroy `ON_FREQS` bin `10.2913 bp`).
- **Unit/safeguard tests (`-O`, zero `assert` reliance):** `python -O -m unittest tests/test_origin_safeguards.py tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` → **`10/10 OK` (`3.403s`)**.
- **Resource envelope:** Stage-0 staging = **43 files / `1,850,554,904` bytes (`1.723 GB` << `15 GB`)** in `/home/oliver/data/weft_phase_ext/rotational_origin_dev/`. Stage-0c audit = **`peak_rss_gb = 1.23 GB`**, `174.7s` (<< `12 GB` RAM / `1h` ceiling).
- **Physical assay separation:** `H4S47C` (`mouse GSE82127`, `human GSE296340 -1 bp`, `S. cerevisiae GSE36063`, `S. pombe GSE46975`), `H3Q85C` (`S. cerevisiae GSE97290`), and `MNase` (`human GSE36979`, `mouse GSE82127`, `D. melanogaster S2`) are never pooled.

---

## 2. Key Stage-0 Findings & Two Actionable Catches

### A. Exposure Audit (`results/origin_stage0_exposure_audit.json`)
- **Retired invalid holdout:** `dm6 chr3L` fresh `VAULT_FINAL` proposal is **withdrawn** (`chr2L`/`chr3L` exposed in `investigations/translational_positioning/run_stage2_dev.py`; all 5 major arms exposed in Track 5 UV `pilot/run_v2_track5_cross_phylum.py` and `pilot/track5_cross_phylum_uv.py`). `dm6` is retained solely as mapped-vs-masked calibration; non-`dm6` closed drosophilids (`Kim et al. 2021`, `PRJNA675888`) are reserved unopened until Stage 3.
- **Human germline dir audit:** `1000g_30x_chr18.annotated.vcf.gz` (`594.91 MB`) and `1000g_30x_chr20.annotated.vcf.gz` (`506.75 MB`) marked `HARD_BLOCKED_HELD_OUT`.
- **Human pedigree/sperm access:** `CEPH` 3-gen DNMs open & staged; `deCODE` `aau1043_datas5_revision1.tsv` `403` to automated HEAD (browser-only supplement); `GEL 2025`, `Neville 2025 NanoSeq` (`EGAD00001015590/2`), and `Qin 2026` require managed/restricted access.

### B. `sacCer2 → sacCer3` Coordinate Crosswalk (`all_16_exact_length_match = false`)
- Only **`chrVIII`** and **`chrXIV`** have `delta_bp = 0`. All other 14 chromosomes differ within `<1%`:
  - `DEV`: `chrI +10`, `chrIII +3`, `chrV +5`, `chrVII -7`, `chrIX +3`, **`chrXI +362`**, `chrXIII +2`, `chrXV +2`.
  - `VAL_DEV` (sealed): `chrIV +14`, `chrVIII 0`, `chrXII +2`, `chrXVI +4`.
  - `VAULT_FINAL` (sealed): `chrII +6`, `chrVI +13`, `chrX +9`, `chrXIV 0`.
- **Stage-1 implication:** Do **not** blindly overlay `sacCer2` `GSE36063` `H4S47C` coordinates onto `sacCer3`; apply explicit liftover/coordinate alignment before Stage-1 benchmarking.

### C. Pillar 1 (*Saccharomyces* `DEV`, 8 chroms, `5,337,078 bp`) — **Catch #1: Compact-Genome Intergenic Collapse**
- Unique 1-to-1 `minimap2` (`-k 11 -w 4 -Y`, keeping `0x800` supplementary + `cov>1` mask) coverage: `spar` **89.92%** (`4,798,985 bp`), `smik` **85.55%** (`4,565,990`), `sjur` **85.65%** (`4,571,322`), `skud` **83.89%** (`4,477,499`), `suva` **81.70%** (`4,360,145`).
- Gap-free 5-species `147 bp` windows = **`1,514,737`**, of which only **`341`** are whole-`147 bp` intergenic non-promoter and **`1,114`** are whole-`147 bp` promoter (`500 bp`), versus **`192,249` `4D` synonymous windows**!
- Proxy early GC disruptions (thinned `200 bp`): **`974` total** (`0` intergenic non-prom, `2` promoter, **`290` `4D` synonymous**); **`974/974`** have both GC signs (`133,752` GC-gain + `87,684` GC-loss callable opportunities).
- **Model disagreement counts:** `R_ij` disagrees with standalone marginal `Q` on **`937/974` (`96.2%`)**, bulk GC restoration on **`916/974` (`94.0%`)**, and forbidden pair cross-term `I_ij` on **`974/974` (`100.0%`)**.
- **Physical map coverage (strictly separated):** `H4S47C` (`GSE36063`, `sacCer2`) = `437,987 bp` / `279` disruptions hit; `H3Q85C` (`GSE97290`, pointwise `>= Q75`) = `89,313 bp` / **`48`** disruptions hit.
- **Spatial ACF (`spatial_acf_qf`, `250–50,000 bp`):** flat (`-0.0261` at `250 bp`, `-0.0036` at `500 bp`, `-0.0098` at `1 kb`, `+0.0397` at `2 kb`, `-0.0055` at `5 kb`, `-0.0082` at `10 kb`, `-0.0039` at `25 kb`, `+0.0159` at `50 kb`; `n_pairs = 1,670–3,113`).
- **Empirical rule-of-thumb power (`α = 0.025` two-sided, 80% power, `within_set_sd_R = 3.425309`):** `MDE` = `0.2180 / 0.1379 / 0.0975 / 0.0617` log-odds per SD of `R` for `200 / 500 / 1,000 / 2,500` realized pairs.

### D. Pillar 2 (Brassicaceae `DEV`, *Conringia* Hard-Blocked) — **Catch #2: `brap` `allc` Build Mismatch**
- `GSE75071` `allc` C/G base-identity build checks via official NCBI `assembly_report.txt` aliases:
  - **`atha`:** `500/500` (`true`), `30,412` genes `cov >= 50`, `median mCG = 0.0229`, `44.67% >= 0.05`.
  - **`esal`:** `500/500` (`true`), `28,338` genes `cov >= 50`, **`median mCG = 0.0050`, `17.85% >= 0.05`** (confirmed `gbM` loss).
  - **`alyr`:** `500/500` (`true`), `31,511` genes `cov >= 50`, `median mCG = 0.1527`, `65.31% >= 0.05`.
  - **`crub`:** `500/500` (`true`), `26,893` genes `cov >= 50`, `median mCG = 0.1244`, `60.55% >= 0.05`.
  - **`brap`:** **`85/500` (`build_verified_ge_95pct = false`!)** — `GSE75071` `B. rapa` `allc` is on `v1.5`, NOT `v3.01` (`GCF_000309985.3`). Must swap to matching `B. rapa v1.5` or drop `brap` methylome prior to Stage 2.
- **`A. thaliana` ancestral `gbM` vs `UM` (Stage-0 cutoff `>= 0.05` / `<= 0.01`; Stage 2 will switch to Bewick 2016 binomial `gbM` test):** `13,215` `gbM` (`604,547` CDS / `329,944` intron CpGs, median len `2,703.0 bp`, GC `0.3886`) vs `11,992` `UM` (`386,494` CDS / `176,921` intron CpGs, median len `1,457.0 bp`, GC `0.3854`). Length common support `[595.7, 3,303.4] bp`: **`8,119` `gbM` + `9,812` `UM`**.

### E. Calibration Arms (`DEV`)
- **Open `CEPH` 11-autosome `DEV` DNMs (`14,926` total `DEV`):** `third_gen = 12,097` (`2,010` pat / `497` mat / `9,590` na; `12,878` non-DEV excluded), `second_gen = 2,251` (`1,777` pat / `435` mat / `39` na), `gonosomal = 244`, `post-pgcs = 334`.
- **`dm6` S2-mapped valid `147 bp` windows:** **`67.89%`** (`62,903,585 / 92,652,418`; `chr2L 68.05%`, `chr2R 67.69%`, `chr3L 67.85%`, `chr3R 68.03%`, `chrX 67.76%`).

---

## 3. Fresh Internal Seal & Blindness Audit (`7813bc9f-5b88-47c1-89e9-0e94d9c7f010`)

Clean-context read-only audit verified `0` `assert`s, zero held-out/`Conringia` reads, and exact math in `origin_metrics.py` (`exact_single_sub_delta_q` vs brute force `<= 1.17e-16`, `WW-SS` exact `0j` on `A↔T`/`G↔C`, `R_ij == -w_j² dx_j² - I_ij` to `3.55e-15`). Six bugs were caught and fixed before re-running and freezing `17b315d`:
1. `best_gc` tie-break bug in `stage0_opportunity_audit.py` (fixed to store `(gc_sc, dm, key)`).
2. Unshuffled `[:2000]` `chr1`-only histogram in Panel c (now plots full `13,215` / `11,992` sets).
3. Yeast GFF CDS `phase` ignored on `68/2,775` records (now slices leading `ph` bases on first exon).
4. `H3Q85C` `.any()` `973/974` coverage artifact (now pointwise `h3_arr[i]` → `48/974`).
5. `dm` window centering (now fixed window `anc[i-hw : i+hw+1]`).
6. Added/hashed all 4 NCBI `*.assembly_report.txt` files in `stage0_stage_dev_refs.py` (`43` files total) and clarified `sacCer2→sacCer3` comment in `stage0_exposure_audit.py`.

**Minor non-blocking items disclosed as-is:** `scer` `sacCer3_dev.fa.gz` is read solely for the `is_4d` compartment flag (strictly withheld from `anc`/`D_i`/`R_ij`/`dm`/`a_bg`); `preset="asm20"` is an unused parameter in `_align_species_to_dev_ref`; `mde_by_n = 3.083/sqrt(N_realized)` is an analytical rule-of-thumb (not a full simulation); `atha_fpkm` is loaded (`33,602` entries) but not yet matched in Stage 0; `cds_m` unions all isoforms.

---

## 4. Programmatic Claims-to-Artifacts Ledger (`SHA256`)

| Artifact Path | SHA256 | Role |
|---|---|---|
| `investigations/rotational_origin/origin_guard.py` | `ef3b11a08e13858ad939e960a40d2707be9e370fa4e2ef0ad6f02f4accea3940` | Split/holdout/`f0` enforcement |
| `investigations/rotational_origin/origin_metrics.py` | `aa46ff1f0c9afd81caec5ab96ad1dc19174643bb8fe91d7af1df47e54ce77091` | Exact `Q_f`, `D_i`, `R_ij`, `I_ij`, `WW-SS` |
| `investigations/rotational_origin/stage0_exposure_audit.py` | `2592074b13dc11dfd4838281b9f64abe7948eaa9583e3f7400f1bf8d9d20e9db` | Exposure & access audit |
| `investigations/rotational_origin/stage0_stage_dev_refs.py` | `27ac38b7682fbdebdafad03f23f89321f2d0eff64d374c6943651327936faade` | `DEV`-only 43-file staging |
| `investigations/rotational_origin/stage0_opportunity_audit.py` | `5489ba27e7ed464836a7f80922333602b42eddf7c6986d6eae50037aa3a1c0ac` | Stage 0c blinded opportunity audit & figure |
| `tests/test_origin_safeguards.py` | `578665f5486cb58816319aa752ef0f41054e324c98be19a20f04f694a7fe3095` | Safeguard & identity unit tests |
| `results/origin_stage0_exposure_audit.json` | `cf01302b487bb5fd20424759ba293c0eda9538d8d8a49cd0fdd83d2247810752` | Stage 0a output |
| `results/origin_stage0_staging_manifest.json` | `e42b295fed24bfe0d731e829d953ced7871a2888d5b09aa40dd51996c1d69077` | Stage 0b manifest (`43` files, `sacCer2→sacCer3`) |
| `results/origin_stage0_opportunity_audit.json` | `ad8e2cfb5c57be05bd77fccbe4f5524b56ceaa354d83d462d499ffa95cb571ba` | Stage 0c output |
| `results/fig_origin_stage0_opportunities.png` | `f12a19daeee5c884b91ac1569324d02eb3f31869cc1aa0ff8ba65b4ac16c1999` | **Stage-0 diagnostic figure (please inspect!)** |
| `splits/human_chrom_splits.tsv` | `ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338` | Pinned untouched |
| `splits/yeast_chrom_splits.tsv` | `cfe12e12f8dea2c97e231829af65a233a0abd662e351ed43f32fd48a6ad7f3ab` | Pinned untouched |
| `splits/CORDUROY_DEV_LOCK.json` | `d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd` | Pinned `DEV_ONLY` |

**Visual inspection request (`AGENTS.md` §2 Rule 11):** Please inspect [`results/fig_origin_stage0_opportunities.png`](../../results/fig_origin_stage0_opportunities.png) alongside `results/origin_stage0_opportunity_audit.json`. *(Stage 0 contains no outcome alignment yet; full Stipulation-S1 phasing plots against `H4S47C`, `H3Q85C`, and `MNase` begin in Stage 1.)*

---

## 5. Copy-Paste External `AUDIT 0` Prompt

```text
Please perform external AUDIT 0 (read-only) on weft-phase commit 17b315d1d90794e8978024b4b66c3892bf1f9228 (docs/audit/HANDOFF_AUDIT_28_ORIGIN_STAGE0.md, docs/ROTATIONAL_ORIGIN_PLAN.md).
Verify: (1) DEV_ONLY seal, Conringia/chr18/chr20 blocks, outcome blindness (no scer/esal test-branch reads), and frozen engine/split hashes; (2) the Stage-0 math/audit scripts, sacCer2->sacCer3 crosswalk, and results/fig_origin_stage0_opportunities.png.
Please rule explicitly on: (a) whether Pillar 1 DEV should scope as 4D-synonymous (+ synonymous-codon null) plus focal-only intergenic sites with exonic flanks given 341 whole-147bp intergenic windows; (b) swapping B. rapa to v1.5 vs dropping brap methylome after the 85/500 build mismatch; (c) required sacCer2->sacCer3 liftover for GSE36063 in Stage 1; and (d) whether Stage 1 (identities, 4 oracles, physical calibration + Stipulation-S1 plots) is cleared to run.
Tag every steer [BLOCKING] or [WORDING]. Do NOT touch VAL_DEV, VAULT_FINAL, or Conringia planisiliqua.
```
