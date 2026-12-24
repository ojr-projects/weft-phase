# `AUDIT 1` Handoff (Pass 26) — Astra `DEV` Gates G1–G2: Intra-`CC` Rotational Choice

- **Date:** 2026-12-24
- **Track:** `weft-phase` / Astra Discovery Arm (`investigations/cc_rotational_choice/`, [`docs/novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md`](../novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md))
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT`** *(Builder-submitted `AUDIT 1` `DEV` freeze prior to Gates G3–G4 external confirmation)*
- **Frozen Code & JSON Commit SHA:** **`071e26369ae4b6c9ad888cdb8efeb7512978a88e`** (`071e263`, pushed to `origin/main`; builds on `54cc0bc` novelty plans and `59441df` Gates G1–G2)
- **Held-Out Split Seal Status:** **`DEV_ONLY` — STRICTLY INTACT** (`splits/CORDUROY_DEV_LOCK.json` SHA256 `d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd`; `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`). Every Astra script enforces first-line exclusion of `VAL_DEV` (`chr4,6,12,14,18,21`) and `VAULT_FINAL` (`chr2,8,10,16,20`), restricting all reads to the **11 human `DEV` odd autosomes** (`chr1,3,5,7,9,11,13,15,17,19,22`).
- **Untouched Paths & Safeguards:** `git diff --stat a915519..071e263 -- weft_phase/ rust/ splits/ manuscript/` is **empty**; frozen `_core.cpython-312-x86_64-linux-gnu.so` unchanged (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`); `python -O -m unittest tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` → **`6/6 OK`** (`3.083s`).

---

## 1. Executive Summary (Strictly From Committed JSON Artifacts)

Astra tests whether nucleosome rotational phase steers **which cytosine** (`2nd-C / 3′-C` vs `1st-C / 5′-C`) mutates inside an isolated UV-sensitive `CC` pair (`ACCA`/`GCCA`, common `CC` midpoint `p0 + 0.5`, strand-oriented `148 bp` windows), conditioning out total lesion incidence.

- **Gate G1 — Blinded `DEV` Feasibility, Hygiene & Oracles (`cc_choice_dev_feasibility.json`, `cc_choice_dev_oracles.json`):**
  - `74,044` matched, thinned (`D_min = 200 bp`), whole-`148 bp`-masked (`umap k50 == 1.0`, non-RepeatMasker, non-TRF, zero `N`) `RCCA` single `C→T` events (`47,991` `ACCA`, `26,053` `GCCA`, `p_2ndC = 0.5401`, `n_non_cds = 71,527`, `n_cds = 2,517`) across `168` deduplicated UV-rich cutaneous melanoma donors (`50` `PCAWG` `MELA-AU`, `n = 23,751`; `118` `non-PCAWG`, `n = 50,293`; `Kish N_eff = 60.64` count / `60.19` weight, `sum_w = 18,167.94`).
  - Pre-thinning hygiene excluded `46` `Eye-Melanoma`, `47` `SBS7 = 0`, and `10` `SBS7`-low `non-PCAWG` samples plus `24` `PCAWG` donors, and caught/removed **`11,867` adjacent split `CC→TT` SNP pairs** in `non-PCAWG` (`0` in `PCAWG`, which retained `932` valid `RCCA` `CC→TT` DNPs).
  - Twin-band verification: `±[200, 500]` bp gave `18.95%` (`ACCA`, `K_eff = 2.575`) and `20.53%` (`GCCA`, `K_eff = 2.845`) attrition; pre-locked `±[200, 1,500]` bp gave **`2.33%` pooled attrition** (`2.24%` / `2.49%`) and **`mean K_eff = 6.651`**.
  - Calibration & oracles: synthetic strand-orientation check **`pass = true`** (phase error `0.21°–0.95°` across `0°, ±90°, 180°`; unoriented `±90°` cancels `2.6082 → 0.03899` and `2.65561 → 0.00724`). Common-midpoint real-genome null (`1,000` draws): **`FPR = 0.049`** (`median_p = 0.5038`, `0` CGM PSD fixes). **Oracle-Fail #1** (1 bp shifted anchor centering on the mutated C): **`FPR = 1.000`** (`200/200`, `mean_amp = 0.15985`, `median |φ| = 61.3°`). **Oracle-Fail #2** (unstratified `ACCG`): see Caveat #1 below.
- **Gate G2 & G2b — Primary `DEV` Test, Sensitivity Sweep & Physical `A2` Confirmation (`cc_choice_dev_primary.json`, `cc_choice_dev_a1_a2_diag.json`):**
  - Positive control total `RCCA` phasing: `amp = 0.27383`, `phi = −44.14°`, `R_nb = 13.5998`, `p_rademacher <= 0.001 (1,000 draws)`. Local `hg19` `DEV` `GSE119249` `RCCA` CPDs: cellular `amp = 0.11339, phi = +11.1°, R_nb = 2.9587, p <= 0.001`; naked `amp = 0.03013, phi = +138.94°, R_nb = 0.3870, p = 0.019`.
  - **Primary map-free `A1` (`M = 6` bp, two-way `donor + 10 kb block` CGM 2-df test):** raw **`amp = 0.09046`, `phi = −33.63°`, `T² = 16.2215`, `p_perm <= 0.001 (0/1,000 ge)`**; covariate-residualized (oriented `6-mer`, `tx_strand`, cohort, 12-feature cubic composition) **`amp = 0.09072`, `phi = −33.68°`, `T² = 16.4424`, `p_perm <= 0.001 (0/1,000 ge)`**; block-Rademacher `p_perm <= 0.001`; parameter-free `WW−SS` `amp = 0.07359`, `phi = −49.0°`, `p_perm = 0.0210`.
  - **63-frequency narrowband selectivity:** raw `R_nb = 2.1991 [0.9303, 4.6760]`, `delta_nb = +0.006713 [−0.000602, +0.013511]`; resid **`R_nb = 2.3252 [1.0278, 4.4087]`, `delta_nb = +0.006890 [+0.000277, +0.013649]`** (see Caveat #2).
  - **Concordance (`17/17` core sensitivity arms `p <= 0.030`, `phi ∈ [−25.46°, −49.0°]`):** `M = 10` (`p = 0.0040, φ = −33.09°`), `M = 15` (`p = 0.0030, φ = −47.66°`), same-strand twins (`p <= 0.001, φ = −32.71°`), `ACCA` (`p <= 0.001, φ = −38.63°`), `GCCA` (`p = 0.0080, φ = −25.46°`), `+` strand (`p = 0.0210, φ = −29.91°`), `−` strand (`p <= 0.001, φ = −34.76°`), `5%` donor weight cap (`p <= 0.001, φ = −35.18°`), `PCAWG` (`p = 0.0300, φ = −27.19°`), `non-PCAWG` (`p = 0.0040, φ = −36.16°`), `non-CDS` (`p <= 0.001, φ = −32.42°`), `TS` (`p = 0.0090, φ = −41.56°`), `NTS` (`p = 0.0210, φ = −37.62°`), `intergenic` (`p <= 0.001, φ = −26.79°`), and leave-one-donor-out across all `168` donors (`T² ∈ [15.232, 18.158]`, `amp ∈ [0.08211, 0.09480]`). Underpowered `CDS_only` (`n = 2,357, p = 0.346`) and `PCAWG` tandem `CC→TT` share (`n = 913` DNPs / `24,664`, `t2 = 0.4593, p = 0.8042, R_nb = 0.8892`) are null.
  - **5-fold grouped CV (`M1` vs `M0` incl. donor/6-mer/cubic/simple-dinuc):** donor-grouped **`ΔLL = +0.000316/ev [+0.000116, +0.000501]`** (`total = +23.415`, `dp_half_obs = 1.841 pp [1.083, 2.516]`, `6.78×` de-attenuated **`δ_bio = 12.48 pp [7.35, 17.06]`**); chrom-grouped **`+0.000315/ev [+0.000116, +0.000504]`** (`dp_half_obs = 1.773 pp`, `δ_bio = 12.02 pp [6.90, 16.59]`).
  - **Independent physical `A2` HeLa interphase H4S47C dyad overlay (`26,551` hits, `−1 bp` shift):** `corr(A1.re, cos_pyr) = +0.2982`, `corr(A1.im, +sin_pyr) = +0.3116`, **`arg(A1 × conj(A2_pos)) = −0.96°`**. `A2` 2-df CGM test: **`T² = 13.4705`, `p_perm <= 0.001 (0/1,000 ge)`, `p2 R_nb = 5.05`**, peak-to-trough **`δ_bio_A2 = 3.864 pp`** (`a2_sin_pyr` binned `52.16%` vs `56.06% = −3.90 pp`; `a2_cos_pyr` `+0.78 pp`). Map-free `A1` replicates outside HeLa dyads (`n = 47,493`, `amp = 0.08409, phi = −30.32°`); twin controls are neutral (`z_ctrl diff amp = 0.01066`).

---

## 2. Internal Code & Data Integrity Reviews (`AGENTS.md` §3 Mode A Rule 3)

1. **G1 Reviewer (`1de7b525-0d9d-4334-9f4c-81ff084f9bfd`):** Audited `dsp_cc.py` and `session1_blinded_feasibility.py`. Caught and resolved 3 bugs before the final G1 run: (a) synthetic unit-check phase sign inversion and ~15° mononuc-to-dinuc offset; (b) `within_donor_motif_block` unequal-size concatenation (replaced with `(stratum, block)` Rademacher sign-flip); (c) `-`-strand `Oracle-Fail #1` `+1 bp` offset relative to index 73. Verified `+`/`-` strand `C1`/`C2` parity, mask/GTF columns, cohort joins, `±2 bp` proximity, and first-line vault guards clean.
2. **G2 Reviewer (`014dce64-8846-4056-ae73-603bf2d622ac`):** Audited `session2_dev_primary.py`. Caught and resolved 4 bugs (initial G2 run cancelled prior to output; re-run cleanly): (a) `_grouped_cv_logit` `beta_x` slice offset for `cv_chrom`; (b) `-`-strand `ev_cnt == 0` `NaN` poisoning in HeLa `A2` overlay; (c) `-`-strand `hi = searchsorted(dy, pm + 73)` missing bin `+73.5` (fixed to `pm + 74`); (d) `GSE119249` front-of-file `break` biasing to `chr1` (replaced with per-chrom reservoir sampling across all 11 `DEV` autosomes).

---

## 3. Claims-to-Artifacts Ledger, Stipulation-S1 Plot & SHA256s

> **Visual Inspection Request (`AGENTS.md` §2 Rule 11 — Stipulation S1):** Both Claude Fable and O.J.R. are requested to inspect [`results/fig_s1_cc_choice_geometry.png`](../../results/fig_s1_cc_choice_geometry.png) alongside the JSON metrics before any alignment verdict or Gate G3–G4 unsealing.

| Artifact Path | SHA256 | Role |
|---|---|---|
| `investigations/cc_rotational_choice/dsp_cc.py` | `7e23e10b76fb46a9e0fc330ce244e686e68dfb8856c8d13b0a0576e0d69e7eec` | Strand-oriented `148 bp` DSP, `4-mer` twins, CGM & perm engine |
| `investigations/cc_rotational_choice/session1_blinded_feasibility.py` | `d2c2021640768b9b65bddcd0be36baa06b600089b89f2da8bdc5d7527d507352` | Gate G1 extraction, hygiene, feasibility & oracles |
| `investigations/cc_rotational_choice/session2_dev_primary.py` | `8beb5949ece162378519a08bd8be00a1d2d9c718b0685656576bfb3b0503a697` | Gate G2 primary tests, CV, `A2` HeLa, `GSE119249` & S1 plot |
| `investigations/cc_rotational_choice/session2b_a1_a2_alignment_diag.py` | `4dffe86a854d351fe1cf48b5a02fd307a103526e75b85c3098853c8a2386b3b8` | Gate G2b `A1`-vs-`A2` alignment, twin neutrality & joint OLS |
| `results/cc_choice_dev_feasibility.json` | `f7907b98707f91fe7f73833ba3d082c4b930523fab69389b82d80c868800d354` | Blinded Gate G1 counts, attrition, MDE, ACF |
| `results/cc_choice_dev_oracles.json` | `578fb7b58d64cef90895929466f83e07fc55d613782ef3caf2fff7754a622197` | Synthetic strand check, null FPR & Oracle-Fail #1/#2 |
| `results/cc_choice_dev_primary.json` | `fa69b117ec0f3b2e509645b2a4d15314351d67a100719731947501e7989ae5686` | Gate G2 primary/sensitivity/CV/`A2`/`GSE119249` output |
| `results/cc_choice_dev_a1_a2_diag.json` | `c7a6dbf823b5f6b56ebd3c00675d0293e33a25194027c39a968f181069a15c8b` | Gate G2b `A1`-vs-`A2` alignment & twin-neutrality JSON |
| `results/fig_s1_cc_choice_geometry.png` | `db3ce6df90788ff0dea5c8955f2410cb32d642ad3c238addadae3b446b10183a` | **Stipulation-S1 plot** (spectra, complex vector, `A2` overlay, forest) |

---

## 4. Upfront Caveats & Honest Provenance Disclosures

1. **`Oracle-Fail #2` (Unstratified `ACCG`) Did Not Cross `> 25%` (`0.060` vs `0.040`):** With `n_accg = 6,163` (`11.4%` of `ACCA+ACCG`), `marginal_p2_acca = 0.5423` vs `marginal_p2_accg = 0.4082`, and `4-mer` twin-subtracted means `(+0.194, −0.183)` vs `(+0.085, −0.105)`, the unstratified bias is attenuated to ~`0.12σ`, leaving `fpr_unstratified_broken = 0.060` (`pass_broken_gt_25pct: false`) and `fpr_motif_stratified_fixed = 0.040`. All G2 inference stays strictly `(donor, motif)`-stratified.
2. **Raw `delta_nb` 95% Lower CI Grazed Zero (`−0.000602`):** `spectrum_63freq_raw` cleared `R_nb = 2.1991 >= 2.0`, but a secondary ~`13.0 bp` bump in Panel a pulled `delta_nb_ci95[0]` to `−0.000602` (flagging automated `gate_g2_stat_pass = false`). The covariate-residualized spectrum passes both (`R_nb = 2.3252`, `delta_nb_ci95 = [+0.000277, +0.013649]`). **Audit ask:** please inspect Panel a closely for whether the `13.0 bp` bump reflects finite-sample noise or a flanking/broadband mode, and advise on whether the `13.0 bp` sideband warrants a specific check in G3–G4.
3. **`A1` `Re` Boost vs `A2` Quarter-Turn `Im` Slope & Sign Convention:** On the exact same `26,551` HeLa-hit events, `A2` (`a2pos`, `cos + i·sin`) puts the choice vector squarely at quarter-turn slope (`phi = −76.65°`, `Re = +0.0093, Im = −0.0394`; `sin` high−low `−3.90 pp`, `cos` `+0.78 pp`), whereas `A1` has matching `Im` (`−0.0506` pooled, `−0.0648` on hits) **plus** a larger `Re` difference (`+0.0764` pooled, `+0.0819` on hits; `phi = −33.52°` / `−38.35°`; descriptive unclustered joint OLS on hits: `A2_sin z = −3.93`, `A1_re z = +3.16`, `A2_cos z = +0.12`, `A1_im z = −1.30`). Note that `session2` `a2_mh_twoway_test` uses `exp(−i·2πf₀d)`, the exact complex conjugate of `A1`'s `cos + i·sin` (`phi = +80.3°` raw JSON = `−80.3°` in `A1`'s frame). Also note the magnitude gap between `A1`'s `6.78×` de-attenuated swing (`12.48 pp`) and `A2`'s direct physical HeLa swing (`3.864 pp`).
4. **Execution Chronology (`SANDBOX`):** Gate G1 initially OOM-killed (`14.77 GB` RSS) before the 9-byte array/bitmask rewrite (`13.25 GB` peak); `session2_dev_primary.py` had a post-run `suptitle` clipping fix re-rendered from saved JSON (`cc_choice_dev_primary.json` untouched). Scripts ran on `DEV` during `SANDBOX` and were committed/pushed in `59441df` and `071e263` (`LAB_NOTEBOOK.md` Entry 25).

---

## 5. Proposed Gates G3–G4 Design for Fable Vetting (Not Yet Executed)

No new downloads or held-out runs will begin until Claude Fable clears `AUDIT 1`:
- **Gate G3 (Tier-1 Mechanistic Bridge — Local WSL2, `< 2 GB`):** Stage processed paired cellular *rad16Δ* (`GSE284099`) vs *in vitro* naked-DNA (`GSE284778`) yeast `dCPD-seq` (Laughery et al. 2026) strictly on `splits/yeast_chrom_splits.tsv` `DEV` chromosomes first, verifying exact `5′-U` vs `3′-U` cleavage convention on `TCG` positive controls before testing the identical `RCCA` / isolated-`CC` midpoint `2nd-U − 1st-U` cellular-minus-naked contrast (plus yeast `VAL_DEV` → `VAULT_FINAL` once pre-registered).
- **Gate G4 (Independent External Human Confirmation — `PCAWG`/`non-PCAWG` `VAL_DEV` & `VAULT_FINAL` Stay Permanently Sealed):** Freeze the `DEV` unit vector `û_DEV` (`phi = −33.68°` resid `A1` and `−80.3°` `A2` conjugate), and test once on a SHA256-locked **50/50 donor split (`EXT_VAL` → `AUDIT 2`, `EXT_VAULT` → `AUDIT 3`)** pooling donor-deduplicated `HipSci` `F-hiPSC` calls (`10.17632/6rfc2xrnyd.1`, `< 2 GB`) and `Tang et al. 2020` normal human skin melanocytes (`< 100 MB`), with `B-hiPSC` blood lines as UV-negative specificity control. *(Optional human `GSE159807` `circle-damage-seq` only on AWS EC2 Spot post-`AUDIT 1` if processed 1 bp gap BEDs are absent.)*

---

## 6. Copy-Paste Prompt for Claude Fable (`AUDIT 1` — Astra Pass 26)

```text
AUDIT 1 (Astra Pass 26 — DEV Gates G1-G2 Freeze, commit 071e263): Review docs/audit/HANDOFF_AUDIT_26_ASTRA_DEV.md, LAB_NOTEBOOK.md (Entry 25), investigations/cc_rotational_choice/{dsp_cc,session1_blinded_feasibility,session2_dev_primary,session2b_a1_a2_alignment_diag}.py, results/cc_choice_dev_{feasibility,oracles,primary,a1_a2_diag}.json, and Stipulation-S1 plot results/fig_s1_cc_choice_geometry.png.
Scrutinize: (1) strict DEV-only seal compliance & frozen engine untouched, (2) Gate G1 hygiene/oracles incl. Oracle-Fail #2 (0.060 vs 0.040), (3) the Panel a ~13.0 bp bump / raw delta_nb CI [-0.000602, +0.013511] vs resid [+0.000277, +0.013649], (4) the A1 Re boost (phi=-33.6 deg, 6.78x delta_bio=12.48 pp) vs physical HeLa A2 quarter-turn Im slope (conj phi=-80.3 deg, delta_bio=3.86 pp) & joint OLS (A2_sin z=-3.93, A1_re z=+3.16), plus the null PCAWG CC->TT tandem test (p=0.804), and (5) whether our proposed Gates G3-G4 (yeast rad16Δ dCPD-seq GSE284099/GSE284778 + 50/50 donor-split HipSci/Tang2020 external human confirmation) need any pre-registration tightening or extra confound checks before execution.
Log your pass in docs/audit/AUDIT_LOG.md tagging each steer [BLOCKING] or [WORDING], and state clearly whether G1-G2 clears AUDIT 1 to proceed to Gates G3-G4 (and any editorial ceiling verdict).
```
