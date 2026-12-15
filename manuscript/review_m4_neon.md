# Stage M4 Independent Manuscript Review (`review_m4_neon.md`)

**Reviewer:** Independent Neon Review Subagent (Stage M4, clean context)  
**Target:** `manuscript/draft.md` (cross-checked against `docs/MANUSCRIPT_PROTOCOL.md` §§2.1–2.4, `manuscript/FIGURE_SPEC.md` Section 2, `docs/audit/AUDIT_LOG.md` Pass 25 `Steers 81, 83, 84a–g`, and read-only result JSONs)  
**Overall Assessment:** Strong scientific core, clear three-pillar narrative, and completely free of workflow/vault/SHA256/audit-process leaks. However, **submission to M5/M6.5 is blocked by concrete data-table column mismatches in Table 1, a reversed stratification clause in Section 2.3, missing `Steer 84e` details, out-of-order and incomplete references (`[27]`–`[44]`), non-monotonic `Supplementary Table S4`–`S6` ordering, heavy number-peppering in several Results paragraphs, and Unicode math/US-spelling lint items.**

---

## 1. Priority 1 — Blocking Factual, Data-Parity & Steer Compliance Fixes

1. **`Table 1` (`L53–L65`) puts earlier 1:1 map-free (`v1` A1) phases into the `HeLa dyad phase (°)` column.**
   Cross-checking `Table 1` against `results/audit3_vault_summary.json` shows that five of the six populated entries in the `HeLa dyad phase (°)` column actually list the legacy 1:1 map-free phase (`vault_a1_phi_deg`) rather than the physical HeLa dyad overlay phase (`vault_phi_deg`):
   - **L55 (SBS7a):** reads `+2.1` (`vault_a1_phi_deg = 2.14°`), whereas HeLa dyad `vault_phi_deg` is **`+1.7°`** (`1.74°`).
   - **L56 (SBS17b):** reads `+179.8` (`vault_a1_phi_deg = 179.76°`), whereas HeLa dyad `vault_phi_deg` is **`+180.0°`** (`179.99°`, rounded per §2.2 Rule 1).
   - **L58 (PFV cells):** reads `+175.7` (`vault_a1_phi_deg = 175.72°`), whereas HeLa dyad `vault_phi_deg` is **`+179.2°`** (`179.24°`).
   - **L60 (UV A375 CPD):** reads `+2.5` (`vault_a1_phi_deg = 2.52°`), whereas HeLa dyad `vault_phi_deg` is **`+3.1°`** (`3.09°`, matching `FIGURE_SPEC.md` L40).
   - **L63 (cfDNA 278 individuals, 5′ ends):** reads `−3.4 to +4.2`, which is the range of 1:1 map-free (`A1`) phases (`−3.42°` pooled, `+4.17°` IH01, `−3.85°` BH01), not the HeLa dyad (`A2`) phases (`+1.16°` pooled, `+4.72°` IH01, `+1.72°` BH01).
   - *(Only L65 `1000G` `+172.9 (n.s.)` uses the true `A2` phase.)* Replace these five entries with the actual `A2` HeLa dyad phases.

2. **`Results` 2.2 (`L45`) mixes 1:8 and 1:1 A375 UV CPD phases and mischaracterises naked UV CPD.**
   - **L45:** `(+0.58° to +2.52°)` is not a range across independent datasets; `+0.58°` is 1:8 A375 (`v2_vault_final_ktwins.json`) and `+2.52°` is 1:1 A375 (`audit3_vault_track4.json`), while GM12878 is `−4.43°` (`v2_vault_final_ktwins.json`). State the 1:8 A375 phase (`+0.6°`; GM12878 `−4.4°`) cleanly.
   - **L45:** `reversing weak opposite-phase background on naked DNA` overstates `UV_CPD_Naked` on test chromosomes, which is statistically flat noise (`R_nb = 0.87`, `p = 0.153`, `φ = −99.2°` in `v2`; `R_nb = 0.39`, `p = 0.688` in `v1`), not a coherent opposite-phase signal. State that paired naked DNA lacks rotational periodicity (or remains flat).

3. **`Table 1` (`L61–L62`) mixes pre-matching counts and wrong-stratum counts into `Matched pairs (map-free)`, and puts `Δφ` in `Map-free phase (°)`.**
   - **L61 (*D. melanogaster* CPD):** `380,585 (pooled)` is `n_thinned_200bp` (pre-matching thinned sites), whereas `Matched pairs` for 6-mer 1:8 `UV0hr_Pooled` in `results/v2_track5_cross_phylum_ktwins.json` is **`199,824`** (`195,992` Rep 1; `198,101` Rep 2). Also, `+6.5 vs. S2` in the `Map-free phase (°)` column is `Δφ` against S2 MNase dyads, not the raw map-free phase—move `Δφ = 6.5° vs. S2 MNase` into the `Verification summary` column and report the raw map-free phase (or `≈ 0`).
   - **L62 (*C. elegans* CPD, `PATC < 275`):** `157,071+` is Rep 1 of the stricter `PATC < 100` stratum (`outside_PATC_strict_100`). In `outside_PATC_275` (`PATC < 275`), matched pair counts are **`169,748`** (Rep 1), **`172,646`** (Rep 2), and **`170,530`** (pooled). Update `157,071+` to the actual `PATC < 275` counts.

4. **`Results` 2.3 (`L73`) inverts the *C. elegans* `PATC` stratification wording.**
   - **L73:** `replicate positive minor-groove-out damage across both replicates whether excluding PATC scores ≥ 275, < 100, or whole-genome reads` literally says the analysis *excluded* `< 100` and *excluded* whole-genome reads. Rewrite cleanly to: `whether restricting to PATC scores < 275, stricter scores < 100, or evaluating whole-genome reads`.

5. **Cancer signature count parity (`L43`, `Table 1` L55, `Supplementary Table S3` L345).**
   - **L43** states `All 12 periodic cancer signatures tested on frozen held-out test chromosomes replicate cleanly`, then lists only **11** by name (`SBS7a, SBS7c, SBS7d`, `SBS1`, `SBS4 lung`, `SBS17a, SBS17b, SBS18, SBS5, SBS12, SBS40`), omitting `SBS4 liver (ICGC)`. Meanwhile **`Supplementary Table S3` (`L345`)** reports `SBS4 liver (ICGC)` (`n = 3,380`, `R_nb = 2.25`, `p = 0.032`) as `Dyad overlay null` without `Pass`, even though `passes_joint_gate = True` in `results/v2_all_splits_summary.json` (and `11 + SBS4 liver = 12 of 14` in `Table 1` L55 and `Fig. 2a`). Reconcile L43 and `Table S3` L345 (mark `Pass (dyad overlay null; p = 0.032)` or clarify `12 of 14` explicitly).

6. **`Steer 84e` & `Table 1` / `Supplementary Note 1` / `Table S4` parity (`L87`, `L298`, `L363`).**
   - **L298 (`Supplementary Note 1` item 5):** Reports the descriptive 7-mer-normalised HeLa dyad overlay instability (`R_nb = 0.90–12.02 on test chromosomes`), **but omits the 20-draw permutation floor** required explicitly by `Steer 84e` (`AUDIT_LOG.md` L2723). Add the 20-draw floor and cross-partition instability explicitly.
   - **L87:** Cites `(Supplementary Note 1; Supplementary Table S4)` right after `unstable descriptive overlays against physical dyads are omitted from inference`, yet `Supplementary Table S4` contains zero rows for those descriptive overlays (`5b`). Either add a compact non-gating `5b` summary block to that table or remove the misleading table pointer on that clause.

7. **Minor rounding/data reconciliation with `FIGURE_SPEC.md` Section 2 & `Table 1` (`L60`, `L103`, `L112`).**
   - **`Model A2` validation `R²_het` (`L103`, `L112`):** `draft.md` gives `0.738` (matching raw `0.738456` in `corduroy_endpoints_val_dev_addendum.json`), whereas `FIGURE_SPEC.md` L85 (`0.739`) and `AUDIT_LOG.md` L2685 (`0.739`) rounded up by `0.001`. Harmonise `FIGURE_SPEC.md`/Fig. 5 and `draft.md` to `0.738`.
   - **Naked `(6-4)PP` in `Table 1` (`L60`) vs `L47`/`Fig. 2d`:** `L47` reports `0.18` on held-out *validation* chromosomes (`Fig. 2d`), while `Table 1` L60 reports `naked (6-4)PP flat (0.02)` on held-out *test* chromosomes. Add `(test)` or `(0.02 test; 0.18 val.)` in `Table 1` L60 so readers do not see an unexplained discrepancy.
   - **`Supplementary Note 1` (`L295`) liftover timing:** `Both corrections were incorporated cleanly prior to final held-out testing` conflates the pre-test `-1 bp` HeLa shift with the `hg19 -> hg38` UV liftover fix that corrected an initial cross-build UV run (`FIGURE_SPEC.md` L123, L318). Phrase accurately: the `-1 bp` HeLa shift was applied prior to held-out testing, while the `hg19 -> hg38` liftover fix resolved an initial build mismatch on human UV CPD data (`Z = 37.50`).

---

## 2. Priority 2 — Citation Ordering, Reference Completeness & Table Ordering

1. **Out-of-order first citations (`MANUSCRIPT_PROTOCOL.md` §2.3 Rule 5).**
   References `[1]`–`[26]` appear in order in `Introduction` (`L19–L21`), after which the draft breaks order twice:
   - **`[27]`–`[37]`:** `L43` cites `[35, 36]` and `[34]`, and `L45` cites `[33, 37]` and `[32]`, **before** `[27]` (`L71`), `[28, 29]` (`L73`), and `[30, 31]` (`L85`).
   - **`[42]`–`[44]`:** `L134` cites `[43, 44]` **before** `[42]` (`L140`).
   Renumber `[27]`–`[44]` strictly by order of first appearance.

2. **Incomplete and suspicious references (`[38]`–`[41]`, `L258–L264`) plus misplaced `[42]` (`L154`).**
   - **`[38]` (`L258`):** Missing the article title (`Churchman, L. S., & Weissman, J. S. (2011). *Nature*...`).
   - **`[39]` (`L260`) and `[40]` (`L262`):** Missing article title, volume, issue, and page numbers.
   - **`[41]` (`L264`):** `Chen et al. (2026). *Molecular Cell*. https://doi.org/10.1016/j.molcel.2026.06.019` lacks author initials, article title, volume, issue, and pages, and `2026.06.019` appears to be an unverified or placeholder DOI. Verify or replace immediately ahead of M6.
   - **`L154`:** Cites Thomson (1982) `[42]` directly on `80 bp Hann-tapered windows [42]`. Since Pillar 2 uses Hann tapering rather than Slepian multitapers (`FIGURE_SPEC.md` L258), remove `[42]` from `L154` (keep `[42]` only at `L140` for harmonic regression/F-test).

3. **Non-monotonic Supplementary Table numbering (`MANUSCRIPT_PROTOCOL.md` §2.4 Rule 2).**
   In running text: `S1` (`L33`) → `S2` (`L35`) → `S3` (`L43`) → **`S5` (`L71`) → `S6` (`L75`) → `S4` (`L87`, `L106`, `L110`)** → `S7` (`L124`). Renumber `S4`–`S6` in order of first citation (cross-phylum = `S4`, cfDNA = `S5`, translational/exploratory/heterogeneity = `S6`).

4. **Table column, footnote & `Steer 84d` gaps (`Table 2`, `Table S1`, `Table S3–S6`).**
   - **`Table 2` (`L97–L98`, `L106`):** Define `(unif.)` in the `Table 2` footnote (`L106`) as the uniform gene-body control used in the earlier K562 validation run (matching `Fig. 4d` and `Steer 84c`), and state `999 permutations` for floor `≤ 0.001` (`Steer 84d`). Also state `999 permutations` in the notes to `Supplementary Tables S3`, `S4`, and `S5`, and alongside `L11` (`Δρ`) and `L47` (`p ≤ 0.001`).
   - **`Supplementary Table S1` (`L307`, `L309`):** `L307` (`MLV`) puts `×1.54 (val)` inside the `Test CI narrowing` column; move it to a validation ratio column or footnote, and clarify in a brief note why UV CPD lists `×3.03` CI narrowing here versus `×3.09` SNR gain in `L33` and `Fig. 1e`.
   - **`Supplementary Table S6` (`L397`):** `Circular mean (°)` for mononucleosome midpoints says `≈ ±180`, whereas `v2_track6_unique_donors_summary.json` reports `signed_0deg_mean = −0.045` and `98.9% < 0` without a circular-mean angle; write `— (98.9% < 0 at 0°)` unless a formal circular mean was computed.

---

## 3. Priority 3 — Big-Picture Clarity & De-Peppered Prose (`MANUSCRIPT_PROTOCOL.md` §2.2 Rule 1)

### Big-Picture Sense, Target & Real-World Payoff
The Introduction → Results → Discussion arc clearly communicates what Corduroy does, why pooling with matched local controls replaces fragile target-species maps, and where single-locus, pooling, and causal limits lie. Three small structural edits will sharpen readability further:
- **L21:** Starts with a lowercase typo (`despite widespread interest...` → `Despite widespread interest...`).
- **L23 & §2.1 (`L29–L31`):** Introduce **Pillar 1 (rotational)**, **Pillar 2 (translational)**, and **Pillar 3 (pooled diagnostics)** explicitly in `L23`, and open `L31` with a one-sentence bridge explaining the frozen 16-dinucleotide projection before jumping into `1:8` local twin subtraction (`Fig. 1a`).
- **L122 (`Discussion`):** Replace `diverge linearly across 10 kb GC isochores` with `diverge monotonically across 10 kb GC isochores`, because Pillar 3 evaluates Spearman rank correlation (`ρ`), not linear regression.

### Number-Peppered Paragraphs to De-Pepper & Offload to Tables
Paragraph-level density checks flag the following sections for trimming/table offloading:
- **`Abstract` (`L11`):** 249 words total (within the 275-word ceiling), but `L11` carries ~11 numeric/test tokens (`±250 bp`, `*|x|* > 20 bp`, `4`, `p ≤ 0.001` twice, `999 permutations`, `Δρ = +0.118`, `63%`, `278`, `±10°`). Dropping `±250 bp`, `*|x|* > 20 bp`, and `999 permutations` from the Abstract leaves 4–5 crisp headline numbers (§2.3 Rule 2).
- **`Results` 2.1 (`L33`, `L35`, `L37`):** `L33` packs 21 numbers / 7 parentheticals (`×1.30`, `×1.32`, `×0.79`, `×1.07`, `×0.85`, `×0.96–×4.07`, `×3.09`, `×7.2`) already tabled in `Supplementary Table S1`; keep only the `×1.30 vs ×1.32` block vs `×1.07` donor contrast and `×0.96–×4.07` range. `L37` packs 22 numbers across runtime, end-to-end parity tolerances, and the HeLa dyad shift; split runtime/parity from the dyad symmetry check into two short paragraphs.
- **`Results` 2.2 (`L43`, `L45`, `L47`):** `L43` is the densest paragraph in the paper (43 numbers/tokens, 11 parentheticals) because it enumerates 13 individual `SBS` identifiers inline inside stacked parentheticals despite `Fig. 2a` and `Supplementary Table S3`. Replace the inline list with biological classes (`12 of 14 tested signatures pass, spanning UV melanoma, 5-methylcytosine deamination, tobacco, and oxidative or 5-fluorouracil signatures, while APOBEC SBS2 and SBS13 remain flat; Fig. 2a; Supplementary Table S3`).
- **`Results` 2.3 (`L75`):** 30 numbers / 12 parentheticals in 170 words (`278`, `294`, `50,000`, `100–150 bp`, `±10°`, `0°`, `2.7°`, `160–175 bp`, `98.9%`, `−0.045`, `200`, `r = 0.58`, `r = 0.16`, `p = 0.91`, `~27%`). Retain the headline metrics (`278/278` within `±10°`, `2.7°` SD, `98.9%` midpoint inversion, `~27%` biological variance share) and refer to `Supplementary Table S6` for correlations and cohort details.
- **`Results` 2.4 (`L81`, `L87`):** `L81` mixes 10 geometric coordinates (`80 bp`, `5 bp`, `±250 bp`, `10.3 bp`, `7.5 bp`, `15 bp`, `≤ 65 bp`, `105–195 bp`, `41 bp`, `600–2,000 bp`) with validation checks (`0.4°`, `2.5–9.5%`, `+0.096`, `−0.0001`); move full window specifications to `Methods 4.4` and `Fig. 4a`. `L87` lists all four individual `PRO-seq` estimates (`+0.0068`, `+0.0040`, `+0.0083`, `+0.0034`) directly above `Table 2`; summarize the range (`+0.0034 to +0.0083 across all four libraries, all p ≤ 0.001`) and cite `Table 2`.
- **`Results` 2.5 (`L110`, `L112`):** `L110` (23 numbers, 10 parentheticals) and `L112` (27 numbers, 6 parentheticals) echo cells already presented in `Table 2` and `Supplementary Table S4` (`Model A1` 0.372, `A2` 0.628/0.738/0.822, `Model B` +0.001/+0.050/−0.007 with all three `p`-values, plus full covariate lists). Keep `Model B`'s non-replicating range and `63%` held-out variance in prose and let `Table 2` carry the full cross-split grid.
- **`Methods` 4.6 (`L168`) & `4.1` (`L134`):** `L168` is a single 103-word sentence with 14 parenthetical GSE/cohort tokens duplicating `Supplementary Table S7`; replace with a clean domain-level summary pointing to `Supplementary Table S7`. In `L134`, round `33.18%` to `33.2%` (`~33%`). In `L146`, lift `R_nb` out of the long parenthetical into a clean inline/display definition.

---

## 4. Priority 4 — Protocol §§2.1–2.4 Hygiene, Typography & Anti-Leak Check

- **Whole-Paper Process-Free Check (PASS):** Zero occurrences of `vault`, `unseal`, `sha256`, `cryptograph`, `single-shot`, `single-pass`, `pre-regist`, `hillclimb`, `goodhart`, `sandbag`, `VAL_DEV`, `VAULT_FINAL`, `DEV`, `post-audit`, `Extended Data Note`, `process_governance`, `edfig1`, `CP0`–`CP3`, `AUDIT`, `Steer`, `Pass`, or `spent`. Note that `audit` appears four times (`L29`, `L37`, `L150`, `L322`, `L335`) strictly for the scientific palindromic `check-dyads` step—consider changing `audit` to `check` if M6.5 uses a strict literal `\baudit\b` lint rule.
- **Closing AI Declaration & Code Availability (`L176–L178`) (PASS):** Includes `https://github.com/ojr-projects/weft-phase` and the exact §2.1 closing AI-assisted development paragraph naming `Gemini Neon`, `Claude Fable 5.2`, `Claude Opus 5.5`, and `Oliver J. Rimington`.
- **US Spellings (§2.4 Rule 5):** Convert `generalization` (`L43`) → `generalisation`; `orthogonalizing` (`L140`) → `orthogonalising`; `normalized` (`L148`, `L150`, `L298`) → `normalised`.
- **Bold-for-Emphasis in `Supplementary Note 1` (`L294–L299`) (§2.2 Rule 3):** Six list items open with bold run-in labels (`**Single-window phase-unknown calling...:**`). Convert to italic run-ins (`*Single-window phase-unknown calling...:*`) or numbered `####` subheadings so the M6.5 bold-in-prose lint gate does not trip.
- **Unicode Subscripts, Greek Symbols & Mixed Math Notation (§2.4 Rule 6):** Replace all bare Unicode subscripts, superscripts, and Greek letters with LaTeX math (`$...$`):
  - `L11`, `L101`, `L110`, `L372–374`: `Δρ` → `$\Delta\rho$` (especially `L373`, which currently mixes Unicode `Δρ` with `$\rho_{\mathrm{chem}}$` in one cell).
  - `L31`, `L56`, `L73`, `L112`, `L140`, `L150`, `L162`, `L381`, `L399`: `*ρ*`, `2*σ*²`, `(1 + 1/*K*)*σ*²`, `*I*²`, `Aₙ/Tₙ`, `*τ*²`, `*R*²ₕₑₜ` (Unicode `ₕₑₜ` risks missing glyphs in Latin Modern!), `Δ*R*²ₕₑₜ`, `*f*₀`, `C₂`, `Δ(0°)`, `|Δ*φ*|`. Notice `L162` mixes `$\tau^2_{\mathrm{DL}}$` and `*I*²` on the same line.
  - `L298`: `$R_{\mathrm{nb}} = 0.90\text{–}12.02$` → `$R_{\mathrm{nb}} = 0.90\text{--}12.02$` (or `$0.90$–$12.02$`).
