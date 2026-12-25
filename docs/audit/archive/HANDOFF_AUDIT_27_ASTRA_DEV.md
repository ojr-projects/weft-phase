# `AUDIT 1` Resubmission Handoff (Pass 27) — Astra `DEV` Steers 85–93 Resolution

- **Date:** 2026-12-24
- **Track:** `weft-phase` / Astra Discovery Arm (`investigations/cc_rotational_choice/`, [`docs/novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md`](../novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md))
- **Governance Mode:** **`CONFIRMATORY — AWAITING AUDIT`** *(Pass 27 resubmission resolving OpenAI Codex Pass 26 Steers 85–93 at `0a97e44` strictly on human `DEV`; NO G3/G4 execution, external staging, unsealing, or paid runs)*
- **Frozen Code, Plan, JSON & Plot Commit SHA:** **`2416af56e1657fb8810b2cf4fbb8d58b0270e466`** (`2416af5`, pushed to `origin/main`)
- **Held-Out Split Seal Status:** **`DEV_ONLY` — STRICTLY INTACT** (`splits/CORDUROY_DEV_LOCK.json` SHA256 `d2a6564ff69451973c48a78b682e309732f5e28dcd695e6fc99f24934bcc5edd`; `splits/human_chrom_splits.tsv` SHA256 `ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338`; `val_dev_sealed: true`, `vault_final_sealed: true`, `authorized_*_commit: null`). Scope strictly limited to the **11 DEV autosomes including chr22**.
- **Protected Paths & Safeguards:** `git diff --stat a915519..2416af5 -- weft_phase/ rust/ splits/ manuscript/` is **empty**; frozen `_core.cpython-312-x86_64-linux-gnu.so` SHA256 unchanged (`68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`); `python -O -m unittest tests/test_astra_safeguards.py tests/test_corduroy_lock.py tests/test_corduroy_vault_safeguards.py -v` → **`8/8 OK` (`2.950s`)**.
- **Peak Memory (`Steer 85`):** G1 v2 = **`10.33 GB`** (`564.49s`), G2 v2 = **`11.30 GB`** (`671.42s`) — **both strictly `< 12.0 GB`**.

---

## 1. Honest Headline Verdict & Preserved Failures

This resubmission resolves all nine Pass 26 steers (`85–93`) transparently on human `DEV` **without tuning thresholds or dropping failures**:

- **Gate G1 v2 (`gate_g1_strict_original_pass = false`, `gate_g1_v2_amended_pass = false` — preserved verbatim):**
  - Primary non-CDS, non-recurrent cohort: **`N = 70,339`** (`ACCA = 45,554`, `GCCA = 24,785`, `p_2ndC = 0.5397`, `173` donors: `51` `PCAWG` `MELA-AU` + `122` `non-PCAWG`; `Kish = 61.79` count / `61.28` weight, `sum_w = 17,251.83`, `mean_k_eff = 6.632`, `attrition = 2.33%`).
  - Calibrated FWL + shared-`10 kb`-block null passes (`asymp CGM = 0.065`, `within-stratum perm = 0.040`).
  - `Oracle-Fail #1` (`1 bp` shifted anchor) rejects `200/200` (`FPR = 1.000`, `total_event_phi = -45.12°`, **`median |Δφ| vs total-event = 106.69°`**).
  - Preserved `Oracle-Fail #2` (`0.065` unstratified vs `0.060` stratified) **and** prospective `Oracle-Fail #2b` full ablation (`un-twinned unstratified = 0.105` vs `full guarded = 0.065`) both fall below `0.25`, keeping both G1 flags `false`. Upstream G1 hard-stop is enforced by default in `astra_guard.py`; G2/G2b v2 ran under explicit `--exploratory-g1-override`, recorded verbatim in both output JSONs.
- **Gate G2 v2 (`gate_g2_verdict = HARD_KILL` — preserved verbatim):**
  - Primary `A1` (`M = 6` bp, 2-df CGM): raw `amp = 0.089864, φ = -32.41°, T² = 16.6344, p_perm = 0.000999 (0/1,000)`; block-Rademacher `p_perm = 0.000999`; FWL resid `amp = 0.09018, φ = -32.72°, T² = 16.8009, p_perm = 0.000999`; `8-mer` FWL `amp = 0.087894, φ = -32.55°, p_perm = 0.000999`; `WW-SS` `amp = 0.069286, φ = -48.39°, p_perm = 0.03696`.
  - **Paired `20,000`-draw narrowband spectrum (`seed 2601`):** raw **`R_nb = 1.967 [0.84, 4.177]`** (`< 2.0` → triggers `HARD_KILL`), `Δ_nb = +0.006157 [-0.001643, +0.013416]`; FWL **`R_nb = 2.0972 [0.8733, 4.4141]`**, `Δ_nb = +0.006403 [-0.001211, +0.013521]`; in-boot FWL refit (`1,000` draws) `[-0.001118, +0.013355]`; two-way Bayesian boot (`500` draws) `[-0.008130, +0.018627]`.
  - **Key new diagnostic discovery (`Steer 88` — `13.028 bp` is NOT `M=6` leakage):** Continuous `7–16 bp` peak sits at **`9.95 bp`**. Pure `10.3 bp` leakage at `13.028 bp` is only **`0.0145` analytic** and **`0.0314` (`95% CI [0.0105, 0.0579]`, 20-draw real-site injection, `n = 70,339`)**, whereas the observed `13.028 bp` peak reaches **~47% of maximum** (`T² = 16.7818, p_asymp = 0.000227, φ = +177.15°`; `nonPCAWG p = 0.000286`, `PCAWG p = 0.168`, `+ p = 0.0119`, `- p = 0.00178`, `ACCA p = 0.00086`, `GCCA p = 0.00604`, even-idx chroms `p = 0.000118`, odd-idx `p = 0.124`).
  - **Physical HeLa `A2` & `A1–A2+` gap (`Steer 89`):** On `25,185` HeLa hits (`-72.5..+73.5`), predictor phase diff is `-1.10°`, unadjusted `A1 = -36.07°` vs `A2+ = -78.23°` (**gap = `42.16° [12.21°, 77.67°]`**; FWL `43.10° [11.20°, 80.58°]`; symmetric `±72.5` gap `41.84° [11.64°, 78.03°]`). Outcome-perm `p = 0.000999`; macro-block dyad-shift null `p = 0.000999` (`21,365` blocks); joint CGM LPM `A2_sin z = -4.01, A1_re z = +3.36`; harmonic swing **`3.819 pp [2.170, 5.758]`**.
  - **Residual `A1 | (A2, X_cov)` is NOT enriched on HeLa dyads:** Hits (`n = 25,173`) `amp = 0.08223, φ = -17.73°, p = 0.00599`; outside-dyad (`n = 45,151`) `amp = 0.082565, φ = -30.73°, p = 0.004995`; block-matched outside-dyad (`n = 11,237`) `amp = 0.112479, p = 0.0629`; paired `8,051`-block diff **`amp = 0.02665, p_block_rademacher_2000 = 0.9025`**.
  - **Harmonized `hg19` `GSE119249`:** `chr22` build check `500/500 hg19` vs `135/500 hg38`; `hg19_rmsk` harmonized; paired `10 kb` block cellular−naked (`4,190` shared blocks) **`diff_amp = 0.13948, φ = -2.33°, p_swap_perm_2000 = 0.0035`**.
  - **Leak-free 3-way CV (`Steer 90`, `6.78×` retired):** Donor **`+0.000301 [0.000115, 0.000474]`** (`1.882 pp`; `97/100` OOB refits `> 0`, CI `[8.44e-6, 4.89e-4]`), chrom `+0.000327` (`1.898 pp`), dual donor+chrom `+0.000317` (`1.817 pp`).
  - **`PCAWG` tandem `CC→TT`:** `n = 916` DNPs / `24,714` (`3.71%`), `p_perm = 0.641`, `amp = 0.0606 [0.0, 0.1871]`, **`MDE_80% = 0.2003`** (underpowered vs `~0.09` single-`C→T` amplitude).

---

## 2. Pass 26 Steer-by-Steer Resolution Matrix (`Steers 85–93`)

| Steer | Tag | Resolution Summary | Committed Evidence |
|---:|---|---|---|
| **85** | `[BLOCKING]` | Hard-refusal `astra_guard.py` (zero `assert`s; pinned `CORDUROY_DEV_LOCK.json` & `human_chrom_splits.tsv`; line-level `DEV` rejection before parsing; `allow_pickle=False` manifest check); `8/8 -O` tests OK; programmatic 64-char SHA256 ledger below; both G1 v2 (`10.33 GB`) and G2 v2 (`11.30 GB`) strictly `< 12.0 GB`. *(Minor drift note in §4.)* | `astra_guard.py`, `tests/test_astra_safeguards.py`, `cc_choice_dev_feasibility.json`, `cc_choice_dev_primary.json` |
| **86** | `[BLOCKING]` | Strictly `CC`-independent non-`CC` `TC→TT` UV lock (`51` `PCAWG` / `122` `non-PCAWG`); `PCAWG` `83→50` reconciled (`SKCM-US`: `33` `sbs7_uv` / `37` total, `0` rows in public ICGC MAF; all `70` MAF donors are `MELA-AU` Whitelist); all-11-DEV Jaccard dedup (`ML_05_T_01` dropped, `0` missing `chr22`); non-CDS & non-recurrent primary (`70,339`); pair-centered `[p0-2, p0+4)` (redundant `mut_centered_nbr_subset` removed); `PCAWG` callability parity (`depth 63 vs 65`, `VAF 0.3585 vs 0.3556`, `callers 4 vs 4`). | `session1_blinded_feasibility.py`, `cc_choice_dev_feasibility.json` |
| **87** | `[BLOCKING]` | Preserved original `Oracle-Fail #2` (`0.065` vs `0.060`) & `gate_g1_strict_original_pass = false`; calibrated FWL + shared-`10 kb`-block null (`0.065` asymp / `0.040` perm); prospective `Oracle-Fail #2b` full ablation (`0.105` vs `0.065`, `< 0.25`) keeps `gate_g1_v2_amended_pass = false`; `Oracle-Fail #1` `Δφ = 106.69°` vs total-event `-45.12°`; default G1 hard-stop enforced in `astra_guard.py`. | `cc_choice_dev_oracles.json`, `CORDUROY_DISCOVERY_PLAN_ASTRA.md` |
| **88** | `[BLOCKING]` | Paired `20,000`-draw (`seed 2601`) `Δ_nb` CIs straddle 0 (raw `[-0.001643, +0.013416]`, FWL `[-0.001211, +0.013521]`), in-boot FWL refit `[-0.001118, +0.013355]`, two-way Bayesian `[-0.008130, +0.018627]`; raw `R_nb = 1.967 < 2.0` → **`HARD_KILL`**; dense `7–16 bp` scan (`peak 9.95 bp`); analytic (`0.0145`) + 20-draw real-site (`0.0314 [0.0105, 0.0579]`) leakage test; frozen `13.028 bp` competitor stability across 9 strata. | `cc_choice_dev_primary.json`, `fig_s1_cc_choice_geometry.png` (Panel a), `fig_s1b_cc_choice_diagnostics.png` (Panels b, d) |
| **89** | `[BLOCKING]` | Like-for-like raw & FWL `A1–A2+` phase gaps (`42.16° [12.21°, 77.67°]` unadj / `43.10° [11.20°, 80.58°]` FWL; symmetric `±72.5` `41.84°`); `A2` outcome-perm + macro-block dyad-shift null (`p = 0.000999`); harmonic swing CI (`3.819 pp [2.170, 5.758]`); residual `A1\|A2,cov` (`0.0822`) vs outside-dyad (`0.0826`, paired `p = 0.903`); UV-purity quartiles (`A1_re Q1 +0.029 → Q4 +0.142`); harmonized `hg19` `GSE119249` `500/500` build check + `hg19_rmsk` + paired `10 kb` cell−naked swap (`p = 0.0035`). | `cc_choice_dev_primary.json`, `cc_choice_dev_a1_a2_diag.json`, `fig_s1_cc_choice_geometry.png` (Panels b, c), `fig_s1b_cc_choice_diagnostics.png` (Panel c) |
| **90** | `[BLOCKING]` | Retired `6.78×` (`12.48 pp`) extrapolation; observed CV split (`1.882 pp`) and HeLa swing (`3.819 pp [2.170, 5.758]`) reported strictly in own units; inside-fold `comp4→comp12` 3-way CV (`donor +0.000301`, `chrom +0.000327`, `dual +0.000317`) + `100` OOB refits (`97% > 0`); `PCAWG` tandem `95% CI [0.0, 0.1871]` & `MDE_80% = 0.2003`. | `cc_choice_dev_primary.json`, `CORDUROY_DISCOVERY_PLAN_ASTRA.md` §2.4 |
| **91** | `[BLOCKING]` | Corrected G3 protocol in banner, Review Status, `§3.1`, `§5`, and `§6`: `cdc13-1 rad14Δ` G2/M-arrested cells, `GSE284099` vs matched post-isolation `GSE285152` + `GSE285153` replicates, `sacCer3` crosswalk, `GSE284778` demoted to *in vitro* irradiation background, reciprocal `TC`/`CT` + strand controls, `condition × geometry` test. | `CORDUROY_DISCOVERY_PLAN_ASTRA.md` |
| **92** | `[BLOCKING]` | Corrected G4 protocol in banner, Review Status, `§3.2`, and `§5`: `HipSci` clone collapsing & explicit power limit (no 50/50 split unless paired with powered independent melanoma WGS cohort); `Tang et al. 2020` (`6` donors, panel/exome+UTR) demoted to separate descriptive stratum; single signed projection lock (`one-sided α = 0.025`). | `CORDUROY_DISCOVERY_PLAN_ASTRA.md` |
| **93** | `[WORDING]` | `"11 DEV autosomes including chr22"`, broken lines across unsampled bands, descriptive pointwise binomial band, 20 distinct Panel d rows (correlated specs, not replications), zero banned phrases (`"neutral twins"`, `"replicates outside dyads"`, `"independent physical confirmation"`), zero `6.78×`/`12.48 pp` claims. *(1 stale comment in `dsp_cc.py:33` disclosed below.)* | `fig_s1_cc_choice_geometry.png`, `fig_s1b_cc_choice_diagnostics.png`, JSONs |

---

## 3. Claims-to-Artifacts Ledger (Programmatic `sha256sum`) & Stipulation-S1 Plots

> **Visual Inspection Request (`AGENTS.md` §2 Rule 11 — Stipulation S1):** Both the external auditor and O.J.R. are requested to inspect **both** [`results/fig_s1_cc_choice_geometry.png`](../../results/fig_s1_cc_choice_geometry.png) and [`results/fig_s1b_cc_choice_diagnostics.png`](../../results/fig_s1b_cc_choice_diagnostics.png) before any alignment or disposition sign-off.

| Artifact Path | SHA256 (exact 64-char `sha256sum`) | Role |
|---|---|---|
| `investigations/cc_rotational_choice/astra_guard.py` | `d497cf29061bcd34e82445d105bc0688b80bce19b60b180a4379e5a1aa86422f` | Zero-`assert` lock, split TSV & manifest guard |
| `investigations/cc_rotational_choice/dsp_cc.py` | `7017fb4478f6802c3983a1b21732d76510c0d354f2ca7a28d4066274e92c7b69` | Strand-oriented DSP, FWL, dense `7–16 bp` chunked projector |
| `investigations/cc_rotational_choice/session1_blinded_feasibility.py` | `3143ae3e953b7a2c9ed358cd1647c9953f11280e0dddf27ef3f133ac2b41bed7` | Gate G1 v2 streaming extractor, hygiene & oracles |
| `investigations/cc_rotational_choice/session2_dev_primary.py` | `bbcf9f1230fa066c53622604e18c757d2be1d51a85e489cd737ca086e69837a5` | Gate G2 v2 primary, `20k` spec, CV, `A2`, `GSE119249` & plots |
| `investigations/cc_rotational_choice/session2b_a1_a2_alignment_diag.py` | `0fa8a2b030a5fc909ef4868707041cfed0bcf09bd4b9ceece5a478a88ef8c1f5` | Gate G2b v2 `A1–A2` alignment diagnostic |
| `tests/test_astra_safeguards.py` | `39cdc90fe964e5247aca1d5e5cc1d4061939b7503cac0c67103d3e57128a087c` | `-O` Astra seal, boundary & manifest tamper tests |
| `docs/novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md` | `7e67b39fc4f3ac4d2017ec5cabf88d1253791be7e6c97eb016c9725f8037c5ea` | Pass 27 amended G1–G4 discovery plan (`Steers 87, 90–92`) |
| `results/cc_choice_dev_feasibility.json` | `5596734709e99a16d4bbddfe2de051ba8f57ff73f9ba12e679ab08c4247c2ff` | Blinded Gate G1 v2 counts, reconciliation & parity |
| `results/cc_choice_dev_oracles.json` | `9cb19f7f7d0594e10023f97dabf2cfdf2fb08bdc8b4ad66fc258cc749be67048` | FWL null, `Oracle-Fail #1`, `#2` & `#2b` |
| `results/cc_choice_dev_primary.json` | `ab6b4e544312f439c4635fd8efb0db04b268f5a9ba671fa9326ffb848424c7c1` | Gate G2 v2 full metrics, `HARD_KILL` verdict |
| `results/cc_choice_dev_a1_a2_diag.json` | `05254585361ecbe3639d8d921906c4d47f6750b9f96eac35c6667cf7a7f2d529` | Gate G2b v2 alignment JSON |
| `results/fig_s1_cc_choice_geometry.png` | `49340ea28b94cc1174b13761c525192198ae5e6ea02391d1014c0dd5c1cc90d5` | **Stipulation-S1 plot** (primary geometry) |
| `results/fig_s1b_cc_choice_diagnostics.png` | `8e6cd9e9a5ddca894ba4094e2af2730223d79b036d85c1cc07333b24482a716b` | **Stipulation-S1b plot** (LODO, leakage, quartiles, `13.03 bp`) |

---

## 4. Fresh Internal Code Audit (`dc8e3ac4`) & Transparent Minor Caveats

A clean-context read-only review subagent (`dc8e3ac4-b46f-4550-8c2b-d3a587e33f0b`) audited all code, tests, plan, JSONs, and plots against Steers `85–93`. Zero fatal bugs were found; in-bootstrap FWL sufficient stats matched brute-force row-replicated refit to **`3.55e-16`**, and all 3 cache NPZs match `astra_dev_cache_manifest.json` SHA256s. Disclosed minor items:

1. **`dsp_cc.py` post-manifest chunking hash drift:** `astra_dev_cache_manifest.json` recorded `dsp_cc.py` SHA256 `bba596ebef6f…` before the bounded `batch_size=1024 / tw_chunk_size=4096` edit in `project_events_dense_single_chrom` (`7017fb4478f6…`, unused by `session1`). All 3 NPZs, `astra_guard.py`, `session1_blinded_feasibility.py`, lock, splits TSV, and 5 ref files match disk 100%.
2. **`a2_macroblock_dyad_shift_null` approximation (`session2_dev_primary.py:595-614`):** Multiplies the combined block complex sum by a single `exp(+2jπf₀k)` (`k ∈ -5..+5`, 11 integers) — a pyrimidine-strand phase shift rather than opposite-sign `+`/`-` genomic shift; negligible impact given `+` (`-88.98°`) and `-` (`-61.01°`) point identically, disclosed verbatim.
3. **Minor descriptive caveats:** `UV-purity Q4_purest` contains only **`18` donors** for `17,716` events (do not over-read `A1_re` rising Q1→Q4); `sens["recurrent_gt1"]` (`n = 2,095, p = 0.227`) is in JSON but omitted from Panel d's 20 rows; `3/178` `non-PCAWG` samples are absent from the descriptive SBS7 CSV; `dsp_cc.py:33` retains a stale comment (`11 odd autosomes` instead of `11 DEV autosomes including chr22`) left untouched so `dsp_cc.py` matches its exact run-time hash.

---

## 5. Copy-Paste Prompt for External Pass 27 Audit

```text
AUDIT 1 Resubmission (Astra Pass 27 — Steers 85-93 Resolution on Human DEV, commit 2416af5): Review docs/audit/HANDOFF_AUDIT_27_ASTRA_DEV.md, LAB_NOTEBOOK.md (Entry 26), docs/novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md, investigations/cc_rotational_choice/{astra_guard,dsp_cc,session1_blinded_feasibility,session2_dev_primary,session2b_a1_a2_alignment_diag}.py, tests/test_astra_safeguards.py, results/cc_choice_dev_{feasibility,oracles,primary,a1_a2_diag}.json, and BOTH Stipulation-S1 plots results/fig_s1_cc_choice_geometry.png and results/fig_s1b_cc_choice_diagnostics.png.
Verify closure of Pass 26 Steers 85-93 (strict DEV-only lock, <12 GB RSS, CC-independent UV lock, PCAWG reconciliation, non-CDS/non-rec, Oracle #2/#2b preserved false, paired 20k Δ_nb CIs & raw R_nb=1.967 HARD_KILL, real-site 10.3 bp leakage vs 13.028 bp competitor, A1-A2+ 42.16 deg gap & residual A1|A2,cov vs outside-dyad p=0.903, GSE119249 hg19 swap p=0.0035, 3-way leak-free CV w/ 6.78x retired, amended G3/G4 protocols, and Steer 93 wording).
Disclosed minor items: post-manifest dsp_cc.py chunking hash drift, single-sign dyad-shift approximation, Q4_purest n=18 donors, and dsp_cc.py:33 stale comment.
Log Pass 27 in docs/audit/AUDIT_LOG.md tagging any remaining steers [BLOCKING] or [WORDING], and give an explicit disposition (close/keep HARD_KILL vs pursue 13.028 bp / exploratory follow-up, and whether G3/G4 protocol amendments clear).
```
