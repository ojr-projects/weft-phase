# Pre-Registration — Unified `WEFT-Phase v1.1.0` (`1:8` K-Twins) `VAULT_FINAL`, Track 5, and Track 6-Healthy Confirmatory Sweep

**Engine Commit:** `65aff40` (`weft_phase v1.1.0`) — committed and pushed BEFORE any `VAULT_FINAL` v2 execution.  
**Historical `v1.0.0` Preservation:** Original `AUDIT 3` (`results/audit3_vault_*.json`), `Track 5` (`results/track5_*.json`), and `Track 6` (`results/track6_*.json`) files remain untouched. All `v1.1.0` outputs write exclusively to `results/v2_*.json` and `results/logs/v2_*.log`.

## 1. Governance & Scope Disclosure
- `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) was previously unsealed and passed `AUDIT 3` under `weft_phase v1.0.0` (`1:1` matched local control, capped at `80k–120k` events).
- Following the frozen `DEV` + `VAL_DEV` K-twins investigation (`investigations/k_twins_power/REPORT.md`, commit `f1484c3`) and upgrade of `weft_phase` to `v1.1.0` (`65aff40`), O.J.R. authorized a single pre-registered **v2 methodological confirmation** running the unified `v1.1.0` estimator across:
  1. `VAULT_FINAL` (Tracks 1, 2, 4 — original passing arms, `DEV`+`VAL_DEV`-passing Tier-2 Track 1 `A1` arms, newly rescued `cfDNA_Mono` + `1000G` germline strata, `HIV1` broadband contrast, negative/naked controls, and paired `A2` GSE296340 interphase dyad overlays for promoted arms),
  2. Track 5 (`Drosophila` `dm6` GSE267055 & `C. elegans` `ce11` GSE280347 UV damage under `1:8` K-twins + `[200, 1500]` bp sparse fallback + withheld S2 dyad bridge), and
  3. Track 6-Healthy (`Cristiano` + `Jiang` `D = 278` unique individuals / `294` libraries across 320 Mb, evaluating both `Short_100_150_5pEnd` at `N_sub=50,000` and `Mono_160_175_Midpoint` under `1:8` K-twins + matched `N_sub=50,000` human null).

## 2. Locked Estimator & Decision Thresholds (`v1.1.0`)
- **Projector:** `proj_gls_batch` (`< 1e-13` parity vs `dinuc16_gls_batch`, `DPSS(L, NW=1.0)`, `mask_radius = M` per track: `M=5` Track 1/1000G, `M=12` Track 2, `M=6` Track 4/5/6).
- **Matched Local Controls:** `k_twins = 8` distinct whole-147bp/148bp-valid center 3-mer (or 2-mer for `is_half=True`) twins sampled without replacement from `±[200, 500]` bp; automatic expansion to `[200, 1500]` bp (`band_fallback=True`) whenever realized `K_eff_mean < 4.0`. Equal event weights (`ivw=False`); no unmatched control fallback.
- **Event Thinning & Caps:** `thin_bp = 200` bp greedy deterministic thinning (within-donor for Track 1); **`max_events = None` (uncapped)** for `VAULT_FINAL` (`N_sub = 50,000` preserved for Track 6-Healthy cross-library equitability).
- **Joint `A1` Gate:** `p_FWER <= 0.05` (across the 13-point ON band `[10.0, 10.6]` bp, 1,000 macroblock/donor Rademacher flips) **and** `R_nb >= 2.0` (CLI strict) / narrowband selectivity >= `1.5` (noting Track 2/4 `R_nb`, and explicitly tracking `HIV1` `R_nb < 1.5` biological broadband contrast).
- **Paired Cell-vs-Naked `A1` Contrast:** Variance-stabilized 10-kb macroblock swap (`p_swap <= 0.05` & 95% bootstrap CI > 0).
- **Physical `A2` Overlay Confirmation (`cfDNA_Mono` + Promoted Tier-2 Track 1):** Whole-147bp `human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz`, `k_mer = 3`, expecting `|d_phi| <= 30°` vs `A1` and `p_FWER <= 0.05, R_nb >= 2.0`.

## 3. Exact Pre-Registered Arm List

### 3.1 `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20` ONLY)
- **Track 1 (`M=5`, integer centers, donor-clustered):**
  - *Primary Tier-1 (6):* `SBS7a` (OUT), `SBS7d` (OUT), `SBS7c` (OUT), `SBS17a` (IN), `SBS17b` (IN), `SBS1` (OUT).
  - *Promoted Tier-2 `A1` (6):* `SBS5`, `SBS40`, `SBS18`, `SBS4_LungNonPCAWG`, `SBS12`, `SBS4_LiverICGC` (plus `A2` overlay).
  - *Negative Controls (2):* `SBS2` (APOBEC), `SBS13` (APOBEC).
- **Track 2 (`M=12`):**
  - *Passing + Paired Naked:* `PFV_Cellular_WT_hg38` (`is_half=True`) paired with `PFV_InVitro_NakedDNA_hg38` (`is_half=True`); `MLV_K562_WT` (`is_half=True`).
  - *Broadband Biological Contrast:* `HIV1_293T_WT` (`is_half=False`).
- **Track 4a UV (`M=6`, `is_half=True`):**
  - `UV_CPD_Cellular_GSE119249` paired with `UV_CPD_NakedDNA_GSE119249`; `UV_CPD_GM12878_GSE98025`; `UV_64PP_NakedDNA_GSE98025` (negative control).
- **Track 4c Healthy cfDNA (`M=6`, `is_half=False`, 5 `AUDIT 3` 20-Mb windows `100 Mb`):**
  - `IH02` (`EE86275`), `IH01` (`EE86274`), `BH01` (`EE86217`): both `Short_100_150_5pEnd` (`A1`) and `Mono_160_175_Midpoint` (`A1` + `A2`).
- **Track 4d `1000G` Germline (`chr20` local NYGC/WEFT-shared `1000g_30x_chr20.annotated.vcf.gz`, `M=5`, `is_half=False`):**
  - All 6 strata (`Rare_AC2_5_nonCpG`, `AC1_nonCpG`, `Rare_AC2_5_CpG`, `AC1_CpG`, `Common_AF5pct_nonCpG`, `Common_AF5pct_CpG`).

### 3.2 Track 5 (`dm6` + `ce11`) & Track 6-Healthy (`320 Mb`)
- **Track 5 (`1:8`, `[200, 500]` with `[200, 1500]` fallback when `K_eff < 4.0`, 6-mer/4-mer/3-mer):**
  - Same arms & `PATC` sensitivity strata + withheld S2 dyad bridge + 200-replicate `dm6`/`ce11` `1:8` null calibration.
- **Track 6-Healthy (`1:8`, `[200, 500]` bp, 320 Mb cached windows, `D <= 294` libraries = `278` unique individuals):**
  - `Short_100_150_5pEnd` (`N_sub = 50,000`) & `Mono_160_175_Midpoint` (`N_sub = 50,000` where available), covariates, partial correlations, unique-individual deduplication, and 200-replicate `1:8` real-genome null.
