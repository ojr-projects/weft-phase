# `AUDIT 2` (`VAL_DEV`) Confirmatory Replication Handoff — `WEFT-Phase` *(Steers 31 & 33 Amended)*

> **Governance Gate:** Mode B — **`AUDIT 2` (`VAL_DEV` Replication — Result Accepted by Fable Pass 9; Amended Per Steers 31, 33 & 34)**
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — **ZERO** lines modified in any frozen `pilot/` or `DEV` `results/` file; verified in Pass 9)
> **Pre-Registration Commit (Steer 28 `(a)–(h)`):** `f718b07` (`docs/AUDIT2_PREREGISTRATION.md`, `VERIFIED_CLOSED` in Pass 9)
> **Held-Out Vault Status:** **`VAL_DEV` analysis tracks executed once (summarizer re-run once after a Panel-B figure-label edit; no further `VAL_DEV` runs)** | **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) STRICTLY SEALED** (vault rows were skipped at the first-line guard in every reader; whole-genome files were streamed through them; no evidence of any `VAULT_FINAL` read).

---

## 1. Execution Provenance, Honest Process Disclosure & Seal Record (`Steer 31`)

- **Frozen Code Integrity:** All `VAL_DEV` execution lived in three new read-only scripts (`pilot/audit2_stage_valdev.py`, `pilot/audit2_valdev_core.py`, `pilot/audit2_valdev_runner.py`). `git diff 0cce49b..766b81a -- pilot results splits` has 13 added files and zero modified frozen files.
- **Honest `AUDIT 2` Process Disclosures (`Steer 31 a–f`):**
  - **(a) Uncommitted scripts at run time:** `pilot/audit2_stage_valdev.py`, `pilot/audit2_valdev_core.py`, and `pilot/audit2_valdev_runner.py` were **uncommitted when executed** (so `HEAD = f718b07` in the run log does not identify the runner code that ran; they were committed at `766b81a`).
  - **(b) Re-plot re-run of `--summarize`:** After the initial `--summarize` run at `15:24 UTC`, `pilot/audit2_valdev_runner.py` was edited at `15:31 UTC` purely to nudge overlapping Panel-B annotation offsets in `_make_audit2_figures`, and `--summarize` was re-run (not captured in `results/audit2_valdev_run_log.txt`, which ends at `15:24 UTC`). Analysis tracks (`--tracks 1,2,3` and `--tracks 4`) were not re-run. Also note that the figure captions in `audit2_valdev_runner.py` hard-coded `N = 627,865`, `φ = 179.77°`, and `0.4953×` (revising the inaccurate `"ZERO hard-coded numbers"` docstring claim — Steer 33g).
  - **(c) Off-machine dyad staging (`AWS EC2`, `2026-12-04 15:04–15:05 UTC`):** `data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` (`3,741,383` B, SHA256 `e31503f4e5d8985432f74a5fcd4ce7f758ad076eedf9bc2be4f34a6ef831a9e8`, `627,865` dyads across `chr4, 6, 12, 14, 18, 21`, `WW-SS φ = 179.77°`) was staged on AWS EC2 from `GSM8968767_Hela-NS-chem-1_umap.bw` & `GSM8968768_Hela-NS-chem-2_umap.bw` (pooled median `3.03`, `D_min = 200 bp`, `-1 bp` shift + whole-147bp mask). Verbatim sanitized staging stdout recovered from the session task log:
    ```text
    1. Loading hg38 VAL_DEV sequences & building whole-147bp validity masks...
       VAL_DEV bp=728,422,829 | base_valid=0.4593 | whole147_valid=0.3292
    2. Loading GSE296340 interphase rep1 & rep2 bigWigs strictly on VAL_DEV...
       Staged 627,865 VAL_DEV (-1 bp) dyads -> human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz (sha256=e31503f4e5d89854...)
       WW-SS symmetry check: shift=0 -> 144.73°, shift=-1 (ADOPTED) -> 179.77°, shift=-2 -> -145.19°
    Wrote <REPO_ROOT>/results/audit2_valdev_dyads_qc.json (runtime 57.6s)
    ```
  - **(d) Deleted intermediate manifests:** Per-machine manifests (`audit2_valdev_manifest_local.json` and `audit2_valdev_manifest_aws_ec2.json`) were deleted before commit `766b81a` after merging into `results/audit2_valdev_input_manifest.json`.
  - **(e) Vault counters:** `vault_final_chroms_processed` / `vault_final_chroms_seen` are post-guard constants (`0` recorded after the first-line guard drops vault rows during whole-genome streaming).
  - **(f) Manifest omissions & mask hashes:** `results/audit2_valdev_input_manifest.json` omits the two GSE296340 bigWigs (hashed separately in `results/audit2_valdev_dyads_qc.json`), the mouse DEV template inputs, and the PCAWG/nonPCAWG signature lookup tables. Local decompressed SHA256s of the two repeat mask files are: `hg38_rmsk.txt.gz` = `c7935a24ce1a1ac2762a91a0f77c2c673193580cc74cbe8d5b0c6ecfa0c4769a`, `hg38_simpleRepeat.txt.gz` = `33cfc4d5b4b40054a676778ba0d2ab2589543ec3a297a75017fdc836ac329e6d`. The EC2 box used for `AUDIT 2` was terminated before decompressed hashes could be checked there (so compressed-hash equality across machines was not verified for those two mask files; `AUDIT 3` fixes all of `(a)–(f)` structurally by pre-committing scripts and logging decompressed mask hashes + raw unedited logs on every machine).

---

## 2. Tier 1 Confirmatory Results — **`10 / 12` PASS ALL 5 CRITERIA** (`2 / 12` FAIL & Withdrawn)

*(Single analysis run, zero re-tuning, exact criteria `(i)–(v)` from `docs/AUDIT2_PREREGISTRATION.md` §2; source: `results/audit2_valdev_summary.json`; `A_rot` in raw `S1` units, `amp_f0` normalized by `DPSS0_COS_NORM`.)*

| # | Track | Arm | Exp Sign | `VAL_DEV` A2 `N` | `VAL_DEV` `amp_f0` (`ratio` vs `DEV`) | `VAL_DEV` `R_nb` (`Δ_nb` lo95) | `p_FWER` | `VAL_DEV` `φ̂_A2` (`|Δφ|` vs `DEV`) | `VAL_DEV` `φ̂_A1` (`joint`) | `A_rot` / Diff lo95 *(raw `S1`)* | Verdict |
|---:|:---:|---|:---:|---:|---|---|---:|---|---|---|---:|
| 1 | 1 | `SBS7a` | `OUT` | `483,874` | `0.1554` (`0.93×`) | `34.6` (`+0.9268`) | `0.001` | `+1.0°` (`2.2°`) | `-0.6°` (`True`) | `+0.864` | **PASS** |
| 2 | 1 | `SBS7d` | `OUT` | `7,245` | `0.2058` (`0.97×`) | `26.9` (`+0.9274`) | `0.001` | `-0.9°` (`2.1°`) | `+5.2°` (`True`) | `+1.010` | **PASS** |
| 3 | 1 | `SBS17a` | `IN` | `13,305` | `0.3330` (`0.93×`) | `13.5` (`+2.8426`) | `0.001` | `+177.6°` (`6.8°`) | `+179.9°` (`True`) | `+1.763` | **PASS** |
| 4 | 1 | `SBS17b` | `IN` | `40,081` | `0.3472` (`0.94×`) | `50.1` (`+3.3841`) | `0.001` | `+179.2°` (`0.5°`) | `-178.9°` (`True`) | `+1.861` | **PASS** |
| 5 | 1 | `SBS1` | `OUT` | `39,374` | `0.0669` (`0.87×`) | `6.5` (`+0.0948`) | `0.001` | `-2.0°` (`12.6°`) | `+5.5°` (`True`) | `+0.290` | **PASS** |
| 6 | 2 | `PFV_Cellular_WT` vs `NakedDNA` | `IN`; Cell≫Nak | `7,254` / `97,729` | `0.2313` (`0.83×`) vs `0.0262` | `8.9` (`+1.0303`) vs `3.6` (`-0.0047`) | `0.001` *(swap & shift)* | `+174.8°` (`8.7°`) | `-179.4°` (`True`; Nak `False`*) | `A_rotΔ +0.964`; `A1Δ +0.374` | **PASS** |
| 7 | 2 | `MLV_K562_WT` *(consistent w/)* | `IN` | `6,018` | `0.2593` (`1.02×`) | `31.4` (`+1.5462`) | `0.001` | `+179.5°` (`3.9°`) | `+179.4°` (`True`) | **`+1.278`** | **PASS** |
| 8 | 2 | **`HIV1_293T_WT`** | `IN` | `17,169` | `0.1008` (`0.66×`) | **`1.52` (`-0.0904`)** | `0.001` | `+162.8°` (`3.0°`) | `-178.0°` (`False` M12) | `+0.423` | **FAIL `(ii)` — WITHDRAWN** |
| 9 | 4 | `UV_CPD_Cellular` vs `Naked` (`GSE119249`) | `OUT`; Cell≫Nak | `198,934` / `189,523` | `0.0676` (`0.90×`) vs `0.0099` | `53.0` (`+0.1268`) vs `3.5` (`-0.0035`) | `0.001` *(swap & shift)* | `+0.3°` (`2.4°`) | `-9.4°` (`True`; Nak `False`†) | `A_rotΔ +0.379`; `A1Δ +0.111` | **PASS** |
| 10 | 4 | `UV_CPD_GM12878` *(consistent w/)* | `OUT` | `111,156` | `0.0491` (`0.97×`) | `15.5` (`+0.0500`) | `0.001` | `-6.8°` (`1.2°`) | `-6.3°` (`True`) | `+0.228` | **PASS** |
| 11 | 4 | `cfDNA_Short_100_150_5pEnd` *(1 donor `IH02`, consistent w/)* | `OUT` | `62,200` | `0.0888` (`0.96×`) | `14.8` (`+0.2114`) | `0.001` | `-7.9°` (`13.3°`) | `-0.7°` (`True`) | **`+0.436`** | **PASS** |
| 12 | 4 | **`cfDNA_Mono_160_175_Midpoint`** *(1 donor `IH02`)* | `IN` | `51,211` | `0.0322` (`0.85×`) | **`2.68` (`-0.0132`)** | `0.006` | `-169.6°` (`6.7°`) | `-171.6°` (`True`) | `+0.104` | **FAIL `(ii)` — WITHDRAWN** |

*\*`PFV_InVitro_NakedDNA_hg38` (`Steer 33b`): NOT null in `A2` (`p = 0.004, R_nb = 3.6, φ = +170.5°, amp = 0.0262` vs. `DEV 0.009`, `Δ_nb lo95 = -0.0047`); in `A1 M12 rank-12`, `p = 0.048, R_nb = 0.70` (fails joint gate on `R_nb` only). The supported claim is **cellular far exceeds naked** (`A_rot` diff lo95 `+0.964`, `A1` diff lo95 `+0.374`, both swap `p = 0.001`).*
*†`UV_CPD_NakedDNA_GSE119249` (`Steer 33b`): `A1 M6 rank-12` `p = 0.986, R_nb = 0.06` (joint gate `False`); `A2` `p = 0.144, R_nb = 3.5, amp = 0.0099`. Supported claim: **cellular far exceeds naked** (`A_rot` diff lo95 `+0.379`, `A1` diff lo95 `+0.111`, swap `p = 0.001`).*

- **Honest Withdrawal of Both Failing Tier-1 Arms:** Both `HIV1_293T_WT` and `cfDNA_Mono_160_175_Midpoint` failed criterion `(ii)` on `VAL_DEV` and are **permanently withdrawn** without rescue.

---

## 3. Tier 2 Secondary Results (`3 / 9` PASS) & Bonus Descriptive Arm *(with `A1` Joint Gate — `Steer 33e`)*

| # | Track | Arm | `A1` Joint Gate (`p≤0.05 & R_nb≥2`) | Key `VAL_DEV` Metrics | Verdict |
|---:|:---:|---|:---:|---|---:|
| 1 | 1 | **`SBS7c`** | `True` (`M5 rank12`) | `A2 N = 13,092`, `amp = 0.0910` (`0.99×`), `R_nb = 17.1`, `Δ_nb lo = +0.1551`, `p = 0.001`, `φ = -7.0°` (`|Δφ| = 14.5°`), `A1 = -0.6°`, `A_rot lo = +0.372` | **PASS (all 5)** |
| 2 | 1 | `SBS18` | `True` (`M5 rank12`) | `A2 N = 8,127`, `amp = 0.0581` (`0.72×`), `R_nb = 1.74`, `Δ_nb lo = -0.1325`, `p = 0.035`, `φ = +177.7°` (`|Δφ| = 5.0°`) | FAIL `(ii)` |
| 3 | 1 | `SBS5` | `True` (`M5 rank12`) | `A2 N = 162,484`, `amp = 0.0184` (`0.96×`), `R_nb = 2.02`, `Δ_nb lo = -0.0055`, `p = 0.001`, `φ = +171.0°` (`|Δφ| = 12.0°`) | FAIL `(ii)` |
| 4 | 1 | `SBS4_LungNonPCAWG` | `True` (`M5 rank12`) | `A2 N = 19,043`, `amp = 0.0326` (`0.78×`), `R_nb = 1.08`, `Δ_nb lo = -0.0727`, `p = 0.065`, `φ = +21.3°` | FAIL `(i, ii)` |
| 5 | 1 | `SBS40` | `True` (`M5 rank12`) | `A2 N = 58,904`, `amp = 0.0184` (`0.85×`), `R_nb = 2.68`, `Δ_nb lo = -0.0176`, `p = 0.011`, `φ = -168.4°` | FAIL `(ii)` |
| 6 | 1 | `SBS12` | `True` (`M5 rank12`) | `A2 N = 2,423`, `amp = 0.1666` (`1.69×`), `R_nb = 7.18`, `Δ_nb lo = -0.0174`, `p = 0.001`, `φ = -171.1°` | FAIL `(ii)` |
| 7 | 1 | `SBS4_LiverICGC` | `False` (`M5 rank12`) | `A2 N = 1,516`, `amp = 0.1014` (`0.99×`), `R_nb = 3.48`, `Δ_nb lo = -0.5051`, `p = 0.128`, `φ = -40.1°` | FAIL `(i, ii)` |
| 8 | 4 | **`1000G Rare AC=2–5 non-CpG`** *(`A1`-only sequence-level cell: `chr18+chr21`, `M5 rank12`, cap `80k`)* | `True` (`M5 rank12`) | `A1 N = 75,861`, **`z = 3.43, R_nb = 3.47, p_FWER = 0.001, φ = +177.3°` (IN)** *(attenuated from `DEV z = 4.9, R_nb = 9.6`; **`A2` on HeLa dyads is NULL: `R_nb = 0.8, p = 0.318, φ = +138.8°`**)* | **PASS (`A1`-only rule)** |
| 9 | 2 | **`SHL ±3.5 Docking Contrast`** (`PFV WT vs Naked`) | `True` (WT) / `False` (Nak) | **`excess_diff = +2.094`**, **`95% CI [+1.749, +2.425]`**, `p_boot = 0.001` *(vs. `DEV +2.673 [+2.351, +2.973]`)* | **PASS (pre-reg rule)** |
| — | 2 | *Bonus (descriptive, non-gating): `HIV1_HeLa_All_Matched`* | `False` (`M12 rank12`) | Pooled 2 untreated + 6 KD libraries (`A2 N = 341`, `amp = 0.1203`, `R_nb = 0.65`, `p = 0.683`, `φ = -117.3°`, `A_rot lo = -0.667`) | FAIL `(i, ii, iv)` |

---

## 4. Pre-Registered Falsification Tests (`F1–F3`) — Amended Per Steers 33(a) & 34

| # | Track | Arm(s) | `VAL_DEV` Outcome | Binding Conclusion |
|---:|:---:|---|---|---|
| **F1** | 1 | `SBS2` & `SBS13` (APOBEC) | `SBS2`: `A1 z=0.57, p=0.544, φ=+87.5°`, `A2 p=0.034, R_nb=1.59, φ=+158.1°`, `A_rot_vs_A1 = +0.071 [-0.047, +0.185]`; `SBS13`: `A1 p=0.086, φ=+154.4°`, `A2 p=0.246, R_nb=0.64, φ=-156.3°`. | **`Steer 33a`:** Anti-phase did not recur; `A1` detects no 10-bp signal for APOBEC on `VAL_DEV`; **F1 is indeterminate**. *(The JSON summary's `antiphase_falsification_recurs: true` flag for `SBS2` is an artifact of evaluating a binary `OUT/IN` sign-class rule on a non-significant `A1` phase `+87.5°`; F1 is dropped from `AUDIT 3`.)* |
| **F2** | 3 | `NRF1`, `MAX`, `SPI1` *(+ `SOX2`, `FOXA1`)* | **`0 / 3` (`0 / 5`) replicate `A2 B/U`:** `NRF1` (`R=0.09, p=0.973`), `MAX` (`R=0.20, p=0.797`), `SPI1` (`R=0.89, p=0.340`), `SOX2` (`R=1.23, p=0.050`), `FOXA1` (`R=0.42, p=0.150`). | Zero Track 3 TF claims promoted. **`Steer 34` Confirmation:** Confirmed from JSONs that `SPI1` (`DEV`: `P* = 10.6 bp, z_f0 = 0.50, p_FWER = 0.001, p_f0 = 0.783`; `VAL_DEV`: `z_f0 = 1.08, p_FWER = 0.001, R_nb = 5.12`) and `SOX2` (`DEV`: `P* = 10.6 bp, z_f0 = 0.75, p_FWER = 0.001, p_f0 = 0.589`) trigger band-maximum `p_FWER` at the `10.6 bp` band edge with no `f0` signal; Track 3 `p_f0` & `P*` reporting is folded into pre-release Steer 26/34 cleanup. |
| **F3** | 4 | `UV_64PP_NakedDNA` (`GSE98025`) & `UV_CPD_NakedDNA` (`GSE119249`) | **`UV_64PP_NakedDNA` RECURS in `A2`:** `N=237,593, amp=0.0457, R_nb=11.25, Δ_nb lo=+0.0442, p=0.001, φ=-176.1°`, with `A1` null (`R_nb=0.18, p=0.091`). `UV_CPD_NakedDNA`: `A1 p=0.986`, `A2 p=0.144`. | **Permanently locks the wording rule:** standalone `A2` without a paired naked-DNA control is strictly *"consistent with"* — never standalone proof of — nucleosome mechanics. |

---

## 5. Claims-to-Artifacts Ledger & O.J.R. Stipulation-S1 Visual Inspection

> **O.J.R. Stipulation S1 Status (2026-12-04):** O.J.R. visually inspected both `VAL_DEV` Stipulation-S1 figures below and cleared them (*"the plots are kinda cool, no problems with that"*). Note per Pass 9: no `VAL_DEV` plot exists for `1000G`, `F1`, or `F2`; `AUDIT 3` will generate Stipulation-S1 plots for all carried arms including `1000G` `A1` spectrum.

| Artifact | Purpose / Claim Verified |
|---|---|
| [`results/fig_audit2_valdev_replication.png`](../../results/fig_audit2_valdev_replication.png) | **Stipulation-S1 Plot #1:** `DEV` vs. `VAL_DEV` phase parity (`±30°` band), amplitude consistency (`0.5×–2.0×` band), and Tier-1/Tier-2 scoreboard *(O.J.R. inspected & cleared)* |
| [`results/fig_audit2_valdev_curves.png`](../../results/fig_audit2_valdev_curves.png) | **Stipulation-S1 Plot #2:** 4-panel `VAL_DEV` (solid) vs. `DEV` (dashed) `r(d)` phasing overlays + `VAL_DEV` WW-SS reference wave *(O.J.R. inspected & cleared)* |
| [`results/audit2_valdev_summary.json`](../../results/audit2_valdev_summary.json) | Programmatic pass/fail evaluation across all Tier-1, Tier-2, Bonus, and F1–F3 arms |
| [`results/audit2_valdev_track1.json`](../../results/audit2_valdev_track1.json), [`track2`](../../results/audit2_valdev_track2.json), [`track3_f2`](../../results/audit2_valdev_track3_f2.json), [`track4`](../../results/audit2_valdev_track4.json) | Full per-arm `VAL_DEV` `A1`, `A2`, paired contrasts, bootstrap CIs, and `r(d)` curves |
| [`results/audit2_valdev_dyads_qc.json`](../../results/audit2_valdev_dyads_qc.json) | `VAL_DEV` `GSE296340` (`-1 bp`) dyad staging QC, bigWig SHA256s, and `179.77°` WW-SS symmetry audit |
| [`results/audit2_valdev_input_manifest.json`](../../results/audit2_valdev_input_manifest.json) | Merged local + EC2 SHA256 manifest (97 entries; see Steer 31(f) for omissions) |
| [`results/audit2_valdev_run_log.txt`](../../results/audit2_valdev_run_log.txt) | Composite sanitized run log (`local` + `aws_ec2` + initial `15:24` `--summarize`; see Steer 31(b,c)) |

---

## 6. Carried-Forward `AUDIT 3` (`VAULT_FINAL`) Slate (`Steer 33c` Separation + O.J.R. Extension)

Strictly separated by evidence class (see `docs/AUDIT3_PREREGISTRATION.md` for full locked rules):
- **12 Physical-Overlay (`A2` + `A1`) & Docking Arms:**
  - *10 Replicated Tier-1 Arms:* `SBS7a`, `SBS7d`, `SBS17a`, `SBS17b`, `SBS1`, `PFV_Cellular_WT` vs. `NakedDNA`, `MLV_K562_WT`, `UV_CPD_Cellular` vs. `NakedDNA` (`GSE119249`), `UV_CPD_GM12878`, `cfDNA_Short_100_150_5pEnd` (`IH02`)
  - *2 Replicated Tier-2 `A2`/Docking Arms:* `SBS7c`, `SHL ±3.5` PFV WT vs. Naked Docking Contrast
- **1 Separate Sequence-Level (`A1`-Only) Arm (NOT grouped with `A2` physical dyad arms):**
  - `1000G` `Rare_AC2_5_nonCpG` (`A1 M5 rank-12`, `chr16 + chr20`, cap `80,000` — sequence-level `180°` IN periodicity around rare non-CpG variants against matched controls; shows nothing about physical position relative to HeLa nucleosome dyads where `A2` is null)
- **+2 O.J.R.-Authorized Deep Healthy `cfDNA` Generalization Donors (`[EXTENDED — O.J.R. 2026-12-04]`):**
  - `cfDNA_IH01_Short_100_150_5pEnd` (`EE86274`) & `cfDNA_BH01_Short_100_150_5pEnd` (`EE86217`), same Snyder-2016 dsDNA cohort as `IH02`, pre-registered for zero-shot cross-donor + cross-chromosome confirmation on `VAULT_FINAL` against `IH02`'s frozen `0cce49b` `DEV` reference (`φ̂_DEV = +5.36°`, `amp_f0_DEV = 0.0928`, `OUT = 0°`). Zero withdrawn arms return.
