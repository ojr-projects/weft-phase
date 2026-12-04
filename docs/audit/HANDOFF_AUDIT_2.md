# `AUDIT 2` (`VAL_DEV`) Confirmatory Replication Handoff — `WEFT-Phase`

> **Governance Gate:** Mode B — **`AUDIT 2` (`VAL_DEV` Single-Shot Replication, Pre-Unseal Verification)**
> **Frozen `DEV` Baseline Commit:** `0cce49bb8092f860fb1d359a16c46ffc4e81367d` (`0cce49b` — **ZERO** lines modified in any frozen `pilot/` or `DEV` `results/` file!)
> **Pre-Registration Commit (Steer 28 `(a)–(h)`):** `f718b07` (`docs/AUDIT2_PREREGISTRATION.md`, committed before any `VAL_DEV` read with `git diff 0cce49b..f718b07 -- pilot results` empty)
> **Held-Out Vault Status:** **`VAL_DEV` executed ONCE (frozen, zero re-runs)** | **`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) STRICTLY SEALED & UNTOUCHED** (`0` `VAULT_FINAL` chromosomes read across all 97 manifest entries).

---

## 1. Execution Provenance, Seal Verification & Transparency Notes (`Steer 28e, h`)

- **Frozen Code Integrity:** All `VAL_DEV` execution lives strictly in three new read-only scripts (`pilot/audit2_stage_valdev.py`, `pilot/audit2_valdev_core.py`, `pilot/audit2_valdev_runner.py`) importing frozen `0cce49b` mathematical primitives verbatim. `git diff 0cce49b -- pilot/dsp_core.py pilot/cp0_* pilot/cp1_* pilot/sandbox_* results/sandbox_* results/fig_sandbox_*` is **empty (0 bytes)**.
- **Staged `VAL_DEV` Dyads (`results/audit2_valdev_dyads_qc.json`):** `data/staged/human_gse296340_interphase_valdev_dyads_shiftm1.tsv.gz` (`3,741,383` B, SHA256 `e31503f4e5d8985432f74a5fcd4ce7f758ad076eedf9bc2be4f34a6ef831a9e8`, ignored by `.gitignore:data/`), staged directly from `GSM8968767` & `GSM8968768` bigWigs strictly on `VAL_DEV` (`chr4, chr6, chr12, chr14, chr18, chr21`; `728,422,829 bp`), pooled median `3.03`, `D_min = 200 bp`, `-1 bp` shift + whole-147bp validity mask → **`627,865` dyads**, **`WW-SS` symmetry `φ = 179.77°`** (vs. `144.73°` at shift `0`, `-145.19°` at shift `-2`), `0` `VAULT_FINAL` or `DEV` chroms.
- **Off-Machine Provenance (`Steer 28h`):** Tracks 1, 2, and 3 (`F2`) ran locally (`local`, `581.1s`); Track 4 ran on an O.J.R.-authorized AWS EC2 box (`aws_ec2`, `465.5s`). Complete SHA256 + chromosome audit for all 97 input files is committed in `results/audit2_valdev_input_manifest.json` (`vault_final_chroms_processed_total = 0`), and the full sanitized execution log is committed in `results/audit2_valdev_run_log.txt` (zero hostnames, IPs, private key paths, or S3 bucket paths).
- **Proactive Transparency Note #1 (Shared Mask Gzip Timestamps):** Four of six shared reference inputs (`hg38.fa.gz`, `hg19ToHg38.over.chain.gz`, `hg38_k50.umap.bed.gz`, staged `VAL_DEV` dyads) match SHA256 bit-for-bit across `local` and `aws_ec2`. `hg38_rmsk.txt.gz` (`155,633,856` B on both) and `hg38_simpleRepeat.txt.gz` (`29,804,554` B on both) have identical exact byte sizes with different compressed SHA256s due to gzip header timestamps from separate UCSC downloads; both machines retained the exact same `627,865 / 627,865` whole-147bp-valid `VAL_DEV` dyads (`audit2_valdev_run_log.txt`).
- **Fresh Internal Code & Data Integrity Review:** A fresh independent review subagent audited all 7 checks (freeze diff, vault seal, staged dyads, independent recomputation of every Tier-1/Tier-2/F1–F3 verdict, equivalence to `0cce49b`, secret scan, file sizes) and confirmed **0 code, coordinate, seal, or verdict bugs**.

---

## 2. Tier 1 Confirmatory Results — **`10 / 12` PASS ALL 5 CRITERIA** (`2 / 12` FAIL & Withdrawn)

*(Single run, zero re-tuning, exact criteria `(i)–(v)` from `docs/AUDIT2_PREREGISTRATION.md` §2; source: `results/audit2_valdev_summary.json`.)*

| # | Track | Arm | Exp Sign | `VAL_DEV` A2 `N` | `VAL_DEV` `amp_f0` (`ratio` vs `DEV`) | `VAL_DEV` `R_nb` (`Δ_nb` lo95) | `p_FWER` | `VAL_DEV` `φ̂_A2` (`|Δφ|` vs `DEV`) | `VAL_DEV` `φ̂_A1` (`joint`) | `A_rot` / Diff lo95 | Verdict |
|---:|:---:|---|:---:|---:|---|---|---:|---|---|---|---:|
| 1 | 1 | `SBS7a` | `OUT` | `483,874` | `0.1554` (`0.93×`) | `34.6` (`+0.9268`) | `0.001` | `+1.0°` (`2.1°`) | `-0.6°` (`True`) | `+0.864` | **PASS** |
| 2 | 1 | `SBS7d` | `OUT` | `7,245` | `0.2058` (`0.97×`) | `26.9` (`+0.9274`) | `0.001` | `-0.9°` (`2.1°`) | `+5.2°` (`True`) | `+1.010` | **PASS** |
| 3 | 1 | `SBS17a` | `IN` | `13,305` | `0.3330` (`0.93×`) | `13.5` (`+2.8426`) | `0.001` | `+177.6°` (`6.7°`) | `+179.9°` (`True`) | `+1.763` | **PASS** |
| 4 | 1 | `SBS17b` | `IN` | `40,081` | `0.3472` (`0.94×`) | `50.1` (`+3.3841`) | `0.001` | `+179.2°` (`0.6°`) | `-178.9°` (`True`) | `+1.861` | **PASS** |
| 5 | 1 | `SBS1` | `OUT` | `39,374` | `0.0669` (`0.87×`) | `6.5` (`+0.0948`) | `0.001` | `-2.0°` (`12.6°`) | `+5.5°` (`True`) | `+0.290` | **PASS** |
| 6 | 2 | `PFV_Cellular_WT` vs `NakedDNA` | `IN`; Nak null | `7,254` / `97,729` | `0.2313` (`0.83×`) vs `0.0262` | `8.9` (`+1.0303`) | `0.001` *(swap & shift)* | `+174.8°` (`8.7°`) | `-179.4°` (`True`; Nak `False`*) | `A_rotΔ +0.964`; `A1Δ +0.374` | **PASS** |
| 7 | 2 | `MLV_K562_WT` *(consistent w/)* | `IN` | `6,018` | `0.2593` (`1.02×`) | `31.4` (`+1.5462`) | `0.001` | `+179.5°` (`3.9°`) | `+179.4°` (`True`) | `+1.351` | **PASS** |
| 8 | 2 | **`HIV1_293T_WT`** | `IN` | `17,169` | `0.1008` (`0.66×`) | **`1.52` (`-0.0904`)** | `0.001` | `+162.8°` (`3.0°`) | `-178.0°` (`False` M12) | `+0.423` | **FAIL `(ii)` — WITHDRAWN** |
| 9 | 4 | `UV_CPD_Cellular` vs `Naked` (`GSE119249`) | `OUT`; Nak null | `198,934` / `189,523` | `0.0676` (`0.90×`) vs `0.0099` | `53.0` (`+0.1268`) | `0.001` *(swap & shift)* | `+0.3°` (`2.4°`) | `-9.4°` (`True`; Nak `False`†) | `A_rotΔ +0.379`; `A1Δ +0.111` | **PASS** |
| 10 | 4 | `UV_CPD_GM12878` *(consistent w/)* | `OUT` | `111,156` | `0.0491` (`0.97×`) | `15.5` (`+0.0500`) | `0.001` | `-6.8°` (`1.2°`) | `-6.3°` (`True`) | `+0.228` | **PASS** |
| 11 | 4 | `cfDNA_Short_100_150_5pEnd` *(1 donor `IH02`, consistent w/)* | `OUT` | `62,200` | `0.0888` (`0.96×`) | `14.8` (`+0.2114`) | `0.001` | `-7.9°` (`13.3°`) | `-0.7°` (`True`) | `+0.451` | **PASS** |
| 12 | 4 | **`cfDNA_Mono_160_175_Midpoint`** *(1 donor `IH02`)* | `IN` | `51,211` | `0.0322` (`0.85×`) | **`2.68` (`-0.0132`)** | `0.006` | `-169.6°` (`6.7°`) | `-171.6°` (`True`) | `+0.104` | **FAIL `(ii)` — WITHDRAWN** |

*\*`PFV_InVitro_NakedDNA_hg38` `A1 M12 rank-12`: `p = 0.048, R_nb = 0.70` → fails joint `A1` gate (`False`); `A2`: `amp = 0.0262, R_nb = 3.6, Δ_nb lo95 = -0.0047, p = 0.004` (vs. cellular `amp = 0.2313`, swap `p = 0.001`).*
*†`UV_CPD_NakedDNA_GSE119249` `A1 M6 rank-12`: `p = 0.986, R_nb = 0.06` → fails joint `A1` gate (`False`); `A2`: `amp = 0.0099, p = 0.144` (NS).*

- **Honest Withdrawal of Both Failing Tier-1 Arms:** Both `HIV1_293T_WT` (broadband sideband risk explicitly pre-flagged in Steer 28a) and `cfDNA_Mono_160_175_Midpoint` (`DEV Δ_nb lo95 = +0.0164` modest margin) failed criterion `(ii)` on `VAL_DEV` and are **withdrawn from confirmatory status** without rescue or re-tuning. All 10 passing Tier-1 arms replicated with `0.83×–1.02×` amplitude consistency and `≤ 13.3°` phase error!

---

## 3. Tier 2 Secondary Results (`3 / 9` PASS) & Bonus Descriptive Arm

| # | Track | Arm | Key `VAL_DEV` Metrics | Verdict |
|---:|:---:|---|---|---:|
| 1 | 1 | **`SBS7c`** | `A2 N = 13,092`, `amp = 0.0910` (`0.99×`), `R_nb = 17.1`, `Δ_nb lo = +0.1551`, `p = 0.001`, `φ = -7.0°` (`|Δφ| = 14.5°`), `A1 = -0.6°`, `A_rot lo = +0.372` | **PASS (all 5)** |
| 2 | 1 | `SBS18` | `A2 N = 8,127`, `amp = 0.0581` (`0.72×`), `R_nb = 1.74`, `Δ_nb lo = -0.1325`, `p = 0.035`, `φ = +177.7°` (`|Δφ| = 5.0°`) | FAIL `(ii)` |
| 3 | 1 | `SBS5` | `A2 N = 162,484`, `amp = 0.0184` (`0.96×`), `R_nb = 2.02`, `Δ_nb lo = -0.0055`, `p = 0.001`, `φ = +171.0°` (`|Δφ| = 12.0°`) | FAIL `(ii)` |
| 4 | 1 | `SBS4_LungNonPCAWG` | `A2 N = 19,043`, `amp = 0.0326` (`0.78×`), `R_nb = 1.08`, `Δ_nb lo = -0.0727`, `p = 0.065`, `φ = +21.3°` | FAIL `(i, ii)` |
| 5 | 1 | `SBS40` | `A2 N = 58,904`, `amp = 0.0184` (`0.85×`), `R_nb = 2.68`, `Δ_nb lo = -0.0176`, `p = 0.011`, `φ = -168.4°` | FAIL `(ii)` |
| 6 | 1 | `SBS12` | `A2 N = 2,423`, `amp = 0.1666` (`1.69×`), `R_nb = 7.18`, `Δ_nb lo = -0.0174`, `p = 0.001`, `φ = -171.1°` | FAIL `(ii)` |
| 7 | 1 | `SBS4_LiverICGC` | `A2 N = 1,516`, `amp = 0.1014` (`0.99×`), `R_nb = 3.48`, `Δ_nb lo = -0.5051`, `p = 0.128`, `φ = -40.1°` | FAIL `(i, ii)` |
| 8 | 4 | **`1000G Rare AC=2–5 non-CpG`** *(1 cell ONLY: `chr18+chr21`, rank-12 `A1 M5`, cap `80k`)* | `A1 N = 75,861`, **`z = 3.43, R_nb = 3.47, p_FWER = 0.001, φ = +177.3°` (IN)** *(vs. `DEV -166.3°`; HeLa `A2` NS `R_nb = 0.8, p = 0.318`)* | **PASS (pre-reg rule)** |
| 9 | 2 | **`SHL ±3.5 Docking Contrast`** (`PFV WT vs Naked`) | **`excess_diff = +2.094`**, **`95% CI [+1.749, +2.425]`**, `p_boot = 0.001` *(vs. `DEV +2.673 [+2.351, +2.973]`)* | **PASS (pre-reg rule)** |
| — | 2 | *Bonus (descriptive, non-gating): `HIV1_HeLa_All_Matched`* | Pooled 2 untreated + 6 KD libraries (`A2 N = 341`, `amp = 0.1203`, `R_nb = 0.65`, `p = 0.683`, `φ = -117.3°`, `A_rot lo = -0.667`) | FAIL `(i, ii, iv)` |

---

## 4. Pre-Registered Falsification Tests (`F1–F3`) — Binding Interpretations Applied

| # | Track | Arm(s) | `VAL_DEV` Outcome | Binding Conclusion |
|---:|:---:|---|---|---|
| **F1** | 1 | `SBS2` & `SBS13` (APOBEC) | `SBS2`: `A1 z=0.57, p=0.544, φ=+87.5°` (`OUT`), `A2 p=0.034, R_nb=1.59, φ=+158.1°` (`IN`), `A_rot_vs_A1 = +0.071 [-0.047, +0.185]`; `SBS13`: `A1 p=0.086, φ=+154.4°` (`IN`), `A2 p=0.246, R_nb=0.64, φ=-156.3°` (`IN`). | **Transparency Note #2:** `SBS2` triggers the binary `OUT/IN` sign-class mismatch (`A1 = +87.5°` pure noise vs. `A2 = +158.1°`), though continuous `|Δφ| = 70.6° < 90°` (`A_rot` CI does not lie `< 0`). Explicitly report that `A1` fails to reliably phase APOBEC/replication-fork signatures (`p = 0.544 / 0.086`). |
| **F2** | 3 | `NRF1`, `MAX`, `SPI1` *(+ `SOX2`, `FOXA1`)* | **`0 / 3` (`0 / 5`) replicate `A2 B/U`:** `NRF1` (`R=0.09, p=0.973`), `MAX` (`R=0.20, p=0.797`), `SPI1` (`R=0.89, p=0.340`), `SOX2` (`R=1.23, p=0.050`), `FOXA1` (`R=0.42, p=0.150`). | Zero Track 3 TF claims promoted (and per Steer 28b power note, non-replication alone does not prove a negative boundary). |
| **F3** | 4 | `UV_64PP_NakedDNA` (`GSE98025`) & `UV_CPD_NakedDNA` (`GSE119249`) | **`UV_64PP_NakedDNA` RECURS in `A2`:** `N=237,593, amp=0.0457, R_nb=11.25, Δ_nb lo=+0.0442, p=0.001, φ=-176.1°`, while **`A1` stays null (`R_nb=0.18, p=0.091`)**. `UV_CPD_NakedDNA` is NS in both (`A1 p=0.986`, `A2 p=0.144`). | **Permanently locks the wording rule:** standalone `A2` without a paired naked-DNA control is strictly *"consistent with"* — never standalone proof of — nucleosome mechanics. (Map-free `A1` cleanly rejects BOTH naked controls!) |

---

## 5. Claims-to-Artifacts Ledger & O.J.R. Stipulation-S1 Visual Inspection Request

> **O.J.R. Stipulation S1:** Please inspect BOTH `VAL_DEV` Stipulation-S1 figures below alongside the numeric tables before clearing `AUDIT 2`!

| Artifact | Purpose / Claim Verified |
|---|---|
| [`results/fig_audit2_valdev_replication.png`](../../results/fig_audit2_valdev_replication.png) | **Stipulation-S1 Plot #1:** `DEV` vs. `VAL_DEV` phase parity (`±30°` band), amplitude consistency (`0.5×–2.0×` band), and full Tier-1 (`10/12`) + Tier-2 scoreboard |
| [`results/fig_audit2_valdev_curves.png`](../../results/fig_audit2_valdev_curves.png) | **Stipulation-S1 Plot #2:** 4-panel `VAL_DEV` (solid) vs. `DEV` (dashed) `r(d)` phasing overlays + `VAL_DEV` WW-SS reference wave (Tracks 1, 2, 4a/F3, 4c) |
| [`results/audit2_valdev_summary.json`](../../results/audit2_valdev_summary.json) | Complete programmatic pass/fail evaluation across all Tier-1, Tier-2, Bonus, and F1–F3 arms |
| [`results/audit2_valdev_track1.json`](../../results/audit2_valdev_track1.json), [`track2`](../../results/audit2_valdev_track2.json), [`track3_f2`](../../results/audit2_valdev_track3_f2.json), [`track4`](../../results/audit2_valdev_track4.json) | Full per-arm `VAL_DEV` `A1`, `A2`, paired contrasts, bootstrap CIs, and `r(d)` curves |
| [`results/audit2_valdev_dyads_qc.json`](../../results/audit2_valdev_dyads_qc.json) | `VAL_DEV` `GSE296340` (`-1 bp`) dyad staging QC, SHA256, and `179.77°` WW-SS symmetry audit |
| [`results/audit2_valdev_input_manifest.json`](../../results/audit2_valdev_input_manifest.json) | Steer 28(h) SHA256 & chromosome provenance manifest across all 97 local + EC2 inputs (`0` `VAULT_FINAL` chroms) |
| [`results/audit2_valdev_run_log.txt`](../../results/audit2_valdev_run_log.txt) | Steer 28(h) complete sanitized single-shot run log (`local` + `aws_ec2` + `--summarize`) |
| [`pilot/audit2_stage_valdev.py`](../../pilot/audit2_stage_valdev.py), [`audit2_valdev_core.py`](../../pilot/audit2_valdev_core.py), [`audit2_valdev_runner.py`](../../pilot/audit2_valdev_runner.py) | Committed regenerating `VAL_DEV` scripts (zero edits to frozen `0cce49b` files) |

---

## 6. Proposed `AUDIT 3` (`VAULT_FINAL`) Slate (Pending Fable `AUDIT 2` Sign-Off + O.J.R. Authorization)

If Claude Fable clears `AUDIT 2` and O.J.R. authorizes unsealing `VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`), we propose carrying ONLY the **13 replicated arms** forward into the single-shot `VAULT_FINAL` confirmation (strictly keeping `HIV1_293T_WT`, `cfDNA_Mono_160_175_Midpoint`, all 6 non-replicated Tier-2 somatic arms, and all Track 3 TFs excluded from confirmatory claims), plus closing deferred post-`AUDIT 2` code/docstring items (`Steer 26` & `Steer 30`) before the Release Trio:
- **10 Replicated Tier-1 Arms:** `SBS7a`, `SBS7d`, `SBS17a`, `SBS17b`, `SBS1`, `PFV_Cellular_WT` vs. `NakedDNA`, `MLV_K562_WT`, `UV_CPD_Cellular` vs. `NakedDNA` (`GSE119249`), `UV_CPD_GM12878`, `cfDNA_Short_100_150_5pEnd`
- **3 Replicated Tier-2 Arms:** `SBS7c`, `1000G` `Rare_AC2_5_nonCpG` (`A1 M5`, single cell on `VAULT_FINAL` `chr20` + `chr16`), `SHL ±3.5` PFV WT vs. Naked Docking Contrast

---

## 7. Copy-Paste Prompt for Claude Fable (`AUDIT 2` Verification)

```text
Please run Pass 9 (`AUDIT 2` — `VAL_DEV` single-shot confirmatory replication verification) on `weft-phase` starting from `docs/audit/HANDOFF_AUDIT_2.md`, `docs/AUDIT2_PREREGISTRATION.md` (`f718b07`), `results/audit2_valdev_summary.json`, `results/audit2_valdev_input_manifest.json`, `results/audit2_valdev_run_log.txt`, and `results/fig_audit2_valdev_{replication,curves}.png`.
Verify: (1) `git diff 0cce49b` is empty across all frozen `pilot/` and `DEV` `results/` files and `VAULT_FINAL` (`chr2,8,10,16,20`) remains strictly untouched; (2) Steer 28 `(a)–(h)` amendment & off-machine provenance manifest/log are closed cleanly; (3) every Tier-1 (`10/12` PASS; `HIV1_293T_WT` & `cfDNA_Mono` withdrawn), Tier-2 (`3/9` PASS: `SBS7c`, `1000G Rare AC=2–5 non-CpG A1 M5`, `SHL ±3.5`), and Falsification (`F1–F3`) verdict matches `docs/AUDIT2_PREREGISTRATION.md` verbatim.
Please append your Pass 9 verdict and any `[BLOCKING]`/`[WORDING]` steers for `AUDIT 3` (`VAULT_FINAL` unseal) + Release Trio scope to `docs/audit/AUDIT_LOG.md`.
```
