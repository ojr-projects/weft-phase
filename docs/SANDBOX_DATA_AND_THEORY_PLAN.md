# SANDBOX Data, Split & Mathematical Theory Plan — `weft-phase`

> **Governance Mode:** **`Mode A — SANDBOX` (Open Methodological Hillclimbing on `DEV` Only; `VAL_DEV` & `VAULT_FINAL` Strictly Sealed!)**
> **Mandate:** Free to break beyond WEFT v1 / `S_cross` / 1-channel `S1(f)` and push toward the **information-theoretic maximum capability** across both (1) **Generalized Set-Wise Map-Free Rotational Phasing (Tracks 1–4)** and (2) **Single-Window Phase-Invariant Nucleosome Detection (Claim B / `S_cross` theory & ceiling)**. All exploratory hillclimbing stays strictly on `DEV`, prints `DEV` real-genome null calibration alongside baselines, uses fresh internal code/data integrity review subagents, logs every iteration in [`LAB_NOTEBOOK.md`](../LAB_NOTEBOOK.md), and freezes for builder-submitted Claude Fable confirmatory audits (`AUDIT 1` `DEV` → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`).

---

## 1. Unified High-`N` Split Architecture (`DEV` / `VAL_DEV` / `VAULT_FINAL`)

To guarantee **zero cross-track chromosome leakage** when comparing map-free flanking-DNA phase predictions (`A1`) against physical chemical/MNase nucleosome overlays (`A2`) across all four biological tracks, **every genomic dataset reuses our existing SHA256-locked single-axis chromosome splits** ([`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md)):

| Organism / Domain | Split Axis & Manifest | `DEV` (`SANDBOX` Hillclimbing) | `VAL_DEV` (`AUDIT 2` — Sealed) | `VAULT_FINAL` (`AUDIT 3` — Sealed) |
|---|---|---|---|---|
| **Human (`hg38`) — Tracks 1, 2, 3, 4** | 22 autosomes (`splits/human_chrom_splits.tsv`, `ca1cb6c2...`) | **11 chroms (`51.15%`):** `chr1,3,5,7,9,11,13,15,17,19,22` | **6 chroms (`25.34%`):** `chr4,6,12,14,18,21` | **5 chroms (`23.51%`):** `chr2,8,10,16,20` |
| **Mouse (`mm9`/`mm10`) — Claim B & Track 4b SPO11** | 19 autosomes (`splits/mouse_chrom_splits.tsv`, `f6c37789...`) | **10 chroms (`52.10%`):** `chr1,3,5,7,9,11,13,15,17,19` | **5 chroms (`25.98%`):** `chr4,6,12,14,18` | **4 chroms (`21.91%`):** `chr2,8,10,16` |
| **Yeast (`sacCer2`/`sacCer3`) — `GSE310967` & High-SNR Ceiling** | 16 nuclear chroms (`splits/yeast_chrom_splits.tsv`, `cfe12e12...`) | **8 chroms (`44.21%`):** `chrI,III,V,VII,IX,XI,XIII,XV` | **4 chroms (`34.14%`):** `chrIV,VIII,XII,XVI` | **4 chroms (`21.65%`):** `chrII,VI,X,XIV` |
| **Synthetic SELEX (`PRJEB22684`/`PRJNA1048449`, if staged)** | SHA256 hash of deduplicated 147-bp ligand sequence | `hash % 4 ∈ {0, 1}` (**50%**) | `hash % 4 == 2` (**25%**) | `hash % 4 == 3` (**25%**) |

### Why Every Track Clears High-`N` Floors in ALL THREE Splits (`DEV`, `VAL_DEV`, `VAULT_FINAL`)
From our exact Cramér–Rao sample-size law (Section 2.2), achieving **95% phase CI $\le \pm 15^\circ$** with rank-12 multi-dinucleotide `WEFT-Phase-MC` requires only $N_{\min} \approx 127$ (strong `SBS17b`-scale) to $N_{\min} \approx 3{,}305$ (weak $A_{\text{flank}} = 0.010$) independent events. Our primary datasets deliver **`10×–1,000×` surplus** in every split:

| Track | Primary Arms & Built-In Negative Controls | Post-Filter `N_DEV` | Projected `N_VAL_DEV` | Projected `N_VAULT_FINAL` | Mandatory Local Guard |
|---|---|---:|---:|---:|---|
| **1. Pan-Cancer Signatures** | **Opposite-phase:** `SBS7a/c/d` (`~0°` UV) vs. `SBS17a/b`, `SBS18` (`~180°`) + `SBS4` (Liver/Lung), `SBS1`, `SBS2/13`, `SBS9`; **5 flat controls:** `SBS5`, `SBS40`, `SBS3`, `SBS12`, `MMRd_pool` | `30k–8M` per sig (`N_eff >= 16–669`) | `15k–4M` | `14k–3.7M` | `P>=0.70` + `k=1..7`-mer conditioning + donor-cluster bootstrap |
| **2. Retroviral & TE Integrations** | **Human PFV** `GSE97973` (`hg38`) cell vs. **`3–4M` paired naked human DNA**; **HIV-1** `GSE264152`/`279615` (WT + `CPSF6-KO`/`SETD2-KO`); **HIV/MVV/PFV** `GSE310967` chromatin vs. **sonicated naked DNA**; **MLV** `LaFave2014`; **`piggyBat`** `GSE245531` | `100k–1.5M` per arm | `50k–760k` | `47k–700k` | Empirical TSD-center logo QC + `[-12,+12]` masked GLS + unused `TTAA`/`TA` controls |
| **3. Pioneer vs. Non-Pioneer TFs** | **12 Pioneers** (`FOXA1`, `GATA3`, `ESR1`, `SPI1`, `NR3C1`, `CEBPA`, `POU5F1`, `ASCL1`, `TP53`, `SOX2`, `KLF4`, `FOXA2`) + `CTCF` vs. **6 Non-Pioneer NDR controls** (`MAX`, `YY1`, `MYC`, `CREB1`, `SP1`, `NRF1`) + **1:1 PWM-matched JASPAR 2024 unbound motifs** | `9k–80k` per TF (`>150k` pooled class) | `4.5k–40k` | `4.2k–37k` | Whole-147bp `umap+non-rmsk+non-TRF` + **`[-15,+15]` masked GLS** (kills `TP53` 10-bp self-motif!) |
| **4. Damage/Repair, DSBs, `cfDNA`, Germline** | **4a:** `GSE119249` CPD cell vs. **naked UV** + `GSE98025` **`0h` vs. `24h` CPD phase shift** & **CPD vs. 6-4PP**; **4b:** `GSE136943` TOP2 CC-seq (`VP16` vs. `UT`) + `GSE84689` mouse SPO11; **4c:** FinaleDB `BH01` `cfDNA` (`DEV`-only tabix stream, short vs. mono `5′` ends + midpoints); **4d:** `1000G` `AC=1` singletons (`chr22` local!) vs. `Roulette` + CEPH **paternal sperm vs. maternal oocyte** `dnSNVs` | `10k–3M+` per arm | `5k–1.5M+` | `4.5k–1.4M+` | Paired naked-DNA / `UT` controls + `[-6,+6]` cleavage-motif mask + `4-mer`/`7-mer` conditioning |

---

## 2. Core Mathematical & Information-Theoretic Synthesis

*(Derived from first principles by our Information-Theoretic Analyst and cross-checked on mouse `DEV` `chr19` only; full-`DEV` committed replication is Hillclimb Step 1 below.)*

### 2.1 Part 1 — Single-Window Phase-Invariant Nucleosome Detection (`S_cross` / Claim B Ceiling)

1. **Exact Neyman–Pearson Ceiling Theorem:**
   For a length-$L$ window with $C$ channels and unknown uniform rotational phase $\phi \sim \mathrm{Unif}[0, 2\pi)$, the exact phase-marginalized log-likelihood ratio is $\Lambda(\mathbf{Z}) = -\frac{\lambda}{2} + \log I_0\!\big(\sqrt{\lambda\,T_{\text{opt}}(\mathbf{Z})}\big)$ with sufficient statistic $T_{\text{opt}} = 2|\mathbf{w}^\dagger \mathbf{Z}(f_0)|^2 / (\mathbf{w}^\dagger \mathbf{\Sigma}(f_0)\mathbf{w})$ and noncentrality $\lambda = 2\,\boldsymbol{\mu}(f_0)^\dagger \mathbf{\Sigma}(f_0)^{+} \boldsymbol{\mu}(f_0)$. Its exact closed-form Bayes-optimal AUROC is:
   $$\text{AUROC}^*_{\text{rot}}(\lambda) = 1 - \frac{1}{2} e^{-\lambda/4} \approx \frac{1}{2} + \frac{\lambda}{8} \qquad (\text{vs. phase-known } \Phi(\sqrt{\lambda/2}) \approx \frac{1}{2} + \frac{\sqrt{\lambda}}{2\sqrt{\pi}}).$$
   - **Noncoherent Squaring Loss:** Unknown phase crushes low-SNR AUROC margin by $0.443\sqrt{\lambda}$ (**72–79% loss** on mammalian nucleosomes: `0.698` aligned → `0.546` phase-unknown on mouse chemical; **`0.515–0.518`** on mouse MNase).
   - **Hard Ceiling Verdict:** The pre-registered `+0.02` margin above incumbents on mouse MNase is **mathematically unreachable by any purely rotational phase-invariant detector**. On **Yeast** ($A_{\text{WW-SS}} = 0.088$, $2.15\times$ mouse), $\lambda \approx 0.9\text{–}1.3$ escapes the squaring floor to **`AUROC ~ 0.60–0.65`**.

2. **Smoking-Gun Audit of `M_acf` (`0.5270`) vs. `S_cross` (`0.5182`) on Mouse MNase:**
   - `S_cross` genuinely loses **42.4% of deflection** ($d'_{S_{\text{cross}}}/d'_{|Z|^2_{\text{box}}} = 0.576$) by discarding intra-half short-lag pairs and the 12-bp center.
   - **HOWEVER, ~80% of `M_acf`'s apparent victory on MNase was non-periodic poly(dA:dT) red-noise leakage!** Because `mean(R(10),R(20),R(30)) - mean(R(5),R(15),R(25))` has **unequal mean lags (`20` vs `15` bp)**, its transfer function leaks low-frequency red noise ($H_{\text{acf}}(1/20) = -0.288$) and aliases periods `2.0`/`3.33` bp ($H=+1.76$). On mouse `DEV` `chr19` MNase, **pure non-periodic slope `R(30) - R(5)` scores `0.5377`** (beating `M_acf`!), while slope-balanced `Sym(no-5, 15..35)` collapses `M_acf` from `0.5223` down to **`0.5055`** (tied with `S_cross` `0.5053`), whereas narrowband fixed-frequency **`|Z(f0)|^2 / mean_SB`** gets **`0.5151`** (`|Z(f0)|^2 / var`: **`0.5176`** — **3× `S_cross`'s pure rotational gain**).

3. **Full Signal-Component Decomposition (Where Real Single-Window Headroom Lives):**
   - Pure 10.3-bp rotational (phase-unknown, optimal rank-12 Bessel $I_0$): `0.546` chem (`0.522` `|t|>6.5`) / `0.515–0.518` MNase
   - Stationary 1st-order Markov (pure 2-mer composition / poly(dA:dT) exclusion): `0.526` chem / **`0.590`** MNase
   - **Phase-marginalized $\pm 5$ bp 1st-order Markov LLR** (exact Bayes-optimal jitter-invariant dinucleotide model): **`0.681`** chem / **`0.617`** MNase!
   - Aligned 1st-order Markov LLR (`NuPoP`-equivalent): `0.862` chem / `0.644` MNase

### 2.2 Part 2 — Information-Theoretic Optimum for Set-Wise Map-Free Rotational Phasing (`WEFT-Phase-MC`)

1. **Kirchhoff Rank-12 Multi-Dinucleotide Fisher-Optimal Estimator:**
   Flow conservation $\sum_a I_{ab}(t-1) = \sum_c I_{bc}(t)$ imposes 3 complex linear constraints on the 16 dinucleotide DFTs (leaving **exact rank 12**). Truncating $\mathbf{\Sigma}_{16}(f_0)$ to its exact rank-12 eigenspace yields the unique Cramér–Rao-optimal scalar complex projection:
   $$\hat{Z}_{\text{opt}} = \frac{\boldsymbol{\mu}_{\text{nuc},12}^\dagger \mathbf{\Sigma}_{12}(f_0)^{+} \bar{\mathbf{Z}}_{16}(f_0)}{\boldsymbol{\mu}_{\text{nuc},12}^\dagger \mathbf{\Sigma}_{12}(f_0)^{+} \boldsymbol{\mu}_{\text{nuc},12}}, \qquad \hat{\phi}_{\text{ML}} = -\arg(\hat{Z}_{\text{opt}}).$$
   - **Gain:** Boosts set-wise Fisher information by **`1.63×–1.79×`** over 1-channel `WW-SS`, cutting required sample size $N_{\min}$ by **~40%** and shrinking phase SE by **22–25%**! (And the 3 biophysical channels `WW-SS, TA-AT, YR-RY` already capture **90–99%** of rank-12!)
2. **Unbiased Masked-Support $2\times 2$ GLS (`|t| > M`):**
   Replaces naive DFT on masked anchors (`M = 5–15 bp` for HIV-1, TOP2, pioneer TFs) with exact $2\times 2$ detrended GLS on $\mathcal{M}^c = \{|t| > M\}$, eliminating `1.4–2.6%` $2f_0$ orthogonality leakage while preserving **`83.6–93.2%`** of full-window Fisher efficiency.
3. **Exact Conditional $k$-mer Control Subtraction + Fourier Deconvolution:**
   For map-free `A1`, subtracting empirical local $k$-mer-matched control profiles $\tilde{\mathbf{x}}_m(t) = \mathbf{x}_m(t) - \hat{\boldsymbol{\mu}}_0(t \mid \mathcal{M}_k(m))$ cancels 100% of local motif leakage & boundary Markov propagation, enabling direct Fourier deconvolution of both rotational phase $\hat{\phi}_{\text{rate}}$ and effective modulation product $\widehat{a_{\text{rot}} f_{\text{nuc}}}$.

---

## 3. Ranked `SANDBOX` Hillclimbing Execution Sequence (`DEV` Only)

1. **Hillclimb 1 (`v0.1` — Zero-Download Immediate Win, Track 1 Pan-Cancer Atlas + `WEFT-Phase-MC` Core):**
   - Implement `pilot/sandbox_phase_mc.py` (Kirchhoff rank-12 multi-dinucleotide + 3-channel + `WW-SS` masked-GLS estimator + conditional $k$-mer control subtraction + `G0.2`-style `DEV` real-genome null calibration check!).
   - Run the **15+ Tier-1 Pan-Cancer COSMIC SBS Signatures** already on disk (`SBS7a/c/d` UV minor-groove-out vs. `SBS17a/b` & `SBS18` minor-groove-in vs. `SBS4`, `SBS1`, `SBS2/13`, `SBS9`, and **5 flat null controls `SBS5/40/3/12/MMRd`**) on `DEV` — both map-free (`A1`) and overlaid on `GSE296340` (`-1 bp`) + `GSE36979` (`A2`), with full Stipulation-S1 plots!
2. **Hillclimb 2 (`v0.2` — Single-Window Theory Closure & Full-`DEV` `M_acf` Decomposition + Phase-Marginalized Markov / AR-Whitened `|Z_opt|^2`):**
   - Run full 10-chromosome mouse `DEV` replication of the `M_acf` asymmetric-lag audit (`R(30)-R(5)` vs. `Sym` vs. `S_cross` vs. `|Z_opt|^2 / mean_SB` vs. phase-marginalized 1st-order Markov LLR) + yeast high-SNR ceiling test (`GSE36063`), proving both the exact Bayes ceiling theorem AND how far phase-marginalized/AR-whitened models climb (`0.518 → 0.617+` MNase / `0.681+` chem)!
3. **Hillclimb 3 (`v0.3` — Track 2 Retroviral/TE Causal Proof: Cellular vs. In Vitro Naked DNA):**
   - Stage `GSE97973` (`hg38` PFV cell vs. `3–4M` naked human DNA), `GSE264152`/`279615` (HIV-1 WT + `CPSF6-KO`/`SETD2-KO`), `GSE310967` (`sacCer3` HIV/MVV/PFV chromatin vs. sonicated naked DNA + H4S47C dyads), `LaFave2014` MLV, and `GSE245531` `piggyBat` (`DEV` only!). Prove masked-GLS (`|t|>12 bp`) recovers sharp `10.3 bp` rotational phase in chromatinized/cellular integrations and **ZERO** in paired naked DNA!
4. **Hillclimb 4 (`v0.4` — Track 3 Pioneer vs. Non-Pioneer TFs & Track 4 Damage/Repair + `cfDNA` + Germline):**
   - Stage UniBind 2021 + JASPAR 2024 unbound controls (Track 3) and `GSE119249`/`GSE98025` (`0h` vs. `24h` CPD phase-shift + naked DNA), `GSE136943` TOP2 CC-seq, `GSE84689` mouse SPO11, FinaleDB `BH01` `DEV`-only `cfDNA`, and local `1000G chr22` + CEPH sperm-vs-oocyte `dnSNVs` (Track 4).
   - Spawn fresh internal code/data integrity review subagents after each major module, run our **"Stone's Throw" pause**, and freeze the strongest, cleanest unified candidate for builder-submitted **Claude Fable `AUDIT 1`**!
