# Wave 2 Adversarial Review 4 (`adv-math-gov`) — Statistical, Identifiability, Novelty & Code Hygiene Audit (`Exp T-TSS` Stage 0)

> **Stage 0 Governance Receipt (`STRICTLY READ-ONLY / ZERO BIOLOGICAL OUTCOMES`):**  
> - **Reviewer:** Wave 2 Adversarial Reviewer 4 (`adv-math-gov`)  
> - **Scope:** Cross-agent reconciliation and adversarial verification of Wave 1 deliverables (`AGENT_E`, `AGENT_F`, `AGENT_G`, `AGENT_H`), `investigations/tree_of_life/t_tss/stage0_provenance_probe.py`, `results/t_tss_stage0_provenance_probe.json`, and all 8 raw inventory TSVs (`raw_inventories/agent_{a,b,c,d}_{species,pairs}.tsv`).  
> - **Prohibitions Verified:** Zero biological positioning outcomes computed; zero biological datasets downloaded; zero `VAL_DEV`/`VAULT_FINAL` access; zero modifications to `pos_lab/`, `splits/`, `rust/`, `weft_phase/`, `stage0_provenance_probe.py`, or any pre-existing file. All numerical checks below are pure synthetic math (`OMP_NUM_THREADS=1 python3 -O`), live read-only repo/AST/TSV audits, and read-only literature XML verification (`PMC13802631`).

---

## Executive Verdict & Blocking Triage Summary

| Audit Domain | Severity | Core Finding | Required Action Before Stage 1 Freeze |
|---|---|---|---|
| **1. "La 2026 Detent Paradox" (Agents E, F, G)** | **[BLOCKING — RESOLVED]** | Agent F's Table 1.2 assumed pooled PE-MNase (`120–170 bp`, $\sigma_{\text{assay}} = 5\text{--}8\text{ bp}$, $A_{\text{DW,diff}} \le 4.1\times 10^{-5}$), declaring fine `10.3 bp` register extinct on *all* PE-MNase and leaving **zero fresh unexposed chemical-map sister pairs on Earth**. Direct `PMC13802631` XML audit + steric-barrier modeling prove **core-filtered `147 ± 5 bp` (`142–152 bp`) PE-MNase** clamps asymmetric linker overhangs to $\sigma_{\text{mid}} \approx 1.7\text{--}2.5\text{ bp}$ ($A_{\text{DW}} \approx 0.31\text{--}0.57$, $A_{\text{DW,diff}} \approx 0.056\text{--}0.158$) — **3,800× higher** than pooled PE-MNase — **subject to non-cancelling MNase AT-cut end-bias** (exact coupling $2\cos(\pi L/10.3) = +0.782$ across `142–152 bp`). Meanwhile, `pos_lab`'s localized STFT `KM-Whittle` excess-power envelope `q_incoh(x)` (`±40 bp` Hann) breaks `10.3 bp` phase periodicity (`k` vs `k±1`) with `< 10⁻⁵` response to smooth `180 bp` GC/AT waves. | Split Stage 1A into **Tier 1A** (Chemical / Benzonase), **Tier 1B** (Core-filtered `142–152 bp` PE-MNase + mandatory naked-DNA/in-vitro end-bias control), and **Tier 2** (Pooled `120–170 bp` PE-MNase for Regime 4B `q_incoh(x)` coarse turn selection). |
| **2. `Frame-H` + Estimator (b) `Placebo-1` Leakage (Agents E, F)** | **[BLOCKING — MATH BUG CAUGHT]** | Under `Placebo-1` ($S_A \equiv S_B$, $y_A \equiv y_B$, $c_{\text{TSS},B} = c_{\text{TSS},A} + \delta$, zero evolution & zero nucleosome shift), **Estimator (a)** ($\Delta g_{i,AB}^{\text{evo}}$) is **exact zero** (`max_abs = 0.000e+00`), **BUT Agent F's Estimator (b)** ($\Delta\hat{\mu}_{i,AB}^{\text{rot}}$ vs $\Delta e_{i,AB}^{\text{obs}}$) **catastrophically fails** (`r = +0.911`, `t = +98.7` for localized $r(u)$; `r = +1.000`, `t = +15,370` for Gaussian $r(u)$; **`r = +0.235`, `t = +10.8` even for pure random $r(u)$ uncorrelated with $y$!**; and `r = +0.971`, `t = +74.1` even inside `H1: |δ| <= 3 bp`!). Agent E's `H2` `M_rot` vs `M_track` contrast also leaks `+0.1010 nats`, and `H2` union masking clips **`22.0%`** of $W^{\text{hom}}_\ell$ at $|\delta| = 80\text{ bp}$. | **Replace Estimator (b)** with Swapped-Sequence Expectation Contrast **Estimator (b')** ($\Delta\hat{\mu}_{i,AB}^{\text{swap-rot}} \equiv 0$ identically under `Placebo-1`); restrict `H2` to swap contrasts only; cap `H2` $|\delta| \le 30\text{ bp}$ or shrink $W^{\text{hom}}_\ell$ to $[\max(c_A,c_B)+20, \min(c_A,c_B)+160]$. |
| **3. Code, Git, Locks & Probe JSON Integrity (Agent H)** | **[NON-BLOCKING — STALE RECEIPT]** | `git status` confirms **`0` edits** in `pos_lab/`, `splits/`, `rust/`, `weft_phase/`. `stage0_provenance_probe.py` passes `601 <= 650` LOC, **`0` AST `assert`s**, zero vault payload reads, and `8/8` lock/split/binary SHA256 matches. **Catch:** `pos_lab/calibrate_physical_dyads.py` was concurrently refactored and committed in `HEAD a987337` (`11:16:07Z`, **`655` LOC**, `8b3f2484...`) 17 minutes *after* Agent H ran the probe (`10:59:04Z`, `970` LOC, `c07066c2...`), leaving `t_tss_stage0_provenance_probe.json` stale on 1 of 7 `pos_lab` hashes. | Re-run `stage0_provenance_probe.py` once before Stage-0 lock so `pos_lab_readonly_snapshot` pins `HEAD a987337` (`655` LOC). |
| **4. Raw-TSV Schema, Collisions & Exposure Conflicts (Agents A–D)** | **[BLOCKING FOR CONSOLIDATION]** | **100% structural pass** across all 8 TSVs (`185` species × `24` cols, `51` pairs × `17` cols, `0` malformed widths, `0` invalid `evidence_state` tags, `0` duplicate IDs). **Catches:** `50` duplicated species (`49` cross-agent, `185 → 124` unique), `9` NCBI TaxID conflicts (incl. **`G. arboreum` TaxID error `29730` vs `29729`**), `6` cross-agent pair overlaps (incl. **`Drosophila` 5-sp `PAIR_MET_08` `INCOMPATIBLE` vs `P07` `VERIFIED`**), **`28` cross-agent `evidence_state` disagreements**, and **`7` hard exposure/split contradictions** (*Saccharomyces* sisters, *A. thaliana*, *Z. mays* `B73` vs locked `W22`, *H. sapiens*, *M. musculus*, *D. simulans/erecta*). | Enforce Agent H's authoritative exposure ledger, standardize species-level TaxIDs, separate `tss_evidence_state` from `physical_map_evidence_state`, and deduplicate the `185 → 124` species and `51` pairs before locking Stage 1 manifests. |

---

## 1. Resolving the "La 2026 Detent Paradox" Between Agents E, F, and G

### 1.1 Anatomy of the Cross-Agent Contradiction
Wave 1 left `Exp T-TSS` Objective 4 trapped in an apparent physical dead end:
- **Agent G (§5)** established from **La, Trouth, Ramani & Ramachandran (Oct 2026, *Cell Reports* 45:118077, `PMC13802631`)** that a pure `10.3 bp` rotational sinusoid is periodic modulo `10.3 bp` and therefore cannot select helical turn $k$ versus $k \pm 1$; accordingly, Agent G identified **Regime 4A (sub-turn evolutionary rotational re-phasing `Δφ mod 10.3 bp`)** as the cleanest unscooped flagship advance.
- **Agent F (Table 1.2)** assigned *all* paired-end MNase-seq an irreducible localization floor $\sigma_{\text{assay}} = 5.0\text{--}8.0\text{ bp}$, concluding cross-species Debye-Waller attenuation $A_{\text{DW}}(\sigma_{\text{diff}}) \le 4.13 \times 10^{-5}$ ("fine extinct" on every PE-MNase map) and restricting Regime 4A strictly to **chemical cleavage (`H4S47C`/`H3Q85C`)**.
- **Agent H (§1.3)** proved that the **only four eukaryotes on Earth with H4S47C/H3Q85C chemical maps** (*S. cerevisiae*, *S. pombe*, *M. musculus* `mm9`, *H. sapiens* `hg38`) are **ALL `EXPOSED_CALIBRATION_ONLY`** — leaving **zero fresh unexposed sister pairs** eligible for Regime 4A!

Both halves of this paradox resolve cleanly once we audit (a) the exact fragment-length physics of La et al. (2026) and (b) the spatial envelope physics of `pos_lab`'s localized STFT `KM-Whittle` estimator.

### 1.2 Part (a): Exact Quantification of Core-Length `147 ± 5 bp` (`142–152 bp`) PE-MNase vs Pooled `120–170 bp` PE-MNase

Direct full-text JATS XML inspection of `PMC13802631` (*STAR Methods: Multitaper analysis of rotational phasing* and *Results: Preferred rotational settings observed at individual nucleosome positions*) confirms why La et al. recovered strong individual-nucleosome rotational phasing (`r = 0.79` WT vs TKO FERP) from PE-MNase-seq:
1. **Strict core-length filtering:** La et al. did **NOT** pool `120–170 bp` mononucleosome fragments. They filtered strictly to **`147 ± 5 bp` (`142–152 bp`)** PE-MNase fragments with a `2 bp` smoothing window (defining their "high-resolution" MNase track).
2. **Physical mechanism (asymmetric steric barrier, NOT iid Gaussian cuts):** Let $e_L, e_R$ denote left and right digestion offsets relative to the true `147 bp` core boundaries $(-73.5, +73.5)$ (positive = unclipped linker overhang, negative = internal core nibbling). Fragment length is $L = 147 + e_L + e_R$, and midpoint error is $\Delta_{\text{mid}} = \frac{1}{2}(e_R - e_L)$. Under naive iid unbounded Gaussians, $(e_R - e_L) \perp (e_R + e_L)$, so length filtering would not narrow $\Delta_{\text{mid}}$. **Physically**, however, the histone octamer creates an **asymmetric hard barrier**: MNase readily leaves asymmetric external linker overhangs ($e \in [0, +25]\text{ bp}$) while resisting deep internal invasion ($e \ge -b_{\text{in}}$, $b_{\text{in}} \approx 2\text{--}3\text{ bp}$, except for discrete 10-bp subnucleosomal invasion yielding `137`/`127 bp` fragments). Conditioning on $L \in [142, 152]\text{ bp}$ simultaneously forces both ends tight against the octamer wall, collapsing asymmetric overhang variance!

**Table 1.1 — Synthetic Verification (`N = 500,000` fragments): Core-Length `147 ± 5 bp` vs Pooled `120–170 bp` PE-MNase:**  
*(Model A: steric core barrier with internal nibbling $U(0, 3)\text{ bp}$ + external linker overhang $\text{Exp}(10\text{ bp})$; Model B adds 18%/7% one-sided 10/20-bp internal core invasion; cross-species $\sigma_{\text{diff}}$ assumes two independent species with sharp TSS $\sigma_{\text{TSS}} = 1.0\text{ bp}$ and $M_{\text{core}} = 100$ fragments, $\sigma_{\text{fuzz}} = 10\text{ bp}$.)*

| PE-MNase Fragment Stratum | Retained Fraction | Midpoint Error $\sigma_{\text{mid}}$ (bp) | Single-Sp. Empirical $A_{\text{DW}}$ | Single-Sp. Gaussian $A_{\text{DW}}$ | Cross-Species $\sigma_{\text{diff}}$ (bp) | Cross-Species $A_{\text{DW,diff}}$ | Ratio vs Pooled `120–170` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Strict core `145–149 bp` (`147 ± 2`)** | `8.2%` | `1.31 bp` | `0.7229` | `0.7274` | `2.72 bp` | **`0.25138`** | `513×` |
| **La 2026 core `142–152 bp` (`147 ± 5`)** | **`19.1%`** | **`1.72 bp`** | **`0.5708`** | **`0.5764`** | **`3.15 bp`** | **`0.15785`** | **`322×`** *(3,820× vs F's `4.1e-5`!)* |
| **Tight core `140–154 bp`** | `26.4%` | `2.04 bp` | `0.4515` | `0.4603` | `3.51 bp` | `0.10065` | `205×` |
| **Pooled mono `120–170 bp` (Model A)** | `73.2%` | `4.30 bp` | `0.1189` | `0.0321` | `6.40 bp` | `0.00049` | `1.0×` |
| **Broad mono `120–180 bp` (Model A)** | `87.3%` | `5.31 bp` | `0.1025` | `0.0053` | `7.77 bp` | `0.00001` | `0.02×` |
| *Model B (10-bp invasion): `142–152 bp`* | `26.9%` | `4.48 bp`\* | **`0.4414`**\* | — | — | — | *Non-Gaussian core peak retains phase!* |
| *Model B (10-bp invasion): `120–170 bp`* | `85.7%` | `5.55 bp` | `0.1004` | — | — | — | *Pooled phase crushed by 137/127 bp* |

*\*Note on Model B:* Even when rare one-sided 10-bp invasion + 10-bp opposite overhang creates heavy tails inflating raw SD to `4.48 bp`, the **empirical characteristic function** $A_{\text{DW,emp}} = |\mathbb{E}[e^{2\pi i \Delta_{\text{mid}}/10.3}]| = 0.4414$ remains high because the `±5 bp` tail mass is small and centered on a sharp `±1.5 bp` core peak — confirming why Stage 1A MUST measure the **empirical characteristic function** rather than plugging raw SD into a Gaussian formula!

**Closed-Form Bridge to Agent F's Table 1.2 ($\sigma_{\text{TSS}} = 1.0\text{ bp}$, $M_{\text{core}} = 200$, $\sigma_{\text{fuzz}} = 10\text{ bp}$):**
- At **$\sigma_{\text{assay}} = 1.5\text{ bp}$** (chemical or optimal `145–149 bp` core PE-MNase): $A_{\text{DW}}(\sigma_{\text{assay}}) = 0.6579$, $\sigma_{\text{diff}} = 2.74\text{ bp}$, $A_{\text{DW,diff}} = \mathbf{0.2477}$, $R_{\Delta,\text{fine}} = 0.4545$.
- At **$\sigma_{\text{assay}} = 2.0\text{ bp}$** (typical La 2026 `142–152 bp` core PE-MNase): $A_{\text{DW}}(\sigma_{\text{assay}}) = 0.4751$, $\sigma_{\text{diff}} = 3.32\text{ bp}$, $A_{\text{DW,diff}} = \mathbf{0.1292}$, $R_{\Delta,\text{fine}} = 0.3623$.
- At **$\sigma_{\text{assay}} = 2.5\text{ bp}$** (upper `142–152 bp` core PE-MNase): $A_{\text{DW}}(\sigma_{\text{assay}}) = 0.3126$, $\sigma_{\text{diff}} = 3.94\text{ bp}$, $A_{\text{DW,diff}} = \mathbf{0.0559}$, $R_{\Delta,\text{fine}} = 0.2874$.
- Compare Agent F's pooled PE-MNase ($\sigma_{\text{assay}} = 5.0\text{--}8.0\text{ bp}$): $A_{\text{DW}}(\sigma_{\text{assay}}) \le 0.0095$, $A_{\text{DW,diff}} \le 4.9\times 10^{-5}$ (extinct).

**Mandatory Catch & Control — Why `142–152 bp` PE-MNase Does NOT Automatically Cancel MNase End-Cut Sequence Bias (`σ_bias`):**  
If naked DNA carries a `10.3 bp` WW-SS wave $\cos(2\pi x / 10.3)$ and MNase cuts preferentially at A/T (`WW`) steps with log-rate bias $c_{\text{bias}}$, then a fragment of length $L$ centered at midpoint $x$ has ends at $x - L/2$ and $x + L/2$, producing exact log-probability midpoint modulation:
$$c_{\text{bias}}\left[\cos\!\left(\frac{2\pi(x - L/2)}{10.3}\right) + \cos\!\left(\frac{2\pi(x + L/2)}{10.3}\right)\right] \;=\; \underbrace{2\cos\!\left(\frac{\pi L}{10.3}\right)}_{\text{Exact end-bias coupling gain}} c_{\text{bias}} \cos\!\left(\frac{2\pi x}{10.3}\right).$$
Evaluating $2\cos(\pi L / 10.3)$ across the `142–152 bp` core window proves **constructive, non-cancelling bias**:
- $L = 142\text{ bp}$ (`+1.566`), $L = 144\text{ bp}$ (`+1.996` — nearly maximal!), $L = 145\text{ bp}$ (`+1.941`), $L = 146\text{ bp}$ (`+1.706`), **$L = 147\text{ bp}$ (`+1.314`)**, $L = 148\text{ bp}$ (`+0.800`), $L = 149\text{ bp}$ (`+0.213`), $L = 150\text{ bp}$ (`-0.394`), $L = 152\text{ bp}$ (`-1.446`).
- **Window average over `142–152 bp` = `+0.7818` (`+1.1949` over `145–149 bp`)!** Thus MNase AT-cut preference injects a **strong positive `10.3 bp` midpoint oscillation even on naked DNA** unless explicitly controlled. That is precisely why La et al. (2026) ran naked yeast gDNA MNase controls (`PMC13802631` Fig. S2A–F) showing zero WW-quintile trend and negligible DERP correlation on naked DNA.

**Binding Stage-1A Resolution Policy (Updating Agent F Table 5.1 & Agent H `map_adapter.py`):**
1. **Replace Agent H's `120–170 bp` default with a dual-stratum extractor:** Emit BOTH `core_142_152` (for Regime 4A) and `mono_120_170` (for Regime 4B), noting the `~5×` depth requirement (`19%` retention $\implies$ require $M_{\text{core}} \ge 50$ reads in $W$ on `142–152 bp`).
2. **Add `Tier 1B (Core-Filtered PE-MNase)` to Agent F Table 5.1:** Fresh PE-MNase sister pairs (e.g., *Chlamydomonas* in vivo vs in vitro, *Tetrahymena* MAC vs in vitro + naked gDNA `GSE64061`, *Neurospora*/yeast Rapid PE-MNase `GSE141676`, *Triticum* subgenomes, or mammalian PE-MNase/Benzonase) **CAN test Regime 4A (`Δφ mod 10.3 bp`)** IF AND ONLY IF they (i) pass Stage 1A empirical $\hat{A}_{\text{DW,diff}} \ge 0.10$ on `142–152 bp` fragments, AND (ii) pass a **naked-DNA MNase bias control** (or matched *in vitro* vs *in vivo* contrast / chemical calibration) showing that end-cut bias explains `< 15%` of the observed rotational contrast.

### 1.3 Part (b): How `pos_lab`'s Localized STFT `KM-Whittle` Envelope `q_incoh(x)` Breaks `10.3 bp` Periodicity for Regime 4B

Agent G's critique (*"a pure `10.3 bp` sinusoid is invariant modulo `10.3 bp` and cannot pick turn $k$ vs $k\pm 1$"*) applies strictly to a **constant-amplitude stationary sinusoid** (or pure circular phase $\arg z(x)$). In `investigations/tree_of_life/pos_lab/`, however, every candidate dyad offset $x \in [+20, +160]\text{ bp}$ emits **TWO orthogonal rotational channels** (`masking_gls.py:553–650`, `incoh_power.py:113–215`):
1. **Local Coherent Complex Projection (`Re/Im z_10.3(x)`):** Evaluated inside a `stft_half_w = 40.0 bp` Hann window (`81 bp` support) with `[1, u, u^2]` polynomial trends projected out exactly by `PrefixSumMultiHoleGLS`. Its local phase $\arg(z_{\text{loc}}(x))$ tracks the exact groove register modulo `10.3 bp` (**Regime 4A**).
2. **Localized `KM-Whittle` `10.3 bp` Incoherent Excess-Power Envelope (`q_incoh(x) = km_linear`):** Computes $q_{\text{incoh}}(x) = \frac{V_0(x)}{V_{0,\text{ref}}}\bigl[P_{\text{norm}}(x; f_0) - \sum_{m=1}^{8} \alpha_m(x)\,P_{\text{norm}}(x; f_{\text{sb},m})\bigr]$ using `KM8_SIDEBANDS = (0.040, 0.051, 0.062, 0.074, 0.122, 0.140, 0.162, 0.185) bp⁻¹`, whose curvature-cancelling weights $\alpha_{\text{km}}$ annihilate white noise, complex MA(1), $1/f$, and $1/f^2$ PSD backgrounds!

When a real `+1` nucleosome footprint carries localized `10.3 bp` rotational modulation $s(t) = A(t)\cos(2\pi(t - x_0)/10.3)$ (envelope $\sigma_{\text{env}} \approx 55\text{ bp}$ matching a `147 bp` core), convolving $|A(t)|^2$ with the `±40 bp` Hann kernel yields a **unimodal spatial power envelope $q_{\text{incoh}}(x)$ that peaks uniquely on the true helical turn $k$ ($x \approx x_0$) and decays across turns $k \pm 1, k \pm 2, k \pm 3$**, while remaining **strictly orthogonal to smooth GC/AT/CAPs waves (`B1–B3`)**!

**Table 1.2 — Exact `pos_lab` STFT Verification (`stft_profile_multi_hole` + `compute_km_incoh_contrast`, `half_w = 40 bp` Hann, `KM8`):**  
*(Signal 0: localized `10.3 bp` wave $0.35 \exp(-(t-70)^2/(2\cdot 55^2))\cos(2\pi(t-70)/10.3)$ superimposed on a massive smooth `180 bp` GC/AT wave $0.80\cos(2\pi(t-40)/180) + 0.30(t/250)$; Signal 1: smooth `180 bp` GC/AT wave ONLY.)*

| Candidate Offset $x$ (bp) | Helical Turn $(x - 70)/10.3$ | Signal 0: `q_incoh(x)` (`KM8`) | Signal 0: Local Phase $\arg(z_{\text{loc}})$ | Signal 1 (Smooth `180 bp` Wave ONLY): `q_incoh(x)` |
|---:|---:|---:|---:|---:|
| `+39 bp` | `-3.01` | `+1.145384` | `-3.5°` *(same phase as turn 0!)* | `+0.000001` |
| `+49 bp` | `-2.04` | `+1.345306` | `-14.0°` | `+0.000000` |
| `+60 bp` | `-0.97` | `+1.494282` | `+10.5°` | `-0.000002` |
| **`+70 bp` (true dyad)** | **`0.00`** | **`+1.541513`** *(peak `+1.5424` at `+69`)* | **`0.0°`** | **`-0.000004`** |
| `+80 bp` | `+0.97` | `+1.495097` | `-10.5°` | `-0.000006` |
| `+91 bp` | `+2.04` | `+1.344600` | `+13.9°` | `-0.000006` |
| `+101 bp` | `+3.01` | `+1.145409` | `+3.4°` | `-0.000004` |
| `+120 bp` | `+4.85` | `+0.712467` | `-52.4°` | `+0.000000` |

**Reconciled Dual-Mechanism Architecture:**
- **Regime 4A (`Δφ mod 10.3 bp`, Sub-Turn Register):** Driven by **`Re/Im z_10.3(x)`**; requires `Tier 1A` (Chemical/Benzonase) or `Tier 1B` (Core-filtered `142–152 bp` PE-MNase + naked-DNA bias check).
- **Regime 4B (`Δk · 10.3 bp`, Coarse Turn Selection):** Driven by **`q_incoh(x)`** (localized `10.3 bp` excess-power envelope, strictly zero on smooth `B1–B3` / Mondo CAPs waves, `max |q_incoh| <= 6e-6`!); admissible on **`Tier 1A`, `Tier 1B`, and `Tier 2` (pooled `120–170 bp` PE-MNase)**!

---

## 2. [BLOCKING CATCH] Algebraic & Numerical Audit of Agent E's `Frame-H` + Agent F's Estimators Under `Placebo-1`

### 2.1 Setup of `Placebo-1` (Zero Sequence Evolution, Zero Nucleosome Shift, Moving TSS)
In Agent E §3.2 System (a)(2)–(5), for an orthologous pair with TSS alignment columns $c_{\text{TSS},A}$ and $c_{\text{TSS},B} = c_{\text{TSS},A} + \delta$:
- Common homologous window $W^{\text{hom}}_\ell = [+20, +160]\text{ bp}$ relative to midpoint $\bar{c}_{\text{TSS}} = \operatorname{round}(\frac{1}{2}(c_{\text{TSS},A} + c_{\text{TSS},B}))$.
- Symmetric union core mask: $[-35, +10]\text{ bp}$ around **both** $c_{\text{TSS},A}$ and $c_{\text{TSS},B}$.
- Under **`Placebo-1`**, $S_A \equiv S_B$ and $y_A(u) \equiv y_B(u)$ (centered at fixed homologous dyad $u^*$), while $c_{\text{TSS},B} = c_{\text{TSS},A} + \delta \neq c_{\text{TSS},A}$. Because the window and union mask are symmetric, the masked rotational feature fields are **identically equal**: $\tilde{r}_{i,A}(u) \equiv \tilde{r}_{i,B}(u) \equiv \tilde{r}(u)$ on $W^{\text{hom}}_\ell$. **Crucially, however, the nuisance baselines differ ($p_{0,i,A}(u) \neq p_{0,i,B}(u)$)** because $p_{0,i,A}$ is centered on $c_{\text{TSS},A}$ while $p_{0,i,B}$ is centered on $c_{\text{TSS},B}$!

### 2.2 Exact Algebraic Proof: Estimator (a) Passes (`≡ 0`), While Agent F's Estimator (b) Catastrophically Fails!
1. **Agent F Estimator (a) ($\Delta g_{i,AB}^{\text{evo}}$) — PASSES EXACTLY:**
   $$p_{1,i,A\leftarrow B}(u) \propto K_A * \bigl(p_{0,i,A}^{\text{lat}}(u)\exp\{\beta^\top \tilde{r}_{i,B}(u)\}\bigr) \equiv K_A * \bigl(p_{0,i,A}^{\text{lat}}(u)\exp\{\beta^\top \tilde{r}_{i,A}(u)\}\bigr) = p_{1,i,A}(u),$$
   and symmetrically $p_{1,i,B\leftarrow A}(u) \equiv p_{1,i,B}(u)$. Thus $\log[p_{1,i,A}/p_{1,i,A\leftarrow B}] \equiv 0$ and $\Delta g_{i,AB}^{\text{evo}} \equiv 0$ **identically** regardless of $p_{0,A} \neq p_{0,B}$!
2. **Agent F Estimator (b) ($\Delta\hat{\mu}_{i,AB}^{\text{rot}}$ vs $\Delta e_{i,AB}^{\text{obs}}$) — [BLOCKING MATHEMATICAL FAILURE]:**  
   Agent F §2.1 defines the co-primary positional interpretability estimator as:
   $$\hat{\delta}_{i,s}^{\text{rot}} = \hat{\mu}_{1,i,s} - \hat{\mu}_{0,i,s}, \qquad \Delta\hat{\mu}_{i,AB}^{\text{rot}} = \hat{\delta}_{i,A}^{\text{rot}} - \hat{\delta}_{i,B}^{\text{rot}} = (\hat{\mu}_{1,i,A} - \hat{\mu}_{1,i,B}) - (\hat{\mu}_{0,i,A} - \hat{\mu}_{0,i,B}),$$
   regressed against the baseline-residualized physical displacement:
   $$\Delta e_{i,AB}^{\text{obs}} = (\bar{y}_{i,A} - \bar{y}_{i,B}) - (\hat{\mu}_{0,i,A} - \hat{\mu}_{0,i,B}).$$
   Under **`Placebo-1`** ($\bar{y}_A \equiv \bar{y}_B$, $\tilde{r}_A \equiv \tilde{r}_B \equiv \tilde{r}$, $\hat{\mu}_{0,B} - \hat{\mu}_{0,A} \approx +\delta$):
   - **Response side:** $\Delta e_{i,AB}^{\text{obs}} = 0 - (\hat{\mu}_{0,A} - \hat{\mu}_{0,B}) = +(\hat{\mu}_{0,B} - \hat{\mu}_{0,A}) \approx +\delta \neq 0$.
   - **Predictor side (even when $\tilde{r}_A \equiv \tilde{r}_B$!):** Because the *same* localized sequence potential $\tilde{r}(u)$ (peaking at $u^*$, or **even peaking at an arbitrary random location $u_{\text{rand}}$ completely unrelated to $y$!**) shrinks both $\hat{\mu}_{1,A}$ and $\hat{\mu}_{1,B}$ toward its own mode with precision fraction $\kappa \in (0, 1)$, we have $\hat{\mu}_{1,B} - \hat{\mu}_{1,A} = (1 - \kappa)(\hat{\mu}_{0,B} - \hat{\mu}_{0,A})$, hence:
     $$\Delta\hat{\mu}_{i,AB}^{\text{rot}} = (\hat{\mu}_{1,A} - \hat{\mu}_{1,B}) - (\hat{\mu}_{0,A} - \hat{\mu}_{0,B}) \;=\; +\kappa\bigl(\hat{\mu}_{0,B} - \hat{\mu}_{0,A}\bigr) \;\approx\; +\kappa\,\delta \neq 0!$$
   - **Catastrophic consequence:** Both predictor $\Delta\hat{\mu}_{i,AB}^{\text{rot}}$ and response $\Delta e_{i,AB}^{\text{obs}}$ share the **exact same baseline-difference term $+(\hat{\mu}_{0,B} - \hat{\mu}_{0,A})$ with the exact same positive sign**, yielding spurious slope $\hat{\gamma} \approx 1/\kappa > 1$ and correlation $r \to +1$ under **ZERO sequence evolution and ZERO nucleosome movement** — and **even when $\tilde{r}(u)$ is pure random noise unrelated to the physical nucleosome!**
3. **Related Leak in Agent E §3.2 (`H2: shifted-TSS` `M_rot` vs `M_track`):** Comparing `M_rot` directly against `M_track` on the shifted arm ($g_B = \sum y \log[p_{1,B}/p_{0,B}]$) leaks **`+0.1010 nats`** above $g_A$ under `Placebo-1` because `M_track` falsely shifts $p_{0,B}$ by $+\delta$ while `M_rot` pulls back toward the unmoved dyad at $u^*$.

**Table 2.1 — Python Verification of `Placebo-1` ($N = 2,000$ synthetic loci, $S_A \equiv S_B$, $y_A \equiv y_B$, $\delta \sim \mathcal{N}(0, 15^2)$, $\sigma_0 = 20\text{ bp}$, $\sigma_r = 12\text{ bp}$):**

| Estimator / Contrast Evaluated on `Placebo-1` | Predictor SD (bp) | Response SD (bp) | Pearson $r$ | Slope $\hat{\gamma}$ | $t$-Statistic | `Placebo-1` Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Agent F Estimator (a) $\Delta g_{i,AB}^{\text{evo}}$** | — | — | — | `mean = 0.000e+00` | `max_abs = 0.000e+00` | **EXACT ZERO (PASS)** |
| **Agent F Estimator (b) — Localized `q_incoh + cos` $r(u)$** | `5.312` | `14.204` | **`+0.9110`** | **`+2.4354`** | **`+98.7`** | **CATASTROPHIC FAIL** |
| **Agent F Estimator (b) — Gaussian $r(u)$ ($1/\kappa = 1.360$)** | `10.323` | `14.204` | **`+1.0000`** | **`+1.3760`** | **`+15,369.5`** | **CATASTROPHIC FAIL** |
| **Agent F Estimator (b) — PURE RANDOM $r(u) \perp y$!!** | `3.680` | `14.204` | **`+0.2346`** | **`+0.9053`** | **`+10.8`** | **CATASTROPHIC FAIL** |
| **Agent F Estimator (b) — Pure `10.3 bp` cos only** | `0.045` | `14.204` | `+0.0362` | `+11.4622` | `+1.6` | Weak (tiny $\kappa$) |
| *Inside `H1: stable-TSS` ($|\delta| \le 3\text{ bp}, n=335$) — Localized $r(u)$* | `0.747` | `1.672` | **`+0.9710`** | **`+2.1725`** | **`+74.1`** | **FAILS EVEN IN `H1`!** |
| *Inside `H1: stable-TSS` ($|\delta| \le 3\text{ bp}, n=335$) — Random $r(u)$* | `0.475` | `1.672` | **`+0.2167`** | **`+0.7642`** | **`+4.1`** | **FAILS EVEN IN `H1`!** |
| **Agent E `H2` `M_rot` vs `M_track` ($g_B - g_A$)** | — | — | — | **`+0.1010 nats`** | — | **LEAKS ON `Placebo-1`** |
| **FIXED Estimator (b') — Swapped-Seq $\Delta\hat{\mu}_{i,AB}^{\text{swap-rot}}$** | `0.000` | `0.000` | — | `mean = 0.000e+00` | `max_abs = 0.000e+00` | **EXACT ZERO (PASS)** |

### 2.3 Exact Mathematical Fix — Estimator (b') & `H2` Window-Clipping Patch
1. **Replace Agent F Estimator (b) with Swapped-Sequence Expectation Contrast Estimator (b'):**  
   Compute the expectation tilt strictly by comparing each species' own rotational forecast against its **sister-swapped forecast under the SAME baseline $p_{0,i,s}$**:
   $$\hat{\delta}_{i,A\leftarrow B}^{\text{swap}} \equiv \hat{\mu}_{1,i,A} - \hat{\mu}_{1,i,A\leftarrow B}, \qquad \hat{\delta}_{i,B\leftarrow A}^{\text{swap}} \equiv \hat{\mu}_{1,i,B} - \hat{\mu}_{1,i,B\leftarrow A},$$
   $$\Delta\hat{\mu}_{i,AB}^{\text{swap-rot}} \equiv \frac{1}{2}\Bigl(\hat{\delta}_{i,A\leftarrow B}^{\text{swap}} - \hat{\delta}_{i,B\leftarrow A}^{\text{swap}}\Bigr),$$
   paired against the **swapped-sequence residual displacement** (symmetric pair covariance $\frac{1}{2}[\hat{\delta}_{i,A\leftarrow B}^{\text{swap}}(\bar{y}_{i,A} - \hat{\mu}_{1,i,A\leftarrow B}) + \hat{\delta}_{i,B\leftarrow A}^{\text{swap}}(\bar{y}_{i,B} - \hat{\mu}_{1,i,B\leftarrow A})]$, or $\Delta\hat{\mu}_{i,AB}^{\text{swap-rot}}$ vs raw homologous shift $\bar{y}_{i,A} - \bar{y}_{i,B}$). Whenever $\tilde{r}_{i,A} \equiv \tilde{r}_{i,B}$, $\hat{\delta}_{i,A\leftarrow B}^{\text{swap}} \equiv \hat{\delta}_{i,B\leftarrow A}^{\text{swap}} \equiv 0$ **identically**, restoring exact `Placebo-1` zero-invariance for arbitrary $p_{0,A} \neq p_{0,B}$!
2. **Patch Agent E's `H2: shifted-TSS` Union-Mask Clipping Trap:**  
   Under Agent E §3.2 System (a)(2)–(3), setting $W^{\text{hom}}_\ell = [+20, +160]$ relative to $\bar{c}_{\text{TSS}} = \frac{1}{2}(c_A + c_B)$ while union-masking `[-35, +10]` around both $c_A$ and $c_B$ invades $W^{\text{hom}}_\ell$ once $|\delta| > 20\text{ bp}$:
   - $|\delta| \in [0, 10]\text{ bp}$: **`0/141` (`0.0%`)** masked; $|\delta| = 20\text{ bp}$: `1/141` (`0.7%`); $|\delta| = 30\text{ bp}$: `6/141` (`4.3%`); $|\delta| = 40\text{ bp}$: `11/141` (`7.8%`); $|\delta| = 60\text{ bp}$: `21/141` (`14.9%`); **$|\delta| = 80\text{ bp}$ (`H2` ceiling): `31/141` (`22.0%`) masked (`[+20, +50]`)**, plus severe asymmetric hole clipping of the `±40 bp` STFT Hann window across `[+51, +90]`!
   - **Binding Fix:** Either (i) cap `H2` at $|\delta| \le 30\text{ bp}$ on fixed midpoint $W^{\text{hom}}_\ell$, OR (ii) define $W^{\text{hom}}_\ell = [\max(c_A, c_B) + 20,\, \min(c_A, c_B) + 160]$ (requiring window width $\ge 80\text{ bp}$, i.e., $|\delta| \le 60\text{ bp}$), keeping $W^{\text{hom}}_\ell$ strictly downstream of both core-promoter masks! And in `H2`, evaluate ONLY the cross-species swap contrasts (Estimators (a) and (b')), never bare `M_rot` vs `M_track`.

---

## 3. Code, Git, Lock & Probe-JSON Governance Audit

Executed strictly read-only via `git status`, `git log`, AST inspection, and live SHA256 recomputation (`OMP_NUM_THREADS=1 python3 -O`):

1. **Protected Directory Immutability (`PASS`):**  
   `git status --short -- investigations/tree_of_life/pos_lab/ splits/ rust/ weft_phase/` returned **zero modifications** (`0` modified, `0` deleted, `0` untracked files inside protected trees).
2. **`investigations/tree_of_life/t_tss/stage0_provenance_probe.py` Hygiene (`PASS`):**
   - **LOC:** `601` (`<= 650` limit, **PASS**).
   - **AST `assert` count:** **`0`** (`python3 -O` safe, **PASS**).
   - **File-read AST calls:** Strictly 5 read calls across the entire module (`L97` `sha256_file` on lock/split/pos_lab files, `L127` `CORDUROY_DEV_LOCK.json`, `L129` `TOL_STAGE0_LOCK.json`, `L145` `pos_lab/*.py`, `L543` `__file__`). Zero opens of any `VAL_DEV`/`VAULT_FINAL` or biological payload file; cache inspection uses `os.scandir`/`lstat` exclusively; zero hardcoded biological outcome literals.
   - **Script self-SHA256:** Live `f19b08f3800339a0321ed85b8b9b16cafa6aaae31b62182770960076a12097bc` matches `results/t_tss_stage0_provenance_probe.json` byte-for-byte.
3. **Lock, Split & Binary SHA256 Verification (`8/8 PASS`):**  
   All 8 tracked lock/split/binary files (`TOL_STAGE0_LOCK.json`, `CORDUROY_DEV_LOCK.json`, `AUDIT3_LOCK.json`, `EXP_A_ORDER4_EXECUTION_LOCK.json`, `human/mouse/yeast_chrom_splits.tsv`, `_core...so`) match their recorded SHA256s in `results/t_tss_stage0_provenance_probe.json` with **`0` mismatches**.
4. **[NON-BLOCKING GOVERNANCE CATCH] Stale `pos_lab` Snapshot in `results/t_tss_stage0_provenance_probe.json`:**  
   - `6/7` `pos_lab/*.py` files match live disk identically, **but `calibrate_physical_dyads.py` mismatches**:
     - Probe JSON (`2026-12-30T10:59:04Z`): `loc = 970`, SHA256 `c07066c2d02d40735d66e5bd3cad5dceecda2f726fe21c9959b7e0f08d6902c9`.
     - Live committed `HEAD a987337` (`2026-12-30T11:16:07Z`): refactored to **`loc = 655`**, SHA256 `8b3f248481f543119424b09f475919caf21d91f6c6d88a7160be4d2fced93659`.
   - **Root cause:** Benign commit race (the concurrent `pos_lab` commit landed 17 min after Agent H ran the probe, and happily refactored `calibrate_physical_dyads.py` from `970` LOC down to `655` LOC — well below the `700`-LOC target!).
   - **Action:** Re-run `stage0_provenance_probe.py` once before Stage-0 freeze so the committed JSON receipt matches `HEAD a987337`.

---

## 4. Programmatic Raw-TSV Schema, Duplicate Collision & Exposure Contradiction Audit

All 8 files in `docs/pos_lab/stage0_campaign/raw_inventories/agent_{a,b,c,d}_{species,pairs}.tsv` were audited programmatically:

### 4.1 Structural Schema Verification (`100% PASS`)
- **Species TSVs (`4` files, `185` data rows):** `agent_a` (`20`), `agent_b` (`32`), `agent_c` (`30`), `agent_d` (`103`). All 4 share the **exact identical `24`-column header**, **`0` bad-width rows**, **`0` duplicate `record_id`s**, and **`0` invalid `evidence_state` tags** (`VERIFIED`: 83, `PARTIALLY_VERIFIED`: 38, `INCOMPATIBLE`: 26, `UNVERIFIED_LEAD`: 22, `BLOCKED_BY_PRIOR_EXPOSURE`: 16).
- **Pairs TSVs (`4` files, `51` data rows):** `agent_a` (`12`), `agent_b` (`12`), `agent_c` (`12`), `agent_d` (`15`). All 4 share the **exact identical `17`-column header**, **`0` bad-width rows**, **`0` duplicate `pair_id`s**, and **`0` invalid `evidence_state` tags** (`VERIFIED`: 26, `PARTIALLY_VERIFIED`: 13, `INCOMPATIBLE`: 7, `BLOCKED_BY_PRIOR_EXPOSURE`: 4, `UNVERIFIED_LEAD`: 1).

### 4.2 Duplicate Species (`50`), NCBI TaxID Collisions (`9`) & Cross-Agent Pair Overlaps (`6`)
1. **Species Deduplication (`185` rows $\to$ `124` unique normalized species):** **`50` species appear `>1×`** (`49` cross-agent collisions — primarily Agent D's 103-row broad survey overlapping domain specialists A, B, and C — plus `9` within-agent multi-record entries such as *Zea mays* with 4 records in Agent C and *Homo sapiens* with 3 in Agent B).
2. **9 NCBI TaxID Collisions on Identical Species:**  
   - **8 strain-vs-species TaxID inconsistencies** (must normalize to canonical species-level TaxID before manifest lock): *S. cerevisiae* (`A:559292` vs `D:4932`), *C. albicans* (`A:237561` vs `D:5476`), *D. hansenii* (`A:284592` vs `D:4959`), *S. japonicus* (`A:402676` vs `D:4897`), *S. octosporus* (`A:483514` vs `D:4899`), *Y. lipolytica* (`A:284591` vs `D:4952`), *M. pusilla* (`C:564608` vs `D:38833`), *Z. mays* (`C10–12/D:4577` vs `C13:381124` subsp. *mays*).
   - **1 genuine wrong-species TaxID bug:** ***Gossypium arboreum*** is tagged **`29730`** (*G. raimondii* / D5 cotton!) in `C:C25_garb_cotton_leaf` versus **`29729`** (*G. arboreum* / A2 cotton) in `D:D_ARC_020`! Must correct `C25` to `29729` during consolidation.
3. **6 Cross-Agent Pair Overlaps (3 with Contradictory Verdicts):**
   - **`[CONFLICT]` *Drosophila* 5-species RAMPAGE:** `B:PAIR_MET_08` = **`INCOMPATIBLE`** (lacks matched developmental physical maps across the 4 sisters) vs `D:P07_DROSOPHILA_5SP_RAMPAGE` = **`VERIFIED`** (map-free TSS-only scope!).
   - **`[CONFLICT]` *Triticum aestivum* vs *T. urartu* & *Zea mays* vs *Sorghum bicolor*:** `C:P_C02_wheat_vs_urartu` (`PARTIALLY_VERIFIED`) and `C:P_C03_maize_b73_vs_sorghum` (`PARTIALLY_VERIFIED`) vs `D:P14_POACEAE_MONOCOT_SISTERS` (`VERIFIED`), plus `C:P_C10_poaceae_mapfree_panel` (`VERIFIED`).
   - **Exact duplicate pairs (consistent `VERIFIED`, must deduplicate):** `A:PAIR_YEA_05_LWAL_LKLU` $\leftrightarrow$ `D:P04_LACHANCEA_SISTER_PHYSICAL`; `A:PAIR_YEA_06_SPOM_SJAP` $\leftrightarrow$ `D:P08_SCHIZOSACCHAROMYCES_SISTER`.

### 4.3 Hard Exposure / Split Contradictions (`7`) & Systematic `evidence_state` Inflation (`28`)

**Table 4.1 — Binding Resolution of All 7 Substantive Cross-Agent Exposure & Split Contradictions:**

| Species / Lineage | Conflicting Agent Tags | Authoritative Agent H Ledger & Binding Resolution |
|---|---|---|
| ***Saccharomyces* sisters** (`spar`, `smik`, `suva`, `skud`) | Agent A: **`FRESH_75_25_ELIGIBLE`** (`VERIFIED`) vs Agent D: `PARTIAL_EXPOSURE_AUDIT_REQUIRED` (`VERIFIED`) | **`PARTIAL_DEV_LOCKED` (Agent H):** Must inherit `splits/yeast_chrom_splits.tsv` `DEV` syntenic mask whenever paired with *S. cerevisiae*; never map `sacCer3` `VAL_DEV`/`VAULT_FINAL` orthologs into `DEV`! |
| ***Zea mays*** (`B73`, `W22`, `A632/NC350/Til11`) | Agent C `C10/C11/C13`: **`0% virgin`** (`VERIFIED`/`PARTIALLY_VERIFIED`) vs `C12` (`W22`): `BLOCKED_BY_PRIOR_EXPOSURE` vs Agent D `D_ARC_015`: `EXP_A_33_33_33_LOCKED` (`VERIFIED`) | **`PARTIAL_DEV_LOCKED` (`chr1,4,7,10` `DEV` ONLY):** `B73` and `W22` are cultivars of the same species (`>98%` synteny); treating `B73` as `0% virgin` would leak `W22`'s sealed `VAL_DEV`/`VAULT_FINAL` chromosomes (`chr2,3,5,6,8,9`). Lock all *Z. mays* builds to `DEV=chr1,4,7,10` unless O.J.R. grants a written build-independence ruling. |
| ***Arabidopsis thaliana*** | Agent C `C22`: `BLOCKED_BY_PRIOR_EXPOSURE` (`EXPOSED_CALIBRATION_ONLY`); `C23`: `PARTIALLY_VERIFIED` vs Agent D `D_ARC_010`: `VERIFIED` (`PARTIAL_EXPOSURE_AUDIT_REQUIRED`) | **`EXPOSED_CALIBRATION_ONLY` (Agent H):** `TAIR10` was exposed whole-genome in archived Origin Pillar 2; keep strictly calibration/sensitivity-only. |
| ***Homo sapiens* & *Mus musculus*** | Agent B `MET_MAM_01/02/11`: **`VERIFIED`** (while noting `EXPOSED_CALIBRATION_ONLY` / `PARTIAL_DEV_LOCKED` in status text) vs Agent D `D_VER_015/016`: **`BLOCKED_BY_PRIOR_EXPOSURE`** | **`EXPOSED_CALIBRATION_ONLY` (`DEV` autosomes only):** Schema ambiguity — Agent B used `evidence_state` for metadata verification whereas Agent D used it for discovery-eligibility blocking. Separate `metadata_verification_state` from `exposure_governance_state` in consolidated Stage-1 TSVs! |
| ***Drosophila simulans* & *D. erecta*** | Agent B `MET_DRO_03/04`: `PARTIAL_EXPOSURE_ORIGIN_P1_BLINDED_ONLY` (`PARTIALLY_VERIFIED`) vs Agent D `D_ART_002/003`: `FRESH_75_25_ELIGIBLE_WITH_ORIGIN_PROVENANCE_NOTE` (`VERIFIED`) | **`FRESH_75_25_ELIGIBLE` (Agent H):** Zero tip outcomes were read in archived Origin P1 (`tip_outcomes_read = false`); eligible for fresh `75/25` provided `dm6` stays strictly `EXPOSED_CALIBRATION_ONLY`. |
| **Systematic `evidence_state` Inflation (`28` species disagreements)** | On **20+ overlapping species**, Agent D assigned **`VERIFIED`** where domain specialists A/B/C assigned `PARTIALLY_VERIFIED` — and on **5 species** (*D. hansenii*, *N. glabratus*, *M. pusilla*, *O. lucimarinus*, *S. purpuratus*), A/B/C tagged **`INCOMPATIBLE`** (missing TSS or incompatible map) while Agent D tagged **`PARTIALLY_VERIFIED`**! | **Root cause:** Agent D graded **map-free TSS-only** eligibility (`Objective 3`), whereas A/B/C graded **joint TSS + physical-map** compatibility (`Objectives 1/2/4`). Consolidation MUST split into **`tss_evidence_state`**, **`physical_map_evidence_state`**, and **`exposure_status`** columns so map-free `VERIFIED` rows never silently overwrite physical-map `INCOMPATIBLE` verdicts! |

---

## 5. Actionable Consolidation Checklist for Wave 3 Synthesis

1. **Adopt the Three-Tier Resolution Ladder for Objective 4:** `Tier 1A` (Chemical / Benzonase — calibration or fresh if acquired) $\to$ `Tier 1B` (Core-filtered `142–152 bp` PE-MNase + mandatory naked-DNA/in-vitro end-bias control — unlocks fresh Regime 4A `Δφ mod 10.3 bp` via `Re/Im z_10.3(x)`) $\to$ `Tier 2` (Pooled `120–170 bp` PE-MNase — Regime 4B coarse turn selection via `pos_lab` `q_incoh(x)` orthogonal to `B1–B3` smooth waves).
2. **Patch Objective 4 Math Spec Before Coding:** Replace Agent F's broken Estimator (b) with **Swapped-Sequence Estimator (b')** ($\Delta\hat{\mu}_{i,AB}^{\text{swap-rot}} \equiv 0$ on `Placebo-1`), enforce swap-only scoring in `H2`, and cap `H2` $|\delta| \le 30\text{ bp}$ (or shrink $W^{\text{hom}}_\ell$ to $[\max(c_A, c_B)+20, \min(c_A, c_B)+160]$).
3. **Refresh `results/t_tss_stage0_provenance_probe.json`:** One read-only re-run of `stage0_provenance_probe.py` to pin `pos_lab/calibrate_physical_dyads.py` at committed `HEAD a987337` (`655` LOC, `8b3f2484...`).
4. **Normalize & Deduplicate Master Stage-0 Inventories:** Collapse `185 → 124` species and deduplicate `51` pairs under Agent H's exposure ledger, fix `G. arboreum` TaxID `29730 → 29729`, normalize strain TaxIDs to species TaxIDs, and split `evidence_state` into `tss_evidence_state`, `physical_map_evidence_state`, and `exposure_governance_state`.
