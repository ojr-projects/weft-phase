# Designer's Guide — Tractable Capabilities, Physical Limits & Quantitative Power Envelopes (`Increments 1–3`)

[Method (`01`)](01_METHOD.md) · [Directions (`02`)](02_RESEARCH_DIRECTIONS.md) · [Exon Pilot (`03`)](03_SYNONYMOUS_EXON_PILOT.md) · [Execution Plan (`04`)](04_REVIEW_AND_EXECUTION_PLAN.md) · [Wave-1 Report (`05`)](05_WAVE1_BENCHMARK_REPORT.md) · [Master Queue (`UPCOMING_EXPERIMENTS.md`)](../UPCOMING_EXPERIMENTS.md)

> **Programmatic Basis:** This guide specifies the physical admissibility boundary and `80%`-power sample-size equations ($N_{\text{eff,80\%}}$, $\alpha=0.05$) for designing new biological investigations on `investigations/latent_nucleosome/` (`Increments 1–3`). Every attenuation factor, `146`-bond `DPSS(NW=1.0)` common-hole metric, lever arm $L(\Delta)$, and power cell is computed directly from [`field_projector.py`](../../investigations/latent_nucleosome/field_projector.py), [`inference_bounds.py`](../../investigations/tree_of_life/pos_lab/inference_bounds.py), [`wave1_disjoint_transport.json`](../../results/latent_nucleosome/wave1_disjoint_transport.json), and [`wave1_physical_field_benchmark.json`](../../results/latent_nucleosome/wave1_physical_field_benchmark.json).

---

## 1. The Hard Physical Boundary: Two Classic Modes Falsified Fundamentally

1. **Falsified Regime A — Sequence-Only Translational Center & Linker Calling (`Exp T-TSS`, Pass 48 `2125fe8`):**  
   Across a `147-bp` octamer footprint (`146` dinucleotide bonds, period $P=10.3\text{ bp}$, $\omega=2\pi/10.3=0.610018\text{ rad/bp}$), helical translation degeneracy creates `~5–10` near-equal rotational slots ($\pm 10.3k\text{ bp}$) exposing virtually identical inward minor grooves. Sequence envelopes shift predicted centers by `< 0.5 bp` (`SD = 0.47 bp` on frozen `4B`) versus `~16 bp` (`15.96 bp`) remodeler- and barrier-driven cellular shifts, killing sequence-predicted dyad-distance histograms ($x - \hat{d}$) and sequence-only core-versus-linker calls.

2. **Falsified Regime B — Lateral One-Sided Sequence Phase Extrapolation (`>= 60–75 bp` Gap, Wave 1B):**  
   In [`05_WAVE1_BENCHMARK_REPORT.md` §4](05_WAVE1_BENCHMARK_REPORT.md), cross-fitted out-of-block quadrature transport between disjoint `48-bp` `DPSS(NW=1.0)` tracts separated by $g=25\text{ bp}$ (center-to-center $L_{\text{cc}}=73\text{ bp}$) gave $R^2 < 10^{-4}$ across all clean/residualized `DEV` strata (`broken g=-24 bp` overlap oracle $z=+33.6\text{ to }+76.7$):
   - **`hg38 DEV` `L >= 154 bp` coding exons (`24,462` windows, `5,452` blocks):** raw `WW-SS` $R^2=-0.064\times 10^{-3}$ ($z=-0.93$); `MCMC-S3` synonymous residual $R^2=+0.033\times 10^{-3}$ ($z=-1.45$).
   - **`hg38 DEV` noncoding `>= 2 kb` (`22,444` windows, `5,799` blocks):** $R^2=-0.101\times 10^{-3}$ ($z=+0.55$; `-0.109×10⁻³`, $z=-0.43$ at `g=12 bp`, $L_{\text{cc}}=60\text{ bp}$).
   - **`sacCer3 DEV` synonymous-residual yeast CDS (`16,392` windows, `57` blocks):** $R^2=-0.114\times 10^{-3}$ ($z=+0.68$; raw yeast CDS `+0.272×10⁻³`, $z=+3.18$ reflects amino-acid $\alpha$-helix periodicity that vanishes after synonymous residualization).

   Pitch dispersion ($\sigma_P\approx 0.20\text{ bp}$) decoheres single-tract phase past $L_{\text{cc}}\approx 60\text{–}85\text{ bp}$, permanently excluding: **(i)** `Direction 3` post-indel flank phase repair; **(ii)** `EXP-2-R` (`J_syn` intron-loss coding-seam compatibility); **(iii)** blind one-sided `~75-bp` flanking `3'ss` extrapolation; and **(iv)** `[±56, ±202]` distal-flank `CTCF` scoring.

---

## 2. Universal Blur & Statistical Power Primitives (`Increments 1–3`)

Every admissible investigation operates **inside or straddling one shared `147-bp` (`[-73, +73]`) octamer**, governed by two exact laws:

1. **Combined Assay + Landmark Debye–Waller Blur ($\sigma_{\text{tot}}=\sqrt{\sigma_a^2+\sigma_L^2}\le 2.0\text{ bp}$):**  
   Independent Gaussian dyad-assay error $\sigma_a$ and landmark coordinate jitter $\sigma_L$ multiply first-harmonic amplitudes by $A_{\text{DW}}(\sigma_{\text{tot}})=\exp\bigl(-\tfrac{1}{2}\omega^2(\sigma_a^2+\sigma_L^2)\bigr)$ and multiply KL divergence / Fisher information by $A_{\text{DW}}^2(\sigma_{\text{tot}})=\exp\bigl(-\omega^2(\sigma_a^2+\sigma_L^2)\bigr)$ ($\omega^2=0.372122\text{ bp}^{-2}$):

| $\sigma_{\text{tot}}$ (bp) | Assay / Landmark Regime | $A_{\text{DW}}$ | $A_{\text{DW}}^2=e^{-\omega^2\sigma_{\text{tot}}^2}$ | $N_{\text{eff}}$ Inflation | Gate Verdict |
|---:|---|---:|---:|---:|---|
| `0.00` | Exact `0-bp` SNV / `TA` / `TTAA` / splice bond ($\sigma_L=0$) | `1.0000` | `1.000000` | `1.00×` | `PASS` |
| `0.75` | Sharp `H4S47C` / `H4S48C` chemical map | `0.9006` | `0.811137` | `1.23×` | `PASS` |
| `1.00` | Human `GSE296340` `H4S47C` ($\hat\sigma_{\text{eff}}=0.99\text{ bp}$) | `0.8302` | `0.689270` | `1.45×` | `PASS` |
| `1.10` | Yeast `GSE97290` `H3Q85C` ($\hat\sigma_{\text{eff}}=1.10\text{ bp}$) | `0.7984` | `0.637458` | `1.57×` | `PASS` |
| `1.50` | Moderate chemical / `1-bp` end-resection jitter | `0.6579` | `0.432889` | `2.31×` | `PASS` |
| **`2.00`** | **Hard rotational admissibility ceiling** | **`0.4751`** | **`0.225714`** | **`4.43×`** | **`MAX ADMISSIBLE`** |
| `3.50` | Sharp `147±5 bp` PE-MNase (`95.4×` KL loss) | `0.1024` | `0.010478` | **`95.44×`** | **`STOP_AT_CEILING`** |
| `5.00` | Standard MNase / Micro-C (`10,971×` KL loss) | `0.0095` | `0.000091` | **`10,971.42×`** | **`STOP_AT_CEILING`** |

2. **Exact Noncentrality Multipliers ($\alpha=0.05$, $80\%$ Power):**  
   `1-df` frozen $\phi_0=\pi$ (`1-sided`): $C_{1\text{df},1\text{s}}=(z_{0.95}+z_{0.80})^2=\mathbf{6.1826}$; `1-df` frozen $\phi_0=\pi$ (`2-sided`): $C_{1\text{df},2\text{s}}=\lambda_{1,0.80}=\mathbf{7.8489}$ (`1-df` TOST: $\mathbf{8.5638}$); `2-df` score/Hotelling: $C_{2\text{df}}=\lambda_{2,0.80}=\mathbf{9.6347}$ *(avoiding nested OOF $\Delta\text{LL}$ Vuong `3.07×` inflation)*; `2-df` Berger-IUT `Disk-TOST` ($z_{0.95}=1.644854$): $C_{\text{Disk-TOST}}(\boldsymbol{\theta}=\mathbf{0})=(z_{0.95}+\sqrt{\chi^2_{2,0.80}})^2=\mathbf{11.8266}$ ($\mathbf{14.5329}$ at $\|\boldsymbol{\theta}\|=0.25\delta$).

---

## 3. The Four Tractable Single-Octamer Capabilities, Limits & Power Tables

### Capability 1 — Co-Located Counterfactual Sequence Decomposition Against Physical Chemical Dyads (`Z_counterfactual` vs `mu_constraint`)

- **(a) Biological Question Template:** Holding functional constraints fixed (amino-acid string, codon counts, ESE/ESS hexamers, half-crop GC, and CpG via `MCMC-S3`), does the zero-mean counterfactual residual $Z_{\text{cf},i}=z(X_i)-\mu_{\text{constraint},i}$ align with co-located physical dyad phase (Wave-2 Arm 2A/2B-Physical on `GSE296340` `H4S47C` + `GSE296336` `PSI >= 0.95` `L >= 154 bp` exons)?
- **(b) Admissibility Limits:** Require `0-bp` co-location on $\hat\sigma_a\le 2.0\text{ bp}$ chemical maps (`H4S47C`/`H3Q85C`, `0 bp` `check_dyad_symmetry` after `GSE296340`'s `-1 bp` shift; MNase $\sigma_a\ge 3.5\text{ bp}$ is `STOP_AT_CEILING`), `12`-term `Model B` + $\mu_{\text{constraint},i}$ controls, and failing cross-AA shuffle + `+1/+2 bp` shift broken oracles. **Current-state alignment proves biophysical affinity, not evolutionary maintenance:** separating selection from nucleosome-modulated germline mutation imprinting (`Pich et al. 2018`) requires contrasting rare (`MAC = 1–2`) versus established/fixed variants.
- **(c) Power Scaling:** Let $v_{\text{tot}}:=\operatorname{Var}(Z_{\text{cf}})/\operatorname{Var}(z)$. In human CDS, unconstrained synonymous share is $v_{\text{AA}}=0.2091$ and `MCMC-S3` retains $v_{\text{cond}}=\operatorname{Var}(Z_{\text{syn}})/\operatorname{Var}(Z_{\text{syn,uncorr}})\in[0.2616,0.4514]$, giving $v_{\text{tot}}=v_{\text{AA}}v_{\text{cond}}\in[0.0547,0.0944]$ (Wave-1 empirical `0.0508`). With $m_{\text{eff}}$ co-located dyads/locus, relative coupling $\gamma=1$, and observed RMS concentration $\rho_{\text{phys}}=\sqrt{\mathbb{E}[|\Delta R_1|^2]}$, $N_{\text{eff,80\%}}=\bigl\lceil C_{\text{test}}/(2 m_{\text{eff}}\gamma^2 v_{\text{tot}}\rho_{\text{phys}}^2 A_{\text{DW,rel}}^2)\bigr\rceil\propto (v_{\text{cond}}|\Delta R_1|^2)^{-1}$:

| Counterfactual Regime ($\gamma=1.0$) | $v_{\text{tot}}$ (`v_cond`) | $\rho_{\text{phys}}$ | $m_{\text{eff}}$ | `1-df` $\phi_0=\pi$ (`1s`/`2s`) | `2-df` Score | `Disk-TOST` |
|---|---:|---:|---:|---:|---:|---:|
| `hg38` Exon `MCMC-S3` (`4`-bin) on `H4S47C` | `0.0547` (`26.2%` syn) | `0.1212` | `1.0` | **`3,848`/`4,885`** | **`5,996`** | **`7,360`** |
| `hg38` Exon `MCMC-S3` (`4`-bin) on `H4S47C` | `0.0547` (`26.2%` syn) | `0.1212` | `2.0` | **`1,924`/`2,443`** | **`2,998`** | **`3,680`** |
| `hg38` Exon `MCMC-S3` (ESE-bin) on `H4S47C` | `0.0944` (`45.1%` syn) | `0.1212` | `1.0` | **`2,230`/`2,831`** | **`3,475`** | **`4,265`** |
| `hg38` Strict Within-CDS Dyads (`MCMC-S3`) | `0.0547` (`26.2%` syn) | `0.1597` | `1.0` | **`2,216`/`2,814`** | **`3,454`** | **`4,239`** |
| General Counterfactual (`v_tot = 0.26` / `0.45`) | `0.2600` / `0.4500` | `0.1212` | `1.0` | `810`/`1,028` · `468`/`594` | `1,262` · `729` | `1,549` · `895` |
| *Inadmissible PE-MNase ($\sigma_a=3.5\text{ bp}$)* | *`0.0547` (`26.2%` syn)* | *`0.1212`* | *`1.0`* | *`255,713`/`324,632`* | *`398,495`* | *`489,152` (`STOP`)* |

---

### Capability 2 — Close-Range Multi-Candidate Competition on One Shared Octamer (`Delta = 2..30 bp`, Common-Hole `[-73, +73]`)

- **(a) Biological Question Template:** Among $M\ge 2$ candidates separated by $\Delta=|j_2-j_1|\in[2,30]\text{ bp}$ on one octamer — alternative `TA` bounds on `26–80 bp` *Paramecium* IESs (`Exp B`), tandem `NAGNAG` (`3 bp`) / local cryptic `3'ss`/`5'ss` (`3–18 bp`), or clustered `TTAA`/mutable bases (`choice_lab`) — does differential groove phase predict choice above motif strength?
- **(b) Common-Hole `DPSS` Limits (`recompute_common_hole_field`):** Masking the symmetric union of all candidate motifs leaves flanks `[-73, -m] U [+m, +73]` ($2m$ central bonds $|u|<m$ removed). Because `146`-bond `DPSS(NW=1.0)` peaks at $u=\pm 0.5\text{ bp}$ (`0.009779`, `4.06×` its `±72.5 bp` edge `0.002407`), **$m\le 15\text{–}18\text{ bp}$ retains `71.13%–65.60%` weight**, whereas $m\ge 45\text{ bp}$ starves the central octamer (`<= 23.59%` weight, `< 96` bonds; winner-only masking is the mandatory failing broken oracle):

| Hole $m$ (bp) | Unmasked Flanks | Kept Bonds (`/146`) | `DPSS` Weight | `3×3` / `5×5` `VIF` | Projector $R_{\text{hole}}^2(m)$ | Admissibility |
|---:|---|---:|---:|---:|---:|---|
| `5` | `[-73,-5] U [+5,+73]` | `136` (`93.2%`) | **`90.24%`** | `1.075×` / `1.076×` | **`0.8756`** | Optimal (`NAGNAG`, `TTAA`, SNV) |
| `10` | `[-73,-10] U [+10,+73]` | `126` (`86.3%`) | **`80.58%`** | `1.161×` / `1.161×` | **`0.7537`** | Strong (`<=12 bp` pair) |
| `12` | `[-73,-12] U [+12,+73]` | `122` (`83.6%`) | **`76.77%`** | `1.198×` / `1.201×` | **`0.7058`** | Strong (`CTCF` core, `15 bp` pair) |
| `15` | `[-73,-15] U [+15,+73]` | `116` (`79.5%`) | **`71.13%`** | `1.260×` / `1.262×` | **`0.6372`** | Target ceiling |
| `18` | `[-73,-18] U [+18,+73]` | `110` (`75.3%`) | **`65.60%`** | `1.328×` / `1.327×` | **`0.5690`** | Pass (`<=26 bp` pair) |
| `20` | `[-73,-20] U [+20,+73]` | `106` (`72.6%`) | `61.98%` | `1.375×` / `1.374×` | `0.5276` | Marginal (`1.90×` $N$) |
| `25` | `[-73,-25] U [+25,+73]` | `96` (`65.8%`) | `53.22%` | `1.511×` / `1.517×` | `0.4277` | Hard `96`-bond floor |
| `35` | `[-73,-35] U [+35,+73]` | `76` (`52.1%`) | `37.20%` | `1.880×` / `1.897×` | `0.2598` | Inadmissible (`<96` bonds) |
| `45` | `[-73,-45] U [+45,+73]` | `56` (`38.4%`) | **`23.59%`** | `2.497×` / `2.553×` | **`0.1383`** | Starved (`[±56,±202]` failure) |
| `50` | `[-73,-50] U [+50,+73]` | `46` (`31.5%`) | `17.78%` | `3.021×` / `3.011×` | `0.0936` | Starved (`10.7×` $N$) |

- **(c) Pairwise Rotational Lever Arm & Choice-Set Power:** On identical common-hole posterior $p_\theta(d\mid X_{\setminus H_m},D_i)$, $\Delta R_1^{(m)}(j_1+\Delta)-\Delta R_1^{(m)}(j_1)=(e^{i\omega s\Delta}-1)\Delta R_1^{(m)}(j_1)$ gives exact lever arm $L(\Delta)=|e^{i\omega\Delta}-1|=2|\sin(\pi\Delta/10.3)|$. For balanced binary pairs ($w_0=0.25$) at sequence-level groove odds modulation $\beta_{\text{seq}}=\log(1+\epsilon_{\text{seq}})=\kappa_{\text{phys}}\rho_{R_1}$, $\mathcal{I}_{\text{set}}=\tfrac{1}{8}L(\Delta)^2 R_{\text{hole}}^2(m)\beta_{\text{seq}}^2$ yields $N_{\text{eff,80\%}}=\lceil C_{\text{test}}/\mathcal{I}_{\text{set}}\rceil$ (at $m=12\text{ bp}$, $R_{\text{hole}}^2=0.7058$):

| $\Delta$ (bp) & Biological System | $L(\Delta)$ | $N$ vs `5 bp` | `5%` Odds (`1-df 2s`/`2-df`/`Disk-TOST`) | `10%` Odds (`1-df 2s`/`2-df`/`Disk-TOST`) | `20%` Odds (`1-df 2s`/`2-df`/`Disk-TOST`) |
|---|---:|---:|---:|---:|---:|
| `2 bp` (dinucleotide / `TA` step) | `1.1458` | `3.04×` | `28,467`/`34,944`/`42,893` | `7,460`/`9,157`/`11,241` | `2,039`/`2,503`/`3,072` |
| **`3 bp` (`NAGNAG` `3'ss`)** | **`1.5852`** | **`1.59×`** | `14,873`/`18,257`/`22,410` | **`3,898`/`4,785`/`5,873`** | **`1,066`/`1,308`/`1,605`** |
| **`5 bp` (half-turn peak)** | **`1.9979`** | **`1.00×`** | `9,363`/`11,493`/`14,107` | **`2,454`/`3,012`/`3,697`** | **`671`/`823`/`1,011`** |
| **`6 bp` (`2`-codon splice / `TA`)** | **`1.9332`** | **`1.07×`** | `10,000`/`12,275`/`15,068` | **`2,621`/`3,217`/`3,949`** | **`717`/`880`/`1,080`** |
| `9 bp` (`3`-codon shoulder) | `0.7724` | `6.69×` | `62,637`/`76,889`/`94,381` | `16,415`/`20,149`/`24,733` | `4,486`/`5,507`/`6,759` |
| **`10 bp` (full-turn blind spot!)** | **`0.1828`** | **`119.52×`** | `1,118,936`/`1,373,524`/`1,685,997` | `293,219`/`359,934`/`441,818` | `80,130`/`98,362`/`120,739` |
| **`15 bp` (`1.5`-turn peak)** | **`1.9812`** | **`1.02×`** | `9,521`/`11,687`/`14,346` | **`2,495`/`3,063`/`3,760`** | **`682`/`837`/`1,028`** |
| `18 bp` (cryptic splice site) | `1.4250` | `1.97×` | `18,405`/`22,592`/`27,732` | `4,823`/`5,921`/`7,268` | `1,318`/`1,618`/`1,986` |
| **`26 bp` (`2.5`-turn *Paramecium* IES)** | **`1.9942`** | **`1.00×`** | `9,397`/`11,536`/`14,160` | **`2,463`/`3,023`/`3,711`** | **`673`/`827`/`1,014`** |
| `30 bp` (`~2.91`-turn trough) | `0.5421` | `13.58×` | `127,142`/`156,070`/`191,575` | `33,318`/`40,899`/`50,203` | `9,105`/`11,177`/`13,720` |

---

### Capability 3 — Rotational Lock-Strength (`|Delta R_1(j)|`) Stratification & Dose–Response (`[-73, -m] U [+m, +73]`)

- **(a) Biological Question Template:** Do unmapped `0-bp` genomic events (`MNU`/`EMS`/`ENU` alkylation, `piggyBac` `TTAA`, or central-octamer `±12 bp`-masked `CTCF` 1-SNV birth `EXP-1-R`) exhibit rotational phase preference scaling monotonically across the 5 sequence-predicted $|\Delta R_1(j)|=|R_1(j)-R_{1,B}(j)|$ quintiles?
- **(b) Admissibility & Empirical Quintiles:** Wave 1 verified `~5.0×–5.3×` amplitude leverage (`~25×–28×` information leverage) across predicted $|\Delta R_1|$ quintiles: **`hg38 DEV` noncoding** `[0.0403, 0.0790, 0.1109, 0.1471, 0.2115]` (`5.24×`, `RMS = 0.1315`, `SD = 0.0586`; `coding_exon`: `0.0341 -> 0.1776`); **`sacCer3 DEV`** `[0.0314, 0.0600, 0.0830, 0.1088, 0.1566]` (`4.99×` pred, `0.0289 -> 0.1729` = `5.98×` obs, `RMS = 0.0978`, `SD = 0.0428`). Require $\sigma_L\le 2.0\text{ bp}$, `StratifiedTwinMatcher` / mutation-supply offsets, failing unmasked-motif oracle, and **positive `Q5 > Q1` / 5-quintile dose–response** to rule out flat `k`-mer biases.
- **(c) Event Power Table (`N_eff,80%`):** Under physical groove coupling $\kappa_{\text{phys}}$, per-event information is $\mathcal{I}_{\text{GW}}=\tfrac{1}{2}\kappa_{\text{phys}}^2\rho_{\text{RMS}}^2 R_{\text{hole}}^2(m)$ (multiply $N$ by `9/8 = 1.125` for `K=8` twins), 5-quintile slope information is $\mathcal{I}_{\text{slope}}=\tfrac{1}{2}\kappa_{\text{phys}}^2\operatorname{Var}(|\Delta R_1|)R_{\text{hole}}^2(m)$, and `Q5 vs Q1` contrast information is $\mathcal{I}_{Q5-Q1}=\tfrac{1}{20}\kappa_{\text{phys}}^2(|\Delta R_1|_{Q5}-|\Delta R_1|_{Q1})^2 R_{\text{hole}}^2(m)$:

| Genome & Hole $m$ | $\kappa_{\text{phys}}$ (`e^κ`) | `GW 1-df 2s` | `GW 2-df` | `Q5`-Only (`2-df`) | 5-Bin Slope (`1-df 1s`) | `Q5 vs Q1` (`1-df 1s`) | `GW Disk-TOST` |
|---|---|---:|---:|---:|---:|---:|---:|
| `hg38` ($m=5\text{ bp}$, $R_{\text{hole}}^2=0.8756$) | `0.25` (`1.28×`) | `16,583` | `20,356` | `7,875` | `65,733` | `77,152` | `24,986` |
| `hg38` ($m=5\text{ bp}$, $R_{\text{hole}}^2=0.8756$) | `0.40` (`1.49×`) | **`6,478`** | **`7,952`** | **`3,076`** | **`25,677`** | **`30,138`** | **`9,761`** |
| `hg38` ($m=12\text{ bp}$, `EXP-1-R`, $0.7058$) | `0.25` (`1.28×`) | `20,571` | `25,251` | `9,768` | `81,542` | `95,708` | `30,995` |
| `hg38` ($m=12\text{ bp}$, `EXP-1-R`, $0.7058$) | `0.40` (`1.49×`) | **`8,036`** | **`9,864`** | **`3,816`** | **`31,853`** | **`37,386`** | **`12,108`** |
| `hg38` ($m=12\text{ bp}$, `EXP-1-R`, $0.7058$) | `0.60` (`1.82×`) | **`3,572`** | **`4,384`** | **`1,696`** | **`14,157`** | **`16,616`** | **`5,382`** |
| `sacCer3` ($m=5\text{ bp}$, $0.8756$) | `0.40` (`1.49×`) | `11,714` | `14,379` | `5,609` | `48,203` | `56,282` | `17,650` |

---

### Capability 4 — Cellular Override of Intrinsic Rotational Equilibrium Across States (`Model R_pure` vs Base-Pair Chemical Maps)

- **(a) Biological Question Template:** Across biological states on $\hat\sigma_a\le 2.0\text{ bp}$ chemical maps (e.g., `GSE296340` HeLa Interphase vs Metaphase `H4S47C` stratified by `GSE296336` transcription, or yeast remodeler perturbations), where do cells attenuate or shift sequence-driven rotational coupling $\beta_R$ (extending Wave 1's `-11.8%` exon attenuation $\beta_R=4.170\to 3.679$, $\Delta\beta_R=-0.491$ at canonical $\phi_{\text{eff}}=3.136\text{ rad}$)?
- **(b) Admissibility Limits:** Fit **`Model R_pure` ($s_B+\beta_R r_d-\log I_0(\beta_R|z_d|)$)** + `B_env` ($|z_d|^2$) on **identical paired `512-bp` tiles** so occupancy changes never leak (`T6f` oracle); enforce **`>= 20` dyads/tile in EACH state**, **`>= 50–200` `100-kb` blocks**, $\hat\sigma_a\le 2.0\text{ bp}$, and per-state `check_dyad_symmetry` (`1-bp` error fakes $\Delta\phi=-0.614\text{ rad}$).
- **(c) Override `MDE_80%` ($\Delta\beta_R=\beta_R^{(2)}-\beta_R^{(1)}$):** With Wave-1 unblurred information $\mathcal{I}_0=0.0100\text{ dyad}^{-1}$, tile saturation $n_{\text{eff}}=n_{\text{tile}}/(1+n_{\text{tile}}/30)$, and $M=10$ paired tiles/block ($D_{\text{eff}}=10 B n_{\text{eff}}$), $\operatorname{SE}(\Delta\hat\beta_R)=\sqrt{2/(D_{\text{eff}}\mathcal{I}_0 e^{-\omega^2\sigma_a^2})}$ gives MDEs for `10%–25%` shifts ($\Delta\beta_R\approx 0.35\text{–}0.90$):

| Blocks $B$ (`10` tiles/blk) | Dyads/Tile $n_{\text{tile}}$ ($n_{\text{eff}}$) | $\sigma_a=1.0\text{ bp}$ (`1-df 2s`/`2-df`/`Disk-TOST`) | $\sigma_a=2.0\text{ bp}$ (`1-df 2s`/`2-df`/`Disk-TOST`) | MNase $\sigma_a=3.5\text{ bp}$ | Sensitivity vs `10%–25%` Shift (`0.35–0.90`) |
|---:|---:|---:|---:|---:|---|
| `50` (`500` tiles) | `20` (`12.00`) | `0.629`/`0.704`/`0.756` | `1.098`/`1.231`/`1.322` | `5.098` (`STOP`) | Clears `>=18%–25%` shift at $\sigma_a=1.0$ |
| `50` (`500` tiles) | `50` (`18.75`) | **`0.503`/`0.564`/`0.605`** | `0.879`/`0.985`/`1.057` | `4.078` (`STOP`) | Clears `>=15%` shift at $\sigma_a=1.0$ |
| **`100` (`1,000` tiles)** | **`50` (`18.75`)** | **`0.352`/`0.392`/`0.428`** | `0.615`/`0.685`/`0.748` | `2.855` (`STOP`) | **Clears `10%` shift (`0.35`) at $\sigma_a=1.0$** |
| **`200` (`2,000` tiles)** | **`20` (`12.00`)** | **`0.310`/`0.344`/`0.378`** | `0.541`/`0.601`/`0.661` | `2.511` (`STOP`) | **Clears `10%` shift at `20`-dyad floor** |
| **`200` (`2,000` tiles)** | **`50` (`18.75`)** | **`0.248`/`0.275`/`0.303`** | **`0.433`/`0.481`/`0.529`** | `2.009` (`STOP`) | **Clears `7%` ($\sigma_a=1.0$) & `12%` ($\sigma_a=2.0$)** |

---

## 4. Mandatory 7-Point Pre-Flight Design Gate (Pass on Paper Before Coding)

1. **Single-Octamer Geometry:** Co-located or straddling `[-73, +73]` only — **zero** sequence-only dyad/linker calling (`Regime A`) and **zero** `>= 60 bp` one-sided sequence phase extrapolation (`Regime B`).
2. **Common-Hole `DPSS` Retention:** Mask the symmetric union of all competing/landmark motifs across every option ($m\le 18\text{ bp}$ target `>= 65.6%` weight; $m\le 25\text{ bp}$ / `96` bonds hard floor).
3. **Combined Jitter Ceiling:** Verify $\sigma_{\text{tot}}=\sqrt{\sigma_a^2+\sigma_L^2}\le 2.0\text{ bp}$ ($A_{\text{DW}}^2\ge 0.2257$) + `0 bp` `check_dyad_symmetry`; route $\sigma_{\text{tot}}\ge 3.0\text{ bp}$ to `STOP_AT_CEILING`.
4. **Lever-Arm & Mobility Audit:** Avoid integer-turn choice blind spots ($\Delta\approx 10,20,21\text{ bp}$, $L(\Delta)\le 0.364$) or budget $1/L(\Delta)^2$; verify `< 2%` dead rows in outcome-blind `MCMC-S3`.
5. **Calibrated `N_eff,dev` & `Disk-TOST` Floor:** Clear $N_{\text{eff,dev}}\ge 5,000$ independent `100-kb` blocks / paralog clusters (unless pre-waived by O.J.R.) with $\ge 80\%$ `1-df`/`2-df` discovery **and** Berger-IUT `Disk-TOST` power.
6. **Rectification & Mutation-vs-Selection:** Include `12`-term `Model B`, $-\log I_0(\beta_R|z_d|)$, `B_env` ($|z_d|^2$), and `Q5 vs Q1` dose–response; separate selection from `Pich 2018` mutational imprinting via rare-vs-established polymorphism.
7. **Vault Guard, Broken Oracle & `Stipulation-S1`:** Enforce line-1 positive `DEV` contig allow-lists, prove at least one domain broken comparator fails on real nulls, and pre-declare the committed-script repository-relative `Stipulation-S1` plot for O.J.R. inspection.
