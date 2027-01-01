# Red-Team Mathematical, Spectral, Causal-Identifiability & Code-Interface Audit (`EXP-1`–`EXP-5`)

> **Author:** `redteam-math` (Hostile DSP, Codon-Frame, Causal-Identifiability & `pos_lab`/`choice_lab` Code-Interface Assassin)  
> **Scope:** Read-only mathematical & code-interface audit of Astra's Stage B proposals (`docs/pos_lab/features123_ideation/ASTRA_STAGE_B_INVESTIGATIONS.md`) against `investigations/tree_of_life/pos_lab/`, `investigations/tree_of_life/choice_lab/`, `ROADMAP.md` §2–§3, and `docs/audit/AUDIT_LOG.md` (**Pass 44 `a987337` Steers `221–236` & Pass 45 `464aece` closing `221–236` and issuing `Steers 237–240`**). Zero biological sequence/phase outcomes computed; zero `VAL_DEV`/`VAULT_FINAL` data touched; zero files outside this report modified.

---

## Executive Summary & Triage Ledger (`EXP-1`–`EXP-5`)

| Experiment | Dominant Mathematical / DSP / Causal Failure Mode | Severity | Rescuable in Math / Design? | Pass-44 / `choice_lab` Code Readiness |
|---|---|---|---|---|
| **`EXP-1`** (1-SNV CTCF birth) | Weak ancestral proto-motifs (`1–3` bit peripheral SNV $\implies$ `2–8×` $K_d$, still occupied in germline) trigger pre-birth `Pich 2018` trans-imprinting & `Katainen 2015` hypermutation; missing non-human DNM maps | **HIGH (Causal)** | **YES** — restrict to core ZF4–ZF7 invariant bases ($\Delta\text{PWM} \ge 6\text{--}8$ bits, $>20\text{--}50\times$ $K_d$ loss), add `3'`-vs-`5'` asymmetry + rare-vs-fixed contrast, supply disjoint-flank 3-mer/CpG `offsets` | **HIGH** — `choice_lab` `ChoiceDataset(offsets=...)` already supports fixed log-offsets; `BatchProjector` handles `[+56,+202]` (`146/146` steps, `max_cond=4.20`). Missing: `~600 LOC` modular extraction/offset pipeline |
| **`EXP-2`** (Prospective exon seam $J = z_L\overline{z_R}$) | (1) `10.8 bp` amphipathic $\alpha$-helix leaks into `1/10.3` at `-0.87 dB` (`DPSS`) / `-0.51 dB` (`Hann`) with $+127.8^\circ$ cross-flank rotation (`|J|=0.82–0.89`) and survives **100%** of AA-preserving synonymous shuffles; (2) `+5`/`+10 bp` shifts break the `3.00 bp` reading frame; (3) bond-coordinate parity bug (`[-72.5,-6.5]` are bases, not `is_half=True` steps) | **CRITICAL (DSP & Coding)** | **YES** — exact $O(L)$ analytical synonymous-residual $J_{\text{syn}} = (z_L - \mu_{\text{syn},L})\overline{(z_R - \mu_{\text{syn},R})}$ (retains `38.1%` single-flank `WW-SS` spectral variance) + $J_{\text{AA}}$ protein nuisance covariate + frame-preserving `+6/+9/+12/+15 bp` ladder + `±20 bp` ESE mask (`52–53` steps) | **MODERATE** — `PrefixSumMultiHoleGLS` cleared at `a987337` and natively outputs shared-origin `z_L, z_R`; `choice_lab` lacks 91-freq cross-flank `J`/`J_syn` projector and 91-freq interaction OOF wrapper (`~950 LOC` split across 2 modules $\le 550$ LOC each) |
| **`EXP-3`** (tRNA `P` vs `C` post-lesion decay) | Neutral `WW-SS` erasure over mammalian branch $t = 0.05$ (`7.4` subst/`147 bp`) is only **`6.45%–8.00%`**, requiring **`9,640–42,846` independent matched pairs PER ARM** (`2-df`, `80%` power); `±1.0–2.0 bp` boundary/alignment jitter injects **`17.0%–52.5%`** false `A1` loss (`2–6.5×` true signal); post-lesion `ASR` requires $\ge 2$ lesion-sharing descendants and leaks differential reconstruction error | **FATAL (SNR & Jitter)** | **NO** for short mammalian branches (`t <= 0.10`) — cannot clear `80%` power or `±1 bp` jitter immunity without `>10^4` independent deep-branch `P` and `C` origins | **CLEARED at `464aece` (`Q1–Q3`, `profiles_from_stft_km`) with Steer 237 `Q2` rule** — Pass 44 Steers `222–225` closed in Pass 45 (`464aece`), but do NOT interpret `Q2` when `Q3 == UNRESOLVED_BOUNDARY` (`Steer 237`); `Q4` remains withdrawn (`Steer 227`) |
| **`EXP-4`** (Allopolyploid indel tracking $\theta$) | **Errors-in-Variables (`EIV`)** in $X^{(2)} = (e^{-i\omega d}-1)M_{\text{ref}}^{(2)}$ attenuates OLS $\hat{\theta}$ by $\frac{\text{SNR}_{\text{locus}}}{1+\text{SNR}_{\text{locus}}}$ even with independent replicates (at $n_{\text{dyad}}=10$, $a_{\text{rms}}=0.20$: true $\theta=1.0 \mapsto \hat{\theta}_{\text{OLS}}=0.092 < \delta=0.10 \implies$ **false `pure-trans` TOST verdict**); indels in `[-110.5,-70.5]` sit at exact **`+73.5 bp` `3'` MNase cut edge** of dyads in `[-184,-144]` | **CRITICAL (EIV & Assay)** | **CONDITIONAL** — 3-replicate IV estimator removes EIV bias, but requires $n_{\text{dyad}} \ge 50\text{--}100$ allele-specific reads/locus/rep ($N \ge 587\text{--}5,266$) AND chemical maps (or masking `[-191,-137]`) | **NEW ENGINE REQUIRED** — neither `pos_lab` nor `choice_lab` implements complex physical-dyad Fourier IV regression (`~500 LOC` new module) |
| **`EXP-5`** (Remote CTCF partner loss 4-way DiD) | **8× variance inflation** (`16×` vs single-flank single-branch; `5×` even with `0.5×` conserved sister rates) on $t=0.05$ branches requires **`61,698–171,384` independent graph components PER ARM** (`246k–686k` total); `C_gyre` coherent numerator collapses by `>94.9%` at $\sigma_{\text{step}}=4\ \text{bp}$ and `99.999%` at $\sigma_{\text{step}}=8\ \text{bp}$ | **FATAL (Variance & Power)** | **NO** for evolutionary sequence decay on $t \sim 0.05$ branches; `C_gyre` fixed-lag testing is unimplemented and decohered by natural linker jitter | **`Q2/Q3` cleared (`464aece`, obey Steer 237), but `C_gyre` lacks fixed-lag inference** — `cross_gyre_coherence` scans argmax only (zero fixed-lag CI/null) |

---

## 1. `EXP-2` Cross-Flank Product $J = z_L \overline{z_R}$ — Three Deadly Coding & Spectral Traps + Rescue Math

### 1.0 Coordinate-Parity Defect in Astra's `EXP-2` Specification

Before touching the spectral traps, Astra's `EXP-2` specification contains a **half-base vs integer-step parity contradiction**:
- Astra declares the prospective exon–exon seam a phosphodiester **bond** (`is_half=True`, zero halfway between bases $b=-0.5$ and $b=+0.5$), removes `[-5.5, +5.5]`, and states: *"Estimate $z_L$ and $z_R$ separately on $[-72.5, -6.5]$ and $[+6.5, +72.5]$ relative to the future bond."*
- Under `pos_lab` and `choice_lab`'s exact coordinate contract (`RAW_TOOLKIT_AND_CONFOUND_CONSTRAINTS.md` §1.1):
  - For **`is_half=True`** (`148` bases at $b \in \{-73.5, -72.5, \dots, -0.5, +0.5, \dots, +73.5\}$), **dinucleotide step midpoints are INTEGERS** $t \in \{-73, -72, \dots, 0, \dots, +73\}$ (`147` steps).
  - Removing closed base interval `[-5.5, +5.5]` removes `12` bases $\{-5.5, \dots, +5.5\}$. By the mandatory step-touching rule (`holes_to_step_mask`), any step touching $-5.5$ or $+5.5$ is dropped—eliminating all `13` integer steps $t \in \{-6, -5, \dots, 0, \dots, +6\}$ and leaving exact integer steps **`[-73, -7]` (`67` steps) and `[+7, +73]` (`67` steps)** (or **`[-72, -7]` and `[+7, +72]` = `66` steps each** if bases span `[-72.5, +72.5]`).
  - Conversely, `[-72.5, -6.5]` is a **base-coordinate span** (67 bases $\implies$ 66 integer steps `[-72, -7]`), NOT a step-coordinate span on `is_half=True`! Using `[-72.5, -6.5]` as step coordinates silently runs `is_half=False` parity (putting a non-existent base at `0` and shifting both exons by `0.5 bp`, which rotates $J$ by $2\pi f_0 \cdot 1.0 = 35.0^\circ$!).

### 1.1 Trap 1 — `10.8 bp` Protein Amphipathic $\alpha$-Helix Survives 100% of AA-Preserving Synonymous Shuffles

#### Proof of Spectral Leakage and Cross-Flank Phase Rotation
On a $W = 66$-step half-flank (`[-72, -7]` and `[+7, +72]`; `W = 67` on `[-73, -7]`), the Slepian (`DPSS`, `NW = 1.0, K = 1`) Rayleigh frequency resolution is:
$$\Delta f = \frac{1}{W} = \frac{1}{66} = 0.01515\ \text{bp}^{-1} \quad \left(0.01493\ \text{bp}^{-1}\text{ at }W=67\right).$$
Around target frequency $f_0 = 1/10.3 = 0.097087\ \text{bp}^{-1}$, the nominal mainlobe $[f_0 - \Delta f,\, f_0 + \Delta f] = [0.08194,\, 0.11224]\ \text{bp}^{-1}$ spans periods **`[8.91, 12.20] bp`** (`ROADMAP.md` §2).

An amphipathic protein $\alpha$-helix repeats at `3.6` amino acids/turn = **`10.80 bp`** ($f_{\text{hx}} = 1/10.8 = 0.092593\ \text{bp}^{-1}$). Its frequency separation from $f_0$ is:
$$\delta f = f_{\text{hx}} - f_0 = -0.004495\ \text{bp}^{-1} \implies |\delta f| = 0.297\,\Delta f \ll \Delta f.$$

Direct numerical evaluation of the exact quadratic-detrended GLS projector (`[1, u, u^2, cos, sin]`) on symmetric half-flanks proves near-zero attenuation of `10.8 bp` AND exposes a **severe cross-flank phase rotation** across the flank-center separation $\Delta x = \bar{t}_R - \bar{t}_L$ (`79 bp` for `[-72,-7]`/`[+7,+72]`; `80 bp` for `[-73,-7]`/`[+7,+73]`; `93 bp` for ESE-masked `[-72,-21]`/`[+21,+72]`):

| Half-Flank Support (`is_half=True` integer steps) | Taper | Single-Flank Gain $\|H(f_{\text{hx}})/H(f_0)\|$ | Single-Flank Atten. (dB) | Cross-Flank $\mathbb{E}[J_{10.8}]/\mathbb{E}[J_{10.3}]$ | $\|J_{10.8}\|/\|J_{10.3}\|$ | $\arg \mathbb{E}[J_{10.8}]$ |
|---|---|---:|---:|---|---:|---:|
| `[-72, -7]` & `[+7, +72]` (`W = 66`, $\Delta x = 79$ bp) | `DPSS(NW=1)` | `0.9044` | **`-0.87 dB`** | **`-0.5017 + 0.6461i`** | **`0.8180`** | **`+127.8°`** |
| `[-72, -7]` & `[+7, +72]` (`W = 66`, $\Delta x = 79$ bp) | `Hann` | `0.9429` | **`-0.51 dB`** | **`-0.5453 + 0.7021i`** | **`0.8890`** | **`+127.8°`** |
| `[-73, -7]` & `[+7, +73]` (`W = 67`, $\Delta x = 80$ bp) | `DPSS(NW=1)` | `0.9012` | **`-0.90 dB`** | **`-0.5160 + 0.6272i`** | **`0.8122`** | **`+129.4°`** |
| `[-72, -21]` & `[+21, +72]` (`W = 52`, ESE `±20` mask, $\Delta x = 93$ bp) | `DPSS(NW=1)` | `0.9397` | **`-0.54 dB`** | **`-0.7685 + 0.4350i`** | **`0.8831`** | **`+150.5°`** |
| `[-72, -21]` & `[+21, +72]` (`W = 52`, ESE `±20` mask, $\Delta x = 93$ bp) | `Hann` | `0.9640` | **`-0.32 dB`** | **`-0.8087 + 0.4578i`** | **`0.9293`** | **`+150.5°`** |

*Exact phase-rotation derivation:* A continuous `10.8 bp` wave $y(t) = A\cos(2\pi f_{\text{hx}} t - \phi)$ across the stitched seam has local phase $\varphi(t) = \phi - 2\pi(f_{\text{hx}} - f_0)t$ relative to carrier $f_0$. Because $z \propto e^{-i\varphi}$,
$$J_{10.8} = z_L \overline{z_R} \propto |H(f_{\text{hx}})|^2 \exp\!\bigl(+i\,2\pi(f_{\text{hx}} - f_0)(\bar{t}_L - \bar{t}_R)\bigr) = |H(f_{\text{hx}})|^2 \exp\!\bigl(+i\,2\pi(0.004495)\,\Delta x\bigr),$$
giving $+127.8^\circ$ at $\Delta x = 79\ \text{bp}$ ($\cos = -0.613, \sin = +0.790$) and $+150.5^\circ$ at $\Delta x = 93\ \text{bp}$! **Crucial consequence:** if introns inside continuous $\alpha$-helical domains have a *lower* loss rate than inter-domain linker introns (a well-documented feature of exon-shuffling/domain-boundary intron evolution), multiplying $\operatorname{Re}(J_{10.8}) < 0$ by a negative intra-helix loss log-odds manufactures a **spurious POSITIVE $\hat{\theta}_{\text{Re}} > 0$** mimicking in-phase nucleosome compatibility—alongside a large nonzero $\hat{\theta}_{\text{Im}}$!

#### Proof of 100% Survival Under Amino-Acid-Preserving Synonymous Shuffles
In the standard genetic code, the biophysical polarity of an amphipathic $\alpha$-helix is hard-wired into **codon position 2** (which has **zero** synonymous freedom across all 19 non-Serine amino acids: `Var_syn(W-S | AA, pos 2) === 0.000` identically!) and **codon position 1** (`82.5%` locked by AA):
- **Hydrophobic core face** (`L, I, V, F, M`): **100% `T` (`W`) at codon position 2** (`NTN`), giving $\mathbb{E}[\text{WW-SS}_{1\text{-}2}] = +0.500$, $\mathbb{E}[\text{WW-SS}_{2\text{-}3}] = +0.500$.
- **Solvent-exposed polar/small helix face** (`R, A, G, P, S, T` carry **100% `C`/`G` (`S`) at codon position 2**, giving $\mathbb{E}[\text{WW-SS}_{1\text{-}2}] = -0.571$, $\mathbb{E}[\text{WW-SS}_{2\text{-}3}] = -0.500$; even pure acidic/amide/basic `{E, D, Q, K}`, which carry `A` at pos 2, carry `G`/`C` at pos 1 in `E=GAR, D=GAY, Q=CAR`, reducing $\mathbb{E}[\text{WW-SS}_{1\text{-}2}]$ relative to `I, F, M = +1.000`).

Let $p_L \in \mathbb{C}^W$ and $p_R \in \mathbb{C}^W$ be the linear GLS projection vectors for left and right flanks so $z_L = p_L^\top y_L$ and $z_R = p_R^\top y_R$. Conditioned on the ancestral amino-acid sequences $(\text{AA}_L, \text{AA}_R)$ and independent synonymous codon draws $c_k \sim \pi(\cdot \mid \text{AA}_k)$ across codons (preserving 100% of amino acids):
$$\mathbb{E}_{\text{syn}}[z_L \mid \text{AA}_L] = \mu_{\text{syn},L} = p_L^\top \mathbb{E}_{\text{syn}}[y_L \mid \text{AA}_L], \qquad \mathbb{E}_{\text{syn}}[z_R \mid \text{AA}_R] = \mu_{\text{syn},R} = p_R^\top \mathbb{E}_{\text{syn}}[y_R \mid \text{AA}_R].$$
Because left and right coding flanks are separated by the excised gap (`[-5.5, +5.5]` or `[-20.5, +20.5]`), no codon straddles both unmasked flanks, so $z_L$ and $z_R$ are **conditionally independent given $(\text{AA}_L, \text{AA}_R)$** under the synonymous null. Therefore:
$$\mathbb{E}_{\text{syn}}\bigl[J \mid \text{AA}_L, \text{AA}_R\bigr] = \mathbb{E}_{\text{syn}}\bigl[z_L \overline{z_R} \mid \text{AA}_L, \text{AA}_R\bigr] = \mu_{\text{syn},L}\,\overline{\mu_{\text{syn},R}} \equiv J_{\text{AA}} \neq 0!$$

*Direct numerical confirmation (`2,000` synthetic `10.8 bp` amphipathic helices with purely random synonymous codons and ZERO nucleosome phasing, `W=66` `DPSS(NW=1)`):*
- **Raw $J$:** mean $= -0.06720 + 0.08409i$ ($z_{\text{Re}} = -37.20,\ z_{\text{Im}} = +45.69$).
- **AA-preserving synonymous-shuffled $J_{\text{perm}}$:** mean $= -0.06670 + 0.08349i$ ($z_{\text{Re}} = -36.37,\ z_{\text{Im}} = +46.30$) — **statistically identical to raw $J$!** Even restricting the polar face to pure `{E, K, Q, D}` still yields $z_{\text{Re}} = -7.84, z_{\text{Im}} = +12.05$; realistic `{E, K, Q, R, A, D, S}` yields $z_{\text{Re}} = -25.42, z_{\text{Im}} = +30.03$.
- **Why this destroys unresidualized `EXP-2`:** `62.1%` of total single-flank `WW-SS` variance at `1/10.3` is deterministically locked inside $\mu_{\text{syn}}$ (`Var(mu_syn)/Var(z) = 0.621`). Entering raw $J$ into `choice_lab` mixes a massive protein-helix variable (`J_AA`) with the true synonymous rotational phase signal—either creating false positives if synonymous controls are misapplied or causing Astra's synonymous control to falsely kill a real synonymous signal masked by `J_AA`.

#### Exact $O(L)$ Analytical Synonymous-Residual Cross-Spectrum Rescue (`J_syn`)
Decompose $J = z_L \overline{z_R}$ algebraically into three orthogonal-under-null components:
$$J \;=\; \underbrace{(z_L - \mu_{\text{syn},L})\,\overline{(z_R - \mu_{\text{syn},R})}}_{J_{\text{syn}}\ \text{(pure synonymous phase alignment)}} \;+\; \underbrace{\mu_{\text{syn},L}\,\overline{\mu_{\text{syn},R}}}_{J_{\text{AA}}\ \text{(pure protein-helix nuisance)}} \;+\; \underbrace{(z_L - \mu_{\text{syn},L})\,\overline{\mu_{\text{syn},R}} + \mu_{\text{syn},L}\,\overline{(z_R - \mu_{\text{syn},R})}}_{J_{\text{cross}}\ \text{(synonymous-to-AA alignment)}}.$$

1. **Exact $O(L)$ closed-form computation of $\mu_{\text{syn},L}$ and $\mu_{\text{syn},R}$ (zero Monte Carlo):**
   Given exon reading frame and codon-usage table $\pi(c \mid a, g)$ (stratified by gene/expression GC3 bin $g$ so gene-level codon-usage bias cannot leak into $z - \mu_{\text{syn}}$!), for every dinucleotide step $s$ with channel LUT $h(b_0 b_1)$:
   - **Within-codon step (frame offset $0$: pos `1–2`, or offset $1$: pos `2–3`)** inside codon $k$ encoding amino acid $a_k$:
     $$\mathbb{E}_{\text{syn}}[y_s \mid \text{AA}] = \sum_{c \in \mathcal{C}(a_k)} \pi(c \mid a_k, g)\, h(c[r], c[r+1]), \qquad r \in \{0, 1\}.$$
   - **Across-codon-boundary step (frame offset $2$: pos `3–1`)** bridging codon $k$ ($a_k$) and codon $k+1$ ($a_{k+1}$):
     $$\mathbb{E}_{\text{syn}}[y_s \mid \text{AA}] = \sum_{c_1 \in \mathcal{C}(a_k)} \sum_{c_2 \in \mathcal{C}(a_{k+1})} \pi(c_1 \mid a_k, g)\,\pi(c_2 \mid a_{k+1}, g)\, h(c_1[2], c_2[0]).$$
   - Precompute the `20`-entry lookup arrays $E_{12}[a], E_{23}[a]$ and `20 × 20` table $E_{31}[a_1, a_2]$ once per GC3 stratum; then $\mu_{\text{syn},L} = p_L^\top \mathbb{E}_{\text{syn}}[y_L \mid \text{AA}_L]$ and $\mu_{\text{syn},R} = p_R^\top \mathbb{E}_{\text{syn}}[y_R \mid \text{AA}_R]$ evaluate in **exact $O(L)$ time per exon** (`~66` table lookups + 1 dot product!).
2. **Exact null properties & `choice_lab` parameterization:**
   - Under the synonymous null, $\mathbb{E}_{\text{syn}}[J_{\text{syn}} \mid \text{AA}] \equiv 0$ (verified numerically on the 2,000 amphipathic helices above: mean $= +0.00033 + 0.00001i$, $z_{\text{Re}} = +0.82, z_{\text{Im}} = +0.02$ — **complete elimination of the $z = -37/+46$ $\alpha$-helix artifact!**).
   - **Primary predictor in `choice_lab`:** whitened $(\operatorname{Re} J_{\text{syn}},\, \operatorname{Im} J_{\text{syn}})$, while placing $(\operatorname{Re} J_{\text{AA}},\, \operatorname{Im} J_{\text{AA}})$ AND individual flank terms $(|z_L-\mu_{\text{syn},L}|, |z_R-\mu_{\text{syn},R}|, |\mu_{\text{syn},L}|, |\mu_{\text{syn},R}|, \operatorname{Re}/\operatorname{Im}(z_L-\mu_{\text{syn},L}), \operatorname{Re}/\operatorname{Im}(z_R-\mu_{\text{syn},R}))$ inside `X_nuisance`!
   - **Secondary sensitivity channel:** $(\operatorname{Re} J_{\text{cross}},\, \operatorname{Im} J_{\text{cross}})$ tests whether synonymous codons on one exon actively align to the fixed amino-acid-encoded `WW-SS` wave of the partner exon (also $\mathbb{E}_{\text{syn}}[J_{\text{cross}} \mid \text{AA}] \equiv 0$ when $\pi(c \mid a, g)$ is GC3-matched; kept strictly separate from primary $J_{\text{syn}}$ so any residual gene-GC3 $\times$ helix interaction cannot contaminate primary inference).
3. **Exact Variance Retained by $z - \mu_{\text{syn}}$ Across the Standard Genetic Code:**

| Channel | Retained Variance at Pos `1–2` (`b1`) | Retained Variance at Pos `2–3` (`b2`) | Retained Variance at Pos `3–1` (`b3`) | Overall Step/Base Retained Var (61-codon / 20-AA) | Spectral Variance Retained at $f_0 = 1/10.3$ (`W=66` `WW-SS`) |
|---|---:|---:|---:|---:|---:|
| **`WW-SS`** (dinuc) | `8.9%` (`4.6%`) | `47.3%` (`44.3%`) | `56.9%` (`49.4%`) | **`37.9%`** (`33.1%`) | **`38.1%`** (so `J_syn` retains `0.381^2 = 14.5%` of raw `Var(J)`; `J_syn + J_cross` retains `61.4%`) |
| **`TA-AT`** (dinuc) | `0.0%` (`0.0%`) | `59.4%` (`57.1%`) | `74.0%` (`65.6%`) | **`47.6%`** (`39.2%`) | `~47%` |
| **`YR-RY`** (dinuc) | `4.6%` (`2.1%`) | `38.5%` (`25.0%`) | `40.5%` (`25.9%`) | **`28.5%`** (`17.4%`) | `~28%` |
| **`W-S`** (mono base) | `17.5%` (`8.9%`) | **`0.0%`** (`0.0%`) | **`96.2%`** (`90.1%`) | **`37.9%`** (`33.3%`) | `~38%` |

   *Implication:* `z - mu_syn` retains a healthy **`38.1%` of single-flank `WW-SS` variance** (nearly all from 3rd-position wobble + 6-fold degenerate 1st-position `L`/`R`/`S`), proving the rescue is well-powered—while `J_syn` pays a `~1/0.381 = 2.6×` amplitude SNR penalty per flank (`~6.9×` variance reduction relative to raw $J$ on random sequence, or `~2.6×` SE increase if nucleosome selection acts equally on synonymous and nonsynonymous bases, and **zero SNR loss** if purifying protein selection restricts nucleosome-compatibility variation to synonymous sites in the first place!).

### 1.2 Trap 2 — Astra's `+5 bp` and `+10 bp` Virtual Shifts Break the `3.00 bp` Codon Reading Frame

Astra proposes shifting one exon flank by `+5 bp` as an anti-phase sign-flip check and `+10 bp` as a near-return control. **Both shifts are fatally confounded with codon reading-frame phase:**
- Shifting one exon by $\Delta s$ bp shifts its `3.00 bp` codon periodicity and dicodon/hexamer boundaries by $\Delta\phi_{\text{codon}} = \frac{2\pi}{3}(\Delta s \bmod 3)$.
- For **`+5 bp`**: $5 \equiv 2 \pmod 3 \implies \mathbf{+240^\circ}$ **codon reading-frame jump**!
- For **`+10 bp`**: $10 \equiv 1 \pmod 3 \implies \mathbf{+120^\circ}$ **codon reading-frame jump**!
- Consequently, any cross-flank dicodon/frame/ESE compatibility signal at `3.00 bp` (or its `6.0`/`9.0 bp` harmonics) ALSO changes sign at `+5 bp` ($\cos 240^\circ = -0.5$) and fails to return to $0^\circ$ at `+10 bp` ($\cos 120^\circ = -0.5$)!

**Mandatory Replacement — Exact Frame-Preserving Rotational Shift Ladder ($\Delta s \equiv 0 \pmod 3$):**

| Virtual Shift $\Delta s$ | Codon Frame Jump ($\Delta s \bmod 3$) | Rotational Turns ($\Delta s / 10.3$) | Rotational Phase Shift | Expected $\operatorname{Re}(J)$ Multiplier $\cos(2\pi \Delta s / 10.3)$ | Diagnostic Role |
|---:|---|---:|---:|---:|---|
| **`0 bp`** | `0` (`0.0°`, preserved) | `0.000` | `0.0°` | **`+1.000`** | Primary prospective seam |
| **`+3 bp`** | `0` (`0.0°`, preserved) | `0.291` | `104.9°` | `-0.256` ($\sin = +0.967$) | Frame-preserving quadrature check (`Im J` peaks!) |
| *`+5 bp` (BANNED)* | *`2` (`240.0°`, BROKEN)* | *`0.485`* | *`174.8°`* | *`-0.996`* | *Confounded with reading-frame jump — DO NOT USE* |
| **`+6 bp`** | **`0` (`0.0°`, preserved)** | **`0.583`** | **`209.7°`** | **`-0.869`** | **Primary frame-preserving anti-phase sign-flip check** |
| **`+9 bp`** | **`0` (`0.0°`, preserved)** | **`0.874`** | **`314.6°`** | **`+0.702`** | **Frame-preserving near-in-phase return #1** |
| *`+10 bp` (BANNED)* | *`1` (`120.0°`, BROKEN)* | *`0.971`* | *`349.5°`* | *`+0.983`* | *Confounded with reading-frame jump — DO NOT USE* |
| **`+12 bp`** | **`0` (`0.0°`, preserved)** | **`1.165`** | **`59.4°`** | **`+0.509`** | **Frame-preserving near-in-phase return #2** |
| **`+15 bp`** | **`0` (`0.0°`, preserved)** | **`1.456`** | **`164.3°`** | **`-0.963`** | **Deep frame-preserving anti-phase check** |

### 1.3 Trap 3 — $\Delta\text{GC}$ Step Sidelobes, `±20 bp` ESE Masking & Broken-Oracle Zeroing

1. **Exact $\Delta\text{GC}$ Step Sidelobe Annihilation:**
   - On a **stitched single-window** masked GLS (`[-73, -7] ∪ [+7, +73]`, `is_half=True`), a unit exon-to-exon GC step ($-0.5$ on L, $+0.5$ on R) leaks into `1/10.3` with **`|z| = 0.01766`** (`Im(z) = +0.01766`) because `[1, u, u^2]` cannot fit a step discontinuity at `t = 0`.
   - When `z_L` and `z_R` are instead fitted **separately** via `pos_lab.masking_gls.PrefixSumMultiHoleGLS` (each having its own `[1, u, u^2]` polynomial detrending), a constant GC offset on L (`-0.5`) and on R (`+0.5`) lies strictly in the intercept span of each flank and is **annihilated to machine epsilon (`|z_L| = 2.22 × 10^-17`)**! **Warning:** linear GC *ramps* inside each exon are also annihilated, so only cubic-or-higher GC curvature survives.
2. **ESE Hexamer Masking Radius (`±20 bp`):**
   - Exonic splicing enhancers (ESEs, purine-rich `GA`/`AAG` hexamers) cluster strongly within **`±20 bp`** of both `5'ss` and `3'ss` boundaries—well outside Astra's primary `[-5.5, +5.5]` seam mask!
   - Widening the seam mask to `[-20.5, +20.5]` (bases) leaves **`52` integer steps** (`[-72, -21]` and `[+21, +72]`; or **`53` steps** on `[-73, -21]`/`[+21, +73]`) per flank. Verified directly in `PrefixSumMultiHoleGLS`: **`all_91_valid = True`**, **`max_cond_g2 = 1.313`** (at `f0`: `cond_g2 = 1.009`, `v_gain = 0.0864` vs `0.0682` at `W=66`, only `1.13×` SE inflation). Therefore, `±20 bp` ESE masking is **numerically lossless and MUST be a co-primary or mandatory sensitivity gate** (and notice `PrefixSumMultiHoleGLS` evaluates `cos(2*pi*f*t_coords)` in the global seam frame `t_L`/`t_R`, so zero manual phase-unwinding is required!).
3. **Broken-Oracle Check:** Astra's broken oracle (*"ignores frame and permutes arbitrary codons across proteins on a real coding null"*) tests frame/AA destruction, but MUST be supplemented by a **second broken oracle** that feeds **unresidualized raw $J$ on real amphipathic $\alpha$-helix exons with synthetic helix-correlated loss labels**—verifying that raw $J$ produces a catastrophic false positive ($p \ll 10^{-6}$) while $J_{\text{syn}}$ stays calibrated at nominal FWER ($\le 0.05$).

---

## 2. `EXP-1` Causal Identifiability (`Cis-Preexisting` vs Weak-Proto-Motif Imprinting & Self-Leakage)

### 2.1 The Weak-Proto-Motif Trap (`Pich 2018` Pre-Birth Imprinting + `Katainen 2015` Hypermutation)

Astra defines ancestral risk sets as sequences **1 SNV away** from crossing `MA0139.1` `FIMO p < 10^-6`. **Fatal flaw:** `MA0139.1` is a 19-bp PWM whose peripheral positions (e.g., positions 1–4, 16–19) and degenerate core slots have small log-odds penalties (`1–3` bits per mismatch).
- Under Berg–von Hippel thermodynamics ($\Delta\Delta G / RT \approx \lambda \ln 2 \cdot \Delta\text{PWM}$, $\lambda \in [0.7, 1.0]$), a 1-SNV mismatch of `1–3` bits increases $K_d$ by only **`1.6×–8.0×`** (`FIMO p ~ 10^-5 to 10^-4`).
- Because physiological nuclear `[CTCF]` exceeds consensus $K_d$ by `~20–300×`, an ancestral site `2–8×` weaker than consensus STILL achieves fractional occupancy $\theta_{\text{anc}} = \frac{[\text{CTCF}]}{[\text{CTCF}] + K_d} \approx \mathbf{0.60\text{--}0.95}$ in germline chromatin!
- This destroys `EXP-1`'s causal clock via two coupled biases:
  1. **Pre-birth `Pich 2018` mutational imprinting:** The ancestral proto-motif ALREADY bound CTCF and phased flanking nucleosomes *before* the threshold-crossing SNV occurred, stamping a `10.3 bp` wave onto the ancestral `[+56, +202]` flank. Any correlation between ancestral occupancy (which drives motif-strengthening selection or chromatin accessibility) and this pre-existing imprint manufactures an apparent `Cis-preexisting` signal!
  2. **Occupancy-driven motif hypermutation (`Katainen et al. 2015`, *Nat. Genet.* 47:818–821):** Bound CTCF/cohesin blocks nucleotide excision repair (NER) and elevates point-mutation rates inside the motif itself, differentially generating 1-SNV threshold crossings at *already-bound* proto-motifs rather than truly empty ancestors.

### 2.2 Masking & Leakage Audit (`[-20, +20]` / `[-35, +35]` vs `[+56, +202]`)

- **Support & conditioning:** On `is_half=False` (0 = central base 10 of the 19-bp motif), the scored `3'` flank **`[+56, +202]`** (`147` bases, `146` steps `[+56.5, +201.5]`) is **100% disjoint** from BOTH `[-20, +20]` (`36 bp` clearance) and `[-35, +35]` (`21 bp` clearance), and lies strictly outside CTCF's `U` (`[-25, -10]`) and `D` (`[+15, +35]`) auxiliary ZF1–2/ZF9–11 modules. Verified directly in `choice_lab.projector.BatchProjector`: **`146/146` valid steps**, **`all_valid = True`**, **`max_cond = 4.20`** across all 91 frequencies!
- **Residual leakage risks NOT blocked by `[-35, +35]`:**
  1. *Secondary / tandem CTCF or barrier motifs inside `[+56, +202]`* (which would leak directly into `A1` unless masked or excluded);
  2. *CpG-island edge gradients & regional methylation:* Quadratic `[1, u, u^2]` GLS detrending removes constant, linear, and quadratic GC trends across `[+56, +202]`, but does NOT eliminate cubic/sharp CpG-island boundary transitions or correlation between flanking `WW-SS` and CpG methylation at motif positions 2/12 (which alters `C>T` deamination supply by `10–30×`!).

### 2.3 Exact Mathematical & Experimental Fixes for `EXP-1`

1. **Core ZF4–ZF7 Invariant-Contact Stratification ($\Delta\text{PWM} \ge 6\text{--}8$ bits):**
   - Note carefully the distinction between column information content ($I_j \le \log_2 4 = 2.0$ bits per base) and **log-odds PWM drop** $\Delta\text{PWM} = \log_2\!\frac{p_j(b_{\text{cons}})}{p_j(b_{\text{anc}})}$. At invariant core ZF4–ZF7 G/C contact bases ($p(b_{\text{cons}}) \approx 0.98\text{--}0.995$, $p(b_{\text{anc}}) \approx 0.002\text{--}0.015$), a single substitution produces **$\Delta\text{PWM} \ge 6\text{--}8$ bits** (`4.2–5.5 nats`), corresponding to **`>20–50×` $K_d$ loss** ($\lambda \in [0.7, 1.0]$).
   - **Mandatory empirical unbound proof:** Before running discovery, verify on exposed human/mammal ChIP-seq (`GSE266547` K562, `E-MTAB-437` 5-mammal liver) that matched 1-mismatch human paralogs with $\Delta\text{PWM} \ge 6\text{--}8$ bits at those exact ZF4–ZF7 positions exhibit near-zero CTCF ChIP occupancy (`< 5%` of matched consensus-bound peaks), while peripheral `1–4` bit mismatches serve as an explicit positive-control proto-motif stratum.
   - **Exclude any secondary motif (`FIMO p < 10^-4`) inside `[-250, +250]`** and stratify CpG (pos 2/12) vs strictly non-CpG gains.
2. **Prospective `3'` vs `5'` Strand-Oriented Asymmetry & `Fixed` vs `Rare` Retention Contrast:**
   - Score BOTH the cohesin-facing `3'` flank (`[+56, +202]`, yielding $\hat{\theta}_{3'}$) and the mirrored `5'` flank (`[-202, -56]`, conjugated into common distance coordinates, yielding $\hat{\theta}_{5'}$).
   - *Identifiability prediction:* Pre-birth `Pich 2018` imprinting from an already-bound proto-motif reproduces the **bound-CTCF asymmetric polarity** ($\hat{\theta}_{3'} \neq \hat{\theta}_{5'}$ matching occupied ChIP arrays) ALREADY at rare/DNM gain sites; conversely, pure `Cis-preexisting` *target-site accessibility* (birth favored when the prospective motif sits on an exposed rotational face of a pre-existing nucleosome) predicts symmetric accessibility around the motif (or an excess in fixed gains over rare/DNM gains: $\Delta\hat{\theta}_{\text{ret}} = \hat{\theta}_{\text{fixed}} - \hat{\theta}_{\text{rare/DNM}} > 0$ at the identical ZF4–ZF7 1-SNV risk set!).
3. **Handling Missing Species-Level DNM Maps in `choice_lab`:**
   - Most non-human/non-mouse mammals lack deep germline DNM maps. `choice_lab.likelihood.ChoiceDataset` ALREADY supports fixed per-candidate log-offsets (`offsets` array, shape `(N,)`).
   - **Exact risk-set construction:**
     1. Match every risk set strictly on **exact ancestral 3-mer + derived base + CpG-methylation proxy class** (`e.g. ACG -> ATG` only competes against `ACG -> ATG` in the same branch & local `500 kb` syntenic window) so the baseline trinucleotide mutation rate cancels identically out of the conditional likelihood!
     2. Supply residual continuous mutation-rate covariates (local `5-mer`/`7-mer` neutral substitution rate estimated strictly on **disjoint noncoding sequences outside all candidate risk sets**, replication timing, local divergence) via `ChoiceDataset(offsets=log_mu_supply)` plus nuisance terms in `X_nuisance`.
     3. Validate offset calibration on a **within-species polymorphism subset** (rare derived singletons `AC = 1` vs fixed evolutionary gains in mammals with population VCFs, verifying that `offsets` achieves zero residual phase bias on rare singletons).

---

## 3. `EXP-3` Post-Lesion Substitution SNR, `ASR` Bias & Boundary-Jitter Spurious Signal

### 3.1 Analytic Post-Lesion Decay, Variance & Required $N_{\text{eff}}$ Proof

First observe an **exact algebraic identity** for the primary `WW-SS` dinucleotide step channel:
$$\text{WW-SS}(b_i, b_{i+1}) \equiv \frac{1}{2}\bigl(W_i + W_{i+1}\bigr), \qquad W_i = \begin{cases}+1 & b_i \in \{\text{A, T}\},\\ -1 & b_i \in \{\text{C, G}\},\end{cases}$$
since $(+1+1)/2 = +1$ (`WW`), $(-1-1)/2 = -1$ (`SS`), and $(+1-1)/2 = 0$ (`WS`/`SW`).

Under a reversible Kimura 2-parameter (`K2P`) substitution process with transition/transversion ratio $\kappa = \alpha / \beta$ and total neutral branch length $t$ substitutions/bp:
- **100% of transitions** (`A↔G`, `C↔T`) and **50% of transversions** (`A↔C`, `G↔T`) flip $W \leftrightarrow S$ ($+1 \leftrightarrow -1$).
- Therefore, the exact exponential decay eigenvalue of both `W-S` and `WW-SS` is:
  $$c(\kappa) = \frac{2(\kappa + 1)}{\kappa + 2} \implies c(1) = \frac{4}{3} = 1.333\ \text{(JC69)},\quad c(2) = 1.500,\quad c(4) = \frac{5}{3} = 1.667\ \text{(mammalian K2P)}.$$
- Since the GLS projection $z = p^\top y$ is linear in $y$, on a post-lesion neutral branch of length $t$:
  $$\mathbb{E}\bigl[z_{\text{end}} - z_{\text{start}} \mid z_{\text{start}}\bigr] = -\bigl(1 - e^{-c t}\bigr)\,z_{\text{start}} \equiv -E(t)\,z_{\text{start}}.$$
- Because $\text{WW-SS}(b_i, b_{i+1}) = \frac{1}{2}(W_i + W_{i+1})$ multiplies both the stationary PSD and the increment PSD by the identical factor $\cos^2(\pi f_0)$, the exact stationary increment variance of the standardized `A1` vector on `[-222, -76]` (`147 bp`) is:
  $$\frac{\operatorname{Var}(z_{\text{end}} - z_{\text{start}})}{\operatorname{Var}(z_{\text{start}})} = 2\bigl(1 - e^{-c t}\bigr) = 2\,E(t).$$
- For Astra's 4-branch contrast $\theta = \mathbb{E}[D(P)] - \mathbb{E}[D(C)]$, where $D = (\Delta z_{\text{lesion}} - \Delta z_{\text{intact}})$, total variance per balanced `(P, C)` pair is $4 \cdot 2E(t)\sigma_z^2 = 8E(t)\sigma_z^2$ under equal branch rates (or $5E(t)\sigma_z^2$ even if `C` and both intact sister branches evolve at a `0.5×` conserved rate).
- Notice the brutal scaling: signal grows as $E(t)\,\mu_0$ while noise SD grows as $\sqrt{8E(t)}\,\sigma_z$, so **per-pair standardized effect size is only $d_{\text{pair}} = \mu_0 \sqrt{E(t)/8}$**, requiring $N_{\text{arm}} = \frac{\lambda_{2\text{-df}}(0.05, 0.80)}{d_{\text{pair}}^2} = \frac{9.635 \times 8}{\mu_0^2\,E(t)}$ independent pairs **PER ARM** (`P` AND `C` each!):

| Post-Lesion Branch Length $t$ (subst/bp) | Expected Substitutions in `147 bp` | Neutral Erasure $E(t) = 1 - e^{-ct}$ (`JC69` / `K2P κ=4`) | Required $N_{\text{eff}}$ **PER ARM** at $\mu_0 = 0.15\sigma_z$ (4-br / 2.5-br, `K2P κ=4`) | Required $N_{\text{eff}}$ **PER ARM** at $\mu_0 = 0.25\sigma_z$ (4-br / 2.5-br, `K2P κ=4`) |
|---:|---:|---:|---:|---:|
| **`0.02`** | `2.9` | `2.63%` / **`3.28%`** | **`104,496`** / `65,310` | **`37,618`** / `23,512` |
| **`0.05`** | `7.4` | `6.45%` / **`8.00%`** | **`42,846`** / `26,779` | **`15,425`** / `9,640` |
| **`0.10`** | `14.7` | `12.48%` / **`15.35%`** | **`22,315`** / `13,947` | **`8,033`** / `5,021` |

*Verdict:* Over mammalian post-lesion branches $t \in [0.02, 0.10]$, neutral sequence erasure is `< 3.3%–15.4%` (`3–15` single-base changes across `147 bp`), demanding **`5,021–104,496` independent `P` lesions AND `5,021–104,496` independent `C` lesions**! Because a mammalian genome carries only `~300–600` true functional tRNAs, **`EXP-3` is fatally underpowered by 1–2 orders of magnitude on the `C` arm (and likely both arms).**

### 3.2 `ASR` Node-Cancellation & Regression-to-the-Mean Bias

Look carefully at Astra's definition of $D$:
$$D = \bigl(z_{\text{end,lesion}} - \hat{z}_{\text{start,lesion}}\bigr) - \bigl(z_{\text{end,intact}} - \hat{z}_{\text{start,intact}}\bigr).$$
1. If both lineages shared the same starting node ($\hat{z}_{\text{start,lesion}} = \hat{z}_{\text{start,intact}}$), $\hat{z}_{\text{start}}$ would cancel identically, leaving only $z_{\text{end,lesion}} - z_{\text{end,intact}}$ (which includes the lesion-bearing event branch where order of events is unknown!).
2. To isolate a **wholly post-lesion** branch, `start_lesion` MUST be an internal node **strictly below the lesion branch**—meaning every qualifying lesion MUST be shared by **at least 2 descendant species** (eliminating all terminal single-species lesions, cutting yield by another `3–5×`!).
3. **Asymmetric `ASR` Bias:** Reconstructing $\hat{z}_{\text{start,lesion}}$ via parsimony or ML from the lesion clade + intact outgroup induces **opposing biases**:
   - Using descendant lesion tips pulls $\hat{z}_{\text{start,lesion}}$ toward $z_{\text{end,lesion}}$, shrinking apparent decay $|z_{\text{end,lesion}} - \hat{z}_{\text{start,lesion}}|$ toward `0` more strongly when post-lesion sub-branches are uneven;
   - Conversely, if `P` pseudogenes evolve faster or have lower alignment quality than `C`, ML/parsimony `ASR` shrinks $\hat{z}_{\text{start,lesion}}$ more strongly toward the intact outgroup on `P` than on `C`, manufacturing a **spurious excess apparent decay in `P` over `C`** purely from `ASR` uncertainty!

### 3.3 Boundary-Jitter Spurious Signal (`exp(-2 pi^2 sigma^2 / 10.3^2)`)

On stem-damaged `C` pseudogenes (or Box-A/D-loop-damaged `P` pseudogenes), `tRNAscan-SE` `5'`-boundary calls—and even synteny-transferred anchors subjected to small `1–3 bp` indels inside the degenerating tRNA body/leader—suffer Gaussian anchor jitter $\sigma$. By the exact attenuation law $\exp(-2\pi^2 \sigma^2 / 10.3^2)$:

| Anchor Jitter $\sigma$ (bp) | Coherent `A1` Retained | **Spurious Apparent `A1` Decay** | Ratio to True $t=0.05$ Erasure (`8.0%`) |
|---:|---:|---:|---:|
| `0.5 bp` | `95.5%` | **`4.5%`** | `0.56×` |
| `1.0 bp` | `83.0%` | **`17.0%`** | **`2.13×`** |
| `1.5 bp` | `65.8%` | **`34.2%`** | **`4.28×`** |
| `2.0 bp` | `47.5%` | **`52.5%`** | **`6.56×`** |
| `3.0 bp` | `18.7%` | **`81.3%`** | **`10.16×`** |

A mere **`0.7 bp` differential anchor jitter** between `P` and `C` produces an **`8.7%`** false `A1` attenuation—exceeding the entire `8.0%` true evolutionary decay signal over $t = 0.05$!

---

## 4. `EXP-4` Errors-in-Variables (`EIV`) Attenuation Proof, IV Rescue & MNase `AT|TA` Cleavage Bias

### 4.1 Rigorous Proof of `EIV` Attenuation Even With Independent Biological Replicates

At locus $i$ (`i = 1, ..., N`), let the true physical dyad density on the unshifted reference homeologue over `[-260.5, -115.5]` ($L = 145\ \text{bp}$) have rotational modulation amplitude $a_i$ and phase $\phi_i$, so its true complex Fourier moment at $\omega = 2\pi / 10.3$ is:
$$\mu_i = \frac{a_i}{2}\,e^{-i\phi_i} \in \mathbb{C}, \qquad \tau^2 \equiv \mathbb{E}\bigl[|\mu_i|^2\bigr] = \frac{1}{4}\mathbb{E}[a_i^2] = \frac{a_{\text{rms}}^2}{4}.$$
Suppose replicate $r \in \{1, 2\}$ observes $n_{\text{dyad}}$ independent physical dyad midpoints $\{x_{i,1}^{(r)}, \dots, x_{i,n_{\text{dyad}}}^{(r)}\}$ at locus $i$. Its empirical moment $M_{\text{ref},i}^{(r)} = \frac{1}{n_{\text{dyad}}}\sum_{m=1}^{n_{\text{dyad}}} e^{-i\omega x_{i,m}^{(r)}} = \mu_i + \varepsilon_i^{(r)}$ has zero-mean complex sampling error $\varepsilon_i^{(r)}$ with exact complex variance:
$$\sigma_\varepsilon^2 \equiv \mathbb{E}\bigl[|\varepsilon_i^{(r)}|^2\bigr] = \frac{1 - |\mu_i|^2}{n_{\text{dyad}}} \approx \frac{1 - \tau^2}{n_{\text{dyad}}} \approx \frac{1}{n_{\text{dyad}}}.$$

Astra's regression sets:
$$Y_i \equiv M_{\text{shift},i} - M_{\text{ref},i}^{(1)} = \theta\,X_i^{\text{true}} + \bigl(\varepsilon_{\text{shift},i} - \varepsilon_i^{(1)}\bigr), \qquad X_i^{(2)} \equiv \bigl(e^{-i\omega d_i} - 1\bigr)\,M_{\text{ref},i}^{(2)} = X_i^{\text{true}} + \bigl(e^{-i\omega d_i} - 1\bigr)\,\varepsilon_i^{(2)}.$$
Let $c(d_i) \equiv |e^{-i\omega d_i} - 1|^2 = 4\sin^2(\omega d_i / 2)$ (peaking at $c(5) = 3.9916$ for half-turn $d = 5\ \text{bp}$). Because replicate `(2)` is independent of replicate `(1)` and the shifted copy, the OLS numerator is unbiased:
$$\frac{1}{N}\sum_{i=1}^N \overline{X_i^{(2)}}\,Y_i \xrightarrow{p} \theta\,\bar{c}\,\tau^2.$$
**HOWEVER, finite-read measurement noise in $X_i^{(2)}$ inflates the OLS denominator:**
$$\frac{1}{N}\sum_{i=1}^N |X_i^{(2)}|^2 = \frac{1}{N}\sum_{i=1}^N c(d_i)\,|\mu_i + \varepsilon_i^{(2)}|^2 \xrightarrow{p} \bar{c}\,(\tau^2 + \sigma_\varepsilon^2).$$
Hence complex OLS is **inconsistent and biased strictly toward `0` (false `splice-bond-fixed` / `pure-trans` verdict!)** by the exact attenuation factor:
$$\operatorname{plim}_{N \to \infty}\hat{\theta}_{\text{OLS}} = \theta \cdot \frac{\tau^2}{\tau^2 + \sigma_\varepsilon^2} = \theta \cdot \frac{\text{SNR}_{\text{locus}}}{1 + \text{SNR}_{\text{locus}}}, \qquad \text{SNR}_{\text{locus}} = \frac{\tau^2}{\sigma_\varepsilon^2} = \frac{n_{\text{dyad}}\,\tau^2}{1 - \tau^2} \approx \frac{n_{\text{dyad}}\,a_{\text{rms}}^2}{4}.$$

**Catastrophic false-equivalence failure:** At realistic rotational modulation $a_{\text{rms}} = 0.20$ ($\tau^2 = 0.010$) and $n_{\text{dyad}} = 10$ reads/locus/rep, $\text{SNR}_{\text{locus}} = 0.101$, so a **100% tract-following nucleosome ($\theta = 1.0$) produces $\hat{\theta}_{\text{OLS}} = 0.092$ — falling INSIDE Astra's $\delta = 0.10$ equivalence disk around `0` and falsely certifying `pure-trans`!!**

### 4.2 Exact Instrumental-Variables (`IV`) / 3-Way Split-Replicate Estimator & $n_{\text{dyad}} \times N_{\text{loci}}$ Floor

Introduce a **3rd independent biological replicate** (or a 3-way disjoint random read split of independent fragments, each carrying $n_{\text{rep}}$ reads per locus) to form the instrument $Z_i^{(3)} = (e^{-i\omega d_i} - 1)\,M_{\text{ref},i}^{(3)}$, independent of both `(1)` and `(2)`:
$$\hat{\theta}_{\text{IV}} = \frac{\sum_{i=1}^N \overline{Z_i^{(3)}}\bigl(M_{\text{shift},i} - M_{\text{ref},i}^{(1)}\bigr)}{\sum_{i=1}^N \overline{Z_i^{(3)}}\,X_i^{(2)}}$$
(with real tracking component $\operatorname{Re}[\hat{\theta}_{\text{IV}}] = \frac{\operatorname{Re}\sum \overline{Z_i^{(3)}} Y_i}{\operatorname{Re}\sum \overline{Z_i^{(3)}} X_i^{(2)}}$; in practice, average the numerator and denominator over all $3! = 6$ permutations of replicate labels `(1, 2, 3)` as a U-statistic to recover maximal finite-sample efficiency while remaining strictly EIV-unbiased!).

Because $\mathbb{E}[\overline{Z_i^{(3)}} X_i^{(2)}] = c(d_i)\tau^2$, $\hat{\theta}_{\text{IV}}$ is **consistent for $\theta$ at ANY $n_{\text{rep}} \ge 1$**. Its exact asymptotic variance per real/imaginary component at $d = 5\ \text{bp}$ ($c = 3.9916$) is:
$$\operatorname{Var}\bigl(\operatorname{Re}\hat{\theta}_{\text{IV}}\bigr) = \frac{\tfrac{1}{2}\,c\,(\tau^2 + \sigma_\varepsilon^2)\,\bigl(2 + |\theta|^2 c\bigr)\,\sigma_\varepsilon^2}{N\,(c\,\tau^2)^2} = \frac{(1 + \text{SNR}_{\text{locus}}^{-1})(2 + |\theta|^2 c)}{2\,N\,c\,\text{SNR}_{\text{locus}}},$$
and the first-stage weak-instrument $F$-statistic ($F_{\text{1st}} \ge 10$ required to avoid Cauchy-like ratio blowup) is $F_{\text{1st}} \approx N\,\frac{\tau^4}{\tau^2 \sigma_\varepsilon^2 + \frac{1}{2}\sigma_\varepsilon^4}$. To clear Astra's 2-df Disk TOST margin $\delta = 0.10$ with `80%` power at $\alpha = 0.05$ requires per-component $\text{SE} \le 0.029$:

| $a_{\text{rms}}$ ($\tau^2$) | Reads/locus/rep ($n_{\text{rep}}$) | $\text{SNR}_{\text{locus}}$ | OLS Attenuation $\frac{\text{SNR}}{1+\text{SNR}}$ | Min $N_{\text{loci}}$ for IV $F_{\text{1st}} \ge 10$ | Min $N_{\text{loci}}$ for IV $\text{SE} \le 0.029$ ($\theta=0$ / $\theta=1$) |
|---|---:|---:|---:|---:|---:|
| **`0.10`** (`0.0025`) | `10` | `0.025` | `0.024` (`97.6%` bias) | `8,359` | `486,127` / `1,456,347` |
| **`0.10`** (`0.0025`) | `50` | `0.125` | `0.111` (`88.9%` bias) | `398` | `21,347` / `63,951` |
| **`0.10`** (`0.0025`) | `100` | `0.251` | `0.200` (`80.0%` bias) | `120` | `5,931` / `17,768` |
| **`0.20`** (`0.0100`) | `10` | `0.101` | **`0.092` (`90.8%` bias!)** | `589` | **`32,145`** / `96,301` |
| **`0.20`** (`0.0100`) | `20` | `0.202` | `0.168` (`83.2%` bias) | `172` | **`8,774`** / `26,284` |
| **`0.20`** (`0.0100`) | `50` | `0.505` | `0.336` (`66.4%` bias) | `39` | **`1,758`** / `5,266` |
| **`0.20`** (`0.0100`) | `100` | `1.010` | `0.503` (`49.7%` bias) | `15` | **`587`** / `1,758` |
| **`0.30`** (`0.0225`) | `20` | `0.460` | `0.315` (`68.5%` bias) | `45` | `2,053` / `6,149` |
| **`0.30`** (`0.0225`) | `50` | `1.151` | `0.535` (`46.5%` bias) | `12` | `484` / `1,449` |

*Operational kill implication:* In hexaploid wheat (`16 Gb` genome), typical `20–50M` paired-end MNase reads/rep yield `n_rep < 1` allele-informative `147±5 bp` dyads per `145 bp` intronic window—making BOTH OLS (`>99%` attenuation) and IV (`N_req > 10^6`) mathematically unidentifiable without ultra-deep (`>500M–1B` PE reads/rep) or targeted-capture maps!

### 4.3 Geometric Proof of the `±73 bp` MNase `AT|TA` Cleavage-Edge Artifact

Inspect Astra's exact `EXP-4` coordinates:
- **Indel location:** **`[-110.5, -70.5]`** relative to the `3'ss` acceptor bond.
- **Physical dyad scoring interval:** **`[-260.5, -115.5]`**.

Compute the `3'` MNase cleavage boundary (`x + 73.5 bp`) for any `147 bp` nucleosome whose dyad $x$ lies in **`[-184.0, -144.0]`** (the central third of Astra's physical scoring interval!):
$$x \in [-184.0,\,-144.0] \;\Longrightarrow\; x_{\text{cut},3'} = x + 73.5 \in \mathbf{[-110.5,\,-70.5]}!$$
**The `4–6 bp` indel sits DIRECTLY ON TOP OF the `3'` MNase `AT|TA` cut edge of every nucleosome centered in `[-184, -144]`!** Recall that `pos_lab` (`pos_lab_spec_and_calibration.md` §2.2) empirically measured a **`27.2×`** `P_coh` MNase cut-site artifact at `±73 bp` on Human `GSE36979`. Thus inserting or deleting `4–6 bp` inside `[-110.5, -70.5]` shifts observed MNase fragment ends—and hence estimated dyad midpoints—by `2–5 bp` **purely via local `AT|TA` nuclease preference**, even if the physical histone octamer never moved!
- **Required fix:** Either (a) use chemical dyad cleavage (`H4S47C`/`H3Q85C`, cleaving at dyad `±2/±5 bp`, completely blind to `±73 bp`), OR (b) mask dyads whose `±73 bp` cut sites overlap `[-117.5, -63.5]` (removing `[-191, -137]` from `[-260.5, -115.5]`, which discards `37%` of the window and drops `n_rep` proportionally) PLUS verify zero shift on naked-DNA MNase libraries!

---

## 5. `EXP-5` 4-Way DiD Variance Inflation & `C_gyre` Fixed-Lag Power

### 5.1 Exact `8×` Variance Inflation Proof on $t \sim 0.05$ Branches

Trace every difference in Astra's `EXP-5` estimand:
$$\theta = \bigl[\Delta F(\text{conv loss}) - \Delta F(\text{conv ret})\bigr] - \bigl[\Delta F(\text{nonconv loss}) - \Delta F(\text{nonconv ret})\bigr],$$
where $F = z_{3'} - \overline{z_{5'}}$ (inward `[+56, +202]` minus mirrored outward `[-202, -56]`) and $\Delta F = (F_{\text{end}} - F_{\text{start}})_{\text{focal}} - (F_{\text{end}} - F_{\text{start}})_{\text{sister}}$.
1. **Single flank, single neutral branch ($t$):** $\operatorname{Var}(\Delta z) = V_{\text{br}}(t) = 2(1 - e^{-ct})\,\sigma_z^2$.
2. **Inward minus outward flank ($F = z_{3'} - \overline{z_{5'}}$):** two disjoint flanks $\implies \operatorname{Var}(\Delta F_{\text{1-br}}) = 2\,V_{\text{br}}(t)$.
3. **Sister-differenced ($\Delta F$):** two independent post-split branches $\implies \operatorname{Var}(\Delta F) = 4\,V_{\text{br}}(t)$.
4. **4-arm Difference-in-Differences ($\hat{\theta}$) with $N_{\text{arm}}$ independent graph components per arm:**
   $$\operatorname{Var}(\hat{\theta}) = \frac{4}{N_{\text{arm}}}\,\operatorname{Var}(\Delta F) = \frac{16}{N_{\text{arm}}}\,V_{\text{br}}(t) = \mathbf{8\times}\ \text{the variance of a 1-arm paired-branch contrast}\ \left(\frac{2\,V_{\text{br}}(t)}{N_{\text{arm}}}\right)$$
   (and **`16×`** the variance of a single-flank single-branch change; even if the 6 intact/retained branches evolve at `0.5×` conserved substitution rate, total variance is still $\frac{10}{N_{\text{arm}}} V_{\text{br}}(t) = \mathbf{5\times}$!).

**Exact `2-df`, `80%`-power ($\alpha = 0.05$) Sample-Size Floor (`K2P κ=4`):**

| Post-Loss Branch $t$ | Neutral Erasure $E(t)$ | Initial Asymmetry $\mu_0$ | Required $N_{\text{arm}}$ PER ARM (`16×` equal / `10×` conserved) | Total Independent Pair-Networks Across 4 Arms |
|---:|---:|---:|---:|---:|
| **`0.05`** | `8.00%` | `0.15 SD` | **`171,384`** / `107,115` | **`685,536`** / `428,460` |
| **`0.05`** | `8.00%` | `0.25 SD` | **`61,698`** / `38,561` | **`246,793`** / `154,246` |
| **`0.10`** | `15.35%` | `0.15 SD` | **`89,260`** / `55,788` | **`357,042`** / `223,151` |
| **`0.10`** | `15.35%` | `0.25 SD` | **`32,134`** / `20,084` | **`128,535`** / `80,334` |

Against a total upper planning pool of `11,000–30,000` *unfiltered* CTCF births + losses before pair-matching, graph-collapse, and `4`-arm stratification, **`EXP-5` is underpowered by `10×–50×` for sequence-evolutionary decay.**

### 5.2 `C_gyre` Fixed-Lag Power & Linker-Jitter Collapse

In `pos_lab/profiles.py:220–245`, `cross_gyre_coherence` computes:
$$C_{\text{gyre}}(\Delta) = \frac{\sum_x \sum_{b \neq b'} z_b(x)\,\overline{z_{b'}(x+\Delta)}}{\sum_x \sum_{b \neq b'} |z_b(x)|\,|z_{b'}(x+\Delta)|}.$$
Two fatal obstacles block `EXP-5`'s use of `C_gyre` to measure long-range array propagation:
1. **Exponential coherent decoherence under natural linker jitter ($\sigma_{\text{step}}$):** Because `C_gyre` correlates *coherent* projections $z_b(x)$ and $\overline{z_{b'}(x+\Delta)}$ across a full nucleosome repeat lag $\Delta \approx 185\ \text{bp}$, any per-step linker-length dispersion $\sigma_{\text{step}}$ attenuates the numerator by $\exp(-2\pi^2 \sigma_{\text{step}}^2 / 10.3^2)$:
   - $\sigma_{\text{step}} = 3.0\ \text{bp} \implies 18.7\%$ retained;
   - $\sigma_{\text{step}} = 4.0\ \text{bp} \implies \mathbf{5.10\%}$ retained;
   - $\sigma_{\text{step}} = 5.0\ \text{bp} \implies \mathbf{0.955\%}$ retained;
   - $\sigma_{\text{step}} = 8.0\ \text{bp}$ (typical mammalian `NRL` dispersion; in `pos_lab` Human H4S47C calibration `sigma_step` hits its upper bound!) $\implies \mathbf{6.74 \times 10^{-6}}$ (`0.00067%` retained — total coherent annihilation!).
2. **Missing API inference:** `pos_lab.profiles.cross_gyre_coherence` only returns the argmax `{"peak_abs_c_gyre", "peak_delta_bp", "phase_jump_deg"}` over `[nrl_min_bp, nrl_max_bp]`—it implements **zero fixed-lag point estimator, zero block-bootstrap CI, zero null p-value, and zero two-arm difference test**.

---

## 6. Exact `pos_lab` & `choice_lab` Code-Interface & Pass-44/45 Steer Matrix (`Steers 221–240`)

### 6.1 Governance State Progression: Pass 44 (`a987337`) → Remediation (`0853252`) → Pass 45 Clearance (`464aece`)

Verified directly against `git log` and `docs/audit/AUDIT_LOG.md:4967–5023`:
- **Pass 44 (`341052c`/`d080eb4`, commit `a987337`):** Cleared low-level `pos_lab` primitives (`masking_gls`, `incoh_power` on gap-free windows, `disk_tost_equivalence`, `fieller_phase_ci`, `fit_overdispersed_null_and_scan_91freq` sandwich/on-band, `StratifiedTwinMatcher` point estimate, `evaluate_q1_adaptive` with blocks/gap-free, `self_calibrate` with explicit DEV chrom lists), while **blocking** `fit_tss_dual_barrier`, `evaluate_q2_q3_array`, `profiles_from_stft_km`, `calibrate_template_from_fasta` (missing split guard), `evaluate_q4_shl_deconvolution` (withdrawn on real DNA), and `StratifiedTwinMatcher` block covariance (`Steers 221–229` `[BLOCKING]`, `230–236` `[WORDING]`).
- **Pass 45 (`464aece`, auditing remediation commit `0853252`, `AUDIT_LOG.md:4967–5023`):** **CLOSED all 16 Pass-44 steers (`221–236`)** and **CLEARED `pos_lab` (`Q1`, `Q2`, `Q3`, `profiles_from_stft_km`, `KM-8`, `TOST`, `Fieller`, `91-freq scan`, `StratifiedTwinMatcher`, `self_calibrate`) for Tier-1 organism tracks** (splitting `profiles.py` out at `437 LOC`; all 8 `pos_lab/*.py` modules $\le 674\ \text{LOC}$), subject to **4 new Pass-45 conditions (`Steers 237–240`)**:
  - **`Steer 237 [BLOCKING — Exp T-TSS +1/−1/NFR-width claims & Q2 boundary rule]`:** Smooth broad humps/dips (`200 bp`) still trigger false `RESOLVED` calls in `fit_tss_dual_barrier` (`75/120`) and `Q2` (`5/10`, always with `Q3 == UNRESOLVED_BOUNDARY`). Therefore: (a) `+1`, `−1`, and `NFR`-width claims from `fit_tss_dual_barrier` remain **HELD** pending fix; and (b) **do NOT interpret `Q2` whenever `Q3` is `UNRESOLVED_BOUNDARY`**.
  - **`Steer 227` (closed by withdrawal):** `evaluate_q4_shl_deconvolution` **remains WITHDRAWN on real DNA** (`WITHDRAWN_REQUIRES_DYAD_BASELINE`).
  - **`Steer 238 [WORDING]`:** Opposite-barrier correction in `fit_tss_dual_barrier` lacks a dedicated `p_minus1` unit test; commit mutation script before claiming mutant counts.
  - **`Steer 239 [WORDING]`:** `calibrate_template_from_fasta` accepts non-canonical contig aliases (`NC_000002.12`, `chr2_KI270715v1_random`) under `assembly="hg38"` and disables guards if `forbidden_chroms=[]` on an unregistered assembly. Register each Tier-1 organism's split using its FASTA's exact sequence names before reading!
  - **`Steer 240 [WORDING]`:** `mr = 20` `KM-8` vs legacy rejection counts are seed-dependent (`1/72` `KM-8` `|z|>3` across 12 alternate seeds; `3.8–4.7×` reduction vs legacy). Quote counts as seed-specific.
- **`choice_lab/` (`projector.py` `1,442 LOC`, `likelihood.py` `1,595 LOC`, `clustered_cv.py` `2,683 LOC`):** Frozen & cleared across Passes 36–43 (zero drift since `8d77581`). *(Note: conceptual shorthand names like `ConditionalLogitChoice`, `run_91freq_rival_grid`, or `grouped_cv_delta_ll` do NOT exist in `choice_lab`; exact verified symbol names are listed below.)*

### 6.2 Function-by-Function Clearance & Experiment Compatibility Matrix

| Module & Exact Verified Symbol | Pass-44 Status (`a987337`) | Pass-45 HEAD Status (`464aece` / `0853252`) | Applicable Pass-44/45 Steers & Caveats | Used By (`EXP-1`..`5`) & Exact Fit |
|---|---|---|---|---|
| **`choice_lab.likelihood`** `ChoiceDataset` / `build_choice_dataset(y, set_sizes, *, offsets=None, support_mask=None, weights=None, set_ids=None, plant_ids=None, block_ids=None)` | **CLEARED** (Pass 43) | Unchanged (**CLEARED**) | Frozen; **`offsets` natively supported & hashed in `support_fingerprint`** | **`EXP-1`** (mutation-supply log-offset: **READY**), **`EXP-2`** (matched intron risk sets: **READY**) |
| **`choice_lab.likelihood`** `fit_conditional_choice(dataset, X, *, family='bernoulli', l2_penalty=0.0, method='newton', ...)` & `FitNullOnceScanner` (`scan_frequency`, `scan_grid`, `orthogonalize_in_w_metric`) | **CLEARED** (Pass 43) | Unchanged (**CLEARED**) | Refuses `term_type='interaction'` on fixed null (`ValueError`); requires `scan_interaction_with_per_freq_main_effect` | **`EXP-1`** (**READY**); **`EXP-2`** (requires per-freq interaction wrapper across 91 freqs — **NOT YET WRAPPED**) |
| **`choice_lab.likelihood`** `scan_interaction_with_per_freq_main_effect(dataset, X_nuisance, frequency, Z_main, Z_interaction, ...)` | **CLEARED** (Pass 43) | Unchanged (**CLEARED**) | Single-frequency refit of `[X_nuisance, Z_main(f)]`; no 91-freq OOF CV / simultaneous-bootstrap loop built in | **`EXP-2`** (single-freq primitive ready; needs 91-freq OOF harness), **`EXP-5`** (reciprocal gain interaction) |
| **`choice_lab.projector`** `build_competitor_grid(...)`, `BatchProjector(freqs, *, channel='WW-SS', is_half=False, win_bases=None, protected_base_span=..., ...)` | **CLEARED** (Pass 43) | Unchanged (**CLEARED**) | `91` freqs (`14` ON + `77` off-band; `76` live 1-df on `is_half=False`); symmetric full-window DPSS only | **`EXP-1`** (`win_bases=147`, centered at `+129`, `protected_base_span=None`: **READY**); **`EXP-2`** (**NOT SUITABLE** for separate half-flanks—use `PrefixSumMultiHoleGLS`) |
| **`choice_lab.clustered_cv`** `assign_buffered_block_folds`, `run_three_model_cv`, `paired_oof_two_way_inference`, `simultaneous_specificity_test`, `enforce_group_count_policy` | **CLEARED** (Pass 43) | Unchanged (**CLEARED**) | Hard `<20` group guard (`mode='panel_restricted'`); `validate_model3_design` enforces `l2_pos > 0` & forbids joint harmonic+saturated fit | **`EXP-1`** (**READY**), **`EXP-2`** (needs interaction-aware `Z_main(f)` in M1/M2 across 91 freqs) |
| **`pos_lab.masking_gls`** `PrefixSumMultiHoleGLS(t_coords, freqs, *, taper='hann', nw=1.0, weights=None)` & `stft_profile_multi_hole(...)` | **CLEARED** (gap-free windows) | **CLEARED** (gap-safe, `NaN` preserved; Steer 225 closed) | Natively computes shared-origin `z_L, z_R` with separate `[1, u, u^2]` detrending! | **`EXP-1`..`EXP-5`** (**READY**; primary projector for `EXP-2` `z_L, z_R`!) |
| **`pos_lab.incoh_power`** `stft_km_incoh_profile(...)`, `compute_km_incoh_contrast(...)`, `compute_coding_sentinel(...)` | **CLEARED** (gap-free windows) | **CLEARED** (`p0_invalid_triggered` added; Steers 225, 233 closed) | **Steer 233/240:** `KM-8` retains small positive offset (`+1.1z` human / `+1.2z` yeast; `1/72` `|z|>3` across 12 alt seeds) — report "much reduced" vs legacy, not "zero" | **`EXP-1`, `EXP-2`, `EXP-3`, `EXP-5`** (**READY** with Steer 233/240 wording) |
| **`pos_lab.profiles`** `evaluate_q1_adaptive(profiles, *, nrl_bp=186.0, ...)` | **CLEARED** (with blocks, gap-free) | **CLEARED** (`NaN`-aware, `UNRESOLVED_NO_BLOCKS`; Steers 222, 225, 232 closed) | **Steer 232:** report all channels (incl. conflicting `q_incoh` vs `p_coh`) | **`EXP-1`, `EXP-3`, `EXP-5`** (**READY**) |
| **`pos_lab.profiles`** `profiles_from_stft_km(...)` | **BLOCKED** (Steers `224, 225`) | **CLEARED** (unified public builder, `include_p_coh=False`; Steers `224, 225` closed) | Builds matching block arrays for every fitted channel | **`EXP-1`, `EXP-3`, `EXP-5`** (**READY**) |
| **`pos_lab.profiles`** `cross_gyre_coherence(z_blocks, x_bp, *, valid_mask=None, nrl_min_bp=135.0, nrl_max_bp=235.0)` | Descriptive only (no CI/p) | `NaN`-aware, descriptive only (no CI/p) | Scans argmax only; zero fixed-lag test, zero block CI/null, severe $\sigma_{\text{step}}$ decoherence | **`EXP-5`** (**INSUFFICIENT** without new fixed-lag inference module & linker-jitter check) |
| **`pos_lab.array_fit`** `evaluate_q2_q3_array(...)` | **BLOCKED** (Steers `222–225`) | **CLEARED w/ Steer 237 condition** (`NRL [135,235]`, `UNRESOLVED_NO_BLOCKS`, `UNRESOLVED_BOUNDARY`; Steers `222–225` closed) | **Steer 237:** do **NOT** interpret `Q2` when `Q3 == UNRESOLVED_BOUNDARY`; **Steer 231:** Q3 = sequence-array period $\neq$ physical dyad spacing | **`EXP-3`, `EXP-5`** (**READY** as secondary diagnostic strictly obeying Steer 237) |
| **`pos_lab.array_fit`** `fit_tss_dual_barrier(...)` | **BLOCKED** (Steers `221, 222, 225`) | **HELD on `+1/−1/NFR` claims (`Steer 237`)** (cleared for `DEV` sandbox only; Steers `221, 222, 225` closed) | **Steer 237 `[BLOCKING]`:** broad `200 bp` humps yield `75/120` false `RESOLVED`; **Steer 238:** add `p_minus1` test | Not primary for `EXP-1`..`5` (Exp T-TSS only; **DO NOT CLAIM** `+1/−1/NFR` until Steer 237 closes) |
| **`pos_lab.array_fit`** `evaluate_q4_shl_deconvolution(...)` | **BLOCKED / WITHDRAWN** (Steer `227`) | **WITHDRAWN on real DNA** (returns `WITHDRAWN_REQUIRES_DYAD_BASELINE`; Steer `227` closed by withdrawal) | **Steer 227:** fails on real dyads (`32–34 bp` outer-gyre baseline) — **DO NOT CALL** | **BANNED** across `EXP-1`..`EXP-5` |
| **`pos_lab.self_calibrate`** `calibrate_template_from_fasta(fasta_path, *, dev_chroms, assembly=None, forbidden_chroms=None, ...)` | **BLOCKED** unless explicit `dev_chroms` (Steer `226`) | **CLEARED w/ Steer 239 split rule** (`dev_chroms` + `SEALED_CHROMS_BY_ASSEMBLY` enforced; Steers `226, 234` closed) | **Steer 239:** register splits using FASTA's exact contig names (aliases like `NC_000002.12` bypass `hg38` names); never pass empty `forbidden_chroms` on unregistered assembly | **`EXP-1`..`EXP-5`** (**READY** once FASTA-native split is registered per Steer 239) |
| **`pos_lab.inference_bounds`** `disk_tost_equivalence(...)` & `tost_equivalence_1df(...)` | **CLEARED** | **CLEARED** | Disk around difference can hide cancelling signals; pair with arm-specific & `KM-8` bounds | **`EXP-1`..`EXP-5`** (**READY**) |
| **`pos_lab.inference_bounds`** `fieller_phase_ci(theta, cov, *, df=None, alpha=0.05, method='hotelling')` | **CLEARED** (note Steer 236) | **CLEARED** (default `'hotelling'`, `T2 > crit_2df`, `5.3%` null identifiability; Steer 236 closed) | Pass `method='hotelling'` explicitly if ever pinning `a987337` | **`EXP-1`, `EXP-2`, `EXP-4`** (**READY**) |
| **`pos_lab.inference_bounds`** `StratifiedTwinMatcher` (`match_local_band`, `_finalize`) | Point estimate **CLEARED**; block cov **BLOCKED** (Steer `229`) | **CLEARED** (explicit `node_block_ids`/`event_block_ids` required; `block_ids` raises `ValueError`; Steer `229` closed) | Exact invariance verified for sorted vs permuted events | **`EXP-3`, `EXP-5`** (**READY**) |
| **`pos_lab.inference_bounds`** `fit_overdispersed_null_and_scan_91freq(...)` | Sandwich & `p_fwer_on` **CLEARED** (note Steer 236) | **CLEARED** (`p_f0_clustered` primary; `p_f0_lrt_unclustered_diagnostic` renamed; Steer 236 closed) | NEVER gate on `p_f0_lrt_unclustered_diagnostic` (ignores blocks & quasi-$\phi$) | **`EXP-3`, `EXP-5`** (**READY** using `p_f0_clustered` / `p_sandwich` / `p_fwer_on` only) |

### 6.3 Direct Line-by-Line Answers on `choice_lab` & Modular Helper LOC Budget (`<= 700 LOC` Rule)

1. **Does `ChoiceDataset` / `fit_conditional_choice` accept a fixed `offset` vector (`EXP-1`)?**
   - **YES — already implemented and cleared!** `choice_lab/likelihood.py:499` (`ChoiceDataset.offsets: np.ndarray`, shape `(N,)`, passed via `build_choice_dataset(..., offsets=...)` at `:568/:572`) is added directly to `eta = dataset.offsets + X_arr @ b` in `fit_conditional_choice` (`:816, :874, :964`), evaluated in `run_three_model_cv` (`clustered_cv.py:923, 941, 974`), and hashed into `ChoiceDataset.support_fingerprint()` (`likelihood.py:526`). Zero edits to `choice_lab/` are needed for `EXP-1`!
2. **Does `choice_lab` support cross-flank complex product $J = z_L \overline{z_R}$ across the `91`-frequency rival grid (`EXP-2`)?**
   - **NO — two missing modular pieces (neither requires mutating frozen `choice_lab/`):**
     - `projector.py` has no split-flank `(z_L, z_R)` projector and no analytical $O(L)$ synonymous-codon residualizer (`mu_syn,L`, `mu_syn,R`, `J_syn`, `J_AA`, `J_cross`). Build on cleared `pos_lab.masking_gls.PrefixSumMultiHoleGLS` directly!
     - `likelihood.py:1322` (`scan_interaction_with_per_freq_main_effect`) handles one frequency at a time for in-sample Rao score tests, whereas `EXP-2` also needs a **91-frequency per-frequency-main-effect OOF CV loop** feeding per-set `Delta_LL` into `clustered_cv.simultaneous_specificity_test`.
3. **Exact Missing Helper Modules & Modular LOC Budgets (`AGENTS.md` §2 Rule 12: `<= 700 LOC` Target):**

| Surviving Track | Missing Modular Helper Files (All External to Frozen `choice_lab/` & `pos_lab/`) | Estimated LOC | Hard Split Compliance |
|---|---|---:|---|
| **`EXP-1`** (1-SNV CTCF birth — **Top Candidate**) | `exp1_ancestral_riskset.py` (ZF4–ZF7 $\Delta\text{PWM} \ge 6\text{--}8$ bit risk-set enumeration, exact 3-mer/CpG matching, `[-250,+250]` secondary-motif filter, disjoint-flank mutation-supply `offsets`) + `exp1_choice_runner.py` (`BatchProjector` `[+56,+202]`/`[-202,-56]` + `choice_lab` 3-model CV, rare-vs-fixed contrast, `disk_tost_equivalence`, broken oracle, Stipulation-S1 plots) | `~380 LOC` + `~340 LOC` = **`~720 LOC`** | `<= 380 LOC/file` (PASS) |
| **`EXP-2`** (Prospective exon seam $J_{\text{syn}}$ — **Rescued Candidate #2**) | `exp2_syn_cross_projector.py` (`is_half=True` `PrefixSumMultiHoleGLS` on `[-72,-7]`/`[+7,+72]` & `±20 bp` ESE `[-72,-21]`/`[+21,+72]`, closed-form $O(L)$ GC3-matched $\mu_{\text{syn},L}, \mu_{\text{syn},R}$, $J_{\text{syn}}/J_{\text{AA}}/J_{\text{cross}}$, frame-preserving `+3/+6/+9/+12/+15 bp` shift ladder) + `exp2_interaction_91freq_cv.py` (91-freq per-freq main-effect OOF CV + `simultaneous_specificity_test` + helix broken oracle) | `~460 LOC` + `~480 LOC` = **`~940 LOC`** | `<= 480 LOC/file` (PASS) |
| **`EXP-4`** (Conditional ONLY if deep chemical/allele-resolved maps exist) | `exp4_dyad_iv_estimator.py` (3-way split-replicate / 6-perm U-stat complex IV regression, weak-IV $F_{\text{1st}}$ gate, `[-191,-137]` MNase cut-edge mask, `disk_tost_equivalence` against `0` and `1`) | **`~450 LOC`** | `<= 450 LOC/file` (PASS) |
| **`EXP-3` & `EXP-5`** | **DO NOT BUILD** unless deep-branch (`t >= 0.30+`) / >`10^4`-arm cohorts are first proven to exist (SNR and `8×` DiD variance walls kill both on mammalian `t ~ 0.05` branches). | `0 LOC` (deferred/killed) | N/A |

---

## Summary of Binding Mathematical Recommendations for Stage C Triage

1. **Advance `EXP-1` ONLY with Core ZF4–ZF7 $\Delta\text{PWM} \ge 6\text{--}8$ Bit Stratification + Disjoint-Flank `offsets` + `3'`-vs-`5'` & Rare-vs-Fixed Contrasts:** Otherwise weak peripheral proto-motifs re-inject `Pich 2018` trans-imprinting and `Katainen 2015` hypermutation before the SNV occurs. `choice_lab` already supports everything needed cleanly.
2. **Advance `EXP-2` ONLY with Exact $O(L)$ Synonymous-Residual $J_{\text{syn}}$, `J_AA` Nuisance Control, `±20 bp` ESE Mask, `is_half=True` Integer Steps, and Frame-Preserving `+6/+9/+12/+15 bp` Shifts:** Raw $J$ and `+5/+10 bp` shifts fail mathematically on `10.8 bp` $\alpha$-helices (`-0.87 dB`, `z = -37/+46` surviving 100% of AA-preserving shuffles) and `3.00 bp` reading-frame jumps.
3. **Kill or Demote `EXP-3` and `EXP-5` on Mammalian `t ~ 0.05` Branches:** Neutral `WW-SS` erasure (`6.5%–8.0%`) cannot clear `80%` power below `~10k–43k` pairs/arm (`EXP-3`) or `~62k–171k` pair-networks/arm (`EXP-5`, `8×` DiD variance inflation), and `EXP-3` is overwhelmed `2×–6.5×` by `1–2 bp` boundary jitter while `EXP-5` `C_gyre` is annihilated by $\sigma_{\text{step}} \ge 4\ \text{bp}$ linker dispersion.
4. **Gate `EXP-4` Strictly on Empirical $n_{\text{dyad}} \times N_{\text{loci}}$ IV Depth & Chemical/Cut-Masked Maps:** Replace OLS with 3-replicate complex IV to eliminate false `pure-trans` TOST verdicts from EIV attenuation, and resolve the `±73 bp` MNase cut-edge overlap between indels in `[-110.5,-70.5]` and dyads in `[-184,-144]`.
5. **Respect Pass-45 Clearance Boundaries (`464aece`, `Steers 221–240`):** `pos_lab` (`Q1–Q3`, `profiles_from_stft_km`, `KM-8`, `TOST`, `Fieller`, `91-freq scan`, `StratifiedTwinMatcher`, `self_calibrate`) is now **CLEARED** for Tier-1 organism tracks (`Steers 221–236` closed), with four active rules: (a) never interpret `Q2` when `Q3 == UNRESOLVED_BOUNDARY` and never claim `fit_tss_dual_barrier` `+1/−1/NFR` positions until **`Steer 237`** closes; (b) never invoke `Q4` on real DNA (**`Steer 227`**, withdrawn); (c) register FASTA-native split names for `calibrate_template_from_fasta` (**`Steer 239`**); and (d) never gate on `p_f0_lrt_unclustered_diagnostic` (**`Steer 236`**).
