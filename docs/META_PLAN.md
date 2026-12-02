# WEFT Adventures — Master Meta-Plan & Multi-Track Governance Protocol

*Created 2026-12-01. Grounded empirically in `WEFT v1.0.0`'s 6-pass / 19-steer cross-model audit history (`docs/adversarial_audit_account.md`, `docs/interim_audit.md`) and `docs/DEV_INSIGHTS.md`. Every individual track plan and spin-off repository derives strictly from this constitution.*

---

## 1. Core Philosophy: Consolidated 2-Engine Focus + Rigour-First Audit Gates

*Updated 2026-12-02 after 3 clean Stage-1 fast-kills (`weft-chimera` @ `CP1`, `weft-microbe` @ `CP1`, `weft-epidemiology` @ `CP0`).*

The fast-kill funnel worked as designed—exposing fixed-offset jitter limits, raw-scale nonlinear-additive illusions, spatial-ACF/clonal $N$ collapse, and niche-value bars in $< 48\text{ hours}$ with zero Stage-2 Rust bloat and zero AWS spend. The portfolio is now consolidated around **two active flagship engines** backed by `WEFT v1.0.0`'s validated mutagenesis results:

1. **Main Publication Engine — `weft-audit`:** Universal **4-Floor Sequence-Model Error-Benchmarking & Diagnostics Suite** (`pip install weft-audit`) auditing competing SOTA models in their natural habitats across 6 canonical genomic domains (absorbing the model-auditing subcomponents of `weft-rna`, `weft-ribo`, and `WEFT-TSS`).
2. **Biological Credibility & Moonshot Hedge — `weft-phase`:** Map-free nucleosome rotational & jitter-invariant `S_cross(f)` geometry (closing Steer 9 on human chemical dyads `GSE296340`, feeding `weft-audit`'s chromatin habitat, and retaining full upside if breaks/TEs/Tree-of-Life turn into a co-headline or standalone blockbuster).

- **Standing rule across all tracks:** **ZERO CRISPR real-data analyses** (no Cas9/Cas13/PAM/editing mechanics).

---

## 2. Repository & Engine Architecture Decision

### The Verdict: Frozen `WEFT v1.0.0` + Zero-Fork Stage 1 + Shared `weft-core` vs. Sovereign Specialized Engines in Stage 2

Do **NOT** develop extensions inside `~/code/WEFT`, and do **NOT** copy-paste `WEFT/rust/src/` into 7 separate repos.

| Layer | Repository Path(s) | Exact Role & Rules |
|---|---|---|
| **Layer 0: Frozen Foundation** | `~/code/WEFT` (`v1.0.0` tag) | **STRICTLY FROZEN** on `main` (except `adventures/`). Keeps the 6-pass-audited Technical Report, figures, parity tests, and Track B collaborator handoff 100% reproducible and untangled from new development. |
| **Layer 1: Stage-1 Fast-Kill Research Repos (ALL 7 Tracks)** | `~/code/weft-chimera`<br>`~/code/weft-audit`<br>`~/code/weft-ribo`<br>`~/code/weft-forensics`<br>`~/code/weft-phase`<br>`~/code/weft-microbe`<br>`~/code/weft-rna` | **Zero Rust forks during Stage 1 (CP0–CP1)!**<br>• **Tracks 1 (`Chimera`), 4 (`Forensics`), 6 (`Microbe`), 7 (`RNA`)** invoke the **frozen `WEFT v1.0.0` binary** directly + thin Python pre/post wrappers.<br>• **Tracks 2 (`Audit`), 3 (`Ribo`), 5 (`Phase`)** run Day 0–2 kill-gate pilots in fast NumPy/SciPy Python prototypes (+ frozen `weft` where applicable).<br>If a track dies at CP1, it becomes a clean, zero-sunk-cost negative-result archive with zero Rust bloat left behind. |
| **Layer 2A: Shared Upgraded Rust Crate (Stage-2 Survivors Only)** | `~/code/weft-core` *(spawned ONLY after Stage-1 survivors are known)* | Clean extraction from `WEFT v1.0.0`'s verified `rust/src/` implementing **shared $A=4$ upgrades** needed across surviving Class-A tracks (`Audit`, `Chimera`, `Forensics`, `Microbe`, `RNA`):<br>• Multi-word `[u64; W]` bit-packing (`L <= 128/256/512`)<br>• Dynamic sparse `u32` strata (`S <= 65,536`)<br>• Block/cluster-aware stratified Westfall–Young permutations (`--block-col`)<br>• Exact GLM score residuals & Fisher weights (Gaussian+SE, Bernoulli, Poisson, NB, Beta-Binomial)<br>• PyO3/maturin Python bindings<br>**Why one shared crate (never copy-pasted)?** WEFT v1's #1 audit lesson (`adversarial_audit_account.md`): *"A fix does not transfer by itself to sibling code."* One audited `weft-core` pinned by exact git commit/tag in each research repo eliminates cross-repo bug divergence. |
| **Layer 2B: Sovereign Specialized Engines (Stage-2 Survivors Only)** | Inside `~/code/weft-phase` & `~/code/weft-ribo` *(if they pass CP1!)* | Truly distinct mathematical data structures live in their own sovereign Rust crates (optionally depending on `weft-core` only for `gpd`/`eb` utilities) so they never bloat `weft-core`:<br>• **`weft-phase`:** Slepian multi-taper FFTs, $S_{\text{cross}}(f)$, circular von Mises mixtures, STFT envelopes, synonymous-codon nulls.<br>• **`weft-ribo`:** Mixed-radix 3-bit 6-class / 5-bit 20-AA codon packing $\times$ 2-bit downstream nucleotide packing, circular-shift transcript nulls. |

---

## 3. Cross-Model Adversarial Audit Protocol & The `AUDIT_DEBT` State Machine

### 3.1 Roles (Identical to WEFT v1, Formalized for Multi-Track Scale)
- **Director & Filter — O.J.R. (Human):** Owns scientific direction, passes handoff packets between Neon and Fable, intervenes on Fable's steer tags only where needed (overriding a `BLOCKING` / `WORDING` tag or marking a steer `WAIVED (O.J.R.)` to filter Claude's fussiness; untouched steers keep Fable's tag), and controls when `AUDIT_DEBT` is cleared.
- **Implementer — Gemini Neon:** Designs/writes code, runs null gates and benchmarks, maintains `ROADMAP.md` and `AUDIT_STATE.md`, and **HARD-HALTS whenever `AUDIT_DEBT = RED`**.
- **External Auditor — Claude Fable (Read-Only):** Audits named commits against code and result files, tracks unread files explicitly, verifies prior steers before inspecting new work, and logs numbered steers in `docs/audit/AUDIT_LOG.md`.

### 3.2 Empirical Audit Cadence (Calibrated Directly from WEFT v1's 6 Passes / 19 Steers)

In WEFT v1 (`docs/adversarial_audit_account.md`), 19 steers landed across 6 passes over 2 active days—catching **zero arithmetic bugs** and **19 semantic/statistical/design faults** (pooled-vs-stratified mismatch repeated across sibling modes, checks that could not fail, unmeasured periods claimed as confirmed, low Fisher power called "zero blind spots", 50:50 refit-variance doubling, hard-coded script branches, and split burnout by Pass 4).

Accordingly, every track is divided into **5 Mandatory Audit Checkpoints (`CP0`–`CP4`)** plus **hard quantitative debt triggers**:

| Checkpoint | When It Fires | What Claude Fable Audits | Mandatory Hard Stop Until Cleared |
|---|---|---|---|
| **`Pre-CP0` — Scope & Direction Review *(Recommended)*** | Before writing `CP0` code/manifests | Track scope, biological hypotheses, split strategy, baseline definitions, and whether pre-registered gates are actually satisfiable (learned from `weft-epidemiology` Pass 1!). | **NO `CP0` data staging or null coding** until scope is signed off. |
| **`CP0` — Design, Splits & Null-Oracle Lock** | End of Day 0 (before touching positive real data) | Mechanistic win/lose spec; SHA256-hashed **`DEV` / `VAL_DEV` / `VAULT_FINAL` 3-way splits**; real-genome exchangeable null panel + **oracle-fail checks** (proving broken stats fail!); post-filter `N` / `ACF` / `MDE_80%`; comparator sanity check. | **NO positive real-data discovery runs** until `CP0` clears. |
| **`CP1` — 48-Hour Kill-Gate Smoke Verdict** | End of Days 1–2 (Zero-Rust Smoke Panel) | Real-data smoke results on `DEV` split; exact pre-registered Kill Criteria evaluation; confounder checks; Go / Pivot / Kill decision. | **NO new Rust engine engineering & NO heavy data downloads** until `CP1` clears. |
| **`CP2` — Core Engine & Sibling-Mode Parity** | After Stage-2 Rust/Python engine build (`weft-core` or specialized crate) | Every new statistical mode + **sibling-code consistency check** (verifying fixes transferred across `discrete`/`factorial`/`continuous`/`spectral`!); numerical parity (`< 1e-8`); E6 multi-screen real-genome BH calibration. | **NO full-scale discovery sweeps** until `CP2` clears. |
| **`CP3` — Full Discovery, Comparators & Power Bounds** | After full `DEV` + `VAL_DEV` discovery & comparator runs (pre-unseal) | All discovery hits, confounder ablations, power certificates (`W`, `MDE_80%`), comparator runs; verify **zero hard-coded branches** and every number written by runnable code; verify `ROADMAP.md` purged of superseded claims. | **NO unsealing of `VAULT_FINAL`** until `CP3` clears. |
| **`CP4` — `VAULT_FINAL` One-Shot Confirmation + Sense & Equation Audit** | After single-shot untouched confirmation run + manuscript/figure draft | Untouched `VAULT_FINAL` confirmation results; **Sense Audit** (strict boundary between known vs. new biology, zero hype adjectives); **Methods-equation-to-code line-by-line check**; figure-to-artifact numerical verification. | **NO public release / Zenodo DOI / submission** until `CP4` clears. |

### 3.3 The Two-Vault Split Rule (Fixing WEFT v1's Pass-4 Split Burnout!)
In WEFT v1, adversarial audit follow-up requests gradually consumed every dev/test split by Pass 4 (forcing an emergency fresh confirmation run on untouched `chr20`/`chr18`). Every adventure repo MUST lock **three** disjoint splits on Day 0:
1. **`DEV`** (~40–50%): Fast iteration, Day 1–2 smoke panel, mechanism ablation.
2. **`VAL_DEV`** (~25–30%): Internal replication & responding to Fable's `CP1`–`CP3` audit follow-ups.
3. **`VAULT_FINAL`** (~25–30%, cryptographically hashed & physically locked): **NEVER touched for ANY reason until `CP3` is signed off.** Unsealed exactly **once** between `CP3` and `CP4`.

### 3.4 Automatic `AUDIT_DEBT` Triggers (Implementer Self-Enforcement Rules)

Every track repo contains a live **`AUDIT_STATE.md`** at the repo root (read first at the start of every Neon session!). Neon MUST flip `AUDIT_DEBT` to **`RED — HALT & REQUEST AUDIT`** immediately if **ANY** of the following becomes true:

1. **Checkpoint Boundary Reached:** Any milestone `CP0`, `CP1`, `CP2`, `CP3`, or `CP4` is complete.
2. **Volume Cap Exceeded (Between Checkpoints):** Since the last audited commit hash, Neon has written:
   - **$\ge 2$** new statistical tests / estimators / stratification modes, **OR**
   - **$> 500$ lines** of core statistical or evaluation code, **OR**
   - **$\ge 3$** distinct real-data benchmark/discovery tables.
3. **Claim Escalation:** Any biological or methodological claim is added, upgraded, or contradicted relative to `ROADMAP.md` (guarding against WEFT v1's *"enthusiasm outruns evidence at response time"* pattern!).
4. **Unresolved Steers:** Any prior steer is still marked `OPEN` (not yet `VERIFIED_CLOSED (Fable)` or `WAIVED (O.J.R.)`).

> **Strict Implementer Rule:** When `AUDIT_DEBT = RED`, Neon is **FORBIDDEN** from starting the next phase, launching new discovery sweeps, or writing new engine features. Neon may *only* clean up tests/reproducibility for the current commit, write the `AUDIT_HANDOFF` packet, and wait for O.J.R.'s curated steer response.

### 3.5 Frictionless Handoff Packet (Making Manual Orchestration Fast for O.J.R.)

Whenever Neon enters `AUDIT_DEBT = RED`, Neon creates a clean commit and writes **`docs/audit/HANDOFF_CP<N>.md`** (max 1 page) containing:
1. **Commit & Scope:** Exact commit hash, files changed since last audited commit, and **explicit list of files NOT touched** (so Fable knows exactly what to read and what to mark unread).
2. **Claims-to-Artifacts Ledger:** Every quantitative claim in this checkpoint mapped to `(exact_script.py, exact_output.json/tsv, line_number)` — proving zero hard-coded or stale numbers.
3. **Oracle-Fail Proof:** Exact command & output proving that each passing null/check *fails* when the safeguard is turned off.
4. **Known Weaknesses / Open Risks:** 2–3 places where Neon suspects a reviewer could still break the result.
5. **Copy-Paste Prompt for Claude Fable:** A ready-to-paste 5-line audit prompt naming the commit, `HANDOFF_CP<N>.md`, and previous steers to verify first.

### 3.6 3-Tier Steer Tags with Interventional O.J.R. Triage (Filtering Fussiness Cleanly)
Fable tags every steer `[BLOCKING]` or `[WORDING]` when logging it, and that tag stands by default. O.J.R. reads the pass and either passes it to Neon unchanged or intervenes on individual steers (re-tagging, or waiving). O.J.R. does not need to tag each steer explicitly; only overrides are recorded as O.J.R. decisions in `AUDIT_STATE.md`. The three tags:
- **`[BLOCKING]`** — Must be fixed in code/data, rerun, and re-verified by Fable before `AUDIT_DEBT` clears to `GREEN`.
- **`[WORDING]`** — Must tighten prose/claims/limitations honestly; no heavy rerun required.
- **`[WAIVED — O.J.R.]`** — Applied by O.J.R. only. Explicitly dismissed as low-signal fussiness with a 1-line rationale; logged permanently so Fable does not re-litigate it on future passes.

### 3.7 Post-Kill Mandatory `CP0` / `CP1` Safeguards (9 Empirical Rules From `weft-chimera`, `weft-microbe`, & `weft-epidemiology`)
Derived directly from `weft-chimera/KILL_REPORT.md`, `weft-microbe/KILL_REPORT.md`, and `weft-epidemiology/KILL_REPORT.md` (2026-12-01..02) and enforced across **all** active tracks before `CP0` closes:
1. **Mandatory `CP0` Post-Filter `N` & `MDE_80%` Power Pre-Check (`weft-chimera`):** Compute exact post-filter `DEV` sample size $N_{\text{dev}}$ (after splitting, mappability/repeat masking, and deduplication) and analytical/simulated `MDE_80%` *during `CP0`*. **Do NOT double-split** (e.g., odd chromosomes $\times$ donor subset simultaneously) unless $N_{\text{dev}} \ge 10{,}000$; never run a blind 9-df whole-matrix scan on $N_{\text{dev}} < 2{,}000$ without switching to targeted/low-df contrasts or dropping the arm.
2. **Mandatory `CP0` Mappability + Repeat-Matched Controls + 1-Line Complexity Baseline (`weft-chimera`):** Every genomic vs-background arm MUST enforce unique mappability (`umap k50 == 1.0`) and repeat-class matching **in `CP0`** (never deferred to `CP1`) and run a **1-line trivial complexity baseline** (distinct 3-mer count / dinucleotide + GC logistic model) alongside WEFT in `CP1`.
3. **Anti-Saturation Geometric Gate Rule (`weft-chimera`):** Never define a geometric gate that saturated contrasts pass vacuously (e.g., "`>= 1` significant anti-diagonal pair" when `2,016/2,016` pairs are significant). Every structural/periodic claim MUST pre-register an **on-structure vs. distance-matched off-structure (or adjacent sideband) enrichment contrast** AND require the claimed symmetry class to be dominant.
4. **No vs-Background Rescue of a Null Within-Study `dd` (`weft-chimera`):** If the artifact-canceling within-study `dd` contrast is null, vs-genome-background hits NEVER qualify a track to advance.
5. **Live Data-Access & Throughput Verification in `CP0` (`weft-chimera` & `weft-epidemiology`):** Verify live download URLs, bundle sizes (`< 15 GB` local ceiling), and transfer speeds for *every* `CP1` dataset before locking `CP0` manifests.
6. **Strict Provenance & First-Line Vault Guard (`weft-chimera`):** Never quote ad-hoc terminal numbers in handoffs without a committed regenerating script (`AGENTS.md` §2.6), and place the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
7. **Mandatory Link-Additive + Window-Composition Cubic Baseline Before Claiming Order-2 Epistasis (`weft-microbe` Arm 1B):** Raw-scale nonlinearities (e.g., $\exp(\sum_i \beta_i x_i)$ or a cubic in ±15-nt G-count) manufacture hundreds of fake order-2 hits. Before claiming *any* pairwise residual interaction, fit BOTH (a) a link-transformed full-window interaction-free additive model (log/logit/monotone spline) AND (b) a low-df polynomial in window composition (`GC%`, `G-count`, `AT%`, distinct `3-mer`). Only gain **strictly above** that combined baseline counts as pairwise epistasis!
8. **Mandatory `CP0` Spatial-Autocorrelation (`ACF`) & Clade/Gene-Block Effective-$N$ Check (`weft-microbe` 3B & `weft-epidemiology`):** Measure genomic spatial ACF (across lags `40–5,000 bp`) and phylogenetic/clonal/gene-block effective $N$ *in `CP0`*. Verify that post-thinning / block-permuted $N_{\text{dev}}$ still clears `MDE_80%` and holds nominal FWER under realistic genotype-dependent variance before entering `CP1`.
9. **Fixed-Offset Jitter Pre-Check, Strictly Positive Held-Out `ΔR²`/`ΔLL`, & Practical Scope Bar (`weft-microbe` 3A, 3C, Arm 1B):** Never rely on fixed-offset $4^2$ discovery for features with $\pm 2\text{–}5\text{ nt}$ positional jitter (use jitter-invariant spectral/motif-anchored statistics instead); require **strictly positive held-out `ΔR²`/`ΔLL`** above strong incumbents (not merely large-$N$ `p_adj < 0.05`); and confirm at `CP1` that the surviving signal represents a genuinely useful, publishable scope rather than an overly narrow QC quirk.

---

## 4. Shared Workstation, Local Limits & AWS Cloud Escalation Governance

Per `docs/DEV_INSIGHTS.md` §5 (Local WSL2: Ryzen 9 7900X 24T, RTX 4070 12 GB VRAM, ~15 GB visible WSL RAM, sparse `ext4.vhdx` on C:):

### 4.1 Local Execution Envelope vs. Mandatory AWS Box Escalation
**Hard Local Ceiling:** Running up to **12 CPU threads for ~1 hour** (or short RTX 4070 jobs comfortably under 10 GB VRAM / 12 GB system RAM) is acceptable locally — **that is the local limit.** Do **NOT** monopolize the local workstation for hours on end.

**Escalate to an AWS EC2 Spot Box** (flagging O.J.R. to spin up / attach the box) whenever ANY job hits one of these triggers:
1. **CPU / Wall-Time Escalation:** Predicted runtime exceeds **12 threads $\times$ 1 hour** locally (e.g., large-scale multi-cohort sweeps, heavy `mmseqs2`/alignment preprocessing, multi-species GTDB/Zoonomia runs).
2. **GPU VRAM / System RAM Escalation:** Requires **$> 10\text{ GB}$ GPU VRAM** (e.g., `Evo 2 7B/40B`, bulk `Borzoi`/`Enformer`/`RiNALMo 650M`, `Riboformer` large batches, `ESM-3`/`SaProt`, `Dorado` bulk basecalling) or **$> 12\text{ GB}$ RAM**.
3. **Bulk Disk / Raw-Data Escalation:** Downloads or extracts **$> 15\text{ GB}$** of raw data (e.g., multi-platform GIAB/HG008 BAMs, raw SRA Ribo-seq/cfDNA/ONT FASTQs/POD5s, targeted `hal2maf` slices off Zoonomia's 806 GB HAL) — keeping the local WSL `ext4.vhdx` lean (`DEV_INSIGHTS.md` §5.1).

### 4.2 AWS Box Operational Rules (`DEV_INSIGHTS.md` §5.4 & §5.8)
- **No Paid Compute Under `AUDIT_DEBT = RED`:** Never launch a heavy Stage-2 AWS sweep until `CP0` and `CP1` (and `CP2` for new engines) have cleared Fable's audit. (Small, bounded GPU/download AWS jobs required to *execute* a `CP1` smoke gate are allowed with O.J.R.'s explicit approval.)
- **Always Measure Unit Cost First (`DEV_INSIGHTS.md` §3.11):** Time 1 small unit (`wall time`, `peak RSS`, `VRAM`), multiply out total hours, and state the recommended EC2 instance class (e.g., `c7i`/`r7i` spot for CPU/RAM, `g5.xlarge`/`g6.2xlarge` 24 GB VRAM or `g5.12xlarge`/`p4d` for big foundation models) before launching.
- **Fault-Tolerant & Zero-Idle Hygiene:** Use atomic resumable part files, idempotent `box_setup.sh`, `spot_notice.sh` (IMDSv2 5 s poll + emergency result tarball), 30-min result pull-back to local, and **explicit auto-shutdown / termination notice** as soon as the queue drains.
- **Strict Secret Hygiene:** Keep `.pem` keys, AWS credentials, and box hostnames/IPs strictly outside all repos (`~/.ssh/` and environment variables — never inside `docs/` or committed configs).

### 4.3 Local Hygiene Across 7 Parallel Tracks
1. **One Shared Read-Only Reference Vault (`~/data/weft_shared/`):**
   Store `hg38.fa`, `hg19.fa`, GENCODE GTFs, RepeatMasker BEDs, PCAWG / non-PCAWG open VCFs/MAFs, and yeast/mouse reference genomes **once** and symlink read-only into all 7 repos—never duplicate multi-GB genomes 7×!
2. **Stage-1 Local Disk Budget:** Cap each track's local scratch at **$\le 10\text{–}15\text{ GB}$**; stream, extract anchored TSVs, delete raw intermediates, and run `sudo fstrim -v /` after bulk deletions.
3. **Concurrency Guardrails:**
   - Max **12 threads total** locally across concurrent jobs (`RAYON_NUM_THREADS=6` when running 2 tracks concurrently), keeping WSL RAM strictly below 12 GB.
   - Max **1 GPU job** at a time on the local RTX 4070; anything bigger goes to AWS.
4. **Master Portfolio Dashboard:** Track the live `Checkpoint`, `AUDIT_DEBT` (`GREEN` / `YELLOW` / `RED` / `KILLED`), and compute target (`Local` vs. `AWS`) of all 7 repos in `adventures/PORTFOLIO_STATUS.md`.

---

## 5. Standard Day-0 Repo Scaffolding Template (Identical Across All 7 Tracks)

When we spin up the 7 repos (`weft-chimera`, `weft-audit`, `weft-ribo`, `weft-forensics`, `weft-phase`, `weft-microbe`, `weft-rna`), each repo starts with the exact same lean skeleton:

```text
<track_repo>/
  README.md                   # 1-page scope, mechanism, & link to WEFT v1.0 foundation
  AUDIT_STATE.md              # Live Checkpoint (CP0..CP4), AUDIT_DEBT flag, open/waived steers, debt counters
  ROADMAP.md                  # Single master status & prediction registry (derived from adventures/0X_*.md)
  AGENTS.md / CLAUDE.md       # Embedded Meta-Plan rules: NO CRISPR, AUDIT_DEBT HALT rule, <=12T/1h local ceiling (else AWS), DEV_INSIGHTS discipline
  docs/
    DEV_INSIGHTS.md           # Copied reference playbook
    audit/
      AUDIT_LOG.md            # Running numbered steers from Claude Fable (1 file per repo)
      HANDOFF_CP0.md          # Generated by Neon whenever AUDIT_DEBT flips RED
  splits/
    SPLIT_PROTOCOL.md         # Locked DEV / VAL_DEV / VAULT_FINAL definitions + SHA256SUMS
  pilot/                      # Stage-1 Day 0–2 zero-Rust smoke scripts & real-genome null panels
  results/                    # Small committed summary JSON/TSVs (large intermediates gitignored)
  paper/                      # (Stage 3, post-CP4) Technical Report PDF/TeX + Process Report PDF/TeX
  explainer/                  # (Stage 3, post-CP4) Interactive GitHub Pages showcase site (index.html)
  .github/workflows/pages.yml # (Stage 3, post-CP4) Automated GitHub Pages deployment
  .gitignore                  # Ignores raw data/, *.bam, *.fastq*, *.hal, *.h5, target/
```

---

## 6. End-of-Track Release Trio, Master Hub Integration & Coordinated Publicity

Every track that survives `CP1`–`CP4` (and is not cleanly archived as a negative result at `CP1`) ships the exact same **3-Artifact Release Trio** established in `WEFT v1.0.0` (plus any domain-specific shared resources like atlases, leaderboards, or `pip`/`cargo` packages):

1. **Technical Report (`paper/<track>_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`):**
   - Full Methods, calibrated null/power certificates, locked `VAULT_FINAL` confirmation results, honest boundary/failure reporting, and transparent AI-assisted development disclosure.
2. **Development & Process Report (`paper/<track>_process_report.pdf` + `process_report.tex`):**
   - Complete transparent account of the **Neon ↔ Claude Fable cross-model adversarial audit** (every checkpoint `CP0`–`CP4`, every steer opened/closed/waived, every dead end, and what the audit changed).
3. **Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`):**
   - Visual, interactive walkthrough of the track's method, key biological/ML findings, and real data-backed figures (toy examples explicitly labeled toy; real numbers linked to source artifacts).
   - *Bonus Audit Function (`adversarial_audit_account.md`):* Constructing the interactive explainer serves as the **final equation-to-code verification** before tagging `v1.0.0`.

*(Note: Tracks that get cleanly killed at `CP1` do NOT build a Technical Report or Pages site — they close cleanly with a crisp 1-page `KILL_REPORT.md` documenting the exact falsification gate and honest negative result.)*

### Master Hub Integration & Publicity Sequencing
- **Hold wide publicity until the survivor wave completes `CP4`:** Do **not** blast individual spin-offs piecemeal while the portfolio is still mid-flight.
- **Expand the Master WEFT GitHub Pages Site (`WEFT/explainer/`):** Once all surviving tracks have shipped their Release Trios and live GitHub Pages sites, expand the root `WEFT` GitHub Pages site into the **Master Directory & Showcase Hub** for the entire WEFT ecosystem—linking out to every spin-off's Pages site, Technical Report, Process Report, and reusable crate/package (`weft-core`, `weft-audit`, `weft-chimera`, `weft-phase`, etc.).
- **Coordinated Public Launch:** Publicize the unified WEFT ecosystem *together* (following `docs/comms_strategy.md` principles: radical transparency, evidence over authority, Zenodo DOIs, and targeted outreach to domain specialists + Track B collaborators) once the full body of cross-domain findings is live and linked from one master hub!

---

## 7. Recommended Execution Sequence (Next Step)

1. **Confirm Meta-Plan Lock:** Verify `META_PLAN.md` is finalized.
2. **One-Shot Scaffolding Script:** Generate all 7 clean sibling repos (`~/code/weft-chimera` through `~/code/weft-rna`) pre-populated with their tailored `ROADMAP.md` (from `adventures/01`–`07`), `AUDIT_STATE.md` initialized at `CP0 / GREEN`, `AGENTS.md` enforcing `AUDIT_DEBT` hard-stops + `<=12T/1h` local ceiling + AWS escalation + Release Trio target, and `~/data/weft_shared/` symlinks + `weft v1.0.0` binary hook + `adventures/PORTFOLIO_STATUS.md`.
3. **Launch Stage-1 Fast-Kill Wave (`CP0` → `CP1`):** Run Day-0 real-genome null panels (`CP0` audit) and Day 1–2 smoke gates (`CP1` audit) across the 7 tracks—kill losers cleanly with `KILL_REPORT.md`, then extract `weft-core` + build Stage-2 engines strictly for the verified survivors.
4. **Ship Stage-3 Release Trios → Expand WEFT Master Hub → Publicize!**
