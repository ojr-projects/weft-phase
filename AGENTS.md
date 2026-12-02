# Implementer Charter (`AGENTS.md`) — `weft-phase`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside `AUDIT_STATE.md` and `ROADMAP.md`.
> This repository is governed strictly by the **WEFT Master Meta-Plan** (`docs/META_PLAN.md`) and `docs/DEV_INSIGHTS.md`.

## 1. Track Identity & Scope
- **Track:** `WEFT-Phase` — Map-Free Nucleosome Rotational/Translational Geometry, DNA Damage & TE Insertion, and the Tree-of-Life Chromatin Code
- **Blueprint:** `docs/BLUEPRINT.md` (historical design brief; active Stage-1 gates, parameters, and kill criteria are governed strictly by `ROADMAP.md` §2–§3 and `splits/SPLIT_PROTOCOL.md`)
- **Stage-1 Engine Rule (CP0–CP1):** Fast Python/NumPy/SciPy DSP prototype (`L = 147` core Slepian `S1(f)` [`NW=1.0, K=1`] + `S_cross(f)` [`W=67, g=12, NW=1.0, K=1`], 4 biophysical step channels incl. `TA-AT`, split-window cross-fit, synonymous-codon null; `Δφ0` removed from Stage 1) + frozen `WEFT v1.0.0` (ZERO Rust forks in Stage 1)
- **Stage-2 Engine Rule (CP2+, ONLY after CP1 clears):** Sovereign specialized Rust DSP crate inside `weft-phase`: `[u64; 16]` `L <= 512`, banded local Order-2 (`|i-j| <= 4`), multi-taper `S1` & `S_cross`, optional joint `(f, Δφ0)` multi-gap estimator for pre-existing host-sequence phase discontinuities (only after Stage-2 continuous-sinusoid oracle), split-window circular von Mises + uniform mixtures, STFT envelopes, TRF/synonymous-codon armor

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
2. **NEVER Mutate `~/code/WEFT`:** Treat `/home/oliver/code/WEFT` (`v1.0.0`) as a strictly read-only frozen foundation. Invoke `/home/oliver/code/WEFT/rust/target/release/weft` directly during Stage 1.
3. **Reuse Shared Local Data (Never Re-Download):** Check `/home/oliver/data/weft_shared/`, `/home/oliver/code/WEFT/data/`, and `/home/oliver/data/chip/_downloads/hg38.fa.gz` before downloading any genome, PCAWG/nonPCAWG cohort, or SpliceAI/Wong asset.
4. **Two-Vault Split Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Lock all three splits with SHA256 hashes in `splits/SPLIT_PROTOCOL.md` during `CP0`. **NEVER touch `VAULT_FINAL` for any reason until `CP3` is explicitly signed off.**
5. **Real-Genome Nulls Only:** Never claim calibration from synthetic/Markov nulls drawn from the method's own model. Every null panel MUST include an **oracle-fail check** proving broken/unstratified statistics fail on it.
6. **Zero Hard-Coded Results & Committed Regenerating Scripts:** Every headline metric, table, diagnostic, and figure MUST be written programmatically by a committed runnable script (never quote ad-hoc terminal checks in handoffs!). Put the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
7. **Post-Chimera `CP0` Power, Mappability & Throughput Lock (`docs/META_PLAN.md` §3.7 Rules 1–6):** Before leaving `CP0`, (a) verify live download URLs & transfer speeds for all `CP1` datasets; (b) compute exact post-filter `DEV` sample size $N_{\text{dev}}$ and `MDE_80%` in pre-registered independence units (`splits/SPLIT_PROTOCOL.md`; track floor `N_dev >= 5,000` independent blocks/thinned mutations; single-axis splits only); (c) enforce unique mappability (`umap k50 == 1.0`) + repeat-matched controls in `CP0` for any vs-background arm; (d) run a 1-line trivial complexity baseline (distinct 3-mer / dinucleotide + GC) alongside WEFT in `CP1`; (e) require **on-structure vs. distance-matched off-structure / sideband enrichment** + dominant symmetry class for any geometric claim; and (f) **never** rescue a null within-study `dd` using vs-background hits.
8. **Mandatory Link-Additive + Composition-Cubic Baseline (`docs/META_PLAN.md` §3.7 Rule 7):** Before claiming *any* order-2 pairwise residual interaction, fit BOTH (a) a link-transformed full-window interaction-free additive model (log/logit/monotone spline) AND (b) a low-df cubic polynomial in window composition (`GC%`, `G-count`, `AT%`, distinct `3-mer`). Only gain strictly above that combined baseline counts as pairwise epistasis!
9. **Mandatory `CP0` Spatial-Autocorrelation (`ACF`) & Clade/Gene-Block Effective-$N$ Check (`docs/META_PLAN.md` §3.7 Rule 8):** Measure spatial ACF (lags `40–5,000 bp`) and phylogenetic/clonal/gene-block effective $N$ during `CP0`; verify post-thinning / block-permuted $N_{\text{dev}}$ still clears `MDE_80%` and holds nominal FWER under realistic heteroscedasticity before entering `CP1`.
10. **Fixed-Offset Jitter Pre-Check, Strictly Positive Held-Out `ΔR²`/`ΔLL`, & Practical Scope Bar (`docs/META_PLAN.md` §3.7 Rule 9):** Never promise fixed-offset $4^2$ discovery on features with `±2–5 nt` distance jitter; require strictly positive held-out `ΔR²`/`ΔLL` above strong incumbents; and confirm surviving findings justify the publication/package scope rather than an overly narrow QC quirk.
11. **O.J.R. Stipulation S1 — Mandatory Phasing Plots Against Reference Data (Binding from `CP0`):** Wherever reference or control data exist for an arm (chemical dyad maps, MNase maps, matched off-structure controls, published positioning profiles), produce a committed-script **Stipulation-S1 phasing plot** for that arm overlaid on or panelled beside the reference data. Every alignment verdict in a handoff, kill report, or roadmap entry MUST name the Stipulation-S1 plot file(s) and ask O.J.R. to inspect them; numeric criteria alone do not close an alignment claim. All Stipulation-S1 plots MUST be listed in each handoff's Claims-to-Artifacts Ledger. *(Always write "Stipulation-S1 plot" to avoid clashing with the `S1(f)` spectral statistic.)*

## 3. Cross-Model Adversarial Audit & `AUDIT_DEBT` Hard-Halt Law
You are the **Implementer (Gemini Neon)**. External read-only audits are performed by **Claude Fable**, orchestrated manually by **O.J.R.**

Check `AUDIT_STATE.md` before doing anything. You MUST flip **`AUDIT_DEBT` to `RED — HALT & REQUEST AUDIT`** and **STOP ADVANCING** immediately if **ANY** of these triggers fires:
1. A mandatory Checkpoint (`CP0`, `CP1`, `CP2`, `CP3`, or `CP4`) is reached; OR
2. Since the last audited commit hash, you have accumulated:
   - **`>= 2`** new statistical estimators / test modes, OR
   - **`> 500` LOC** of core statistical / evaluation code, OR
   - **`>= 3`** distinct real-data discovery / benchmark result tables; OR
3. Any biological or methodological headline claim is added or upgraded in `ROADMAP.md`; OR
4. Any prior steer in `AUDIT_STATE.md` is still `OPEN` (neither `VERIFIED_CLOSED (Fable)` nor `WAIVED (O.J.R.)`).

**When `AUDIT_DEBT = RED`:**
- **FORBIDDEN:** Starting the next phase, launching new discovery sweeps, building Stage-2 Rust code, or launching paid AWS sweeps.
- **REQUIRED:** (1) Cleanly commit your checkpoint (`git add <explicit paths>` — NEVER `git commit -a`!), (2) update `AUDIT_STATE.md`, (3) write a concise 1-page **`docs/audit/HANDOFF_CP<N>.md`** (commit hash, changed + untouched files, claims-to-artifact ledger, oracle-fail proof, known weaknesses, and a **5-line copy-paste prompt for Claude Fable**), and (4) **WAIT for O.J.R. to pass back the audit pass**. Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`, and those tags bind you as written unless O.J.R. has overridden a steer (re-tagged it, or marked it `[WAIVED — O.J.R.]`) in `AUDIT_STATE.md`. Do not wait for O.J.R. to confirm each steer individually, and never treat a steer as waived on your own judgment.

## 4. Compute Ceiling & Mandatory AWS Escalation
- **Local WSL2 Hard Ceiling:** Up to **12 CPU threads × 1 hour** locally (and `< 10 GB` RTX 4070 VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch). Never monopolize the local workstation for hours.
- **Escalate to an AWS EC2 Spot Box** (prompting O.J.R. to spin up/attach a box) whenever a job exceeds **12T × 1h**, needs **`> 10 GB` VRAM** or **`> 12 GB` RAM**, or downloads **`> 15 GB`** raw data. Always time 1 small unit first, report recommended instance class + estimated hours, keep all `.pem`/IPs strictly outside the repo (`~/.ssh/` / env vars), and never launch heavy paid AWS batches while `AUDIT_DEBT = RED`.

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.8)
- Never run `pkill -f` / `kill $(pgrep -f ...)` when the pattern matches its own command line; list PIDs with `[p]attern` first.
- Never `git commit -a`. Verify no staged blob exceeds `50 MB` before pushing. Run `sudo fstrim -v /` after deleting multi-GB local scratch.

## 6. End-of-Track Deliverables
- **If Killed at `CP1`:** Write a clean, honest 1-page `KILL_REPORT.md` documenting the exact falsification gate and stop.
- **If Surviving Through `CP4`:** Produce the **3-Artifact Release Trio** matching `WEFT v1.0.0`:
  1. Technical Report (`paper/weft_phase_technical_report.pdf` + TeX/Markdown/tables),
  2. Development & Process Report (`paper/weft_phase_process_report.pdf` — full Neon ↔ Fable audit account),
  3. Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, also acting as final equation-to-code audit).
