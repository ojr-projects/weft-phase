# External Audit Handoff — `AUDIT 34`: Pillar 1 Blinded *Drosophila* Design (`READY FOR DESIGN AUDIT`)

> **Design only — ZERO genome/alignment/variant downloads, ZERO counts run, ZERO simulations run, ZERO real tip changes read.**
> *Pass 34 recommended that a **different independent auditor** (not Claude Opus 5.6, who wrote the original count prompt) audit this design.*
> *The `655a063` `droSim1` result (**`WORTH DESIGNING` — feasibility on simulated outcomes**; power rule passed narrowly **`340/400`**, min **`336/400`**) stays untouched.*

- **`DESIGN_COMMIT` (design doc + Steer 135 wording/plot fixes + state/notebook):** **`2ce8bdd5190cfdf6ce8813857eb0e492b490acfc`** (`2ce8bdd`, pushed to `origin/main`)
- **Governance & Seals:** `splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY` (`val_dev_sealed = true`, `vault_final_sealed = true`). All non-Tree-C fly groups (`obscura`, `virilis`, `montium`, `ananassae`, etc.), `VAL_DEV`, `VAULT_FINAL`, `esal`, `scer`, *Conringia*, and *Iljinskaea* remain **strictly sealed**. `git diff --stat 9a10ada..HEAD -- weft_phase rust splits manuscript` is **empty**.
- **Unchanged `655a063` JSON proof:** `results/origin_p1_fly_feasibility.json` SHA256 = **`9e57a2af9a2ee52b5d4c35deb3b22c7ba95f4e2d9b9434a1702d78508685dd00`** (byte-identical to `655a063`).

---

## 1. Summary of Fixed Design (`docs/ROTATIONAL_ORIGIN_P1_FLY_DESIGN.md`)

- **Recommendation:** **`READY FOR DESIGN AUDIT`** (every choice in §§1–6 fixed and sourced; 7 explicit unresolved items listed in the Executive Summary table — nothing hidden in prose).
- **Modern single-strain Tree C genomes (Steer 133):** `Prin_Dsim_3.1` (`GCF_016746395.2`, tip), `ASM438219v2` (`GCF_004382195.2`, `W1`), `dm6` (`GCF_000001215.4`, `W2` ref), `Prin_Dyak_Tai18E2_2.1` (`GCF_016746365.2`, `out1`), `ASM1890452v1` (`GCA_018904525.1`, `out2`, selected over pooled `DereRS2`), aligned to `dm6` with `lastz` v1.04.22 + UCSC chaining/netting keeping Steer 129–130 filters.
- **Errors & polymorphism (Steer 133):** Dual-panel *D. simulans* WGS fixed-call filter (`PRJEB7673` `≥ 15` MD lines, `freq = 1.00` + `PRJNA318623`/`SRP075682` `≥ 100` ZB lines, `freq ≥ 0.99`, `b == b_asm`), symmetric option exclusion (both numerator & denominator; ancestral `X_10`/`M_sj(f)` untouched), `QuarantinedTipAndPop` pooled-rate-only interface, cautious residual error fraction **`e_res = 0.10`**.
- **One polarization rule (Steer 132(ii)):** Strict 4-species agreement (`W1 == W2 == out1 == out2`) for **both** pooled tip rates **and** scored later options.
- **Next blinded count (specified, NOT run):** Tree C only, identical compartments/masks/thinning/weights/400 floor/0.20 true effect among genuine (`0.90`) changes/63 grid periods/draw counts/4 verdict rules, fresh seeds `2026122800–2026122811`, `e_res = 0.10` error mixture + pooled `1 - (c_call * c_mono_given_call)` option thinning; **ONE RUN, FINAL**.
- **Real test (specified, NOT run):** Single look at $\Delta\beta_M$ (`1/10.3`, `100 kb` block-clustered SE, `z_crit` from Step 4); success iff $\widehat{\Delta\beta}_M > 0$, 95% CI excludes `0`, and $R_{\mathrm{nb}} \ge 2.0$. Pre-registered wording for pass/null/wrong-direction; sequence-order claim only.
- **Replication group (Steer 134, KEPT SEALED):** **`virilis` group (`montana` phylad)** — `D. montana` (`GCA_040285305.1`), `D. flavomontana`, `D. lacicola`, outside `D. virilis` (`GCF_030788295.1`, own non-`dm6` RefSeq reference) & `D. americana`, tip WGS `PRJNA828433` (`94` PE, `~71×`). Blind ordering verification (`Unresolved #7`) required before any `virilis` stem/tip count.
- **Rough pre-count estimate (published numbers only; alters no choice):** `N_eff,hit ≈ 300–650` per arm (effective effect `0.18`) — substantial risk (`> 50%`) of closing.

---

## 2. Steer 135 Fixes & Clean-Context Internal Design Review (`0bc3ea1e`)

- **Steer 135 (text & `run_plot()` ONLY — zero math/data changes):**
  - `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md`: states power passed narrowly **`340/400`** (min **`336/400`**; exact 95% CP `lo = 0.800329` vs `0.797625` at `335/400`) and qualifies `WORTH DESIGNING` as *"feasibility on simulated outcomes"*.
  - `results/fig_origin_p1_fly_feasibility.png` (`stage2_p1_fly_feasibility.py` `run_plot()` only): both `"0.000"` labels moved right of the red `5%` dashed line (`x = 0.068`), Panel B title wrapped onto 2 lines with *"(feasibility on simulated outcomes)"*, visually verified clean.
- **Clean-context internal audit (`0bc3ea1e-8c9d-4244-ac53-1312fe5f5f4e`):**
  - Fixed `[HIGH]` non-existent citation (`Bergman & Kreitman 2010` → `Begun et al. 2007`, *PLoS Biol.* 5(11):e310) and `[HIGH]` *montana*-phylad `W1`/`W2` ordering conflict (added **Unresolved #7** citing Morales-Hojas 2011 & Yusuf 2022).
  - Added **Unresolved #5–#6** pinning remaining CLI/panel/BioSample/quarantine/RNG details, fixed `1 - (c_call * c_mono_given_call)` consistency, exact `0.96`-quantile widening & `p_gen`/`p_err` formulas, `0.40` magnitudes for `b/d`, Jackson et al. (2017) page range (`102–123`), and ZB binomial leakage bounds.
  - Verified zero outcome leaks, byte-identical JSON, clean plot, and Steer 135 compliance.

---

## 3. Verified Artifact SHA256 Ledger

| SHA256 (verified programmatically) | Path |
| --- | --- |
| `e7b65c289b9b391eecfec67281aed10f1d6a80974d14587d02db73b8e69e72a7` | `docs/ROTATIONAL_ORIGIN_P1_FLY_DESIGN.md` |
| `0f4659ce833bfc791691ad304b07abd3454c721d6c0e96b9192c46a9de0bf53a` | `docs/ROTATIONAL_ORIGIN_FLY_COUNT.md` |
| `1785fe6285e05d131a889c9c43c01d40564483ce8a6b67f32f9882a6f568f37b` | `investigations/rotational_origin/stage2_p1_fly_feasibility.py` |
| `abd5a81d6d08df1f576f9d0d4809534faf5a2b49d799e18f80c9240b71c9c7ac` | `results/fig_origin_p1_fly_feasibility.png` |
| `9e57a2af9a2ee52b5d4c35deb3b22c7ba95f4e2d9b9434a1702d78508685dd00` | `results/origin_p1_fly_feasibility.json` *(unchanged from `655a063`)* |

---

## 4. Copy-Paste Prompt for Independent External Design Auditor

```text
Please audit the Pillar 1 blinded Drosophila design (docs/audit/HANDOFF_AUDIT_34_ORIGIN_PILLAR1_FLY_DESIGN.md, DESIGN_COMMIT = 2ce8bdd5190cfdf6ce8813857eb0e492b490acfc):
design doc docs/ROTATIONAL_ORIGIN_P1_FLY_DESIGN.md (design only; zero downloads, counts, sims, or real tip reads).
Check Steers 132-135: modern single-strain Tree C genomes, dual-panel fixed-call filter & symmetric option exclusion,
e_res=0.10 justification & error mixture, unified strict 4-species polarization, Unresolved items #1-#7 (esp. virilis W1/W2 ordering),
outcome leaks, real-test wording/alternatives, and Steer 135 fixes (fig "0.000" labels, 340/400 vs 336, JSON 9e57a2af unchanged).
```
