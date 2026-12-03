# Kill Report — Stage-2 Sovereign Rust `S_cross` Engine (`WEFT-Phase` Claim B)

> **Date:** 2026-12-03 | **Checkpoint:** `CP1` (`DEV`-Only Smoke Panel, commit `8d9d39f`, audited by Claude Fable in Pass 6)
> **Scope of Kill (Steer 20h):** Kills **Claim (B) / Stage-2 Sovereign Rust `S_cross` engine** (`CP2`–`CP3` Rust build). Does **not** kill Claim (A) (`G1.A`, WEFT v1 Steer 9 biological closure), which passed its `DEV`-only numeric gates `(i)–(iv)` and is tracked separately in `docs/audit/HANDOFF_CP1.md`.

---

## 1. Exact Falsification Gate (`ROADMAP.md` §3 `G1.B(iii)`)
- **Pre-registered primary comparator gate (`Steer 12e`):** On real same-cell mouse ESC MNase dyads (`GSE82127`, `mm9` `DEV` autosomes, `N = 388,674` 1:1 composition-matched top-50% dyads vs. `>= 300 bp` off-structure controls; `27.6%` of thinned MNase dyads retained; `120,335` 10-kb macro-blocks), 5-fold contiguous chromosome-block CV L2 logistic regression (`C = 1.0`, train-fold scaling via `fit_m0_scaler`) required:
  $$\Delta\text{AUROC} = \text{AUROC}(M_{\text{scross}}) - \max\!\big(\text{AUROC}(M_{\text{per}}),\,\text{AUROC}(M_{\text{acf}})\big) \ge +0.02$$
  with a `1,000`-rep 10-kb macro-block bootstrap `95%` lower CI strictly `> 0`.
- **Measured outcome (`pilot/cp1_g1b_claimB_scross.py` → `results/cp1_g1b_claimB.json`; independently replicated on a 396k-window subsample in `docs/audit/pass6_cp1_check.py`):**

| Dataset (`GSE82127` `mm9` `DEV`, 1:1 matched) | `M0` (12-feat comp) | `M_per` (`M0`+4ch Per) | `M_acf` (`M0`+4ch ACF) | `M_scross` (`M0`+4ch `S_cross`) | **`ΔAUROC(M_scross − max inc)` (`95%` boot CI)** | `ΔLL(M_scross − M0)` (`95%` CI) |
|---|---:|---:|---:|---:|---|---|
| **Mouse Same-Cell MNase (PRIMARY `G1.B(iii)`)** | `0.51383` | `0.51834` | **`0.52697`** | `0.51816` | **`-0.00881` (`[-0.01029, -0.00736]`) — KILLED** | `+0.000183` (`[+0.000139, +0.000228]`) |
| **Mouse Chemical (`90.9%` retained dyads)** | `0.50397` | `0.51175` | `0.51412` | `0.51477` | `+0.00065` (`[-0.00059, +0.00182]`) — tie | `+0.000353` (`[+0.000312, +0.000393]`) |

- **Stipulation-S1 Plots (O.J.R. visual inspection):**
  - [`results/fig_cp1_g1b_claimB_cv.png`](results/fig_cp1_g1b_claimB_cv.png) — Right panel shows `M_acf` (`0.5270`) cleanly above `M_scross` (`0.5182`) with non-overlapping 95% macro-block bootstrap CIs.
  - [`results/fig_cp1_g1b_claimB_spectra.png`](results/fig_cp1_g1b_claimB_spectra.png) — Shows the nuanced ensemble-level picture (`S_cross` recovers narrowband 10.24-bp signal on MNase where coherent `S1` collapses to `R_nb = 0.63`).

---

## 2. Precise Width & Scientific Interpretation (Steer 20h)
1. **What IS killed:** The registered claim that the per-window `S_cross` feature (`Re[C_m(1/10.3)]`) beats simple phase-invariant periodogram (`M_per`) and lag-`{10,20,30}` autocorrelation (`M_acf`) features on real MNase dyads (`ΔAUROC = -0.00881`, `ΔLL(M_scross - M_acf) = -0.000621`, CI `[-0.000726, -0.000524]`). Because `G1.B(iii)` fails, **no Stage-2 sovereign Rust `S_cross` engine will be built**, and Stage-2 `S_cross`-dependent upside arms are archived.
2. **What is NOT killed (exact nuance):**
   - `S_cross(f)` **passed `G1.B(i)`** as an unbiased ensemble-level phase-invariant detector (`W-S`/`WW-SS` `R_nb = 3.89 / 3.84`, `z = 30.4 / 29.8` on chemical; `R_nb = 2.26 / 2.33`, `z = 15.0 / 14.8`, `p_FWER = 0.001` on real jittered MNase where coherent `S1` collapsed to `R_nb = 0.63`) and **passed `G1.B(ii)`** (`ΔLL(M_scross - M0) > 0`, lower CI `> 0` on both datasets).
   - `S_cross` tied the incumbents on the chemical map (`+0.00065`, CI spanning zero).
   - **Ceiling note:** On these 1:1 composition-matched strongly-positioned-vs.-rest controls, **no** model exceeded `M0` by more than `+0.013` AUROC (`M_acf - M0 = +0.0131` on MNase, `+0.0102` on chemical), so a `+0.02` margin above the best incumbent was close to unreachable in this regime. Even without the `+0.02` threshold, however, `M_acf` decisively outperformed `M_scross` on MNase (`-0.0088` AUROC; single best feature = `WW-SS` lag ACF at `0.5195` alone), because `S_cross` discards all short-range `10/20/30 bp` pairs within each 67-bp half-window while lag ACF pools them across the full 147-bp core.
3. **Portfolio Action:** Archive Stage-2 Rust `S_cross` engineering permanently (`CP2` killed). Close Claim (A) (WEFT v1 Steer 9) cleanly in Python/WEFT-v1 subject to Pass 7 audit and O.J.R. sign-off (`VAL_DEV` & `VAULT_FINAL` remain untouched).
