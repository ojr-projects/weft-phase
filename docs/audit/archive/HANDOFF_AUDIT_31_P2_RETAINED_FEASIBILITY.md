# External Audit Handoff — `AUDIT 31`: Pillar 2 Retained-Species Feasibility Test (`Outcome C — CLOSE`)

> **REQUIRED WORDING:** *Pillar 2 closed before outcomes: insufficient information for the registered contrast.*
> *(Do not describe this as evidence that `gbM` loss has no rotational effect. The `esal` contrast and *Conringia planisiliqua* remain strictly sealed. The marginal `CG → TG` drop is not promoted as a finding.)*

- **`FREEZE_V1` Commit (stopped honestly on `null_FPR = 0.068`):** `490ae21` (`490ae210545d8f2f7ef1a627da1e094934bb4a7f`, Pass 31 `c1b1147` Steers `123–126`)
- **`FREEZE_V2` Commit (`Z_CRIT = 2.13`, `freeze_gate_ok = True`, ZERO real phase read):** **`c87b93ed07f2177cc62db4a5842d2b14d7264797`** (`c87b93e`, pushed to `origin/main` before `--mode run`)
- **`RESULT` Commit (single-shot `--mode run` on frozen `c87b93e`):** **`d28249c204421e7db33345cbfc1a6e4832dc6ef8`** (`d28249c`, pushed to `origin/main`)
- **Governance & Seals:** `splits/CORDUROY_DEV_LOCK.json` = `DEV_ONLY` (`val_dev_sealed = true`, `vault_final_sealed = true`). Zero `esal` or `scer` files opened/compared; zero `bole`-branch changes counted, tabulated, or modeled (`bole` used strictly as outgroup polarizing `atha` & `alyr`); zero *Conringia*/*Iljinskaea*/`VAL_DEV`/`VAULT_FINAL`/`chr18`/`chr20` access. `git diff --stat a56c945 -- weft_phase/ rust/ splits/ manuscript/` is **empty**; frozen `_core.cpython-312-x86_64-linux-gnu.so` SHA256 = `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1`; `15/15 OK` under `python -O`.

---

## 1. Outcome & Primary Result (`results/origin_p2_retained_feasibility_real.json`)

**Outcome: `C` — `CLOSE` (not shown to be specific to `10.3 bp`).**
- **Decision rule applied verbatim in order `A → B → C` (unchanged margin `±0.26`, genes, sites, mask, periods, weights, model):**
  - **Rule A (entire primary 95% CI inside `[-0.26, +0.26]`):** **NOT MET** (lower bound `-0.2977 < -0.26`).
  - **Rule B (primary 95% CI excludes `0` AND 63-period `R_nb >= 2.0`):** **NOT MET** (primary CI excludes `0`, **but `R_nb_63 = 1.233 < 2.0`**).
  - **Rule C (anything else):** **TRIGGERED → `CLOSE`.**
- **Primary estimate (`β = β_gbM − β_UM`, overlap-weighted exact `clogit`, `gene × branch` strata, `±5 bp` mask, sister-window `Re(A)` at `1/10.3 bp⁻¹`, `2,450` informative strata, `109,629` mutable-C rows / `2,377` genes, `ESS_gbM = 377.4`, `ESS_UM = 242.1`, `AUC = 0.9738`, `max|SMD| = 0.0000`):**
  - **`β = -0.1498`** (`SE_cl_gene = 0.0694`, `SE_gene_boot = 0.0714`, `z_cl = -2.157`, `converged = true`, `1,000/1,000` bootstraps converged)
  - `(a)` Gene-bootstrap percentile 95% CI (`B = 1,000`): **`[-0.2942, -0.0164]`**
  - `(b)` `est ± 2.13 × SE_cl_gene`: **`[-0.2977, -0.0019]`**
  - **Primary wider 95% CI (`Steer 123`):** **`[-0.2977, -0.0019]`**
- **63-period specificity scan (full refit at all 63 frequencies):**
  - On-band (`10.0–10.6 bp`) max `z²`: **`4.784`** at **`10.495 bp`** (`4.643` at `10.2913 bp`)
  - Sideband (`7.5–9.0` & `11.5–13.5 bp`) max `z²`: **`3.879`** at **`11.500 bp`** (`β = -0.1395`; also `3.700` at **`8.060 bp`** with opposite sign `β = +0.1507`)
  - **`R_nb_63 = 4.784 / 3.879 = 1.233`** (gate `>= 2.0`)
- **Sign wording (`Steer 118`):** Never describe the sign as "outward" or "histone-facing".

---

## 2. All 6 Sensitivities (Informative Only — None Can Change Outcome)

*(Sensitivities use `±2.13 × SE_cl` intervals.)*

| Sensitivity | Sites (`events`) | Strata | `β` (log-odds / SD) | `SE_cl` | `95% CI` (`±2.13 SE`) | `z` |
|---|---:|---:|---:|---:|---:|---:|
| **`4D` synonymous only** | `7,688` (`895`) | `546` | `-0.0515` | `0.2074` | `[-0.4932, +0.3902]` | `-0.248` |
| **`±10 bp` mask** | `109,629` (`5,109`) | `2,450` | `-0.1376` | `0.0730` | `[-0.2931, +0.0180]` | `-1.884` |
| **`atha` branch alone** | `54,982` (`2,722`) | `1,274` | `-0.1407` | `0.0828` | `[-0.3171, +0.0357]` | `-1.699` |
| **`alyr` branch alone** | `54,647` (`2,387`) | `1,176` | `-0.1698` | `0.1117` | `[-0.4077, +0.0680]` | `-1.521` |
| **Unweighted (no overlap)** | `109,629` (`5,109`) | `2,450` | `-0.0715` | `0.0543` | `[-0.1872, +0.0441]` | `-1.318` |
| **`gbM` slope alone (`β_gbM`)** | — | `2,450` | `-0.0969` | `0.0486` | `[-0.2005, +0.0067]` | `-1.992` |
| **`UM` slope alone (`β_UM`)** | — | `2,450` | `+0.0529` | `0.0773` | `[-0.1117, +0.2174]` | `+0.685` |

---

## 3. Mandatory Limitations, Assumptions & Deviations (`Steers 124–126`)

1. **Rule B sensitivity (`Steer 125`):** In Pass 31's external audit, Rule B detected a true `10.3 bp` effect in **`22/30` simulations at `0.26` (`54–88%`)** and **`28/30` at `0.40` (`78–99%`)**. An outcome of **`C`** therefore means **"not shown to be specific"**, **not "absent"**.
2. **Site scope (`Steer 126`):** The gap-free `147 bp` aligned window requirement drops **`~70%` of candidate `gbM` sites** (`52,015/73,538` `atha`, `51,751/72,944` `alyr` before minor exclusions) and **`61–63%` of `UM` sites** (`10,873/17,679` `atha`, `10,944/17,706` `alyr`). These results apply strictly to **well-aligned coding sequence**.
3. **Rule A assumption:** Rule A assumes that losing methylation moves the phase effect **toward zero** and does not reverse or amplify it.
4. **Steer 124 guard proof:** Before `freeze_v2`, running `python -O investigations/rotational_origin/stage2_p2_retained_feasibility.py --mode run --freeze-json results/origin_p2_retained_feasibility_freeze.json` exited `1` with `RuntimeError: REFUSED (Steer 124): freeze_gate_ok is not True in .../origin_p2_retained_feasibility_freeze.json (got False).` On `c87b93e`, `--mode run` passed the guard verifying `freeze_gate_ok=True`, `script_sha256`, and `data_cache_sha256`.
5. **Minor deviations / notes:**
   - **Pre-freeze internal audit fix (`1b2c7959`):** Replaced `+50.0` `log_fac` clip with exact saddlepoint-tilted DP (`sum_pi == k` verified on `n=18/600/1000`, `max_err = 1.05e-07`) and added width-bucketed vectorized DP (`0.00e+00` `ll` err, `3.55e-15` grad err vs scalar reference) prior to `490ae21`.
   - **Freeze v2 parity note:** The `10×200` sandwich-vs-bootstrap parity check (`median SE_cl / SE_boot = 0.9793`) was carried forward from `490ae21` because the model and cached data are identical (on real data, `SE_cl_gene / SE_gene_boot = 0.0694 / 0.0714 = 0.9720`).
   - **Figure note:** In Panel a of `fig_origin_p2_retained_feasibility.png`, the `±0.26 Rule A margin` legend slightly grazes the right tip of the `UM slope alone` error bar; left untouched so `script_sha256` matches `freeze_v2.json` exactly.

---

## 4. `FREEZE_V2` Calibration Simulations (`Z_CRIT = 2.13`, `origin_p2_retained_feasibility_freeze_v2.json`)

| Simulation (`seeds`) | Draws (conv.) | Mean `β` | Emp SD | Med `SE_cl` | Med half-width (`2.13 SE`) | Rate (`5%` / Rule B) | `95%` Clopper–Pearson CI | Coverage (`95%` CP) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **No effect (`10000–10999`)** | `1,000` (`1,000`) | `-0.0019` | `0.0625` | `0.0616` | **`0.1313`** (`<< 0.26`) | FPR **`0.043`** (`um 0.048`) | **`[0.0313, 0.0575]`** | `0.957 [0.9425, 0.9687]` |
| **Equal slopes `+0.30` (`120000–120999`, new)** | `1,000` (`1,000`) | `-0.0007` | `0.0641` | `0.0621` | `0.1323` | FPR **`0.044`** (`um 0.976`) | **`[0.0321, 0.0586]`** | `0.956 [0.9414, 0.9679]` |
| **Injected `+0.26` (`30000–30249`)** | `250` (`250`) | `+0.2564` | `0.0647` | `0.0625` | `0.1332` | Power **`0.980`** | `[0.9539, 0.9935]` | `0.976 [0.9485, 0.9911]` |
| **Injected `11.5 bp` `+0.40` (`40000–40049`)** | `50` | — | — | — | — | False-acc **`0.000`** (`med R_nb = 0.407`) | `[0.0000, 0.0711]` | `100%` rejected |

---

## 5. Stipulation-S1 Inspection & Verified SHA256 Ledger

**Visual inspection requested (`AGENTS.md` §2 Rule 11):**
- [`results/fig_origin_p2_retained_feasibility.png`](../../results/fig_origin_p2_retained_feasibility.png) — Panel a: primary `β` (`-0.1498`, wider CI `[-0.2977, -0.0019]`) + all sensitivities against `±0.26`; Panel b: `63`-period `z²` (`R_nb = 1.233`, gate `>= 2.0`).

| SHA256 (verified programmatically against disk) | Path |
|---|---|
| `68a1a9489042c46ef50afdf053421c1a1042cc5e6da2c791b2342033c36d85c1` | `rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so` |
| `de61042e16754fe3e0cafc3ddb40cbac31e7edaedf58a877d88dc4e2940498f8` | `investigations/rotational_origin/stage2_p2_retained_feasibility.py` |
| `64afe42371398042ac734909ebe848983f6b561515f7053d5d95b356cda16311` | `results/origin_p2_retained_feasibility_freeze.json` |
| `af63dd78669608a87287ad7751406c6e4535fcaf7ce7a77f5ff5116b24830b6f` | `results/origin_p2_retained_feasibility_freeze_v2.json` |
| `5bab477b368d42f44d7bc3dacd905d3d615ddd327ae5b2688e7ab46a1137694a` | `results/origin_p2_retained_feasibility_real.json` |
| `d826fb4ba4cdaeed19eb82ef756c374bdb94b462470c9edb4ca47bab7d46fcb5` | `results/fig_origin_p2_retained_feasibility.png` |

---

## 6. Copy-Paste Prompt for External Audit

```text
Please audit the completed Pillar 2 retained-species feasibility test (docs/audit/HANDOFF_AUDIT_31_P2_RETAINED_FEASIBILITY.md):
FREEZE_V2 = c87b93ed07f2177cc62db4a5842d2b14d7264797 (Steers 123-124 satisfied; null=0.043, eq=0.044, half_w=0.1313, gate=True),
RESULT = d28249c204421e7db33345cbfc1a6e4832dc6ef8 (Outcome C: Beta=-0.1498, wider 95% CI=[-0.2977, -0.0019], R_nb_63=1.233 < 2.0).
Verify Steers 123-126, seals (zero esal/scer/bole-branch/Conringia/VAL_DEV/VAULT_FINAL reads), and fig_origin_p2_retained_feasibility.png.
No esal run is authorised; confirm Pillar 2 closure wording ("Pillar 2 closed before outcomes: insufficient information for the registered contrast.").
```
