# Experiment A — Pre-Set Blind Outer-Band Decision Margins (Pass 41 Ruling B / Steer 195)

- **Generated UTC:** `2026-12-29T19:56:06.051488+00:00` | **Real DEV event positions read:** `False`
- **Generator:** Frozen Order-3 20-col (`±10` primary, true `OR = 1.05`, half-strength `±11..±15` base tail, `R = 50` cohorts/point, target Col-5 power `>= 80%`).
- **Script SHA256:** `ff8073d0ae0c30fdf04e4216767c19d5d9d485c4a276c9db476f4ab486fb485b`

## 1. Pre-Set Numeric Decision Margins (Locked Before Reading Real `DEV`)

| Pooled Whole-Period Band Statistic | Window | Pre-Set Margin (`|obs - pred_20col|`) | Rule |
|---|---|---:|---|
| `mean_gc_pm16_25` | ±16..±25 | `±0.007737` | 95% 100-kb block-bootstrap CI must lie strictly inside `[-0.007737, +0.007737]` |
| `mean_ww_ss_pm16_25` | ±16..±25 | `±0.012498` | 95% 100-kb block-bootstrap CI must lie strictly inside `[-0.012498, +0.012498]` |
| `mean_gc_pm26_35` | ±26..±35 | `±0.002399` | 95% 100-kb block-bootstrap CI must lie strictly inside `[-0.002399, +0.002399]` |
| `mean_ww_ss_pm26_35` | ±26..±35 | `±0.004792` | 95% 100-kb block-bootstrap CI must lie strictly inside `[-0.004792, +0.004792]` |

**Binding Decision Rule (Ruling B Step 4):** `KEEP_20COL` iff ALL 4 95% CIs lie strictly inside their pre-set margins; otherwise `ADD_OUTER_BAND_COLS` ("not significant" alone does not pass).

## 2. Synthetic Sweep Results (`true OR = 1.05`, `±10` Primary Mask, `R = 50`)

| Tail Family | Amp | `Col 1/2/3/4/5` | Col 5 | `ΔGC(±16..25)` | `ΔWW-SS(±16..25)` | `ΔGC(±26..35)` | `ΔWW-SS(±26..35)` |
|---|---:|---|---:|---:|---:|---:|---:|
| `gc_to25` | `0.4000` | `50/50/47/47/47` | `0.940` | `+0.007296` | `-0.014540` | `-0.001432` | `+0.002780` |
| `gc_to25` | `0.5200` | `50/50/16/13/12` | `0.240` | `+0.009500` | `-0.018769` | `-0.001664` | `+0.003285` |
| `gc_to35` | `0.1500` | `50/50/49/49/47` | `0.940` | `+0.002262` | `-0.004493` | `+0.001948` | `-0.003918` |
| `gc_to35` | `0.2700` | `50/50/24/18/18` | `0.360` | `+0.004159` | `-0.008253` | `+0.003815` | `-0.007538` |
| `ww_to25` | `0.0150` | `50/50/50/50/49` | `0.980` | `-0.004753` | `+0.009967` | `+0.000793` | `-0.001552` |
| `ww_to25` | `0.0300` | `50/50/27/15/14` | `0.280` | `-0.009452` | `+0.019810` | `+0.001003` | `-0.002027` |
| `ww_to35` | `0.0200` | `50/50/48/47/45` | `0.900` | `-0.005619` | `+0.011853` | `-0.005297` | `+0.011290` |
| `ww_to35` | `0.0450` | `50/50/0/0/0` | `0.000` | `-0.012214` | `+0.025968` | `-0.011437` | `+0.024359` |

## 3. Threshold Interpolations at 80% Col-5 Power

| Derivation | Bracket `>= 80%` | Bracket `< 80%` | Amp@80% | `|Δ|`@80% |
|---|---|---|---:|---:|
| `gc_to25_on_gc16_25` | `0.4` (`0.940`, `0.007296`) | `0.52` (`0.240`, `0.009500`) | `0.42400` | `0.007737` |
| `gc_to25_on_ww16_25` | `0.4` (`0.940`, `0.014540`) | `0.52` (`0.240`, `0.018769`) | `0.42400` | `0.015386` |
| `ww_to25_on_ww16_25` | `0.015` (`0.980`, `0.009967`) | `0.03` (`0.280`, `0.019810`) | `0.01886` | `0.012498` |
| `gc_to35_on_gc26_35` | `0.15` (`0.940`, `0.001948`) | `0.27` (`0.360`, `0.003815`) | `0.17897` | `0.002399` |
| `gc_to35_on_ww26_35` | `0.15` (`0.940`, `0.003918`) | `0.27` (`0.360`, `0.007538`) | `0.17897` | `0.004792` |
| `ww_to35_on_ww26_35` | `0.02` (`0.900`, `0.011290`) | `0.045` (`0.000`, `0.024359`) | `0.02278` | `0.012742` |

---

## 4. Pass-42 Disclosures (`Steer 213`, Commit `8bb2ae6`)

- **Anti-Leakage Test Scope (`tests/test_exp_a_blind_outer_band_check.py`):** Do not overstate the unit tests as proving that modified code cannot emit single offsets or extra values: in Pass 42, versions altered to print or save extra values failed only the file-hash integrity test. The committed script that actually executed (`investigations/tree_of_life/exp_a_blind_outer_band_check.py`, SHA256 `ff8073d0ae0c30fdf04e4216767c19d5d9d485c4a276c9db476f4ab486fb485b`) contains no single-offset, asymmetric-side, or `10.3 bp` output.
- **Uncommitted `exp_a_order4_pipeline.py` During Blind Real-`DEV` Run:** During the single-shot blind outer-band real-`DEV` check (`results/tol_exp_a_blind_outer_band_real_dev.json`, `f2b250ee...`), `investigations/tree_of_life/exp_a_order4_pipeline.py` had uncommitted edits in the working tree; the pipeline functions actually invoked by `exp_a_blind_outer_band_check.py` are identical in both commits (`d39ff29` and `2c2bc99`).
