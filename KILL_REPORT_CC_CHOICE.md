# Astra intra-CC rotational choice · closure report

**Close the registered human DEV arm at `2416af5`. G1 stopped and the exploratory G2 analysis triggered HARD_KILL.** AUDIT 1 does not clear. Keep G3 and G4 closed. The earlier Corduroy result stands.

## What failed

The test asked whether sequence geometry predicts which cytosine carries a recorded single substitution within RCCA in UV-rich melanoma, with selectivity for the nucleosome rotational band. The [plan, §§2.3 and 5](docs/novelty_plans/CORDUROY_DISCOVERY_PLAN_ASTRA.md) required both raw and adjusted analyses to pass.

- **G1.** The intentionally broken implementations in oracles #2 and #2b rejected in 6.5% and 10.5% of draws. Both missed the required rate above 25%. Neither G1 definition passed. The builder explicitly marked the subsequent DEV analysis exploratory. [Oracle results](results/cc_choice_dev_oracles.json)
- **G2.** Of 70,339 matched non-CDS, non-recurrent events under the submitted filters, 70,338 were informative. Fixed-frequency association and grouped prediction gains survived. The raw ratio of maximum on-band to maximum sideband power was **1.967**, below the hard floor of 2.0. The paired donor-bootstrap intervals for the power difference covered zero both before and after adjustment. The adjusted ratio of 2.097 cannot rescue the raw result. [Primary results](results/cc_choice_dev_primary.json)
- **Physical interpretation.** The sequence and HeLa choice vectors differed by 42.16° on the same hits. The interval spans the 30° tolerance. No residual enrichment was demonstrated on mapped dyads relative to matched outside sites. The observed prediction contrast and descriptive harmonic swing cannot establish a latent biological magnitude. [Alignment diagnostic](results/cc_choice_dev_a1_a2_diag.json)

## What remains

The data support a conditional association on DEV. Its specificity and causal origin remain unresolved. The strongest registered sideband is at 12.938 bp. Keep the earlier 13.028 bp competitor as a diagnostic observation. Selecting it from these data cannot yield independent confirmation. No further tuning, external staging or unsealing is indicated. The stop gives no tight biological upper bound.

O.J.R., please inspect both Stipulation-S1 plots, [geometry](results/fig_s1_cc_choice_geometry.png) and [diagnostics](results/fig_s1b_cc_choice_diagnostics.png), especially geometry panels a–c and diagnostics panels b and d. Visual alignment remains unsigned.

See the [Pass 27 audit](docs/audit/AUDIT_LOG.md#pass-27--astra-audit-1--human-dev-resubmission--2026-12-24) and [reproducible DEV checks](docs/audit/pass27_astra_dev_check.py) for limitations and quantitative verification.
