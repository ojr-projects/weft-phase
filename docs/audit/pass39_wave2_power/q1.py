import json
d=json.load(open('results/tol_exp_a_null_calibration.json'))
print(json.dumps(d['panel_summary'])); print(json.dumps(d['calibration_verdicts'],indent=0)); print(d['metadata']['compute_profile'])
for k,s in d['scenarios'].items():
    print('\n##',k,s['generative_config']); print(s['cohort_stats']); print(s['deff_diagnostics'])
    for a,b in s['corrected_procedure_rates_at_0p025'].items(): print('  ',a,b['k'],b['n'],b['rate'],b['ci_lo'],b['ci_hi'])
    print('  o3',s['oracle3_unclustered_site_se'])
    for o in('oracle1_unrestricted_bg','oracle2_pm4_mask','oof_cv_and_specificity'):
        if o in s: print('  ',o,json.dumps({a:b for a,b in s[o].items() if 'values' not in a}))
b=d['boundary_score_vs_refit_parity']; print(b['overall_summary'],b['boundary_summary'])
