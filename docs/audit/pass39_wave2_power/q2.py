import json,math
d=json.load(open('results/tol_exp_a_power_waterfall.json'))
print(d['config']); print(d['dev_cohort_summary']); print(json.dumps(d['mde80_summary'])); print(d['fisher_info_retention_summary']); print(d['runtime_sec'])
for sid,r in d['waterfall_by_scenario'].items():
    for k,c in r.items():
        w=c['waterfall'];s=c['step_diagnostics']
        print(sid,k,[w[x]['pass_count'] for x in w],'z',s['col1_median_abs_z_block'],'OR',s['col1_mean_or_hat'],'sd',s['col1_sd_or_hat'],'sdb',s['col1_sd_beta_hat'],'cc',s['col4_coding_comb_pass_given_col3'],'lopo',s['col4_lopo_pass_given_col3'],s['col4_lopo_mean_positive_plants_of_17'],s['col3_verdict_counts'],s['col3_strongest_rival_period_median_bp'], (c['model2_vs_model3'] or {}).get('frac_reps_m2_beats_m3'))
print(json.dumps(d['choice_lab_candidate_level_benchmark'])[:3500])
p=d['paired_3stage_ascertainment']
for a,b in p['arms'].items():
    print(a,b['singleton_vs_bound_B_global_retention'],b['singleton_vs_bound_B_hotspot_retention'],b['paired_stage3b_minus_stage3a_slope_std_mean'],b['paired_stage3b_minus_stage3a_slope_std_ci95'])
    for s,v in b['stages'].items(): print('   ',s,v['mean_events'],v['mean_beta_std_hat'],v['sd_beta_std_hat'],v['paired_slope_bias_std_mean'],v['paired_slope_bias_std_ci95'],v['power_alpha_0p025'])
