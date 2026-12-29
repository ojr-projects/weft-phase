import subprocess,sys,shutil,os,re
R="repo/investigations/tree_of_life/"; PI=R+"exp_a_order4_pipeline.py"; RU=R+"exp_a_order4_runner.py"
P="tests/test_exp_a_order4_pipeline.py"; Q="tests/test_exp_a_order4_runner.py"
VT="TestComputeOrder4VerdictAndRealEntrypoint"; BG="TestRecoveryCorrectedBorderGateCalibration"; VI="TestValidateOrder4Inputs"
fast="-k test_03 -k test_04 -k test_05 -k test_06"
M=[
("verdict: thinned never vetoes",PI,"            thin_disagree = False\n            if thinned_summary is not None:","            thin_disagree = False\n            if False:",P,"-k "+VT),
("verdict: pm15 CI-disjoint branch removed",PI,"elif (not pm15_info[\"col1\"]) and (not pm15_info[\"ci95_overlaps_primary\"]):","elif False:",P,"-k "+VT),
("verdict: thinned CI overlap ignored",PI,"thinned_consistent = bool(same_dir_ep and ov_ep and","thinned_consistent = bool(same_dir_ep and",P,"-k "+VT),
("verdict: sensitivity-mask numerical failure ignored",PI,"            num_fail_masks.append(str(m_key))","            pass",P,"-k "+VT),
("border: correction factor 2(1-q) dropped",PI,"float((2.0 * (1.0 - q_hat) * delta_art) / beta_C)","float(delta_art / beta_C)",P,"-k "+BG),
("border: limit 0.50 -> 0.60",PI,"BORDER_GATE_EXPLAINED_FRAC_LIMIT: float = 0.50","BORDER_GATE_EXPLAINED_FRAC_LIMIT: float = 0.60",P,"-k "+BG),
("border: q_hat from left only",PI,"q_denom = 2.0 * n_C + n_L + n_R","q_denom = 2.0 * n_C + 2.0 * n_L",P,"-k "+BG),
("border: L/R asymmetry rule off",PI,"fail_a_asym = bool(strata_ok and math.isfinite(p_lr) and (p_lr <= alpha))","fail_a_asym = False",P,"-k "+BG),
("validator: fold buffer unchecked",PI,"            if d_min <= float(min_buffer_bp):","            if False:",P,"-k "+VI),
("validator: concordant==primary unchecked",PI,"        (not np.array_equal(pt, ct))\n        or (not np.array_equal(pc, cc))","        False",P,"-k "+VI),
("runner: O_EXCL removed",RU,"os.O_CREAT | os.O_EXCL | os.O_WRONLY","os.O_CREAT | os.O_WRONLY",Q,fast),
("runner: input hashes unchecked",RU,"    for key, live_sha in sorted(live_input_hashes.items()):","    for key, live_sha in []:",Q,fast),
("runner: L/R identity check removed",RU,"        not (k_left.shape == k_right.shape and bool(np.array_equal(k_left, k_right))),","        True,",Q,fast),
("runner: lock seed unchecked",RU,"payload.get(\"canonical_seed\") == int(expected_seed)","True",Q,fast),
("runner: lock authorised_by unchecked",RU,"payload.get(\"authorized_by\") == \"O.J.R.\"","True",Q,fast),
("runner: exact counts unchecked",RU,"if k in observed_counts and observed_counts[k] != int(exp_v):","if False:",Q,fast),
("runner: pipeline validator not called",RU,"        val_info = _validate_inputs_via_pipeline(\n","        val_info = (lambda *a, **k: {})(\n",Q,fast),
("runner: canonical real counts changed",RU,"\"singleton_1p1t\": 74_209","\"singleton_1p1t\": 74_208",Q,fast),
]
env=dict(os.environ,OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="2")
for nm,f,a,b,t,k in M:
    s=open(f).read(); assert s.count(a)==1,(nm,s.count(a)); open(f,"w").write(s.replace(a,b))
    try: p=subprocess.run([sys.executable,"-O","-m","unittest",*k.split(),t],cwd="repo",env=env,capture_output=True,text=True); bad=re.findall(r"^(?:FAIL|ERROR): (\S+)",p.stderr,re.M); print(f"{nm:52s} {'KILLED '+str(bad) if p.returncode else 'SURVIVED'}",flush=True)
    finally: open(f,"w").write(s)
