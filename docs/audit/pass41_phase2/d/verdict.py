import sys,itertools,math,collections
sys.path.insert(0,"/home/oliver/code/weft-phase")
from investigations.tree_of_life import exp_a_order4_pipeline as p
def g(o,ci,cols=(1,1,1,1,1),b="PASS_BORDER",nf=False,pv=1e-9):
    B=lambda k:{"pass_count":int(k)}
    return {"border_gate_evaluated":True,"numerical_failure":nf,"numerical_failure_reasons":[],"waterfall":dict(zip(("col1_fixed_score","col2_pos_oof_gain","col3_beats_rivals_76_live","col4_coding_comb_and_lopo","col5_border_recovery_gate"),map(B,cols))),
     "step_diagnostics":{"col1_or_hat":o,"col1_or_ci95":ci,"col1_p_block":pv,"col1_beta_hat":math.log(o) if o==o and o>0 else o,"col5_border_status":b}}
ok=g(1.08,(1.06,1.10)); neg=g(.92,(.9,.94)); V=lambda *a,**k:(lambda v:(v.verdict,v.sub_label,v.direction,[c for c in v.reason_codes]))(p.compute_order4_verdict(*a,**k))
non=(0,0,0,0,0)
def show(n,*a,**k):
    try: print(f"{n:70s}",V(*a,**k))
    except Exception as e: print(f"{n:70s} RAISED {type(e).__name__} {e}")
S=lambda **k:{"sensitivity_mask_results":k}
full=dict(pm7=ok,pm8=ok,pm15=ok); thin=g(1.07,(1.02,1.12),(1,1,0,0,0))
E=lambda **k:{"secondary_endpoint_results":dict({"thinned_10kb":thin},**k)}
show("baseline",ok,**S(**full),**E())
show("no sensitivity masks, no secondaries",ok)
show("no thinned_10kb",ok,**S(**full))
for m in("pm7","pm8","pm15"): show(f"{m} significant opposite sign",ok,**S(**{**full,m:neg}),**E())
for m in("pm7","pm8","pm15"): show(f"{m} null, CI disjoint",ok,**S(**{**full,m:g(1.0,(.98,1.02),non,pv=.9)}),**E())
show("pm15 null OR1.03 CI(.99,1.07) overlapping",ok,**S(**{**full,"pm15":g(1.03,(.99,1.07),non,pv=.2)}),**E())
show("pm15 FAIL_BORDER_ARTEFACT",ok,**S(**{**full,"pm15":g(1.08,(1.06,1.1),(1,1,1,1,0),"FAIL_BORDER_ARTEFACT")}),**E())
show("pm15 fails col3 (offband rival)",ok,**S(**{**full,"pm15":g(1.08,(1.06,1.1),(1,1,0,0,0))}),**E())
show("pm15 significant, CI disjoint, much smaller",ok,**S(**{**full,"pm15":g(1.02,(1.01,1.03))}),**E())
for e in("bound_B_inv_m_coord","singleton_1p1t","bound_B_strict","bound_C_ts","bound_C_all","clean_bound_B_ts"): show(f"{e} significant opposite sign",ok,**S(**full),**E(**{e:neg}))
show("ALL six other secondaries opposite sign",ok,**S(**full),**E(**{e:neg for e in("bound_B_inv_m_coord","singleton_1p1t","bound_B_strict","bound_C_ts","bound_C_all","clean_bound_B_ts")}))
show("clean endpoint numerical failure",ok,**S(**full),**E(clean_bound_B_ts=g(1.08,(1.06,1.1),non,nf=True)))
show("thinned numerical failure",ok,**S(**full),secondary_endpoint_results={"thinned_10kb":g(1.07,(1.02,1.12),non,nf=True)})
show("thinned NaN",ok,**S(**full),secondary_endpoint_results={"thinned_10kb":g(float('nan'),(1.02,1.12),non)})
show("thinned opposite, n.s., CI overlaps",ok,**S(**full),secondary_endpoint_results={"thinned_10kb":g(.99,(.92,1.07),non,pv=.7)})
show("thinned same sign, CI disjoint below",ok,**S(**full),secondary_endpoint_results={"thinned_10kb":g(1.01,(.97,1.05),non,pv=.7)})
show("primary clear null, pm7 numerical failure",g(1.0,(.99,1.01),non,pv=.9),**S(**{**full,"pm7":g(1.,(.9,1.1),non,nf=True)}),**E())
show("primary null, primary border NUMERICAL_FAILURE",g(1.0,(.99,1.01),non,"NUMERICAL_FAILURE",pv=.9),**S(**full),**E())
show("OR 1.03",g(1.03,(1.02,1.04)),**S(pm7=g(1.03,(1.02,1.04)),pm8=g(1.03,(1.02,1.04)),pm15=g(1.03,(1.02,1.04))),secondary_endpoint_results={"thinned_10kb":g(1.03,(.98,1.08),non)})
show("negative",neg,**S(pm7=neg,pm8=neg,pm15=neg),secondary_endpoint_results={"thinned_10kb":g(.93,(.89,.98),non)})
for bad in (float('nan'),float('inf'),0.,-1.): show(f"primary OR={bad}",g(bad,(1,1.1)))
show("col5 pass_count 0 but status PASS_BORDER",g(1.08,(1.06,1.1),(1,1,1,1,0),"PASS_BORDER"))
show("status NOT_EVALUATED",g(1.08,(1.06,1.1),(1,1,1,1,0),"NOT_EVALUATED"))
print(V.__name__, p.compute_order4_verdict(ok,**S(**full),**E()).summary_text)
# exhaustive: which states reach PASS
c=collections.Counter()
for k in range(6):
  for b in ("PASS_BORDER","FAIL_BORDER_ARTEFACT","AMBIGUOUS_BORDER_NOISE","NUMERICAL_FAILURE","NOT_EVALUATED"):
    for nf in(0,1):
      for m15 in(ok,neg,g(1.,(.98,1.02),non,pv=.9)):
        for th in(thin,None,neg):
          v=V(g(1.08,(1.06,1.1),tuple(int(i<k) for i in range(5)),b,bool(nf)),**S(pm15=m15),secondary_endpoint_results={} if th is None else {"thinned_10kb":th}); c[(k,b,nf,v[0],v[1])]+=1
for k,v in sorted(c.items()):
    if k[3]=="PASS" or (k[0]>=4 and not k[2]): print(k,v)
