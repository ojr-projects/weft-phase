import json,math,numpy as np
from scipy.stats import beta,binom
z=1.959963984540054
def wil(k,n):
    p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z/d*math.sqrt(p*(1-p)/n+z*z/4/n/n);return c-h,c+h
a=json.load(open('src/results/tol_exp_a_null_calibration.json'));b=json.load(open('src/results/tol_exp_a_power_waterfall.json'))
bad=0;n=0
def walk(o):
    global bad,n
    if isinstance(o,dict):
        if {'k','n','ci_lo','ci_hi'}<=set(o): l,h=wil(o['k'],o['n']);n+=1;bad+=abs(max(0,l)-o['ci_lo'])>2e-5 or abs(h-o['ci_hi'])>2e-5
        if 'pass_count' in o: l,h=wil(o['pass_count'],o['n_reps']);n+=1;bad+=abs(max(0,l)-o['wilson_ci95'][0])>2e-5 or abs(min(1,h)-o['wilson_ci95'][1])>2e-5
        for v in o.values(): walk(v)
walk(a);walk(b);print('Wilson checked',n,'mismatch',bad)
for N in(24,40,100,120):
    k=max(k for k in range(N) if wil(k,N)[0]<=.025);print(N,'draws: gate still passes at',k,k/N,'| P(pass) if true err .05,.075,.10:',[round(binom.cdf(k,N,e),3) for e in(.05,.075,.1)])
print('pooled 11/420',wil(11,420),'0/40',wil(0,40),'0/100 exact two-sided upper',beta.ppf(.975,1,100),'one-sided',1-.05**.01)
R=b['mde80_summary']
def mde(r,o):
    for i in range(len(o)-1):
        if r[i]<.8<=r[i+1]: f=(.8-r[i])/(r[i+1]-r[i]);return math.exp(math.log(o[i])+f*math.log(o[i+1]/o[i]))
    return o[0] if r[0]>=.8 else np.nan
rng=np.random.default_rng(1)
for k,v in R.items():
    o=v['or_grid'];r=np.array(v['col4_rates']);D=[]
    for _ in range(4000):
        q=rng.beta(r*100+.5,100-r*100+.5);D.append(mde(list(q),o))
    print(k,'col1',round(mde(v['col1_rates'],o),5),v['mde80_col1_or'],'col4',round(mde(list(r),o),5),v['mde80_col4_joint_or'],'MC 95%',np.round(np.nanpercentile(D,[2.5,97.5]),4))
arms=b['paired_3stage_ascertainment']['arms']
for q in('arm_B_target_OR1p05','arm_B_target_OR1p08'):
    A=arms[q];
    for s in('stage3a_bound_B','stage3b_singleton_1p1t'):
        x=A['stages'][s];c=x['paired_slope_bias_std_ci95'];t=A['beta_std_true'];print(q,s,'atten %',round(100*x['paired_slope_bias_std_mean']/t,1),[round(100*y/t,1) for y in c])
