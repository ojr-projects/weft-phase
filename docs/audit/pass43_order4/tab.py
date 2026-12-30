import json,re,math,numpy as np,glob
J=json.load(open('results/tol_exp_a_order4_real_dev.json')); T=open('docs/tol_exp_a_order4_real_dev_report.md').read()
nums=[]
def walk(o,p=''):
    if isinstance(o,dict): [walk(v,p+'/'+str(k)) for k,v in o.items()]
    elif isinstance(o,(list,tuple)): [walk(v,p+f'[{i}]') for i,v in enumerate(o)]
    elif isinstance(o,(int,float)) and not isinstance(o,bool): nums.append((float(o),p))
walk(J); V=np.array([abs(x) for x,_ in nums])
body=T.split('## 7.')[0]; body=re.sub(r'`?[0-9a-f]{8,}(\.\.\.)?`?|https?\S+|\]\([^)]*\)','',body)
un=set()
for m in re.finditer(r'(?<![\w.])[+-]?\d[\d,]*\.\d+(?:e[+-]?\d+)?%?',body):
    s=m.group(); pc=s.endswith('%'); t=s.rstrip('%').replace(',',''); mant=t.split('e')[0]; d=len(mant.split('.')[1]); x=abs(float(t)); ex=int(t.split('e')[1]) if 'e' in t else 0
    tol=.51*10**(ex-d); 
    if pc: x/=100; tol/=100
    if not (np.abs(V-x)<=tol+1e-12).any(): un.add((s,body[max(0,m.start()-45):m.end()+15].replace('\n',' ')))
for u in sorted(un): print(u)
print(len(un),'decimals not found directly')
z=np.load('results/order4_evidence/mask_pm10.npz'); print('contigs',set(z['blk_contigs'].tolist()),'border ids',z['border_block_ids'][:4],'per min/max',z['periods_bp'].min(),z['periods_bp'].max())
for f in glob.glob('results/order4_evidence/*.npz'):
    q=np.load(f)
    if 'blk_contigs' in q: assert set(q['blk_contigs'].tolist())<={'chr1','chr4','chr7','chr10'},f
for k,v in J['border_breakdowns_pm10'].items(): print(k,str(v)[:300])
print(J['input_validation'] if len(str(J['input_validation']))<2500 else str(J['input_validation'])[:2500])
