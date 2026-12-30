import sys,json,numpy as np,math
sys.path.insert(0,'docs/audit/pass42_phase2/d'); import recompute as R
from scipy.stats import norm
J=json.load(open('results/tol_exp_a_order4_real_dev.json'))
print(J.keys()); print(json.dumps(J.get('verdict',J.get('final_verdict')),indent=0)[:3500])
E='results/order4_evidence/'
import glob,os
ch=set()
for f in sorted(glob.glob(E+'*.npz')):
    z=np.load(f)
    if 'blk_contigs' in z: ch|=set(z['blk_contigs'].tolist())
    if 'border_block_ids' in z: ch|={x.split(':')[0].split('|')[0] for x in z['border_block_ids'].tolist()}
    if 'blk_contigs' not in z: continue
    f0=int(z['f0_idx']);O=z['oof_dll_blk'][0];k=z['block_k'][0];g=O.sum(0)/k.sum();per=z['periods_bp']
    r=R.gates(z); rng=np.random.default_rng(1); a=k>0;n=a.sum();w=rng.multinomial(n,np.full(n,1/n),size=2000); tb=(w@O[a][:,f0])/(w@k[a]); 
    o=np.argsort(-g)
    beta=math.log(r['or_'])/float(z['sd_within'][f0]); se=abs(math.log(r['or_'])/r['z']); 
    print(os.path.basename(f),'sum k',round(k.sum()),'blk',n,'gain %.3e'%g[f0],'boot[1.25,2.5,5,97.5]',np.quantile(tb,[.0125,.025,.05,.975]).round(7),'P(<=0)',(tb<=0).mean(),'rank',int((g>g[f0]).sum()+1),'ratio3 %.2f'%(r_:=g[o[0]]/g[f0]),'top',[(round(per[i],2),float('%.3g'%g[i])) for i in o[:6]],'CI %.5f %.5f'%(r['or_']*math.exp(-1.96*se),r['or_']*math.exp(1.96*se)),'97.5CIhi %.5f'%(r['or_']*math.exp(norm.ppf(.9875)*se)),'held',r['held'],'riv',round(r['riv'],2))
    U=z['U_blk_full'][0][:,f0];c=z['blk_contigs'];V=z['V_blk_full'][0][:,f0]
    if 'mask_pm10' in f:
        sd=float(z['sd_within'][f0])
        print('  by chrom',[(x,round(math.exp(sd*U[c==x].sum()/V[c==x].sum()),5),'gain %.2e'%(O[c==x][:,f0].sum()/k[c==x].sum())) for x in np.unique(c)])
        print('  B',r['B']); b=[np.exp(sd*0)]
    # signs of 3bp beta
    i3=int(np.argmin(abs(per-3))); print('  3bp score z', round(float(z['U_blk_full'][0][:,i3].sum()/math.sqrt((z['U_blk_full'][0][:,i3]**2).sum())),2))
print('contigs',ch)
