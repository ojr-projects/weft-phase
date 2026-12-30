import sys,json,numpy as np
def one(fn,n_seeds=40):
    z=np.load(f'results/order4_evidence/{fn}.npz');f0=int(z['f0_idx']);k=z['block_k'][0];a=k>0;k=k[a];G=z['oof_dll_blk'][0][a][:,f0];n=len(k);out=[]
    for s in range(n_seeds):
        w=np.random.default_rng(1000+s).multinomial(n,np.full(n,1/n),size=2000); out.append(np.quantile((w@G)/(w@k),.0125))
    out=np.array(out);print(fn,'Col2 alpha/2 lower bound: mean %.3e sd %.1e; share of seeds >0: %.3f'%(out.mean(),out.std(),(out>0).mean()))
one(sys.argv[1])
