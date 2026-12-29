# independent generator: per-insertion recovery classes, unequal borders, noise; scored with the frozen gate. Synthetic only.
import sys,math,numpy as np,multiprocessing as mp
sys.path[:0]=["/home/oliver/code/weft-phase","/home/oliver/code/weft-phase/tests"]
import importlib.util as iu
sp=iu.spec_from_file_location("tp","/home/oliver/code/weft-phase/tests/test_exp_a_order4_pipeline.py"); tp=iu.module_from_spec(sp); sp.loader.exec_module(tp)
C=tp.TestRecoveryCorrectedBorderGateCalibration; C.setUpClass(); pipe=tp.pipe
sg=lambda x:1/(1+np.exp(-x)); lg=lambda q:math.log(q/(1-q))
def soft(eta):
    e=np.exp(eta-np.maximum.reduceat(eta,C.off)[C.ti]); return e/np.add.reduceat(e,C.off)[C.ti]/C.sz_a.size
def draw(r,b=0,gL=0,gR=0,qs=((1,.254,.254),),noise=0,scale=1):
    p=soft(C.base+b*C.zs); lc=0;ll=0;lr=0
    for w,a,c in qs:
        L=sg(lg(a)+gL*C.zs);R=sg(lg(c)+gR*C.zs); lc=lc+w*p*L*R; ll=ll+w*p*L*(1-R); lr=lr+w*p*R*(1-L)
    N=150529/1.2*scale/lc.sum(); a=noise/(1-noise)*N*ll.sum()
    out=[]
    for lam in(N*ll+a*C.p0,N*lr+a*C.p0,N*lc):
        k=r.poisson(lam); m=k>0; out.append(pipe.SparseDrawEvents(C.ti[m],C.lc[m],k[m].astype(float)))
    return out
def one(a):
    kw,s=a; L,R,Co=draw(np.random.default_rng(s),**kw)
    g=pipe.evaluate_border_recovery_gate(C.src,L,R,Co,n_blocks=C.n_blocks,sd_within_f0=C.sd,f0_idx=C.f0)
    return g["border_status"],g["concordant_or"],g["border_corrected_or"],g["artefact_share_corr"],g["q_hat"],g["fail_reasons"]
l=math.log
het=((.75,.10,.10),(.25,.42,.42)); vh=((.9,.05,.05),(.1,.62,.62))
SC=[("true 1.05",dict(b=l(1.05))),("true 1.03+tilt .015",dict(b=l(1.03),gL=.015,gR=.015)),("true 1.03+tilt .02",dict(b=l(1.03),gL=.02,gR=.02)),("true 1.035+tilt .015",dict(b=l(1.035),gL=.015,gR=.015)),("true 1.04+tilt .01",dict(b=l(1.04),gL=.01,gR=.01)),("true 1.02+tilt .02",dict(b=l(1.02),gL=.02,gR=.02)),
("null tilt .02",dict(gL=.02,gR=.02)),("null tilt .04 left only",dict(gL=.04)),("true 1.03+left-only tilt .02",dict(b=l(1.03),gL=.02)),
("true 1.05 unequal q .15/.40",dict(b=l(1.05),qs=((1,.15,.40),))),("null tilt .04 unequal q .15/.40",dict(gL=.04,gR=.04,qs=((1,.15,.40),))),("null left tilt .06/right .02",dict(gL=.06,gR=.02)),
("true 1.05 two-class q",dict(b=l(1.05),qs=het)),("null tilt .04 two-class q",dict(gL=.04,gR=.04,qs=het)),("true 1.02+tilt .03 two-class q",dict(b=l(1.02),gL=.03,gR=.03,qs=het)),("true 1.02+tilt .03 strongly two-class q",dict(b=l(1.02),gL=.03,gR=.03,qs=vh)),("true 1.02+tilt .02 strongly two-class q",dict(b=l(1.02),gL=.02,gR=.02,qs=vh)),("null tilt .03 strongly two-class q",dict(gL=.03,gR=.03,qs=vh)),
("true 1.05 noise 25%",dict(b=l(1.05),noise=.25)),("true 1.05 noise 40%",dict(b=l(1.05),noise=.4)),("true 1.08 noise 40%",dict(b=l(1.08),noise=.4)),("true 1.05 noise 50%",dict(b=l(1.05),noise=.5))]
if __name__=="__main__":
    n=int(sys.argv[1]); print(f"{'scenario':44s} PASS FAIL AMB NUM | rawOR corrOR share qhat | PASS&raw>=1.05&corr<1.05")
    with mp.Pool(4) as P:
        for i,(nm,kw) in enumerate(SC):
            o=P.map(one,[(kw,10**5*i+k) for k in range(n)]); st=[x[0] for x in o]; f=lambda s:sum(x==s for x in st)
            a=np.array([x[1:5] for x in o]); bad=sum(x[0]=="PASS_BORDER" and x[1]>=1.05 and x[2]<1.05 for x in o)
            print(f"{nm:44s} {f('PASS_BORDER'):3d} {f('FAIL_BORDER_ARTEFACT'):3d} {f('AMBIGUOUS_BORDER_NOISE'):3d} {f('NUMERICAL_FAILURE'):3d} | {a[:,0].mean():.4f} {a[:,1].mean():.4f} {np.median(a[:,2]):.3f} {a[:,3].mean():.3f} | {bad}",flush=True)
